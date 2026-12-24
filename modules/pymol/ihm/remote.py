"""Fetching the files that an entry refers to, like the members of a Zenodo
zip archive, read with HTTP range requests and cached under fetch_path.
Knows nothing about IHM categories.
"""

from __future__ import annotations

import bisect
import http.client
import io
import json
import os
import posixpath
import re
import sys
import tarfile
import time
import urllib.error
import urllib.parse
import urllib.request
import zipfile
from dataclasses import dataclass, field
from functools import partial
from typing import TYPE_CHECKING, Any

from pymol import CmdException, colorprinting

if TYPE_CHECKING:
    from _typeshed import WriteableBuffer
    from collections.abc import Callable, Iterator

cmd = sys.modules["pymol.cmd"]

ZENODO_API = 'https://zenodo.org/api/records/{}'
ZENODO_RECORD_RE = re.compile(r'https?://zenodo\.org/records?/(\d+)/?$')
ZENODO_DOI_RE = re.compile(r'10\.5281/zenodo\.(\d+)$', re.I)
ARCHIVE_SUFFIXES = ('.zip', '.tar', '.tar.gz', '.tgz')
ARCHIVE_DIR = '_archive'
TIMEOUT = 60
MAX_RETRIES = 4
MB = 1e6

# bytes read with the zip central directory, and limits for merging the
# byte ranges of neighboring members into one request
TAIL_BYTES = 1 << 18
MAX_GAP = 1 << 20
MAX_REQUEST = 64 << 20


@dataclass
class Source:
    """Files to fetch from one external reference (a URL or DOI)."""
    url: str
    doi: str
    in_archive: bool
    cache_dir: str
    files: dict[str, str] = field(default_factory=dict)  # path -> cache file


@dataclass
class Download:
    url: str
    nbytes: int | None  # None if the server does not tell the size
    run: Callable[[], None]
    sizes: dict[str, int] = field(default_factory=dict)  # cache file -> bytes


class _NoRanges(Exception):
    """The server does not answer HTTP range requests."""


def clean_path(path: str) -> str:
    """Normalize a deposited file path to a relative POSIX path."""
    parts = posixpath.normpath(path.replace('\\', '/')).split('/')
    return '/'.join(p for p in parts if p not in ('', '.', '..'))


def match_member(names: list[str], path: str) -> str | None:
    """Find the archive member for a deposited file path.

    Archives often have another top-level folder than the deposited path,
    so leading folders are dropped until exactly one member matches.
    """
    path = clean_path(path)
    names = [n for n in names if not n.endswith('/')]
    if path in names:
        return path
    parts = path.split('/')
    for i in range(len(parts)):
        tail = '/'.join(parts[i:])
        hits = [n for n in names if n == tail or n.endswith('/' + tail)]
        if hits:
            return hits[0] if len(hits) == 1 else None
    return None


def _url_name(url: str) -> str:
    return posixpath.basename(urllib.parse.urlparse(url).path)


class _Response:
    """An HTTP response whose body is read on demand.

    :ivar url: URL after redirects
    :raises CmdException: from content and iter_content on network errors
    """

    def __init__(self, url: str,
                 handle: http.client.HTTPResponse | urllib.error.HTTPError
                 ) -> None:
        self.url = getattr(handle, 'url', None) or url
        self.status_code: int = handle.code
        self.headers = handle.headers
        self._handle = handle
        self._content: bytes | None = None

    @property
    def content(self) -> bytes:
        if self._content is None:
            self._content = b''.join(self.iter_content(1 << 20))
        return self._content

    def iter_content(self, chunk_size: int) -> Iterator[bytes]:
        try:
            while chunk := self._handle.read(chunk_size):
                yield chunk
        except (OSError, http.client.HTTPException) as e:
            raise CmdException(f'{self.url}: {e}') from e

    def json(self) -> Any:
        return json.loads(self.content)

    def close(self) -> None:
        self._handle.close()


class _SameMethodRedirect(urllib.request.HTTPRedirectHandler):
    """Follow redirects with the original method, so HEAD stays HEAD
    (Python 3.9 turns it into GET, downloading the whole file)."""

    def redirect_request(self, req, fp, code, msg, headers, newurl):
        new = super().redirect_request(req, fp, code, msg, headers, newurl)
        if new is not None:
            new.method = req.get_method()
        return new


def _open(method: str, url: str, headers: dict[str, str]) -> _Response:
    """One HTTP request, following redirects. Error statuses are returned
    as responses, not raised.

    :raises CmdException: on connection errors and invalid URLs
    """
    headers = {'User-Agent': f'PyMOL/{cmd.get_version()[0]}', **headers}
    try:
        req = urllib.request.Request(url, headers=headers, method=method)
        opener = urllib.request.build_opener(_SameMethodRedirect)
        return _Response(url, opener.open(req, timeout=TIMEOUT))
    except urllib.error.HTTPError as e:
        return _Response(url, e)
    except (OSError, ValueError, http.client.HTTPException) as e:
        raise CmdException(f'{url}: {e}') from e


def _request(method: str, url: str, *,
             headers: dict[str, str] | None = None) -> _Response:
    """HTTP request that waits and retries while rate limited, as Zenodo
    is after a few dozen quick requests.

    :raises CmdException: on connection errors
    """
    for attempt in range(MAX_RETRIES):
        r = _open(method, url, headers or {})
        if r.status_code not in (429, 503) or attempt == MAX_RETRIES - 1:
            break
        r.close()
        try:
            delay = min(float(r.headers.get('Retry-After', '')), 60.0)
        except ValueError:
            delay = 5.0 * 2**attempt
        colorprinting.warning(f' IHM: server busy, retrying in {delay:.0f} s')
        time.sleep(delay)
    return r


class _RangeFile(io.RawIOBase):
    """Read-only, seekable remote file over HTTP range requests. Reads
    within the last fetched span are served from memory."""

    def __init__(self, url: str, size: int) -> None:
        self.url, self.size, self.pos = url, size, 0
        self.span: tuple[int, bytes] = (0, b'')

    def readable(self) -> bool:
        return True

    def seekable(self) -> bool:
        return True

    def tell(self) -> int:
        return self.pos

    def seek(self, offset: int, whence: int = io.SEEK_SET) -> int:
        self.pos = (0, self.pos, self.size)[whence] + offset
        return self.pos

    def fetch(self, start: int, end: int) -> None:
        """Download bytes [start, end) unless already in memory.

        :raises _NoRanges: if the server sends anything but that range
        """
        begin, data = self.span
        if begin <= start and end <= begin + len(data):
            return
        r = _request('GET', self.url,
                     headers={'Range': f'bytes={start}-{end - 1}'})
        if r.status_code != 206:
            r.close()
            raise _NoRanges(self.url)
        self.span = (start, r.content)

    def readinto(self, buffer: WriteableBuffer, /) -> int:
        buf = memoryview(buffer).cast('B')
        end = min(self.pos + len(buf), self.size)
        if end <= self.pos:
            return 0
        self.fetch(self.pos, end)
        begin, data = self.span
        n = end - self.pos
        buf[:n] = data[self.pos - begin:end - begin]
        self.pos = end
        return n


def _member_spans(zf: zipfile.ZipFile, infos: list[zipfile.ZipInfo]
                  ) -> list[tuple[int, int, list[zipfile.ZipInfo]]]:
    """Byte ranges that hold the given members, merging close neighbors.
    A member ends where the next one (or the central directory) starts."""
    offsets = sorted({i.header_offset for i in zf.infolist()} | {zf.start_dir})
    spans: list[tuple[int, int, list[zipfile.ZipInfo]]] = []
    for info in sorted(infos, key=lambda i: i.header_offset):
        start = info.header_offset
        end = offsets[bisect.bisect_right(offsets, start)]
        if spans and start - spans[-1][1] <= MAX_GAP and \
                end - spans[-1][0] <= MAX_REQUEST:
            spans[-1] = (spans[-1][0], end, spans[-1][2] + [info])
        else:
            spans.append((start, end, [info]))
    return spans


def _write(path: str, data: bytes) -> None:
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path + '.part', 'wb') as handle:
        handle.write(data)
    os.replace(path + '.part', path)


def _download(url: str, path: str) -> None:
    r = _request('GET', url)
    try:
        if r.status_code != 200:
            raise CmdException(f'{url}: HTTP {r.status_code}')
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path + '.part', 'wb') as handle:
            for chunk in r.iter_content(1 << 20):
                handle.write(chunk)
    finally:
        r.close()
    os.replace(path + '.part', path)


def _extract(names: list[str], read: Callable[[str], bytes],
             files: dict[str, str]) -> None:
    for path, target in files.items():
        member = match_member(names, path)
        if member:
            _write(target, read(member))


def _read_tar_member(tf: tarfile.TarFile, name: str) -> bytes:
    handle = tf.extractfile(name)
    if handle is None:
        raise CmdException(f'not a file: {name}')
    return handle.read()


def _extract_local(archive: str, files: dict[str, str]) -> None:
    if zipfile.is_zipfile(archive):
        with zipfile.ZipFile(archive) as zf:
            _extract(zf.namelist(), zf.read, files)
    else:
        with tarfile.open(archive) as tf:
            _extract(tf.getnames(), partial(_read_tar_member, tf), files)


def _download_archive(url: str, archive: str, files: dict[str, str]) -> None:
    _download(url, archive)
    _extract_local(archive, files)


def _plan_remote_zip(url: str, size: int,
                     files: dict[str, str]) -> Download | None:
    """Plan reading only the needed members of a remote zip archive.

    :return: None if the archive has none of the files
    :raises _NoRanges: if the server does not support range requests
    """
    remote = _RangeFile(url, size)
    remote.fetch(max(0, size - TAIL_BYTES), size)
    zf = zipfile.ZipFile(remote)
    names = zf.namelist()
    targets: dict[str, list[str]] = {}
    for path, target in files.items():
        member = match_member(names, path)
        if member:
            targets.setdefault(member, []).append(target)
    if not targets:
        return None
    infos = [zf.getinfo(m) for m in targets]
    spans = _member_spans(zf, infos)
    sizes = {t: i.compress_size for i in infos for t in targets[i.filename]}

    def run() -> None:
        for start, end, infos in spans:
            remote.fetch(start, end)
            for info in infos:
                data = zf.read(info)
                for target in targets[info.filename]:
                    _write(target, data)

    return Download(url, sum(end - start for start, end, _ in spans), run,
                     sizes)


def _remote_size(r: _Response) -> int | None:
    """Size of the file of a HEAD response, asking for its first byte when
    the server sends no Content-Length (Content-Range has the total)."""
    if r.headers.get('Content-Length', '').isdigit():
        return int(r.headers['Content-Length'])
    try:
        probe = _request('GET', r.url, headers={'Range': 'bytes=0-0'})
    except CmdException:
        return None
    probe.close()
    total = probe.headers.get('Content-Range', '').rpartition('/')[2]
    return int(total) if probe.status_code == 206 and total.isdigit() else None


def _candidates(src: Source) -> Iterator[tuple[str, str, int | None, bool]]:
    """Files that may hold the wanted ones: the referenced URL, then the
    files of its Zenodo record (for record pages and broken links).

    :return: (url, file name, size, is the referenced URL)
    """
    if src.url and not ZENODO_RECORD_RE.match(src.url):
        try:
            r = _request('HEAD', src.url)
        except CmdException:
            r = None
        if r is not None and r.status_code == 200 and \
                'text/html' not in r.headers.get('Content-Type', ''):
            yield r.url, _url_name(r.url), _remote_size(r), True

    match = ZENODO_RECORD_RE.match(src.url) or ZENODO_DOI_RE.search(src.doi)
    if not match:
        return
    try:
        r = _request('GET', ZENODO_API.format(match.group(1)))
        files = r.json().get('files', []) if r.status_code == 200 else []
    except (CmdException, ValueError):
        return
    referenced = _url_name(src.url)
    for f in sorted(files, key=lambda f: f.get('key') != referenced):
        url, size = f.get('links', {}).get('self'), f.get('size')
        if url and f.get('key'):
            yield url, f['key'], size if isinstance(size, int) else None, False


def plan_download(src: Source) -> Download | None:
    """Find the file that holds the source's files and what fetching costs.

    :return: None if no file was found
    """
    archive_dir = os.path.join(src.cache_dir, ARCHIVE_DIR)
    if os.path.isdir(archive_dir):
        for name in os.listdir(archive_dir):
            if not name.endswith('.part'):
                archive = os.path.join(archive_dir, name)
                return Download(archive, 0,
                                 partial(_extract_local, archive, src.files))

    for url, name, size, primary in _candidates(src):
        lower = name.lower()
        if lower.endswith('.zip') and size:
            try:
                download = _plan_remote_zip(url, size, src.files)
                if download is None:
                    continue
                return download
            except _NoRanges:
                pass  # download the whole archive below
            except (CmdException, OSError, zipfile.BadZipFile):
                continue
        if lower.endswith(ARCHIVE_SUFFIXES):
            archive = os.path.join(archive_dir, name)
            return Download(url, size, partial(_download_archive, url,
                                                archive, src.files))
        for path, target in src.files.items():
            if name == posixpath.basename(clean_path(path)) or (
                    primary and not src.in_archive and len(src.files) == 1):
                return Download(url, size, partial(_download, url, target),
                                 {target: size} if size else {})
    return None


def cache_dir(path: str, url: str, doi: str) -> str:
    key = url.split('://', 1)[-1] or doi
    return os.path.join(path, 'ihm', re.sub(r'[^\w.-]+', '_', key).strip('_'))



def run_downloads(downloads: list[Download]) -> None:
    """Fetch the planned files, warning about failures instead of raising."""
    for download in downloads:
        try:
            download.run()
        except (CmdException, _NoRanges, OSError, zipfile.BadZipFile,
                tarfile.TarError) as e:
            colorprinting.warning(f' IHM: failed to fetch {download.url}: {e}')
