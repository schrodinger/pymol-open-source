"""IHM localization densities (PYMOL-5417): maps stored outside the mmCIF."""

from __future__ import annotations

import http.client
import http.server
import io
import json
import re
import shutil
import socket
import sys
import threading
import zipfile
from collections.abc import Iterator
from pathlib import Path
from typing import Any
from unittest.mock import Mock, patch

import pytest

from pymol import CmdException, cmd, ihm, test_utils
from pymol.ihm import cif, remote

CIF = Path(test_utils.datafile('ihm/ihm1.cif'))
MRC = Path(test_utils.datafile('ihm/density.mrc')).read_bytes()
ARCHIVE_URL = 'https://zenodo.org/record/1000001/files/densities.zip'
FILE_URL = 'https://zenodo.org/record/1000002/files/cluster2_B.mrc'
API_URL = 'https://zenodo.org/api/records/1000001'
CONTENT_URL = 'https://zenodo.org/api/records/1000001/files/densities.zip/content'
MEMBERS = ['densities/cluster1/A_N.mrc', 'densities/cluster1/A_C.mrc',
           'densities/cluster1/B.mrc', 'densities/cluster2/A.mrc']
PADDING = 2 << 20

ALL_MAPS = ['ihm1_e1_A_1-50', 'ihm1_e1_A_51-100', 'ihm1_e1_B', 'ihm1_e2_A',
            'ihm1_e2_B']


def _zip(members: list[str] = MEMBERS) -> bytes:
    """Archive with a large unrelated member ahead of the densities."""
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, 'w') as zf:
        zf.writestr('densities/models.dcd', b'x' * PADDING)
        for name in members:
            zf.writestr(name, MRC, zipfile.ZIP_DEFLATED)
    return buf.getvalue()


class FakeResponse:

    def __init__(self, url: str, status_code: int, content: bytes = b'',
                 headers: dict[str, str] | None = None) -> None:
        self.url, self.status_code, self.content = url, status_code, content
        self.headers = http.client.HTTPMessage()
        for key, value in (headers or {}).items():
            self.headers[key] = value

    def iter_content(self, chunk_size: int = 1) -> Iterator[bytes]:
        for i in range(0, len(self.content), chunk_size):
            yield self.content[i:i + chunk_size]

    def json(self) -> Any:
        return json.loads(self.content)

    def close(self) -> None:
        pass


class BrokenResponse(FakeResponse):
    """Fails while reading the body, like remote._Response does when the
    connection is reset."""

    @property
    def content(self) -> bytes:
        raise CmdException(f'{self.url}: connection reset')

    @content.setter
    def content(self, value: bytes) -> None:
        pass


class FakeWeb:
    """Serves fixed URLs, answering range requests like Zenodo does.

    :param length: send Content-Length with HEAD responses
    :param broken: URLs whose range responses fail while being read
    """

    def __init__(self, files: dict[str, bytes], ranges: bool = True,
                 length: bool = True, broken: tuple[str, ...] = ()) -> None:
        self.files, self.ranges = files, ranges
        self.length, self.broken = length, broken
        self.log: list[tuple[str, str, str | None]] = []
        self.sent: dict[str, int] = {}

    def __call__(self, method: str, url: str, *,
                 headers: dict[str, str] | None = None,
                 **kwargs: Any) -> FakeResponse:
        rng = (headers or {}).get('Range')
        self.log.append((method, url, rng))
        data = self.files.get(url)
        if data is None:
            return FakeResponse(url, 404, b'not found')
        head = {'Content-Length': str(len(data))} if self.length else {}
        if method == 'HEAD':
            return FakeResponse(url, 200, b'', head)
        if rng and self.ranges:
            start, end = map(int, rng.removeprefix('bytes=').split('-'))
            head = {'Content-Range': f'bytes {start}-{end}/{len(data)}'}
            data, status = data[start:end + 1], 206
            if url in self.broken:
                return BrokenResponse(url, status, data, head)
        else:
            status = 200
        self.sent[url] = self.sent.get(url, 0) + len(data)
        return FakeResponse(url, status, data, head)


@pytest.fixture
def web() -> Iterator[FakeWeb]:
    fake = FakeWeb({ARCHIVE_URL: _zip(), FILE_URL: MRC})
    with patch.object(remote, '_request', fake):
        yield fake


def _members(group: str) -> list[str]:
    """Direct children of a group, in creation order."""
    return [e[0] for e in cmd.get_session('', 1)['names'] if e and e[6] == group]


def test_read_localization_densities() -> None:
    rows = ihm.read_localization_densities(CIF.read_text())
    assert [(d.ensemble_id, d.ensemble_name, d.asym_id, d.seq_range)
            for d in rows] == [
                ('1', 'Cluster 1', 'A', '1-50'),
                ('1', 'Cluster 1', 'A', '51-100'),
                ('1', 'Cluster 1', 'B', '1-80'),
                ('2', 'Cluster 2', 'A', '1-50'),
                ('2', 'Cluster 2', 'B', '1-80'),
            ]
    assert [d.file_path for d in rows] == MEMBERS + ['cluster2_B.mrc']
    assert [(d.url, d.in_archive) for d in rows[3:]] == [(ARCHIVE_URL, True),
                                                         (FILE_URL, False)]
    assert rows[0].doi == '10.5281/zenodo.1000001'


def test_read_without_densities() -> None:
    assert ihm.read_localization_densities(
        Path(test_utils.datafile('1bna.cif')).read_text()) == []


@pytest.mark.parametrize('path, member', [
    ('densities/b.mrc', 'densities/b.mrc'),
    ('densities/a.mrc', 'repo-1.0/densities/a.mrc'),
    ('old/densities/a.mrc', 'repo-1.0/densities/a.mrc'),
    ('repo/../densities/a.mrc', 'repo-1.0/densities/a.mrc'),
    ('z/c/d.mrc', None),
    ('missing.mrc', None),
])
def test_match_member(path: str, member: str | None) -> None:
    names = ['repo-1.0/densities/a.mrc', 'densities/b.mrc', 'x/c/d.mrc',
             'y/c/d.mrc', 'densities/']
    assert remote.match_member(names, path) == member


def test_fetch_from_archive(web: FakeWeb, tmp_path: Path) -> None:
    names = ihm.fetch_ihm_densities(str(CIF), path=str(tmp_path))
    assert names == ALL_MAPS
    for name in names:
        assert cmd.get_type(name) == 'object:map'
    assert _members('ihm1_e1') == ALL_MAPS[:3]
    assert _members('ihm1_e2') == ALL_MAPS[3:]
    assert _members('ihm1_densities') == ['ihm1_e1', 'ihm1_e2']
    assert _members('') == ['ihm1_densities']
    assert cmd.get_extent('ihm1_e2_B') == [[10., 20., 30.], [16., 26., 36.]]

    # only the density members were read, not the large unrelated one
    assert all(rng for method, url, rng in web.log
               if method == 'GET' and url == ARCHIVE_URL)
    assert web.sent[ARCHIVE_URL] < PADDING
    cached = sorted(p.name for p in tmp_path.rglob('*.mrc') if p.is_file())
    assert cached == ['A.mrc', 'A_C.mrc', 'A_N.mrc', 'B.mrc', 'cluster2_B.mrc']


def test_second_fetch_uses_cache(web: FakeWeb, tmp_path: Path) -> None:
    ihm.fetch_ihm_densities(str(CIF), path=str(tmp_path))
    cmd.delete('*')
    web.log.clear()
    assert ihm.fetch_ihm_densities(str(CIF), path=str(tmp_path)) == ALL_MAPS
    assert web.log == []


def test_refetch_replaces_maps(web: FakeWeb, tmp_path: Path) -> None:
    ihm.fetch_ihm_densities(str(CIF), chain='B', path=str(tmp_path))
    ihm.fetch_ihm_densities(str(CIF), chain='B', path=str(tmp_path))
    assert cmd.count_states('ihm1_e1_B') == 1


def test_filter_chain(web: FakeWeb, tmp_path: Path) -> None:
    names = ihm.fetch_ihm_densities(str(CIF), chain='B', name='mine',
                                    path=str(tmp_path))
    assert names == ['mine_e1_B', 'mine_e2_B']
    assert cmd.get_names('all') == ['mine_e1_B', 'mine_e2_B', 'mine_e1',
                                    'mine_e2', 'mine_densities']


def test_filter_matches_nothing(web: FakeWeb, tmp_path: Path) -> None:
    with pytest.raises(CmdException, match='no localization densities'):
        ihm.fetch_ihm_densities(str(CIF), chain='Z', path=str(tmp_path))


def test_no_densities(tmp_path: Path) -> None:
    with pytest.raises(CmdException, match='no localization densities'):
        ihm.fetch_ihm_densities(test_utils.datafile('1bna.cif'),
                                path=str(tmp_path))


def test_max_size(web: FakeWeb, tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    with pytest.raises(CmdException, match='max_size'):
        ihm.fetch_ihm_densities(str(CIF), max_size=0.001, path=str(tmp_path))
    assert re.search(r' IHM: 4 files, [\d.]+ MB from https://',
                     capsys.readouterr().out)
    assert cmd.get_names('all') == []
    assert not [p for p in tmp_path.rglob('*') if p.is_file()]
    assert all(method == 'HEAD' or rng for method, _, rng in web.log)


def test_without_range_support(tmp_path: Path) -> None:
    """Servers that ignore Range get the whole archive, which is kept."""
    web = FakeWeb({ARCHIVE_URL: _zip(), FILE_URL: MRC}, ranges=False)
    with patch.object(remote, '_request', web):
        names = ihm.fetch_ihm_densities(str(CIF), path=str(tmp_path))
    assert names == ALL_MAPS
    assert len(list(tmp_path.rglob('densities.zip'))) == 1


def test_size_from_range_without_content_length(tmp_path: Path) -> None:
    web = FakeWeb({ARCHIVE_URL: _zip(), FILE_URL: MRC}, length=False)
    with patch.object(remote, '_request', web):
        names = ihm.fetch_ihm_densities(str(CIF), path=str(tmp_path))
    assert names == ALL_MAPS
    assert web.sent[ARCHIVE_URL] < PADDING


def test_unknown_size_needs_max_size_zero(tmp_path: Path) -> None:
    """Without Content-Length or ranges, max_size cannot be checked."""
    web = FakeWeb({ARCHIVE_URL: _zip(), FILE_URL: MRC}, ranges=False,
                  length=False)
    with patch.object(remote, '_request', web):
        with pytest.raises(CmdException, match='max_size=0'):
            ihm.fetch_ihm_densities(str(CIF), path=str(tmp_path))
        assert not [p for p in tmp_path.rglob('*') if p.is_file()]
        names = ihm.fetch_ihm_densities(str(CIF), max_size=0,
                                        path=str(tmp_path))
    assert names == ALL_MAPS


def test_read_error_while_planning(tmp_path: Path,
                                   capsys: pytest.CaptureFixture[str]) -> None:
    web = FakeWeb({ARCHIVE_URL: _zip(), FILE_URL: MRC}, broken=(ARCHIVE_URL,))
    with patch.object(remote, '_request', web):
        names = ihm.fetch_ihm_densities(str(CIF), path=str(tmp_path))
    assert names == ['ihm1_e2_B']
    assert 'not found at ' + ARCHIVE_URL in capsys.readouterr().out


@pytest.mark.parametrize('url', [
    'https://zenodo.org/record/1000001',  # record page, not a file
    'https://zenodo.org/record/10.5281/files/densities.zip',  # broken link
])
def test_zenodo_record_fallback(url: str, tmp_path: Path) -> None:
    cif = tmp_path / 'ihm1.cif'
    cif.write_text(CIF.read_text().replace(ARCHIVE_URL, url))
    record = {'files': [
        {'key': 'paper.pdf', 'size': 10,
         'links': {'self': API_URL + '/files/paper.pdf/content'}},
        {'key': 'densities.zip', 'size': len(_zip()),
         'links': {'self': CONTENT_URL}},
    ]}
    web = FakeWeb({API_URL: json.dumps(record).encode(),
                   CONTENT_URL: _zip(), FILE_URL: MRC})
    with patch.object(remote, '_request', web):
        names = ihm.fetch_ihm_densities(str(cif), path=str(tmp_path))
    assert names == ALL_MAPS
    assert web.sent[CONTENT_URL] < PADDING


def test_archive_with_top_level_folder(tmp_path: Path) -> None:
    web = FakeWeb({ARCHIVE_URL: _zip(['repo-v1/' + m for m in MEMBERS]),
                   FILE_URL: MRC})
    with patch.object(remote, '_request', web):
        names = ihm.fetch_ihm_densities(str(CIF), path=str(tmp_path))
    assert names == ALL_MAPS


def test_missing_member_is_skipped(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    web = FakeWeb({ARCHIVE_URL: _zip(MEMBERS[:2]), FILE_URL: MRC})
    with patch.object(remote, '_request', web):
        names = ihm.fetch_ihm_densities(str(CIF), path=str(tmp_path))
    assert names == ['ihm1_e1_A_1-50', 'ihm1_e1_A_51-100', 'ihm1_e2_B']
    assert 'densities/cluster1/B.mrc' in capsys.readouterr().out


def test_pdb_id_uses_cached_cif(web: FakeWeb, tmp_path: Path) -> None:
    shutil.copy(CIF, tmp_path / '9zz9.cif')
    names = ihm.fetch_ihm_densities('9ZZ9', chain='A', path=str(tmp_path))
    assert names == ['9ZZ9_e1_A_1-50', '9ZZ9_e1_A_51-100', '9ZZ9_e2_A']


def test_local_file_next_to_cif(tmp_path: Path) -> None:
    shutil.copy(CIF, tmp_path / 'ihm1.cif')
    (tmp_path / 'densities' / 'cluster1').mkdir(parents=True)
    (tmp_path / 'densities' / 'cluster1' / 'B.mrc').write_bytes(MRC)
    (tmp_path / 'cluster2_B.mrc').write_bytes(MRC)
    web = FakeWeb({})
    with patch.object(remote, '_request', web):
        names = ihm.fetch_ihm_densities(str(tmp_path / 'ihm1.cif'),
                                        chain='B', path=str(tmp_path / 'cache'))
    assert names == ['ihm1_e1_B', 'ihm1_e2_B']
    assert web.log == []


def test_request_retries_when_rate_limited() -> None:
    responses = Mock(side_effect=[
        FakeResponse(FILE_URL, 429, headers={'retry-after': '2'}),
        FakeResponse(FILE_URL, 200, b'map'),
    ])
    with patch.object(remote, '_open', responses), \
            patch.object(remote.time, 'sleep') as sleep:
        assert remote._request('GET', FILE_URL).content == b'map'
    sleep.assert_called_once_with(2.0)


class LocalSite:
    """Files served over real HTTP on localhost, with range support.

    :ivar redirects: path -> path to answer with 302
    :ivar log: (method, path, Range header) of each request
    :ivar sent: body bytes sent per path
    """

    def __init__(self, base: str) -> None:
        self.base = base
        self.files: dict[str, bytes] = {}
        self.redirects: dict[str, str] = {}
        self.log: list[tuple[str, str, str | None]] = []
        self.sent: dict[str, int] = {}

    def url(self, path: str) -> str:
        return self.base + path


@pytest.fixture
def site() -> Iterator[LocalSite]:
    site = LocalSite('')

    class Handler(http.server.BaseHTTPRequestHandler):

        def do_HEAD(self) -> None:
            self.serve(body=False)

        def do_GET(self) -> None:
            self.serve(body=True)

        def serve(self, body: bool) -> None:
            rng = self.headers.get('Range')
            site.log.append((self.command, self.path, rng))
            if self.path in site.redirects:
                self.send_response(302)
                self.send_header('Location', site.redirects[self.path])
                self.send_header('Content-Length', '0')
                self.end_headers()
                return
            data = site.files.get(self.path)
            if data is None:
                self.send_error(404)
                return
            if rng:
                start, end = map(int, rng.removeprefix('bytes=').split('-'))
                end = min(end, len(data) - 1)
                self.send_response(206)
                self.send_header('Content-Range',
                                 f'bytes {start}-{end}/{len(data)}')
                data = data[start:end + 1]
            else:
                self.send_response(200)
            self.send_header('Content-Length', str(len(data)))
            self.end_headers()
            if body:
                self.wfile.write(data)
                site.sent[self.path] = site.sent.get(self.path, 0) + len(data)

        def log_message(self, *args: Any) -> None:
            pass

    server = http.server.ThreadingHTTPServer(('127.0.0.1', 0), Handler)
    site.base = f'http://127.0.0.1:{server.server_address[1]}'
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    try:
        with patch.object(remote, 'ZENODO_API', site.url('/api/records/{}')):
            yield site
    finally:
        server.shutdown()
        server.server_close()


def test_fetch_over_http_without_requests(site: LocalSite,
                                          tmp_path: Path) -> None:
    """Real HTTP through the standard library: a redirect (like Zenodo's
    /record/ to /records/) keeps HEAD, members come from range reads, and
    the requests package (only a dev dependency of open-source PyMOL) is
    not needed."""
    archive = '/record/1000001/files/densities.zip'
    content = '/records/1000001/files/densities.zip'
    single = '/record/1000002/files/cluster2_B.mrc'
    site.files = {content: _zip(), single: MRC}
    site.redirects = {archive: content}
    cif = tmp_path / 'ihm1.cif'
    cif.write_text(CIF.read_text().replace(ARCHIVE_URL, site.url(archive))
                   .replace(FILE_URL, site.url(single)))
    with patch.dict(sys.modules, {'requests': None}):
        names = ihm.fetch_ihm_densities(str(cif), path=str(tmp_path / 'cache'))
    assert names == ALL_MAPS
    assert ('HEAD', content, None) in site.log
    assert all(rng for method, path, rng in site.log
               if method == 'GET' and path == content)
    assert site.sent[content] < PADDING


def test_unreachable_server_is_reported(site: LocalSite, tmp_path: Path,
                                        capsys: pytest.CaptureFixture[str]
                                        ) -> None:
    with socket.socket() as sock:
        sock.bind(('127.0.0.1', 0))
        closed = f'http://127.0.0.1:{sock.getsockname()[1]}'
    cif = tmp_path / 'ihm1.cif'
    cif.write_text(CIF.read_text().replace('https://zenodo.org', closed))
    with patch.dict(sys.modules, {'requests': None}), \
            pytest.raises(CmdException, match='could not fetch'):
        ihm.fetch_ihm_densities(str(cif), path=str(tmp_path / 'cache'))
    assert 'not found at ' + closed in capsys.readouterr().out


# --- fetch_ihm ---------------------------------------------------------------

SUMMARY = [
    ' IHM: ihm1: 3 models, 2 ensembles, 3 cross-link restraints',
    ' IHM: ensemble 1 "Cluster 1": states 1-2, 2 of 100 models deposited,'
    ' densities for A B',
    ' IHM: ensemble 2 "Cluster 2": state 3, 1 of 50 models deposited,'
    ' densities for A B',
]


def test_fetch_ihm_model_and_summary(web: FakeWeb, tmp_path: Path,
                                     capsys: pytest.CaptureFixture[str]) -> None:
    assert cmd.fetch_ihm(str(CIF), path=str(tmp_path)) == 'ihm1'
    assert cmd.get_names('all') == ['ihm1', 'ihm1_xl_satisfied',
                                    'ihm1_crosslinks']
    assert cmd.count_states('ihm1') == 3
    assert cmd.count_atoms('ihm1 and state 3') == 3
    assert web.log == []
    out = capsys.readouterr().out.splitlines()
    assert out[:3] == SUMMARY
    assert 'densities=1' in out[3]
    assert 'cross-links satisfied' in out[4]


def test_fetch_ihm_densities_option(web: FakeWeb, tmp_path: Path,
                                    capsys: pytest.CaptureFixture[str]) -> None:
    assert cmd.fetch_ihm(str(CIF), name='m', crosslinks=0, densities=1,
                         path=str(tmp_path)) == 'm'
    assert cmd.get_names('all') == ['m'] + [
        'm' + n[4:] for n in ALL_MAPS] + ['m_e1', 'm_e2', 'm_densities']
    assert cmd.count_states('m') == 3
    assert 'densities=1' not in capsys.readouterr().out


def test_fetch_ihm_again_adds_densities(web: FakeWeb, tmp_path: Path) -> None:
    cmd.fetch_ihm(str(CIF), crosslinks=0, path=str(tmp_path))
    cmd.alter('ihm1', 'b = 42')
    for _ in range(2):
        cmd.fetch_ihm(str(CIF), crosslinks=0, densities=1, chain='B',
                      path=str(tmp_path))
    assert cmd.count_atoms('ihm1 and b = 42') == cmd.count_atoms('ihm1') > 0
    assert sorted(cmd.get_names('all')) == [
        'ihm1', 'ihm1_densities', 'ihm1_e1', 'ihm1_e1_B', 'ihm1_e2',
        'ihm1_e2_B']
    assert cmd.count_states('ihm1_e1_B') == 1


def test_fetch_ihm_over_max_size_loads_nothing(web: FakeWeb,
                                               tmp_path: Path) -> None:
    with pytest.raises(CmdException) as error:
        cmd.fetch_ihm(str(CIF), densities=1, max_size=0.001,
                      path=str(tmp_path))
    assert ' (MB). MB by ensemble: 1: ' in str(error.value)
    assert 'MB by chain: A: ' in str(error.value)
    assert cmd.get_names('all') == []


def test_fetch_ihm_chain_matches_nothing(web: FakeWeb, tmp_path: Path) -> None:
    with pytest.raises(CmdException, match='no localization densities'):
        cmd.fetch_ihm(str(CIF), densities=1, chain='Z', path=str(tmp_path))
    assert cmd.get_names('all') == []


def test_fetch_ihm_without_ensembles(capsys: pytest.CaptureFixture[str]) -> None:
    assert cmd.fetch_ihm(test_utils.datafile('ihm_beads_mini.cif'),
                         densities=1) == 'ihm_beads_mini'
    assert cmd.count_states('ihm_beads_mini') == 2
    out = capsys.readouterr().out.splitlines()
    assert out[0] == (' IHM: ihm_beads_mini: 2 models, no ensembles,'
                      ' no cross-link restraints')
    assert 'no localization densities' in out[1]
    assert len(out) == 2


def test_fetch_ihm_not_ihm(capsys: pytest.CaptureFixture[str]) -> None:
    assert cmd.fetch_ihm(test_utils.datafile('1bna.cif')) == '1bna'
    assert cmd.count_atoms('1bna') > 0
    assert 'no IHM data' in capsys.readouterr().out


def test_fetch_ihm_pdb_id_uses_cached_cif(web: FakeWeb, tmp_path: Path) -> None:
    shutil.copy(CIF, tmp_path / '9zz9.cif')
    assert cmd.fetch_ihm('9zz9', path=str(tmp_path)) == '9zz9'
    assert cmd.count_states('9zz9') == 3


@pytest.mark.parametrize('code, name', [('9zz9', '9zz9'),
                                        ('pdb_00009zz9', '9zz9'),
                                        ('PDB_00009ZZ9', '9ZZ9')])
def test_fetch_ihm_pdb_id_fetches_extended_id(web: FakeWeb, tmp_path: Path,
                                              code: str, name: str) -> None:
    fetched = []

    def fake_fetch(code, type, file, **kwargs):
        fetched.append((code, type))
        file.write(CIF.read_bytes())

    with patch.object(cmd, 'fetch', fake_fetch):
        assert cmd.fetch_ihm(code, path=str(tmp_path)) == name
    assert fetched == [('pdb_00009zz9', 'cif')]
    assert (tmp_path / '9zz9.cif').exists()
    assert cmd.count_states(name) == 3


@pytest.mark.parametrize('code', ['abcd', '9zz9A', 'pdb_9zz9'])
def test_fetch_ihm_rejects_invalid_pdb_id(tmp_path: Path, code: str) -> None:
    with pytest.raises(CmdException, match='not a PDB ID or mmCIF file'):
        cmd.fetch_ihm(code, path=str(tmp_path))


def test_fetch_ihm_command_line(web: FakeWeb, tmp_path: Path) -> None:
    cmd.do(f'fetch_ihm {CIF}, crosslinks=0, densities=1, chain=A,'
           f' path={tmp_path}')
    assert cmd.get_names('all') == ['ihm1', 'ihm1_e1_A_1-50',
                                    'ihm1_e1_A_51-100', 'ihm1_e2_A',
                                    'ihm1_e1', 'ihm1_e2', 'ihm1_densities']


def test_summary_without_ensemble_total() -> None:
    block = cif.read_categories(
        CIF.read_text().replace('dRMSD 50 1', 'dRMSD ? 1'), ihm.CATEGORIES)
    assert ihm._summary(block, 'x', [])[2] == (
        'ensemble 2 "Cluster 2": state 3, 1 model deposited')


def test_fetch_ihm_binary_cif(web: FakeWeb, tmp_path: Path,
                              capsys: pytest.CaptureFixture[str]) -> None:
    bcif = test_utils.datafile('ihm/ihm1.bcif')
    assert cmd.fetch_ihm(bcif, densities=1, chain='B',
                         path=str(tmp_path)) == 'ihm1'
    assert cmd.count_states('ihm1') == 3
    assert capsys.readouterr().out.splitlines()[:3] == SUMMARY
    assert sorted(cmd.get_names('all')) == [
        'ihm1', 'ihm1_crosslinks', 'ihm1_densities', 'ihm1_e1', 'ihm1_e1_B',
        'ihm1_e2', 'ihm1_e2_B', 'ihm1_xl_satisfied']
