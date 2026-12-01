"""Localization densities of IHM entries, loaded as maps.

IHMCIF lists per-ensemble, per-chain probability maps in
``_ihm_localization_density_files``. The maps are not in the mmCIF:
``_ihm_external_files`` and ``_ihm_external_reference_info`` point at them,
nearly always as MRC files inside a Zenodo zip archive.
"""

from __future__ import annotations

import os
import posixpath
import re
import sys
from collections import Counter
from dataclasses import dataclass

from pymol import CmdException, colorprinting

from . import cif, remote
from .remote import MB

cmd = sys.modules["pymol.cmd"]

CATEGORIES = ('_ihm_localization_density_files', '_ihm_external_files',
              '_ihm_external_reference_info', '_ihm_ensemble_info',
              '_ihm_entity_poly_segment')
MAX_LISTED = 30  # chains listed in summaries and size errors


@dataclass
class LocalizationDensity:
    """A ``_ihm_localization_density_files`` row with its file reference."""
    ensemble_id: str
    ensemble_name: str
    asym_id: str
    seq_range: str  # residues of the entity_poly_segment, like "1-50"
    file_path: str  # inside the archive when in_archive
    url: str
    doi: str
    in_archive: bool


@dataclass
class DensityPlan:
    """Densities to load, the map file of each and the downloads for them."""
    densities: list[LocalizationDensity]
    names: list[str]
    targets: list[str]
    downloads: list[remote.Download]


def read_localization_densities(
        contents: str | bytes) -> list[LocalizationDensity]:
    """Read the localization densities that an IHM mmCIF refers to.

    :param contents: mmCIF or BinaryCIF file contents
    :return: densities in file order, empty if there are none
    """
    return densities_from(cif.read_categories(contents, CATEGORIES))


def densities_from(block: cif.CifCategories) -> list[LocalizationDensity]:
    segments = {r.get('id'): f"{r.get('seq_id_begin')}-{r.get('seq_id_end')}"
                for r in cif.rows(block, '_ihm_entity_poly_segment')}
    ensembles = {r.get('ensemble_id'): r.get('ensemble_name', '')
                 for r in cif.rows(block, '_ihm_ensemble_info')}
    files = {r.get('id'): r for r in cif.rows(block, '_ihm_external_files')}
    refs = {r.get('reference_id'): r
            for r in cif.rows(block, '_ihm_external_reference_info')}

    densities = []
    for row in cif.rows(block, '_ihm_localization_density_files'):
        file = files.get(row.get('file_id'), {})
        ref = refs.get(file.get('reference_id'), {})
        densities.append(LocalizationDensity(
            ensemble_id=row.get('ensemble_id', ''),
            ensemble_name=ensembles.get(row.get('ensemble_id'), ''),
            asym_id=row.get('asym_id', ''),
            seq_range=segments.get(row.get('entity_poly_segment_id'), ''),
            file_path=file.get('file_path', ''),
            url=ref.get('associated_url', ''),
            doi=ref.get('reference', ''),
            in_archive=ref.get('refers_to', '').lower() == 'archive'))
    return densities


def _object_names(prefix: str, densities: list[LocalizationDensity],
                  _self=cmd) -> list[str]:
    """<prefix>_e<ensemble>_<chain>, plus the residue range where a chain has
    several densities in one ensemble, and a counter if still not unique."""
    count = Counter((d.ensemble_id, d.asym_id) for d in densities)
    names: list[str] = []
    for d in densities:
        name = f'{prefix}_e{d.ensemble_id}_{d.asym_id}'
        if count[d.ensemble_id, d.asym_id] > 1:
            stem = posixpath.splitext(posixpath.basename(d.file_path))[0]
            name += '_' + (d.seq_range or stem)
        name = base = _self.get_legal_name(name)
        n = 1
        while name in names:
            n += 1
            name = f'{base}_{n}'
        names.append(name)
    return names


def _split_ids(ids: str) -> list[str]:
    return re.split(r'[\s,+]+', ids.strip()) if ids.strip() else []


def select_chains(densities: list[LocalizationDensity], chain: str,
                   code: str) -> list[LocalizationDensity]:
    """:raises CmdException: if no density is left"""
    chains = _split_ids(chain)
    selected = [d for d in densities if not chains or d.asym_id in chains]
    if not selected:
        raise CmdException(f'no localization densities in {code}' +
                           (f' for chain {chain}' if chains else ''))
    return selected


def plan_densities(densities: list[LocalizationDensity], prefix: str,
                    cif_file: str, local: bool, path: str,
                    _self=cmd) -> DensityPlan:
    """Find the map file of each density, and what is not cached yet."""
    # deposited files next to a local mmCIF need no download
    cif_dir = os.path.dirname(os.path.abspath(cif_file))
    sources: dict[tuple[str, str, bool], remote.Source] = {}
    targets: list[str] = []
    for d in densities:
        rel = remote.clean_path(d.file_path)
        target = os.path.join(cif_dir, *rel.split('/')) if rel else ''
        if not (local and os.path.isfile(target)) and (d.url or d.doi) and rel:
            key = (d.url, d.doi, d.in_archive)
            src = sources.setdefault(key, remote.Source(
                *key, remote.cache_dir(path, d.url, d.doi)))
            target = os.path.join(src.cache_dir, *rel.split('/'))
            if not os.path.exists(target):
                src.files[d.file_path] = target
        targets.append(target)

    downloads: list[remote.Download] = []
    for src in sources.values():
        if not src.files:
            continue
        download = remote.plan_download(src)
        if download is None:
            colorprinting.warning(
                f' IHM: {len(src.files)} files not found at '
                f'{src.url or src.doi}')
        elif download.nbytes is None:
            print(f' IHM: {len(src.files)} files, unknown size, from '
                  f'{download.url}')
        elif download.nbytes:
            print(f' IHM: {len(src.files)} files, '
                  f'{download.nbytes / MB:.1f} MB from {download.url}')
        if download:
            downloads.append(download)
    return DensityPlan(densities, _object_names(prefix, densities, _self),
                        targets, downloads)


def check_size(plan: DensityPlan, max_size: float) -> None:
    """:raises CmdException: if the downloads exceed max_size (MB), with
    the MB per ensemble and per chain"""
    if max_size <= 0:
        return
    if any(d.nbytes is None for d in plan.downloads):
        raise CmdException('the download size is unknown, rerun with'
                           ' max_size=0 to download anyway')
    total = sum(d.nbytes or 0 for d in plan.downloads)
    if total <= max_size * MB:
        return

    sizes = {t: n for d in plan.downloads for t, n in d.sizes.items()}
    by_ensemble: dict[str, set[str]] = {}
    by_chain: dict[str, set[str]] = {}
    for d, target in zip(plan.densities, plan.targets):
        if target in sizes:
            by_ensemble.setdefault(d.ensemble_id, set()).add(target)
            by_chain.setdefault(d.asym_id, set()).add(target)

    def per(groups: dict[str, set[str]]) -> str:
        mb = {k: sum(sizes[t] for t in v) / MB for k, v in groups.items()}
        if len(mb) > MAX_LISTED:
            mb = dict(sorted(mb.items(), key=lambda kv: -kv[1])[:MAX_LISTED])
        more = len(groups) - len(mb)
        return ', '.join(f'{k}: {v:.1f}' for k, v in mb.items()) + (
            f' and {more} more' if more else '')

    whole = sum(d.nbytes or 0 for d in plan.downloads if not d.sizes)
    raise CmdException(
        f'{total / MB:.1f} MB to download exceeds max_size={max_size:g} (MB).' +
        (f' MB by ensemble: {per(by_ensemble)}.'
         f' MB by chain: {per(by_chain)}.' if sizes else '') +
        (f' {whole / MB:.1f} MB are whole archives.' if whole else '') +
        ' Pick chains with chain=, or rerun with a larger max_size, 0 for'
        ' no limit')


def load_densities(plan: DensityPlan, prefix: str, zoom: int, quiet: int,
                    _self=cmd) -> list[str]:
    """Download what is missing, then load the maps, grouped by ensemble
    under <prefix>_densities. Maps loaded before are replaced.

    :return: names of the loaded maps
    """
    remote.run_downloads(plan.downloads)

    loaded: dict[str, list[str]] = {}
    for d, obj, target in zip(plan.densities, plan.names, plan.targets):
        if not os.path.isfile(target):
            colorprinting.warning(f' IHM: no map for {obj}: {d.file_path}')
            continue
        _self.delete(obj)
        _self.load(target, obj, zoom=zoom, quiet=quiet)
        loaded.setdefault(d.ensemble_id, []).append(obj)
    if not loaded:
        return []

    groups = []
    for ensemble_id, objects in loaded.items():
        groups.append(_self.get_legal_name(f'{prefix}_e{ensemble_id}'))
        _self.group(groups[-1], ' '.join(objects))
    _self.group(prefix + '_densities', ' '.join(groups))
    names = [obj for objects in loaded.values() for obj in objects]
    print(f' IHM: {len(names)} localization densities in {prefix}_densities')
    return names


def fetch_ihm_densities(code: str, chain: str = '', name: str = '',
                        max_size: float = 100.0, path: str = '',
                        quiet: int = 1, *, _self=cmd) -> list[str]:
    """Download and load the localization densities of an IHM entry, without
    its model. See `fetch_ihm` for the arguments.

    :return: names of the loaded maps
    :raises CmdException: if there are none, or they exceed max_size
    """
    code, max_size, quiet = os.fspath(code), float(max_size), int(quiet)
    path = path or _self.get('fetch_path') or '.'
    entry, cif_file, local = cif.entry_file(code, path, quiet, _self)
    block = cif.read_categories(_self.file_read(cif_file), CATEGORIES)
    densities = select_chains(densities_from(block), chain, code)
    prefix = _self.get_legal_name(name or entry)
    plan = plan_densities(densities, prefix, cif_file, local, path, _self)
    check_size(plan, max_size)
    names = load_densities(plan, prefix, -1, quiet, _self)
    if not names:
        raise CmdException(f'could not fetch localization densities of {code}')
    return names

