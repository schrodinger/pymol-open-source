"""Integrative/hybrid methods (IHM) entries: the ``fetch_ihm`` command.

- ``cif``: reading the entry's mmCIF or BinaryCIF
- ``crosslinks``: cross-link restraints, shown as distance objects
- ``densities``: localization densities, loaded as maps
- ``remote``: fetching the files that an entry refers to, like a Zenodo
  archive
"""

from __future__ import annotations

import os
import sys
from typing import Any

from pymol import CmdException, colorprinting

from . import cif
from .densities import (CATEGORIES as DENSITY_CATEGORIES, MAX_LISTED,
                        LocalizationDensity, check_size, densities_from,
                        fetch_ihm_densities, load_densities, plan_densities,
                        read_localization_densities, select_chains)

__all__ = ['LocalizationDensity', 'fetch_ihm', 'fetch_ihm_densities',
           'read_localization_densities']

cmd = sys.modules["pymol.cmd"]

CATEGORIES = DENSITY_CATEGORIES + (
    '_ihm_model_list', '_ihm_model_group_link', '_ihm_cross_link_restraint')


def _plural(n: int, noun: str) -> str:
    return f'{n} {noun}' + ('' if n == 1 else 's') if n else f'no {noun}s'


def _list_ids(ids: list[str]) -> str:
    more = f' and {len(ids) - MAX_LISTED} more' if len(ids) > MAX_LISTED else ''
    return ' '.join(ids[:MAX_LISTED]) + more


def _states(states: list[int]) -> str:
    """Like "state 3" or "states 1-4, 7"."""
    runs: list[list[int]] = []
    for state in sorted(set(states)):
        if runs and state == runs[-1][1] + 1:
            runs[-1][1] = state
        else:
            runs.append([state, state])
    if not runs:
        return 'no states'
    text = ', '.join(f'{a}' if a == b else f'{a}-{b}' for a, b in runs)
    return ('state ' if len(set(states)) == 1 else 'states ') + text


def _summary(block: cif.CifCategories, entry: str,
             densities: list[LocalizationDensity]) -> list[str]:
    """Models, cross-links, and per ensemble its states, deposited models
    and the chains with densities."""
    models = [r.get('model_id', '')
              for r in cif.rows(block, '_ihm_model_list')]
    state_of = {model: i for i, model in enumerate(models, 1)}
    group_states: dict[str, list[int]] = {}
    for r in cif.rows(block, '_ihm_model_group_link'):
        if r.get('model_id') in state_of:
            group_states.setdefault(r.get('group_id', ''), []).append(
                state_of[r['model_id']])
    ensembles = cif.rows(block, '_ihm_ensemble_info')
    restraints = len(cif.rows(block, '_ihm_cross_link_restraint'))
    lines = [f'{entry}: {_plural(len(models), "model")}, '
             f'{_plural(len(ensembles), "ensemble")}, '
             f'{_plural(restraints, "cross-link restraint")}']

    for e in ensembles:
        ensemble_id, ensemble_name = e.get('ensemble_id', ''), e.get('ensemble_name')
        states = group_states.get(e.get('model_group_id', ''), [])
        deposited = e.get('num_ensemble_models_deposited') or str(len(states))
        total = e.get('num_ensemble_models')
        models = (f'{deposited} of {total} models' if total else
                  _plural(int(deposited), 'model') if deposited.isdigit()
                  else f'{deposited} models')
        line = f'ensemble {ensemble_id}' + (
            f' "{ensemble_name}"' if ensemble_name else '') + (
            f': {_states(states)}, {models} deposited')
        chains = list(dict.fromkeys(d.asym_id for d in densities
                                    if d.ensemble_id == ensemble_id))
        if chains:
            line += ', densities for ' + _list_ids(chains)
        lines.append(line)
    return lines


def _fetch_ihm(code: str, name: str, crosslinks: int, densities: int,
               chain: str, max_size: float, zoom: int, path: str, quiet: int,
               _self=cmd) -> str:
    from .crosslinks import NoCrossLinks, show_crosslinks
    entry, cif_file, local = cif.entry_file(code, path, quiet, _self)
    name = _self.get_legal_name(name or entry)
    data = _self.file_read(cif_file)
    block = cif.read_categories(data, CATEGORIES)
    listed = densities_from(block)
    if cif.rows(block, '_ihm_model_list'):
        for line in _summary(block, entry, listed):
            print(' IHM: ' + line)
    else:
        colorprinting.warning(f' IHM: no IHM data in {code}, loading it as'
                              ' a plain structure')

    # check the download size before loading anything
    plan = None
    if densities and listed:
        plan = plan_densities(select_chains(listed, chain, code), name,
                               cif_file, local, path, _self)
        check_size(plan, max_size)
    elif densities:
        colorprinting.warning(f' IHM: no localization densities in {code}')
    elif listed:
        print(f' IHM: use densities=1 to load {len(listed)} localization'
              ' densities')

    if name not in _self.get_names('objects'):
        _self.load(cif_file, name, zoom=zoom, quiet=quiet)
    if crosslinks:
        try:
            show_crosslinks(code, name, data, chain, _self)
        except NoCrossLinks as e:
            if e.chain:
                print(f' IHM: {e.message}')
    if plan and not load_densities(plan, name, 0, quiet, _self):
        colorprinting.warning(
            f' IHM: could not fetch localization densities of {code}')
    return name


def fetch_ihm(code: str, name: str = '', crosslinks: int = 1,
              densities: int = 0, chain: str = '', max_size: float = 100.0,
              zoom: int = -1, path: str = '', async_: int = 0, quiet: int = 1,
              *, _self=cmd, **kwargs: Any) -> str | None:
    '''
DESCRIPTION

    "fetch_ihm" loads an integrative (IHM) entry from the PDB, prints a
    summary of its models, ensembles and cross-links, and shows the
    cross-links colored by whether they are satisfied in each state. With
    densities=1 it also loads the localization densities of its ensembles:
    probability maps per chain that are not in the mmCIF but usually in a
    Zenodo archive.

USAGE

    fetch_ihm code [, name [, crosslinks [, densities [, chain [, max_size
        [, zoom [, path [, async ]]]]]]]]

ARGUMENTS

    code = str: PDB ID (like 8zz1) or the file name of an IHM mmCIF

    name = str: name of the model object, and the prefix of the cross-link
    and density objects; an existing object of that name is kept
    {default: entry ID}

    crosslinks = 0/1: show cross-link restraints {default: 1}

    densities = 0/1: load localization densities {default: 0}

    chain = str: chains (asym IDs) to load densities for and to show
    cross-links of (either end), like "A B" {default: all}

    max_size = float: largest density download in MB, 0 for no limit, which
    also allows downloads whose size the server does not tell
    {default: 100}

    zoom = int: zoom on the model, see "load" {default: -1}

    path = str: download cache directory {default: fetch_path setting}

    async = 0/1: download in the background {default: 0}

NOTES

    Cross-links are distance objects, <name>_xl_satisfied (blue) and
    <name>_xl_violated (red) per state, grouped under <name>_crosslinks
    and replaced when fetch_ihm runs again. Each end is the named atom
    (by-atom restraints), else CA of an atomic residue, else the bead that
    covers the residue. As in the PDB-IHM validation report, by-feature
    restraints are satisfied if the bead surfaces are within the
    threshold, others by center distance. Of ambiguous restraints (like
    for copies of a subunit) with conditional ANY, only the closest one is
    shown.

    Density maps are named <name>_e<ensemble>_<chain>, plus the residue
    range when a chain has several densities in one ensemble, and grouped
    by ensemble under <name>_densities. Running fetch_ihm again replaces
    them. Only the maps are read from a zip archive when its server
    supports range requests, otherwise the whole archive is downloaded.
    Downloads are cached under the "ihm" folder of path.

EXAMPLES

    fetch_ihm 8zz1
    fetch_ihm 8zz1, densities=1
    fetch_ihm 8zz1, crosslinks=0
    fetch_ihm 8zzc, densities=1, chain=A B, max_size=0

SEE ALSO

    fetch, isosurface, volume
    '''
    crosslinks, densities = int(crosslinks), int(densities)
    max_size, zoom = float(max_size), int(zoom)
    async_, quiet = int(kwargs.pop('async', async_)), int(quiet)
    if kwargs:
        raise CmdException('unknown argument: ' + ', '.join(kwargs))
    args = (os.fspath(code), name, crosslinks, densities, chain, max_size,
            zoom, path or _self.get('fetch_path') or '.', quiet, _self)
    if async_:
        _self.async_(_fetch_ihm, *args, _self=_self)
        return None
    return _fetch_ihm(*args)

