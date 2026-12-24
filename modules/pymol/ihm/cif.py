"""Reading the mmCIF or BinaryCIF of an entry with the C++ CIF parser."""

from __future__ import annotations

import os
import sys
from typing import TYPE_CHECKING

from pymol import CmdException

if TYPE_CHECKING:
    from collections.abc import Iterable

cmd = sys.modules["pymol.cmd"]

# category name -> item name -> column, as `_cmd.cif_get_categories` returns
CifCategories = dict[str, dict[str, list[str]]]


def rows(block: CifCategories, name: str) -> list[dict[str, str]]:
    """Rows of a CIF category keyed by item name, with '' for '.' and '?'."""
    columns = block.get(name, {})
    return [dict(zip(columns, row)) for row in zip(*columns.values())]


def read_categories(contents: str | bytes,
                    names: Iterable[str]) -> CifCategories:
    """Categories of CIF or BinaryCIF contents, by `_cmd.cif_get_categories`."""
    if isinstance(contents, str):
        contents = contents.encode()
    return cmd._cmd.cif_get_categories(contents, list(names))


def entry_file(code: str, path: str, quiet: int,
                _self=cmd) -> tuple[str, str, bool]:
    """Find or download the mmCIF file of an entry.

    :param code: PDB ID or local mmCIF file name
    :return: (entry name, mmCIF file name, is a local file of the user)
    """
    from pymol.importing import _split_pdb_id, filename_to_objectname
    if os.path.isfile(code):
        return filename_to_objectname(code, _self=_self), code, True

    pdb_id = _split_pdb_id(code)
    if not pdb_id or pdb_id[2]:
        raise CmdException(f'not a PDB ID or mmCIF file: {code}')
    entry = pdb_id[1]
    cif_file = os.path.join(path, entry.lower() + '.cif')
    if not os.path.exists(cif_file):
        os.makedirs(path, exist_ok=True)
        try:
            with open(cif_file + '.part', 'wb') as handle:
                _self.fetch(pdb_id[0], type='cif', file=handle, async_=0,
                            quiet=quiet)
            os.replace(cif_file + '.part', cif_file)
        finally:
            if os.path.exists(cif_file + '.part'):
                os.remove(cif_file + '.part')
    return entry, cif_file, False

