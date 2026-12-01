"""
Integrative/hybrid (IHM) mmCIF loading: coarse-grained sphere beads
from `_ihm_sphere_obj_site`, mixed with `_atom_site` atoms (PYMOL-5417).
"""

from pathlib import Path

import pytest

from pymol import cmd
from pymol import test_utils

FIXTURE = test_utils.datafile('ihm_beads_mini.cif')
BEAD = 'name BEAD'


def _bead_rows(selection: str = BEAD) -> list[tuple]:
    rows: list[tuple] = []
    cmd.iterate(selection, 'rows.append((segi, chain, resi, resn, '
                'round(vdw, 3), round(b, 3), p.seq_id_begin, p.seq_id_end))',
                space={'rows': rows})
    return sorted(rows)


def _bead_bonds(selection: str = BEAD, state: int = 1) -> list[tuple]:
    model = cmd.get_model(selection, state=state)
    ids = [(a.segi, int(a.resi)) for a in model.atom]
    return sorted(tuple(sorted((ids[b.index[0]], ids[b.index[1]])))
                  for b in model.bond)


def _without_atom_site(text: str) -> str:
    start = text.index('loop_\n_atom_site.')
    return text[:start] + text[text.index('#', start):]


def test_beads_and_atoms_share_one_multistate_object():
    cmd.load(FIXTURE, 'ihm')
    assert cmd.get_names() == ['ihm']
    assert cmd.count_states('ihm') == 2
    # 8 atomic + 8 beads; no missing-CA filler for bead-covered residues
    assert cmd.count_atoms('ihm') == 16
    assert cmd.count_atoms(BEAD) == 8
    assert cmd.count_atoms(BEAD, state=2) == 8


def test_bead_identifiers_radius_and_rmsf():
    cmd.load(FIXTURE, 'ihm')
    assert _bead_rows() == [
        ('A', 'A', '10', 'GLU', 1.9, 0.8, 10, 10),
        ('A', 'A', '3', 'LEU', 1.9, 0.5, 3, 3),
        ('A', 'A', '4', 'SER', 1.9, 0.6, 4, 4),
        ('A', 'A', '5', 'BEA', 3.5, 1.2, 5, 8),
        ('A', 'A', '9', 'THR', 1.9, 0.7, 9, 9),
        # auth chain/numbering from _pdbx_poly_seq_scheme, like _atom_site
        ('B', 'Z', '101', 'ALA', 1.8, 0.0, 1, 1),
        ('B', 'Z', '102', 'BEA', 3.0, 0.0, 2, 4),
        ('B', 'Z', '106', 'VAL', 1.8, 0.0, 6, 6),
    ]


def test_bead_label_numbering_without_cif_use_auth():
    cmd.set('cif_use_auth', 0)
    cmd.load(FIXTURE, 'ihm')
    assert [r[:4] for r in _bead_rows('segi B')] == [
        ('B', 'B', '1', 'ALA'),
        ('B', 'B', '2', 'BEA'),
        ('B', 'B', '6', 'VAL'),
    ]


@pytest.mark.parametrize('state, z', [(1, 0.0), (2, 1.0)])
def test_bead_coordinates_per_model(state: int, z: float):
    cmd.load(FIXTURE, 'ihm')
    xyz = cmd.get_coords(f'{BEAD} and segi A and resi 5', state=state)
    assert xyz.tolist() == [[16.0, 4.5, z]]


def test_sequence_adjacent_beads_are_bonded():
    cmd.load(FIXTURE, 'ihm')
    assert _bead_bonds() == [
        (('A', 3), ('A', 4)),
        (('A', 4), ('A', 5)),
        (('A', 5), ('A', 9)),
        (('A', 9), ('A', 10)),
        (('B', 101), ('B', 102)),  # 102-104 and 106 are not adjacent
    ]
    assert cmd.count_atoms(f'{BEAD} and neighbor (not {BEAD})') == 0


SPLIT_MODELS = """data_split
loop_
_ihm_sphere_obj_site.id
_ihm_sphere_obj_site.entity_id
_ihm_sphere_obj_site.seq_id_begin
_ihm_sphere_obj_site.seq_id_end
_ihm_sphere_obj_site.asym_id
_ihm_sphere_obj_site.Cartn_x
_ihm_sphere_obj_site.Cartn_y
_ihm_sphere_obj_site.Cartn_z
_ihm_sphere_obj_site.object_radius
_ihm_sphere_obj_site.rmsf
_ihm_sphere_obj_site.model_id
1 1 1 4 A 0.0 0.0 0.0 3.0 . 1
2 1 5 8 A 6.0 0.0 0.0 3.0 . 1
3 1 1 2 A 0.0 0.0 0.0 2.0 . 2
4 1 3 4 A 3.0 0.0 0.0 2.0 . 2
5 1 5 8 A 6.0 0.0 0.0 3.0 . 2
#
"""


def test_beads_bonded_per_model_when_models_split_differently():
    cmd.load_raw(SPLIT_MODELS, 'cif', 'split')
    assert cmd.count_atoms('split') == 4
    assert _bead_bonds(state=1) == [(('A', 1), ('A', 5))]
    assert _bead_bonds(state=2) == [(('A', 1), ('A', 3)), (('A', 3), ('A', 5))]


def test_beads_shown_as_spheres():
    cmd.load(FIXTURE, 'ihm')
    assert cmd.count_atoms(f'{BEAD} and rep spheres') == 8
    assert cmd.count_atoms(f'not {BEAD} and rep spheres') == 0


@pytest.mark.parametrize('seq_id, resi', [(5, '5'), (7, '5'), (8, '5'),
                                          (9, '9')])
def test_select_bead_covering_residue(seq_id: int, resi: str):
    cmd.load(FIXTURE, 'ihm')
    found: set[str] = set()
    cmd.iterate(f'segi A and p.seq_id_begin < {seq_id + 1} and '
                f'p.seq_id_end > {seq_id - 1}', 'found.add(resi)',
                space={'found': found})
    assert found == {resi}


def test_beads_without_atom_site():
    text = _without_atom_site(Path(FIXTURE).read_text())
    cmd.load_raw(text, 'cif', 'beads')
    assert cmd.count_states('beads') == 2
    assert cmd.count_atoms('beads') == 8
    assert cmd.count_atoms('beads and hetatm') == 0
    assert len(_bead_bonds()) == 5


def test_beads_discrete():
    cmd.load(FIXTURE, 'ihm', discrete=1)
    assert cmd.count_atoms('ihm') == 32
    assert cmd.count_atoms(BEAD, state=2) == 8
    assert _bead_bonds(state=2) == _bead_bonds(state=1)
    assert len(_bead_bonds(state=2)) == 5
