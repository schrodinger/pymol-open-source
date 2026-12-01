"""
Integrative/hybrid (IHM) mmCIF loading: coarse-grained sphere beads from
`_ihm_sphere_obj_site` and Gaussian beads from `_ihm_gaussian_obj_site`,
mixed with `_atom_site` atoms (PYMOL-5417).
"""

import io
from pathlib import Path

import numpy
import pytest
from PIL import Image

from pymol import cmd
from pymol import test_utils

FIXTURE = test_utils.datafile('ihm_beads_mini.cif')
BEAD = 'name BEAD'
GAUS = 'name GAUS'
COARSE = 'name BEAD+GAUS'

# (U11, U22, U33, U12, U13, U23) of the fixture Gaussians per model
GAUS_U = {
    1: {('B', 105): (4.0, 1.0, 1.0, 0.0, 0.0, 0.0),
        ('C', 201): (9.0, 4.0, 1.0, 0.0, 0.0, 0.0),
        ('C', 204): (6.0, 5.0, 4.0, 1.0, 0.0, 0.0)},
    2: {('B', 105): (1.0, 4.0, 1.0, 0.0, 0.0, 0.0),
        ('C', 201): (9.0, 4.0, 1.0, 0.0, 0.0, 0.0),
        ('C', 204): (5.0, 6.0, 4.0, -1.0, 0.5, 0.0)},
}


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


def _gaussian_u(selection: str = GAUS, state: int = 1) -> dict:
    model = cmd.get_model(selection, state=state)
    return {(a.segi, int(a.resi)): tuple(round(u, 3) for u in a.u_aniso)
            for a in model.atom}


def _without_atom_site(text: str) -> str:
    start = text.index('loop_\n_atom_site.')
    return text[:start] + text[text.index('#', start):]


def test_beads_and_atoms_share_one_multistate_object():
    cmd.load(FIXTURE, 'ihm')
    assert cmd.get_names() == ['ihm']
    assert cmd.count_states('ihm') == 2
    # 8 atomic + 8 spheres + 3 Gaussians; no missing-CA filler for beads
    assert cmd.count_atoms('ihm') == 19
    assert cmd.count_atoms(BEAD) == 8
    assert cmd.count_atoms(BEAD, state=2) == 8
    assert cmd.count_atoms(GAUS, state=2) == 3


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
    assert [r[:4] for r in _bead_rows(f'{BEAD} and segi B')] == [
        ('B', 'B', '1', 'ALA'),
        ('B', 'B', '2', 'BEA'),
        ('B', 'B', '6', 'VAL'),
    ]
    assert [r[:4] for r in _bead_rows(f'{GAUS} and segi C')] == [
        ('C', 'C', '1', 'BEA'),
        ('C', 'C', '4', 'BEA'),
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
    assert cmd.count_atoms(f'{BEAD} and neighbor (not {COARSE})') == 0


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
    assert cmd.count_atoms('beads') == 11
    assert cmd.count_atoms('beads and hetatm') == 0
    assert len(_bead_bonds()) == 5


def test_beads_discrete():
    cmd.load(FIXTURE, 'ihm', discrete=1)
    assert cmd.count_atoms('ihm') == 38
    assert cmd.count_atoms(BEAD, state=2) == 8
    assert _bead_bonds(state=2) == _bead_bonds(state=1)
    assert len(_bead_bonds(state=2)) == 5
    assert _gaussian_u(state=1) == GAUS_U[1]
    assert _gaussian_u(state=2) == GAUS_U[2]


def test_gaussian_contour_matches_sphere_beads():
    # a Gaussian of covariance r^2/5 (a uniform sphere's) draws with radius ~r
    cmd.load(FIXTURE, 'ihm')
    assert cmd.get('ellipsoid_probability', 'ihm') == '0.82000'
    assert cmd.get('ellipsoid_probability') == '0.50000'
    cmd.load_raw(SPLIT_MODELS, 'cif', 'split')
    assert cmd.get('ellipsoid_probability', 'split') == '0.50000'


def test_gaussians_shown_as_ellipsoids():
    cmd.load(FIXTURE, 'ihm')
    assert cmd.count_atoms(GAUS) == 3
    assert cmd.count_atoms(f'{GAUS} and rep ellipsoid') == 3
    assert cmd.count_atoms(f'{GAUS} and rep spheres') == 0
    assert cmd.count_atoms(f'not {GAUS} and rep ellipsoid') == 0


def test_gaussian_identifiers_weight_and_radius():
    cmd.load(FIXTURE, 'ihm')
    rows: list[tuple] = []
    cmd.iterate(GAUS, 'rows.append((segi, chain, resi, resn, round(q, 3), '
                'round(vdw, 3), b, p.seq_id_begin, p.seq_id_end))',
                space={'rows': rows})
    # q = weight; vdw = radius of the uniform ball with the same covariance
    assert sorted(rows) == [
        ('B', 'Z', '105', 'LEU', 0.5, 3.162, 0.0, 5, 5),
        ('C', 'Y', '201', 'BEA', 3.0, 4.83, 0.0, 1, 3),
        ('C', 'Y', '204', 'BEA', 3.0, 5.0, 0.0, 4, 6),
    ]


@pytest.mark.parametrize('state', [1, 2])
def test_gaussian_covariance_per_model(state: int):
    cmd.load(FIXTURE, 'ihm')
    assert _gaussian_u(state=state) == GAUS_U[state]


def test_gaussian_covariance_in_pdb_anisou():
    cmd.load(FIXTURE, 'ihm')
    pdb = cmd.get_pdbstr(f'{GAUS} and segi B', state=2)
    anisou = [line for line in pdb.splitlines() if line.startswith('ANISOU')]
    assert len(anisou) == 1
    assert [int(v) for v in anisou[0][28:70].split()] == [
        10000, 40000, 10000, 0, 0, 0]


def test_gaussian_covariance_survives_session(tmp_path: Path):
    cmd.load(FIXTURE, 'ihm')
    session = str(tmp_path / 'ihm.pse')
    cmd.save(session)
    cmd.reinitialize()
    cmd.load(session)
    assert _gaussian_u(state=1) == GAUS_U[1]
    assert _gaussian_u(state=2) == GAUS_U[2]


def test_gaussian_covariance_after_removing_atoms():
    cmd.load(FIXTURE, 'ihm')
    cmd.remove(f'resi 1 or ({GAUS} and segi B)')
    expected = {k: v for k, v in GAUS_U[2].items() if k[0] == 'C'}
    assert _gaussian_u(state=2) == expected


def test_gaussian_covariance_in_created_object():
    cmd.load(FIXTURE, 'ihm')
    cmd.create('model2', 'ihm', 2, 1)
    assert _gaussian_u(f'model2 and {GAUS}') == GAUS_U[2]


def test_gaussians_bonded_to_adjacent_beads():
    cmd.load(FIXTURE, 'ihm')
    bonds = _bead_bonds(COARSE)
    assert (('B', 102), ('B', 105)) in bonds
    assert (('B', 105), ('B', 106)) in bonds
    assert (('C', 201), ('C', 204)) in bonds
    assert len(bonds) == 8


GAUSSIAN_ONLY = """data_gauss
loop_
_ihm_gaussian_obj_site.id
_ihm_gaussian_obj_site.entity_id
_ihm_gaussian_obj_site.seq_id_begin
_ihm_gaussian_obj_site.seq_id_end
_ihm_gaussian_obj_site.asym_id
_ihm_gaussian_obj_site.mean_Cartn_x
_ihm_gaussian_obj_site.mean_Cartn_y
_ihm_gaussian_obj_site.mean_Cartn_z
_ihm_gaussian_obj_site.weight
_ihm_gaussian_obj_site.covariance_matrix[1][1]
_ihm_gaussian_obj_site.covariance_matrix[1][2]
_ihm_gaussian_obj_site.covariance_matrix[1][3]
_ihm_gaussian_obj_site.covariance_matrix[2][1]
_ihm_gaussian_obj_site.covariance_matrix[2][2]
_ihm_gaussian_obj_site.covariance_matrix[2][3]
_ihm_gaussian_obj_site.covariance_matrix[3][1]
_ihm_gaussian_obj_site.covariance_matrix[3][2]
_ihm_gaussian_obj_site.covariance_matrix[3][3]
_ihm_gaussian_obj_site.model_id
1 1 1 10 A 0.0 0.0 0.0 1.0 9.0 0.0 0.0 0.0 1.0 0.0 0.0 0.0 1.0 1
2 1 1 10 A 0.0 0.0 0.0 1.0 1.0 0.0 0.0 0.0 9.0 0.0 0.0 0.0 1.0 2
#
"""


def _silhouette_extent(state: int) -> tuple[int, int]:
    cmd.frame(state)
    png = cmd.png(None, width=120, height=120, ray=1)
    with Image.open(io.BytesIO(png)) as image:
        mask = numpy.asarray(image.convert('RGB')).sum(axis=2) > 24
    rows, cols = numpy.nonzero(mask)
    return numpy.ptp(cols) + 1, numpy.ptp(rows) + 1


def test_ellipsoids_follow_covariance_of_each_state():
    cmd.load_raw(GAUSSIAN_ONLY, 'cif', 'gauss')
    assert cmd.count_atoms('gauss') == 1
    assert cmd.count_states('gauss') == 2
    cmd.set('bg_rgb', 'black')
    cmd.set('ray_opaque_background', 1)
    cmd.color('white', 'gauss')
    cmd.set_view((1., 0., 0., 0., 1., 0., 0., 0., 1., 0., 0., -60.,
                  0., 0., 0., 50., 70., -20.))
    width, height = _silhouette_extent(1)
    assert width > 2 * height  # long axis along x in model 1
    width, height = _silhouette_extent(2)
    assert height > 2 * width  # long axis along y in model 2


def _gaussians_cif(rows: list[tuple[int, int, tuple]]) -> str:
    """Gaussian-only IHM mmCIF from (seq_id, model_id, diagonal) rows"""
    items = ['id', 'entity_id', 'seq_id_begin', 'seq_id_end', 'asym_id',
             'mean_Cartn_x', 'mean_Cartn_y', 'mean_Cartn_z', 'weight',
             *(f'covariance_matrix[{i}][{j}]' for i in (1, 2, 3)
               for j in (1, 2, 3)), 'model_id']
    lines = ['data_gauss', 'loop_'] + [f'_ihm_gaussian_obj_site.{k}'
                                       for k in items]
    for i, (seq, model, (u11, u22, u33)) in enumerate(rows, 1):
        cov = (u11, 0, 0, 0, u22, 0, 0, 0, u33)
        lines.append(' '.join(map(str, (i, 1, seq, seq, 'A', 4 * seq, 0, 0,
                                        1, *cov, model))))
    return '\n'.join(lines + ['#', ''])


def test_gaussian_covariance_in_trajectory_with_selection(tmp_path: Path):
    diag = {1: (1, 2, 3), 2: (4, 5, 6), 3: (7, 8, 9)}
    cmd.load_raw(_gaussians_cif(
        [(seq, 1, d) for seq, d in diag.items()] +
        [(seq, 2, d[::-1]) for seq, d in diag.items()]), 'cif', 'gauss')
    trj = tmp_path / 'gauss.trj'
    trj.write_text('frame\n' + ''.join(
        f'{4 * seq:8.3f}{1:8.3f}{0:8.3f}' for seq in diag) + '\n')
    cmd.load_traj(str(trj), 'gauss', state=3, selection='resi 2+3')
    assert cmd.count_states('gauss') == 3
    # frames copy state 1, whose tensors must follow the selected atoms
    assert _gaussian_u('gauss', state=3) == {
        ('A', seq): (*map(float, diag[seq]), 0.0, 0.0, 0.0) for seq in (2, 3)}


ENSEMBLES = test_utils.datafile('ihm_ensembles_mini.cif')


def _titles(name: str) -> list[str]:
    return [cmd.get_title(name, state)
            for state in range(1, cmd.count_states(name) + 1)]


@pytest.mark.parametrize('honor', [0, 1])
def test_state_titles_name_first_ensemble_and_model(honor: int):
    cmd.set('pdb_honor_model_number', honor)
    cmd.load(ENSEMBLES, 'ens')
    # _ihm_model_list lists model 2 first, so it is state 1 unless honored
    first_two = ['Cluster 1: best scoring model', 'Cluster 2: second model']
    expected = first_two if honor else first_two[::-1]
    assert _titles('ens') == expected + ['outlier', 'Cluster 2']


def test_state_titles_without_ensembles():
    cmd.load(FIXTURE, 'ihm')
    assert _titles('ihm') == ['Cluster 1 best', 'Cluster 2 best']


def test_state_titles_unset_without_model_names():
    text = Path(FIXTURE).read_text().replace("'Cluster 1 best'", '.')
    cmd.load_raw(text.replace("'Cluster 2 best'", '?'), 'cif', 'ihm')
    assert _titles('ihm') == ['', '']


def test_state_titles_unset_for_non_ihm_models():
    cmd.load(test_utils.datafile('1v5a-3models.cif'), 'nmr')
    assert _titles('nmr') == ['', '', '']
