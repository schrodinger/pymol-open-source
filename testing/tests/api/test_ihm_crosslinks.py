"""IHM cross-link restraints (PYMOL-5417): distances colored by whether each
restraint is satisfied, per state."""

from __future__ import annotations

import pytest

from pymol import CmdException, cmd, test_utils
from pymol.ihm import crosslinks

FIXTURE = str(test_utils.datafile('ihm/crosslinks_mini.cif'))
BINARY_FIXTURE = str(test_utils.datafile('ihm/crosslinks_mini.bcif'))
BEADS_ONLY = str(test_utils.datafile('ihm_beads_mini.cif'))
OK, BAD = 'crosslinks_mini_xl_satisfied', 'crosslinks_mini_xl_violated'

Point = tuple[float, float, float]

# fixture coordinates: atomic residues A1-A2, beads elsewhere (2: state 2)
N1, CA1, CA2, O2 = (0, 0, 0), (1.5, 0, 0), (4, 2.8, 0), (6, 1.6, 0)
A3, A4, A5_8, A10 = (8, 0, 0), (12, 0, 0), (18, 0, 0), (28, 0, 0)
A9, A9_2 = (24, 0, 0), (24, 20, 0)
B1, B2_4, B2_4_2 = (0, 10, 0), (18, 10, 0), (18, 20, 0)
B6, B6_2 = (28, 10, 0), (28, 30, 0)
C2_4, C2_4_2 = (18, -10, 0), (18, -25, 0)
C5_6, C5_6_2 = (28, -40, 0), (28, -25, 0)

DASHES = {
    # restraints 1, 2 (ANY: B copy), 4+5 (ALL), 6 (atoms N, O), 10, 12
    (OK, 1): [(CA1, A9), (A10, B6), (A5_8, B2_4), (A5_8, C2_4), (N1, O2),
              (CA2, B1), (A4, C5_6)],
    # restraint 9: lower bound
    (BAD, 1): [(A3, A4)],
    # by-feature 4: bead surfaces 13.5 apart, centers 20 (threshold 15)
    (OK, 2): [(A5_8, B2_4_2), (N1, O2), (CA2, B1), (A4, C5_6_2)],
    # by-residue 1: centers 30.1 apart (threshold 29); 2+3 (ANY) shows the
    # closer copy C, 4+5 (ALL) shows both
    (BAD, 2): [(CA1, A9_2), (A10, C5_6_2), (A5_8, C2_4_2), (A3, A4)],
}

# groups 1-9 per state: 5 (one bead) satisfied, 6 (B5 has no bead) missing,
# 9 (ALL) judged on its measured row 12 only, like PDB-IHM validation
COUNTS = [(7, 1, 1), (4, 4, 1)]


def show(path: str = FIXTURE, chain: str = '',
         name: str = 'crosslinks_mini') -> list[crosslinks.CrossLinkCount]:
    """Cross-link counts per state, shown on the model from path."""
    if name not in cmd.get_names():
        cmd.load(path, name)
    return crosslinks.show_crosslinks(path, name, cmd.file_read(path), chain)


def _pairs(pairs: list[tuple[Point, Point]]) -> list[tuple[Point, ...]]:
    def rounded(p: Point) -> Point:
        return tuple(round(float(v), 3) for v in p)  # type: ignore[return-value]
    return sorted(tuple(sorted((rounded(a), rounded(b)))) for a, b in pairs)


def _dashes(name: str, state: int) -> list[tuple[Point, ...]]:
    """Endpoints of a distance object's dashes in a state."""
    data = cmd.get_session(name, 1)['names'][0][5]
    dsets = data[2]
    if state > len(dsets) or not dsets[state - 1]:
        return []
    coords = dsets[state - 1][1]
    coords = [coords[i:i + 3] for i in range(0, len(coords), 3)]
    return _pairs(list(zip(coords[0::2], coords[1::2])))


def test_pseudo_sites_skipped(capsys: pytest.CaptureFixture[str]):
    # restraint 13 (group 10) ends at a pseudo site; counted, it would be met
    assert show() == COUNTS
    assert 'skipping 1 cross-link to pseudo sites' in capsys.readouterr().out


def test_binary_cif():
    assert show(BINARY_FIXTURE) == COUNTS
    assert _dashes('crosslinks_mini_xl_violated', 2) == _pairs(DASHES[BAD, 2])


def test_counts_per_state():
    assert show() == COUNTS


# rows with either end in the chains; groups 2, 3, 6, 8, 9 for B and C
@pytest.mark.parametrize('chain, counts', [
    ('A', COUNTS), ('B+C', [(4, 0, 1), (2, 2, 1)]), ('C', [(2, 1, 0), (1, 2, 0)])])
def test_chain_counts(chain: str, counts: list[tuple[int, int, int]]):
    assert show(chain=chain) == counts


def test_chain_dashes():
    show(chain='C')
    # ANY group 2 is judged on its C row only, so violated in state 1 too
    assert _dashes(OK, 1) == _pairs([(A5_8, C2_4), (A4, C5_6)])
    assert _dashes(BAD, 1) == _pairs([(A10, C5_6)])
    assert _dashes(OK, 2) == _pairs([(A4, C5_6_2)])
    assert _dashes(BAD, 2) == _pairs([(A10, C5_6_2), (A5_8, C2_4_2)])


def test_chain_without_links():
    with pytest.raises(crosslinks.NoCrossLinks, match='for chain Z'):
        show(chain='Z')


@pytest.mark.parametrize('name, state', list(DASHES))
def test_dashes_per_state(name: str, state: int):
    cmd.fetch_ihm(FIXTURE)
    assert _dashes(name, state) == _pairs(DASHES[name, state])


def test_objects_grouped_and_colored():
    cmd.fetch_ihm(FIXTURE)
    assert sorted(cmd.get_names()) == ['crosslinks_mini',
                                       'crosslinks_mini_crosslinks', OK, BAD]
    groups = {e[0]: e[6] for e in cmd.get_session('', 1)['names'] if e}
    assert groups[OK] == groups[BAD] == 'crosslinks_mini_crosslinks'
    assert cmd.count_states(OK) == cmd.count_states(BAD) == 2
    assert cmd.get('dash_color', OK) != cmd.get('dash_color', BAD)


def test_label_numbering_without_cif_use_auth():
    cmd.set('cif_use_auth', 0)
    assert show() == COUNTS
    assert _dashes(OK, 1) == _pairs(DASHES[OK, 1])


def test_discrete_object():
    cmd.load(FIXTURE, 'discrete', discrete=1)
    assert show(name='discrete') == COUNTS
    assert _dashes('discrete_xl_violated', 2) == _pairs(DASHES[BAD, 2])


def test_existing_object_is_kept():
    cmd.load(FIXTURE, 'mine')
    cmd.alter('mine', 'b = 42')
    cmd.fetch_ihm(FIXTURE, 'mine')
    assert sorted(cmd.get_names()) == ['mine', 'mine_crosslinks',
                                       'mine_xl_satisfied', 'mine_xl_violated']
    assert cmd.count_atoms('mine and b = 42') == cmd.count_atoms('mine')


def test_rerun_replaces_objects():
    cmd.fetch_ihm(FIXTURE)
    cmd.fetch_ihm(FIXTURE)
    assert _dashes(OK, 1) == _pairs(DASHES[OK, 1])


def test_entry_without_restraints():
    with pytest.raises(crosslinks.NoCrossLinks):
        show(BEADS_ONLY, name='ihm_beads_mini')


def test_other_errors_are_not_no_crosslinks():
    with pytest.raises(CmdException) as e:
        crosslinks.show_crosslinks(FIXTURE, 'missing', cmd.file_read(FIXTURE))
    assert not isinstance(e.value, crosslinks.NoCrossLinks)


def test_fetch_ihm_shows_crosslinks(capsys: pytest.CaptureFixture[str]):
    assert cmd.fetch_ihm(FIXTURE) == 'crosslinks_mini'
    assert sorted(cmd.get_names()) == ['crosslinks_mini',
                                       'crosslinks_mini_crosslinks', OK, BAD]
    assert _dashes(BAD, 2) == _pairs(DASHES[BAD, 2])
    assert (' IHM: 4-7 of 9 cross-links satisfied per state, shown in'
            ' crosslinks_mini_crosslinks') in capsys.readouterr().out


def test_fetch_ihm_crosslinks_off():
    cmd.do(f'fetch_ihm {FIXTURE}, mine, 0')
    assert cmd.get_names() == ['mine']


def test_fetch_ihm_chain_without_crosslinks(
        capsys: pytest.CaptureFixture[str]):
    assert cmd.fetch_ihm(FIXTURE, chain='Z') == 'crosslinks_mini'
    assert cmd.get_names() == ['crosslinks_mini']
    assert ' IHM: no cross-links for chain Z' in capsys.readouterr().out


def test_fetch_ihm_entry_without_crosslinks(
        capsys: pytest.CaptureFixture[str]):
    assert cmd.fetch_ihm(BEADS_ONLY) == 'ihm_beads_mini'
    assert cmd.get_names() == ['ihm_beads_mini']
    assert 'cross-links' not in capsys.readouterr().out


def test_fetch_ihm_is_the_only_entry_point():
    assert 'fetch_ihm_crosslinks' not in cmd.keyword
    assert not hasattr(cmd, 'fetch_ihm_crosslinks')
    assert not hasattr(crosslinks, 'fetch_ihm_crosslinks')
