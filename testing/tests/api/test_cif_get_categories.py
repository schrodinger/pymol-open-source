"""_cmd.cif_get_categories: CIF and BinaryCIF categories without loading."""

from __future__ import annotations

from pathlib import Path

import pytest

from pymol import CmdException, cmd, test_utils

CIF = Path(test_utils.datafile('ihm/ihm1.cif'))
BCIF = Path(test_utils.datafile('ihm/ihm1.bcif'))


def _get(contents: bytes, categories: list[str]) -> dict:
    return cmd._cmd.cif_get_categories(contents, categories)


def test_text_cif() -> None:
    cats = _get(CIF.read_bytes(), ['_entry', '_ihm_model_list',
                                   '_IHM_Model_Group_Link', '_missing'])
    assert sorted(cats) == ['_entry', '_ihm_model_group_link',
                            '_ihm_model_list']
    assert cats['_entry'] == {'id': ['IHM1']}
    assert cats['_ihm_model_list']['model_name'] == [
        'Cluster 1 best', 'Cluster 1 second', 'Cluster 2 best']
    assert cats['_ihm_model_group_link'] == {'group_id': ['1', '1', '2'],
                                             'model_id': ['1', '2', '3']}


def test_missing_values_are_empty() -> None:
    contents = b'data_x\nloop_\n_a.b\n_a.c\n1 .\n2 ?\n_d.e ?\n'
    assert _get(contents, ['_a', '_d']) == {
        '_a': {'b': ['1', '2'], 'c': ['', '']},
        '_d': {'e': ['']},
    }


def test_binary_cif() -> None:
    contents = cmd.file_read(str(test_utils.datafile('115d.bcif.gz')))
    cats = _get(contents, ['_pdbx_database_status', '_entity_poly',
                           '_pdbx_struct_assembly'])
    assert cats['_pdbx_database_status']['entry_id'] == ['115D']
    assert cats['_entity_poly']['pdbx_strand_id'] == ['A,B']
    assert cats['_pdbx_struct_assembly']['oligomeric_count'] == ['2']


def test_binary_cif_matches_text() -> None:
    names = ['_entry', '_ihm_ensemble_info', '_ihm_external_files',
             '_ihm_sphere_obj_site']
    assert _get(BCIF.read_bytes(), names) == _get(CIF.read_bytes(), names)


@pytest.mark.parametrize('contents', [b'\x83\xa7version', b'loop_\n_a.b\n'])
def test_invalid_contents(contents: bytes) -> None:
    with pytest.raises(CmdException):
        _get(contents, ['_a'])
