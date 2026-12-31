import gzip
import io
import json
import os
import pymol
import pymol.importing as importing
import sys
from pathlib import Path
from pymol import cmd, testing
from pymol import test_utils
import shutil
from pymol.querying import cif_get_array
from unittest.mock import patch

import pytest


@test_utils.requires_version("3.0")
def test_bcif():
    cmd.load(test_utils.datafile("115d.bcif.gz"))
    assert cmd.count_atoms() == 407

@test_utils.requires_version("3.0")
def test_bcif_array():
    obj_name = "foo"
    cmd.set('cif_keepinmemory', 1)
    cmd.load(test_utils.datafile("115d.bcif.gz"), object=obj_name)
    arr = cif_get_array(obj_name, "_pdbx_database_status.entry_id", "s")
    assert arr == ["115D"]

    arr = cif_get_array(obj_name, "_entity_poly.pdbx_strand_id", "s")
    assert arr == ["A,B"]

    arr = cif_get_array(obj_name, "_pdbx_struct_oper_list.name", "s")
    assert arr == ["1_555"]

    arr = cif_get_array(obj_name, "_pdbx_struct_assembly.oligomeric_count", "i")
    assert arr == [2]

@test_utils.requires_version("3.2")
def test_bcif_masked_values_are_missing():
    # Last row's Cartn_x (9.0) and pdbx_formal_charge (7) are masked
    cmd.load(test_utils.datafile("bcif-masked.bcif"), "m")
    atoms = []
    cmd.iterate_state(1, "m", "atoms.append((x, formal_charge))",
                      space={"atoms": atoms})
    assert atoms == [(1.0, 0), (2.0, 0), (0.0, 0)]

@testing.requires('network')
def testFetchAF_basic():
    """Test basic successful fetch of a CIF file from network."""
    cmd.reinitialize()
    code = 'O15552'  
    with testing.mkdtemp() as fetch_path:
        cmd.fetch_af(code, path=fetch_path, async_=0)
        assert sorted(cmd.get_names()) == sorted([code])
        assert cmd.count_atoms(code) == 2624  # Expect a real protein
        expected_file = os.path.join(fetch_path, f'{code}_af.cif')
        assert os.path.exists(expected_file)

@testing.requires('network')
def testFetchAF_typePDB():
    """Test fetching a specific file type (PDB) from network."""
    cmd.reinitialize()
    code = 'O15552' 
    with testing.mkdtemp() as fetch_path:
        cmd.fetch_af(code, type='pdb', path=fetch_path, async_=0)
        assert sorted(cmd.get_names()) == sorted([code])
        assert cmd.count_atoms(code) == 2624
        expected_file = os.path.join(fetch_path, f'{code}_af.pdb')
        assert os.path.exists(expected_file)

def testFetchAF_localFileExists():
    """Test that an existing local file is used instead of downloading."""
    cmd.reinitialize()
    code = 'P00533'
    real_cif = test_utils.datafile('1rna.cif')
    with testing.mkdtemp() as fetch_path:
        destination_file = os.path.join(fetch_path, f"{code}_af.cif")
        shutil.copy(real_cif, destination_file)
        cmd.fetch_af(code, type='cif', path=fetch_path, async_=0, coloring=0)
        assert cmd.get_names() == [code]
        assert cmd.count_atoms(code) == 673

def testFetchAF_invalidCode():
    """Test that an invalid UniProt ID is rejected."""
    cmd.reinitialize()
    cmd.fetch_af('INVALID_CODE', async_=0)
    assert cmd.get_names() == []

AF_CODE = 'P00533'
AF_API_URL = 'https://alphafold.ebi.ac.uk/api/prediction/'


@pytest.fixture
def af_server():
    """Serve AlphaFold API requests from memory, yield the requested URLs."""
    cif = Path(test_utils.datafile('1rna.cif')).read_bytes()
    pdb = Path(test_utils.datafile('1oky-frag.pdb')).read_bytes()
    entry = {'cifUrl': 'https://af.test/model.cif',
             'pdbUrl': 'https://af.test/model.pdb'}
    responses = {entry['cifUrl']: cif, entry['pdbUrl']: pdb}
    urls = []
    file_read = cmd.file_read

    def fake_file_read(finfo, *args, **kwargs):
        if '://' not in str(finfo):
            return file_read(finfo, *args, **kwargs)
        urls.append(finfo)
        if finfo.startswith(AF_API_URL):
            return json.dumps([entry]).encode()
        return responses[finfo]

    cmd.reinitialize()
    with patch.object(cmd, 'file_read', fake_file_read):
        yield urls


def _fetch_af_offline(code, path, **kwargs):
    return cmd.fetch_af(code, path=str(path), async_=0, coloring=0, pae=0,
                        **kwargs)


@pytest.mark.parametrize('file', [None, '', 1, '1', 'auto'])
def test_fetch_af_default_file(af_server, tmp_path, file):
    _fetch_af_offline(AF_CODE, tmp_path, file=file)
    assert cmd.count_atoms(AF_CODE) == 673
    assert os.listdir(tmp_path) == [f'{AF_CODE}_af.cif']
    assert len(af_server) == 2

    # second call finds the file in path
    cmd.delete('*')
    _fetch_af_offline(AF_CODE, tmp_path, file=file)
    assert cmd.count_atoms(AF_CODE) == 673
    assert len(af_server) == 2


# The format comes from the download, not from the file name
@pytest.mark.parametrize('filename, file_type, datafile', [
    ('my.cif', '', '1rna.cif'),
    ('my.pdb', 'pdb', '1oky-frag.pdb'),
    ('noextension', '', '1rna.cif'),
    ('my.pdb', 'cif', '1rna.cif'),
])
def test_fetch_af_new_file(af_server, tmp_path, filename, file_type, datafile):
    path = tmp_path / 'fetch_path'
    path.mkdir()
    file = tmp_path / filename
    _fetch_af_offline(AF_CODE, path, file=str(file), type=file_type)
    contents = Path(test_utils.datafile(datafile)).read_bytes()
    assert file.read_bytes() == contents
    assert os.listdir(path) == []
    assert cmd.get_names() == [AF_CODE]
    cmd.load(test_utils.datafile(datafile), 'ref')
    assert cmd.count_atoms(AF_CODE) == cmd.count_atoms('ref') > 0


def test_fetch_af_new_file_ignores_cache(af_server, tmp_path):
    cached = tmp_path / f'{AF_CODE}_af.cif'
    shutil.copy(test_utils.datafile('1bna.cif'), cached)
    file = tmp_path / 'my.cif'
    _fetch_af_offline(AF_CODE, tmp_path, file=str(file))
    assert file.exists()
    assert cmd.count_atoms(AF_CODE) == 673


def test_fetch_af_existing_file(af_server, tmp_path):
    file = tmp_path / 'my.cif'
    shutil.copy(test_utils.datafile('1rna.cif'), file)
    _fetch_af_offline(AF_CODE, tmp_path, file=str(file))
    assert af_server == []
    assert cmd.get_names() == [AF_CODE]
    assert cmd.count_atoms(AF_CODE) == 673
    assert os.listdir(tmp_path) == ['my.cif']


def test_fetch_af_open_handle(af_server, tmp_path):
    handle = io.BytesIO()
    r = _fetch_af_offline(AF_CODE, tmp_path, file=handle)
    assert not cmd.is_error(r)
    expected = Path(test_utils.datafile('1rna.cif')).read_bytes()
    assert handle.getvalue() == expected
    assert cmd.get_names() == []
    assert os.listdir(tmp_path) == []


@pytest.mark.parametrize('use_handle', [False, True])
def test_fetch_af_file_no_prediction(tmp_path, use_handle):
    cmd.reinitialize()
    handle = io.BytesIO()
    file = handle if use_handle else str(tmp_path / 'my.cif')
    with patch.object(cmd, 'file_read', lambda url: b'[]'):
        r = _fetch_af_offline(AF_CODE, tmp_path, file=file)
    assert cmd.is_error(r)
    assert handle.getvalue() == b''
    assert os.listdir(tmp_path) == []
    assert cmd.get_names() == []


def test_fetch_af_multiple_codes_with_file(af_server, tmp_path):
    codes = 'P00734 P00533'
    file = tmp_path / 'my.cif'
    with pytest.raises(pymol.CmdException, match='single code'):
        _fetch_af_offline(codes, tmp_path, file=str(file))
    assert af_server == []
    assert os.listdir(tmp_path) == []

    _fetch_af_offline(codes, tmp_path, file='auto')
    assert cmd.get_names() == codes.split()


@testing.requires('network')
def testFetchAF_multipleCodes():
    """Test fetching multiple structures from network."""
    cmd.reinitialize()
    codes = 'P00734 P00533'
    code1, code2 = codes.split()
    with testing.mkdtemp() as fetch_path:
        cmd.fetch_af(codes, path=fetch_path, async_=0)
        assert sorted(cmd.get_names()) == sorted([code1, code2])
        assert cmd.count_atoms(code1) > 100
        assert cmd.count_atoms(code2) > 100
        assert os.path.exists(os.path.join(fetch_path, f'{code1}_af.cif'))
        assert (os.path.exists(os.path.join(fetch_path, f'{code2}_af.cif')) or
                os.path.exists(os.path.join(fetch_path, f'{code2}_af.pdb')))
        
def test_load_mtz_generic():
    cmd.load(test_utils.datafile('4rwb.mtz'))

    names = cmd.get_names()
    assert '4rwb.FP_PHIC' in names
    assert '4rwb.FC_PHIC' in names

    mmms = cmd.get_volume_histogram('4rwb.FP_PHIC', 0)
    assert mmms == pytest.approx([-2.4563, 5.0000, 0.0, 1.0], abs=1e-3)


def test_load_mtz_explicit_columns():
    cmd.load_mtz(test_utils.datafile('4rwb.mtz'), 'foo',
            'cryst_1/data_1/FP',
            'cryst_1/data_1/PHIC')

    assert cmd.get_names() == ['foo']

    extent = cmd.get_extent('foo')
    assert extent[0] == pytest.approx([0.0, 0.0, 0.0], abs=1e-3)
    assert extent[1] == pytest.approx([37.350, 40.314, 26.867], abs=1e-3)

    # min, max, mean, stdev
    mmms = cmd.get_volume_histogram('foo', 0)
    assert mmms == pytest.approx([-2.4563, 5.0000, 0.0, 1.0], abs=1e-3)


def test_load_mtz_explicit_columns_with_weights():
    cmd.load_mtz(test_utils.datafile('4rwb.mtz'), 'weighted',
            'cryst_1/data_1/FP',
            'cryst_1/data_1/PHIC',
            'cryst_1/data_1/FOM')

    assert cmd.get_names() == ['weighted']

    mmms = cmd.get_volume_histogram('weighted', 0)
    assert mmms == pytest.approx([-2.5632, 5.0000, 0.0, 1.0], abs=1e-3)


def test_load_mtz_auto_detect():
    cmd.load_mtz(test_utils.datafile('4rwb.mtz'), 'bar')

    names = cmd.get_names()
    assert 'bar.FP_PHIC' in names
    assert 'bar.FC_PHIC' in names

    extent = cmd.get_extent('bar.FP_PHIC')
    assert extent[0] == pytest.approx([0.0, 0.0, 0.0], abs=1e-3)
    assert extent[1] == pytest.approx([37.350, 40.314, 26.867], abs=1e-3)

    mmms = cmd.get_volume_histogram('bar.FP_PHIC', 0)
    assert mmms == pytest.approx([-2.4563, 5.0000, 0.0, 1.0], abs=1e-3)

    mmms_fc = cmd.get_volume_histogram('bar.FC_PHIC', 0)
    assert mmms_fc == pytest.approx([-1.7666, 5.0000, 0.0, 1.0], abs=1e-3)


@pytest.mark.parametrize('spacegroup, cell', [
    ('P 21 21 21', (11, 13, 15, 90, 90, 90)),
    ('P 1 21 1', (12, 13, 15, 90, 130, 90)),
    ('P 41 21 2', (14, 14, 17, 90, 90, 90)),
    ('I 41', (15, 15, 17, 90, 90, 90)),
    ('P 31', (14, 14, 16, 90, 90, 120)),
    ('H 3', (17, 17, 15, 90, 90, 120)),
    ('P 65 2 2', (17, 17, 19, 90, 90, 120)),
    ('P 21 3', (15, 15, 15, 90, 90, 90)),
])
def test_load_cif_map_spacegroup(spacegroup, cell, tmp_path):
    """
    Reflection files only list symmetry unique reflections. The map must be
    the same as the direct summation over all reflections.
    """
    import numpy as np
    from pymol.xray import sg_sym_to_mat_list

    d_min = 2.45
    a, b, c = cell[:3]
    cos_a, cos_b, cos_g = np.cos(np.radians(cell[3:]))
    metric = np.array([
        [a * a, a * b * cos_g, a * c * cos_b],
        [a * b * cos_g, b * b, b * c * cos_a],
        [a * c * cos_b, b * c * cos_a, c * c],
    ])
    volume = np.sqrt(np.linalg.det(metric))

    # one atom on a general position, and its symmetry mates
    matrices = np.array(sg_sym_to_mat_list(spacegroup))
    rot, trans = matrices[:, :3, :3], matrices[:, :3, 3]
    atoms = rot @ [0.13, 0.21, 0.08] + trans

    # all reflections up to the resolution limit
    n = [int(length / d_min) for length in cell[:3]]
    hkl = np.stack(np.meshgrid(
        *[np.arange(-i, i + 1) for i in n], indexing='ij'), -1).reshape(-1, 3)
    inv_d_sq = np.einsum('ij,jk,ik->i', hkl, np.linalg.inv(metric), hkl)
    hkl = hkl[inv_d_sq <= d_min ** -2]
    sf = np.exp(2j * np.pi * (hkl @ atoms.T)).sum(axis=1)

    # write the symmetry unique ones
    seen = set()
    lines = []
    for index, value in zip(hkl, sf):
        if tuple(index) in seen:
            continue
        for mate in np.rint(index @ rot).astype(int):
            seen.add(tuple(mate))
            seen.add(tuple(-mate))
        lines.append('%d %d %d %.4f %.4f 1.0' % (
            *index, abs(value), np.degrees(np.angle(value))))
    assert len(lines) < len(hkl)

    filename = tmp_path / 'unique.cif'
    filename.write_text(f"""data_unique
_cell.length_a {a}
_cell.length_b {b}
_cell.length_c {c}
_cell.angle_alpha {cell[3]}
_cell.angle_beta {cell[4]}
_cell.angle_gamma {cell[5]}
_symmetry.space_group_name_H-M '{spacegroup}'
loop_
_refln.index_h
_refln.index_k
_refln.index_l
_refln.pdbx_FWT
_refln.pdbx_PHWT
_refln.fom
""" + '\n'.join(lines) + '\n')

    cmd.set('normalize_ccp4_maps', 0)
    cmd.load(str(filename), 'unique')
    field = cmd.get_volume_field('unique')

    grid = np.stack(np.meshgrid(
        *[np.arange(i) / i for i in field.shape], indexing='ij'), -1)
    expected = np.zeros(field.shape)
    for index, value in zip(hkl, sf):
        expected += (value * np.exp(-2j * np.pi * (grid @ index))).real
    expected /= volume

    assert np.allclose(field, expected, atol=1e-3 * expected.max())


@testing.requires('network')
def testFetchAF_colors():
    cmd.reinitialize()
    code = 'P00734'
    with testing.mkdtemp() as fetch_path:
        cmd.fetch_af(code, path=fetch_path, async_=0, coloring=1)
        colors = set()
        cmd.iterate(f"{code}", "colors.add(color)", space=locals())
        assert len(colors) > 1


# Extended PDB IDs (PYMOL-5267)

@pytest.mark.parametrize('code, expected', [
    ('1oby', ('pdb_00001oby', '1oby', '')),
    ('1OBY', ('pdb_00001oby', '1OBY', '')),
    ('1obyA', ('pdb_00001oby', '1obyA', 'A')),
    ('1oby.A', ('pdb_00001oby', '1oby.A', 'A')),
    ('1oby_AAA', ('pdb_00001oby', '1oby_AAA', 'AAA')),
    ('1obyABCD', ('pdb_00001oby', '1obyABCD', 'ABCD')),
    ('pdb_00001oby', ('pdb_00001oby', '1oby', '')),
    ('PDB_00001OBY', ('pdb_00001oby', '1OBY', '')),
    ('pdb_00001oby:A', ('pdb_00001oby', '1oby:A', 'A')),
    ('pdb_00001obyAB', ('pdb_00001oby', '1obyAB', 'AB')),
    ('00001oby', ('pdb_00001oby', '1oby', '')),
    ('00001oby_B', ('pdb_00001oby', '1oby_B', 'B')),
    ('pdb_1000axyz', ('pdb_1000axyz', 'pdb_1000axyz', '')),
    ('pdb_1000axyz-A', ('pdb_1000axyz', 'pdb_1000axyz-A', 'A')),
])
def test_split_pdb_id(code, expected):
    assert importing._split_pdb_id(code) == expected


@pytest.mark.parametrize('code', [
    'ATP', 'abcd', '0abc', '1ob', '1ob!', 'pdb_1oby', 'pdb_0000', '0000',
    'AF_AFA0A009IHW8F1',
])
def test_split_pdb_id_rejects(code):
    assert importing._split_pdb_id(code) is None


def _multifetch_calls(code: str, name: str = '',
                      file_type: str = '') -> list[tuple[str, str, str]]:
    """Run _multifetch with a stub _fetch, return its (code, name, type)."""
    calls = []

    def fake_fetch(code, name, state, finish, discrete, multiplex, zoom,
                   type, *args):
        calls.append((code, name, type))

    with patch.object(importing, '_fetch', fake_fetch):
        importing._multifetch(code, name, 0, 1, -1, -2, -1, file_type, '.',
                              None, 1, cmd)
    return calls


@pytest.mark.parametrize('code, file_type, expected', [
    ('1oby', 'cif', ('pdb_00001oby', '1oby', 'cif')),
    ('1oby', '', ('pdb_00001oby', '1oby', 'cif')),
    ('pdb_00001oby', 'cif', ('pdb_00001oby', '1oby', 'cif')),
    ('PDB_00001OBY', 'pdb', ('pdb_00001oby', '1OBY', 'pdb')),
    ('pdb_1000axyz', 'cif', ('pdb_1000axyz', 'pdb_1000axyz', 'cif')),
    ('1oby', '2fofc', ('pdb_00001oby', '1oby_2fofc', '2fofc')),
    ('pdb_00001oby', 'fofc', ('pdb_00001oby', '1oby_fofc', 'fofc')),
    ('pdb_00001avy', 'pdb1', ('pdb_00001avy', '1avy', 'pdb1')),
    ('ATP', '', ('ATP', 'ATP', 'cc')),
    ('emd_3489', '', ('3489', 'emd_3489', 'emd')),
    ('CID_2244', '', ('2244', 'CID_2244', 'cid')),
    ('AF_AFA0A009IHW8F1', '', ('AF_AFA0A009IHW8F1', 'AF_AFA0A009IHW8F1', 'bcif')),
    ('AF_AFA0A009IHW8F1', 'cif', ('AF_AFA0A009IHW8F1', 'AF_AFA0A009IHW8F1', 'bcif')),
    ('ma_mabakcepc0001', '', ('ma_mabakcepc0001', 'ma_mabakcepc0001', 'bcif')),
])
def test_multifetch_code_and_name(code, file_type, expected):
    cmd.set('fetch_type_default', 'cif')
    assert _multifetch_calls(code, file_type=file_type) == [expected]


@pytest.mark.parametrize('code, file_type, default, expected', [
    ('1oby', 'mmtf', 'cif', ('pdb_00001oby', '1oby', 'bcif')),
    ('1obyA', 'mmtf', 'cif', ('pdb_00001oby', '1obyA', 'bcif')),
    ('1oby', '', 'mmtf', ('pdb_00001oby', '1oby', 'bcif')),
])
def test_multifetch_mmtf_redirects_to_bcif(code, file_type, default, expected,
                                           capsys):
    cmd.set('fetch_type_default', default)
    assert _multifetch_calls(code, file_type=file_type) == [expected]
    assert 'RCSB no longer serves MMTF' in capsys.readouterr().out


@pytest.mark.parametrize('code, expected', [
    ('emd_3489', ('3489', 'emd_3489', 'emd')),
    ('CID_2244', ('2244', 'CID_2244', 'cid')),
    ('ATP', ('ATP', 'ATP', 'cc')),
])
def test_multifetch_mmtf_default_keeps_other_types(code, expected, capsys):
    cmd.set('fetch_type_default', 'mmtf')
    assert _multifetch_calls(code) == [expected]
    assert 'MMTF' not in capsys.readouterr().out


@pytest.fixture
def bcif_115d_urls():
    """Serve 115d as BCIF for every download, yields the requested URLs."""
    contents = gzip.decompress(
        Path(test_utils.datafile('115d.bcif.gz')).read_bytes())
    urls = []
    file_read = cmd.file_read

    def fake_file_read(url):
        if '://' not in url:
            return file_read(url)
        urls.append(url)
        return contents

    with patch.object(cmd, 'file_read', fake_file_read):
        yield urls


@pytest.mark.parametrize('code, assembly, chains, states', [
    ('115d', '', ['A', 'B'], 1),
    ('115dB', '', ['B'], 1),
    ('115d', '1', ['A', 'B'], 1),
])
def test_fetch_mmtf_loads_bcif(bcif_115d_urls, code, assembly, chains, states,
                               tmp_path, capsys):
    cmd.set('assembly', assembly)
    cmd.fetch(code, type='mmtf', path=str(tmp_path))
    assert bcif_115d_urls == ['https://models.rcsb.org/115d.bcif.gz']
    assert os.listdir(tmp_path) == ['115d.bcif']
    assert cmd.get_names() == [code]
    assert cmd.get_chains(code) == chains
    assert cmd.count_states(code) == states
    assert 'fetching BCIF instead' in capsys.readouterr().out


def test_fetch_bcif_loads_when_path_is_unwritable(bcif_115d_urls, tmp_path):
    importing._fetch('pdb_0000115d', 'obj', 0, 1, -1, -2, -1, 'bcif',
                     str(tmp_path / 'missing'), None, 1, cmd)
    assert cmd.count_atoms('obj') == 407


def test_multifetch_user_name_and_multiple_codes():
    assert _multifetch_calls('1oby', 'my_protein', 'cif') == [
        ('pdb_00001oby', 'my_protein', 'cif')]
    assert [c[:2] for c in _multifetch_calls('1oby pdb_00001crn AF_X1')] == [
        ('pdb_00001oby', '1oby'), ('pdb_00001crn', '1crn'), ('AF_X1', 'AF_X1')]


@pytest.mark.parametrize('code, file_type, expected', [
    ('pdb_00001oby', 'cif', [
        'https://files.rcsb.org/download/1oby.cif.gz',
        'https://files.wwpdb.org/pub/pdb/data/structures/divided/mmCIF/ob/1oby.cif.gz',
        'https://files-versioned.wwpdb.org/pdb_versioned/views/latest/coordinates/mmcif/ob/pdb_00001oby/pdb_00001oby_xyz.cif.gz',
    ]),
    ('pdb_1000axyz', 'cif', [
        'https://files.rcsb.org/download/pdb_1000axyz.cif.gz',
        'https://files.wwpdb.org/pub/pdb/data/structures/divided/mmCIF/xy/pdb_1000axyz.cif.gz',
        'https://files-versioned.wwpdb.org/pdb_versioned/views/latest/coordinates/mmcif/xy/pdb_1000axyz/pdb_1000axyz_xyz.cif.gz',
    ]),
    ('pdb_00001oby', 'pdb', [
        'https://files.rcsb.org/download/1oby.pdb.gz',
        'https://files.wwpdb.org/pub/pdb/data/structures/divided/pdb/ob/pdb1oby.ent.gz',
    ]),
    ('pdb_00001oby', 'pdb1', [
        'https://files.rcsb.org/download/1oby.pdb1.gz',
        'https://files.wwpdb.org/pub/pdb/data/biounit/coordinates/divided/ob/1oby.pdb1.gz',
    ]),
    ('pdb_00001oby', 'bcif', ['https://models.rcsb.org/1oby.bcif.gz']),
    ('AF_AFA0A009IHW8F1', 'bcif', ['https://models.rcsb.org/af_afa0a009ihw8f1.bcif.gz']),
    ('pdb_00001oby', '2fofc', ['https://www.ebi.ac.uk/pdbe/coordinates/files/1oby.ccp4']),
    ('pdb_00001oby', 'fofc', ['https://www.ebi.ac.uk/pdbe/coordinates/files/1oby_diff.ccp4']),
])
def test_fetch_urls(code, file_type, expected, tmp_path):
    urls = []

    def fake_file_read(url):
        urls.append(url)
        raise pymol.CmdException

    cmd.set('fetch_host', 'pdb')
    with patch.object(cmd, 'file_read', fake_file_read):
        importing._fetch(code, 'obj', 0, 1, -1, -2, -1, file_type,
                         str(tmp_path), None, 1, cmd)
    assert urls == expected


@pytest.fixture
def pdb_mirror(tmp_path):
    """Fetch from the local test mirror into tmp_path."""
    if sys.platform == 'win32':
        pytest.skip('file:// fetch_host not supported on Windows')
    mirror = Path(test_utils.datafile('pdb.mirror')).resolve().as_uri()
    pdb_paths = [p for p in importing.hostPaths['pdb'] if '://' not in p]
    cmd.set('fetch_path', str(tmp_path))
    cmd.set('fetch_host', mirror)
    with patch.dict(importing.hostPaths, {'pdb': pdb_paths}):
        yield tmp_path


@pytest.mark.parametrize('code, name, chains', [
    ('1avy', '1avy', ['A', 'B', 'C']),
    ('pdb_00001avy', '1avy', ['A', 'B', 'C']),
    ('PDB_00001AVY', '1AVY', ['A', 'B', 'C']),
    ('00001avy', '1avy', ['A', 'B', 'C']),
    ('1avyB', '1avyB', ['B']),
    ('pdb_00001avy_B', '1avy_B', ['B']),
])
def test_fetch_extended_id_from_mirror(pdb_mirror, code, name, chains):
    cmd.fetch(code, type='pdb')
    assert cmd.get_names() == [name]
    assert cmd.get_chains(name) == chains
    assert os.listdir(pdb_mirror) == ['1avy.pdb']


def test_fetch_extended_id_reuses_legacy_cache(pdb_mirror):
    cmd.fetch('pdb_00001avy', type='pdb')
    cmd.delete('*')
    cmd.set('fetch_host', (pdb_mirror / 'empty').as_uri())
    cmd.fetch('1avy', type='pdb')
    assert cmd.get_names() == ['1avy']
    assert cmd.count_atoms() > 0


@testing.requires('network')
@pytest.mark.parametrize('code, kwargs, name', [
    ('1oby', {}, '1oby'),
    ('pdb_00001oby', {}, '1oby'),
    ('1obyA', {}, '1obyA'),
    ('1oby', {'type': 'pdb'}, '1oby'),
    ('pdb_00001oby', {'type': 'bcif'}, '1oby'),
    ('pdb_00001oby', {'type': '2fofc'}, '1oby_2fofc'),
    ('AF_AFA0A009IHW8F1', {}, 'AF_AFA0A009IHW8F1'),
    ('MA_MABAKCEPC0001', {}, 'MA_MABAKCEPC0001'),
])
def test_fetch_extended_id_network(code, kwargs, name, tmp_path):
    cmd.fetch(code, path=str(tmp_path), **kwargs)
    assert cmd.get_names() == [name]
    if not name.endswith('2fofc'):
        assert cmd.count_atoms(name) > 0


@testing.requires('network')
def test_fetch_dialog_lookups():
    file_dialogs = pytest.importorskip('pmg_qt.file_dialogs')
    pdbid = file_dialogs._parse_pdb_code('PDB_00001OBY')
    assert pdbid == 'pdb_00001oby'
    assert file_dialogs._get_assemblies(pdbid) == ['1']
    assert file_dialogs._get_chains(pdbid) == file_dialogs._get_chains('1oby')
    assert 'A' in file_dialogs._get_chains(pdbid)


def test_load_mae_plugin_eof(tmp_path):
    """
    The Maestro molfile plugin must only stop at the real end of file.

    The parser stored characters as plain "char". Where that is unsigned
    (Linux arm64), EOF was never detected and loading did not terminate. Where
    it is signed, a 0xFF byte was mistaken for EOF and the file was rejected.
    """
    contents = Path(test_utils.datafile('1molecule.mae')).read_bytes()
    contents = contents.replace(b'\r\n', b'\n')  # Windows checkout
    comment = b'# First column is atom index #'
    title = b'\n  120_ligand \n'
    assert contents.count(comment) == 1
    assert contents.count(title) == 1

    for name, data in [
        ('plain', contents),
        ('byte_ff', contents.replace(comment, b'# \xff #')),
        # UTF-8 "a" with grave accent, then "b". On macOS, isspace(0xA0) is
        # true in UTF-8 locales, which must not split the value in two.
        ('byte_a0', contents.replace(title, b'\n  \xc3\xa0b \n')),
    ]:
        path = tmp_path / f'{name}.mae'
        path.write_bytes(data)
        # "cms" selects the molfile plugin, "mae" is incentive-only
        cmd.load(str(path), name, format='cms')
        assert cmd.count_atoms(name) == 31


def test_load_mae_plugin_truncated_token(tmp_path, capfd):
    """
    A token which is cut off by the end of the file must be null-terminated.

    Otherwise it continues with leftovers from the previous token ("9.0.0"),
    or beyond the end of the token buffer.
    """
    path = tmp_path / 'truncated.mae'
    path.write_bytes(b'{\n s_m_m2io_version\n :::\n 1.0.0\n 9')
    try:
        cmd.load(str(path), 'm', format='cms')
    except pymol.CmdException:
        pass
    assert 'predicted a block name have 9\n' in capfd.readouterr().err
