import os
import pymol
import sys
from pymol import cmd, testing
from pymol import test_utils
import shutil
from pymol.querying import cif_get_array
from unittest.mock import patch
from pymol.querying import cif_get_array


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
        
@testing.requires('network')
def testFetchAF_colors():
    cmd.reinitialize()
    code = 'P00734'
    with testing.mkdtemp() as fetch_path:
        cmd.fetch_af(code, path=fetch_path, async_=0, coloring=1)
        colors = set()
        cmd.iterate(f"{code}", "colors.add(color)", space=locals())
        assert len(colors) > 1
        
