"""Cartoons of head-to-tail cyclic peptides close their ring (PYMOL-5439).

A ring whose residues all have one cartoon type (here 2NB5 as loop, tube or
putty) drew no cartoon at all.
"""

import io

import numpy
import pytest
from PIL import Image

from pymol import cmd, test_utils

# PDB 2NB5 model 1, heavy atoms: strands and loops
CYCLIC_PEPTIDE = "2nb5-cyclic.cif"
ENDS = "first (m and name CA) or last (m and name CA)"


def closure_gap() -> float:
    """
    Return the distance from the midpoint of the ring-closing CA-CA edge of
    object "m" to the nearest exported cartoon vertex.
    """
    view = cmd.get_view()
    # get_mtl_obj writes vertices in camera space
    mid = (cmd.get_coords(ENDS).mean(axis=0) - view[12:15]) @ numpy.reshape(
        view[:9], (3, 3))
    obj = cmd.get_mtl_obj()[1]
    verts = numpy.array([line.split()[1:4] for line in obj.splitlines()
                         if line.startswith("v ")], dtype=float)
    assert len(verts), "no cartoon drawn"
    return float(numpy.linalg.norm(verts - mid, axis=1).min())


@pytest.mark.parametrize("cartoon", ["automatic", "loop", "tube", "putty"])
def test_cartoon_closes_cyclic_peptide(cartoon: str) -> None:
    cmd.load(test_utils.datafile(CYCLIC_PEPTIDE), "m")
    cmd.show_as("cartoon")
    cmd.cartoon(cartoon)
    assert closure_gap() < 1.0


def test_cartoon_leaves_unbonded_ends_open() -> None:
    cmd.load(test_utils.datafile(CYCLIC_PEPTIDE), "m")
    cmd.unbond("m and resi 1 and name N", "m and resi 17 and name C")
    cmd.show_as("cartoon")
    assert closure_gap() > 1.3


@pytest.mark.parametrize("cartoon", ["automatic", "loop"])
def test_ray_closes_cyclic_peptide(cartoon: str) -> None:
    """
    The ray traced cartoon covers the image center, where the ring-closing
    CA-CA edge runs left to right; a slab clips away the rest of the ring.
    """
    cmd.bg_color("black")
    for name, value in (("antialias", 0), ("depth_cue", 0), ("ambient", 1.0),
                        ("specular", 0), ("reflect", 0), ("direct", 0),
                        ("ray_opaque_background", 1), ("orthoscopic", 1)):
        cmd.set(name, value)
    cmd.load(test_utils.datafile(CYCLIC_PEPTIDE), "m")
    cmd.show_as("cartoon")
    cmd.cartoon(cartoon)
    cmd.color("white")
    cmd.orient(ENDS)
    cmd.zoom(ENDS, 2.0)
    cmd.clip("slab", 4.0, ENDS)
    png = cmd.png(None, width=200, height=200, ray=1)
    rgb = numpy.asarray(Image.open(io.BytesIO(png)).convert("RGB"), dtype=int)
    assert (rgb[70:130, 85:115].sum(axis=2) > 30).sum() > 100
