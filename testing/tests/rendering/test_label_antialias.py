import os
import subprocess
import sys

import numpy
import pytest
from PIL import Image

SCRIPT = """
from pymol import cmd
cmd.pseudoatom("m", label="HHH")
cmd.show_as("labels")
cmd.zoom("m", 12)
cmd.set("opaque_background")
cmd.set("label_bg_color", "red")
cmd.set("label_bg_transparency", 0)
cmd.set("label_bg_outline", 1)
cmd.set("label_connector", 1)
cmd.set("label_connector_color", "blue")
cmd.set("label_connector_width", 6)
cmd.set("label_placement_offset", [0, 7, 0])
for size in (30, -3):
    cmd.set("label_size", size)
    for antialias in (0, 1, 2):
        cmd.draw(400, 300, antialias)
        cmd.png(f"{size}_{antialias}.png", prior=1)
cmd.quit()
"""


@pytest.mark.skipif(sys.platform != "darwin",
                    reason="launches the Qt GUI for OpenGL")
def test_draw_antialias_keeps_label_size(tmp_path):
    """Pixel (30) and Angstrom (-3) sized labels, with box and connector"""
    (tmp_path / "render.py").write_text(SCRIPT)
    # An inherited offscreen platform has no OpenGL context and crashes the GUI
    env = {k: v for k, v in os.environ.items() if k != "QT_QPA_PLATFORM"}
    subprocess.run(
        [sys.executable, "-m", "pymol", "-kq", "-W", "400", "-H", "300",
         "render.py"], cwd=tmp_path, env=env, timeout=300)

    def drawn(size, antialias):
        img = Image.open(tmp_path / f"{size}_{antialias}.png").convert("RGB")
        return numpy.asarray(img).max(axis=2) > 128

    for size in (30, -3):
        expected = drawn(size, 0)
        assert expected.any()
        for antialias in (1, 2):
            changed = (drawn(size, antialias) != expected).sum()
            assert changed < 0.2 * expected.sum(), (size, antialias)
