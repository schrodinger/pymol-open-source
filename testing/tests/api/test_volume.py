import os
import subprocess
import sys
import textwrap

import numpy
import pytest

from pymol import cmd
from pymol import test_utils

MAP_FILE = str(test_utils.datafile("h2o-elf-nstart.ccp4"))

GUI_READY = "VOLUME-GL-READY"
GUI_DONE = "VOLUME-GL-DONE"


def test_get_volume_field_after_map_deleted():
    cmd.load(MAP_FILE, "m")
    cmd.volume("v", "m")
    assert isinstance(cmd.get_volume_field("v"), numpy.ndarray)

    cmd.delete("m")
    assert not isinstance(cmd.get_volume_field("v"), numpy.ndarray)


@pytest.mark.skipif(sys.platform != "darwin",
                    reason="launches the Qt GUI for OpenGL")
def test_render_after_map_deleted(tmp_path):
    script = tmp_path / "render.py"
    script.write_text(textwrap.dedent(f"""
        from pymol import cmd
        print({GUI_READY!r}, flush=True)
        try:
            cmd.load({MAP_FILE!r}, "m")
            cmd.volume("v", "m", "esp")
            cmd.delete("m")
            cmd.png({str(tmp_path / "v.png")!r}, width=100, height=100,
                    ray=0)
            print({GUI_DONE!r}, flush=True)
        finally:
            cmd.quit()
    """))
    # An inherited offscreen platform has no OpenGL context and crashes the GUI
    env = {k: v for k, v in os.environ.items() if k != "QT_QPA_PLATFORM"}
    proc = subprocess.run(
        [sys.executable, "-m", "pymol", "-kq", "-W", "100", "-H", "100",
         str(script)], env=env, capture_output=True, text=True, timeout=300)
    if GUI_READY not in proc.stdout:
        pytest.skip(f"GUI did not start (exit {proc.returncode})")
    assert GUI_DONE in proc.stdout, (
        f"exit code {proc.returncode}\n{proc.stdout[-2000:]}"
        f"\n{proc.stderr[-2000:]}")
