'''
Perspective ray tracing edge cases. Rendering runs in a separate PyMOL process
so a hang or crash fails the test instead of taking down the suite.
'''
import subprocess
import sys
import textwrap
from pathlib import Path

import numpy
from PIL import Image

SCRIPT_OK = "RAY-SCRIPT-OK"


def run_ray_script(tmp_path: Path, body: str) -> numpy.ndarray:
    '''
    Runs `body` in a headless PyMOL subprocess, then ray traces a 40x30 image.

    :return: the traced image
    '''
    out = tmp_path / "out.png"
    script = tmp_path / "script.py"
    script.write_text(textwrap.dedent(body) + textwrap.dedent(f'''
        cmd.png({str(out)!r}, width=40, height=30, ray=1)
        print({SCRIPT_OK!r})
    '''))
    proc = subprocess.run(
        [sys.executable, "-m", "pymol", "-ckq", str(script)],
        capture_output=True, text=True, timeout=60)
    assert SCRIPT_OK in proc.stdout, (
        f"exit code {proc.returncode}\n{proc.stderr}")
    return numpy.asarray(Image.open(out))


def test_ray_zero_field_of_view(tmp_path: Path) -> None:
    '''A zero field of view has no visible area, so only background is drawn.'''
    img = run_ray_script(tmp_path, '''
        from pymol import cmd
        cmd.fragment("gly")
        cmd.set("field_of_view", 0)
    ''')
    assert not img[..., :3].any()


def test_ray_non_finite_view(tmp_path: Path) -> None:
    '''Zooming with a zero field of view puts the camera at infinity.'''
    img = run_ray_script(tmp_path, '''
        import math
        from pymol import cmd
        cmd.fragment("gly")
        cmd.set("field_of_view", 0)
        cmd.zoom()
        assert not math.isfinite(cmd.get_view()[11])
    ''')
    assert not img[..., :3].any()
