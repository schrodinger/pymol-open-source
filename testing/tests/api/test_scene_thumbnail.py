'''
Scene thumbnails are rendered later if there is no OpenGL context when the
scene is stored. The scene may be gone or renamed by then. Scripts run in a
separate PyMOL process so a crash fails the test instead of taking down the
suite.
'''
import os
import subprocess
import sys
import textwrap
from pathlib import Path

import pytest

SCRIPT_OK = "SCENE-SCRIPT-OK"

# Overwrite freed memory (macOS, glibc), so that using it crashes reliably
MALLOC_ENV = {"MallocScribble": "1", "MALLOC_PERTURB_": "85"}

PROLOGUE = '''
import pymol
import pymol2

pymol.invocation.parse_args(["pymol", "-ckq"])
p = pymol2.SingletonPyMOL()
p.start()
cmd = p.cmd

def run_deferred():
    for _ in range(10):
        p.idle()
        p.draw()
    assert not cmd._cmd.wait_deferred(cmd._COb)

names = [f"s{i}" for i in range(200)]

def store_all():
    for name in names:
        cmd.scene(name, "store", quiet=1)
    assert cmd._cmd.wait_deferred(cmd._COb)

cmd.fragment("gly")
'''


def run_scene_script(tmp_path: Path, body: str) -> None:
    '''
    Runs `body` in a headless PyMOL subprocess, after PROLOGUE.
    '''
    script = tmp_path / "script.py"
    script.write_text(
        PROLOGUE + textwrap.dedent(body) +
        f"\np.stop()\nprint({SCRIPT_OK!r}, flush=True)\n")
    proc = subprocess.run(
        [sys.executable, str(script)],
        env={**os.environ, **MALLOC_ENV},
        capture_output=True, text=True, timeout=120)
    assert proc.returncode == 0 and SCRIPT_OK in proc.stdout, (
        f"exit code {proc.returncode}\n{proc.stdout[-2000:]}\n{proc.stderr}")


@pytest.mark.parametrize("destroy", [
    pytest.param('cmd.reinitialize()', id="reinitialize"),
    pytest.param('cmd.scene("*", "clear")', id="clear_all"),
    pytest.param('[cmd.scene(n, "clear") for n in names]', id="clear_each"),
    pytest.param('[cmd.scene(n, "rename", new_key="x" + n) for n in names]',
                 id="rename"),
    pytest.param('[cmd.scene(n, "rename", new_key="s0") for n in names[1:]]',
                 id="rename_onto_existing"),
    pytest.param('store_all(); cmd.scene("*", "clear")', id="overwrite_clear"),
    pytest.param('cmd.set_session(session)', id="load_session"),
])
def test_scene_gone_before_thumbnail(tmp_path: Path, destroy: str) -> None:
    '''Pending thumbnails of scenes that no longer exist are dropped.'''
    run_scene_script(tmp_path, f'''
        session = cmd.get_session()
        store_all()
        {destroy}
        cmd.fragment("trp")
        run_deferred()
    ''')


def test_pending_thumbnail_follows_rename(tmp_path: Path) -> None:
    '''A scene renamed before its thumbnail was rendered still gets it.'''
    run_scene_script(tmp_path, r'''
        def has_thumbnail(name):
            return bytes(cmd.get_scene_thumbnail(name)).startswith(b"\x89PNG")

        run_deferred()  # finish startup, which would discard the image below
        cmd.scene("kept", "store")
        cmd.scene("old", "store")
        cmd.scene("old", "rename", new_key="new")
        assert not has_thumbnail("new")
        cmd.ray(40, 30)  # headless thumbnails show the last ray traced image
        run_deferred()
        assert has_thumbnail("kept")
        assert has_thumbnail("new")
    ''')
