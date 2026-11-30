"""POV-Ray rendering must hand batch_prefix to POV-Ray, never to a shell."""

import shutil
import sys
from pathlib import Path

import pytest
from pymol import cmd, povray


@pytest.mark.skipif(sys.platform == "win32", reason="POSIX shell syntax")
def test_batch_prefix_not_run_by_shell(
        tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    true_exe = shutil.which("true")
    if true_exe is None:
        pytest.skip("no 'true' executable")
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(povray, "povray_exe", true_exe)
    cmd.fragment("ala")
    cmd.set("batch_prefix", "x;touch pwned;y")

    cmd.ray(20, 20, renderer=1)

    assert (tmp_path / "x;touch pwned;y.pov").exists(), "no POV-Ray input"
    assert not (tmp_path / "pwned").exists(), "batch_prefix ran in a shell"


@pytest.mark.parametrize("antialias, extra", [(0, []), (1, ["+A"])])
def test_render_from_string_arguments(
        tmp_path: Path, monkeypatch: pytest.MonkeyPatch, antialias: int,
        extra: list[str]) -> None:
    calls: list[list[str]] = []
    monkeypatch.setattr(
        povray.subprocess, "run", lambda args, **kwargs: calls.append(args))
    prefix = str(tmp_path / "a b")

    assert povray.render_from_string("H", "B", prefix, 40, 30, antialias) is None

    assert Path(prefix + ".pov").read_text() == "HB"
    assert calls == [[povray.povray_exe, "-D", f"+I{prefix}.pov",
                      f"+O{prefix}.png", "+W40", "+H30", *extra]]
