"""Roving after session restore: setting strings must never run as Python."""

import pickle
from pathlib import Path
from typing import Any

import pytest
from pymol import cmd, test_utils


def _idle(n: int = 5) -> None:
    """Run the idle loop, which does the roving update."""
    for _ in range(n):
        cmd._cmd._idle(cmd._COb)


@pytest.fixture(autouse=True)
def _startup_done() -> None:
    """The first idle in a process stores the current settings as the
    defaults that reinitialize restores; let it see clean settings."""
    _idle()


def _marker_py(marker: Path) -> str:
    return f"__import__('builtins').open({str(marker)!r}, 'w').write('x')"


def _roving_session(**settings: float | str) -> dict[str, Any]:
    """Current session with roving on, no delay and ``settings`` applied."""
    cmd.set("roving_detail", 1)
    cmd.set("roving_delay", 0.0)
    for name, value in settings.items():
        cmd.set(name, value)
    return cmd.get_session()


def _map_reps(rep: str) -> dict[str, float]:
    """Roving settings that only contour maps, with ``rep`` (isomesh or
    isosurface)."""
    return {"roving_isomesh": 0.0, "roving_isosurface": 0.0,
            "roving_polar_contacts": 0.0, rep: 2.0}


def _replace_setting(session: dict[str, Any], name: str, value: str) -> None:
    """Replace a setting's value in ``session``; sessions only carry
    settings that differ from the default."""
    index = cmd.setting._get_index(name)
    next(s for s in session["settings"] if s and s[0] == index)[2] = value


def _rename(data: list[Any], old: str, new: str) -> None:
    """Replace every ``old`` string in nested lists with ``new``."""
    for i, item in enumerate(data):
        if item == old:
            data[i] = new
        elif isinstance(item, list):
            _rename(item, old, new)


def _restore(session: dict[str, Any], how: str, tmp_path: Path) -> None:
    """Restore ``session`` into a fresh PyMOL and run the idle loop."""
    cmd.reinitialize()
    if how == "load":
        pse = tmp_path / "roving.pse"
        pse.write_bytes(pickle.dumps(session, 1))
        cmd.load(str(pse))
    else:
        cmd.set_session(session)
    _idle()


@pytest.mark.parametrize("how", ["set_session", "load"])
def test_roving_selection_payload_does_not_run(tmp_path: Path, how: str) -> None:
    marker = tmp_path / "pwned_roving_selection.txt"
    cmd.fragment("ala")
    session = _roving_session(roving_selection="placeholder")
    payload = f"''');{_marker_py(marker)};('''"
    _replace_setting(session, "roving_selection", payload)

    _restore(session, how, tmp_path)

    assert cmd.get("roving_selection") == payload
    assert not marker.exists(), "roving_selection ran as Python"


@pytest.mark.parametrize("rep, prefix", [
    ("roving_isomesh", "rov_m"), ("roving_isosurface", "rov_s")])
@pytest.mark.parametrize("n", [1, 2, 3])
def test_roving_map_name_payload_does_not_run(
        tmp_path: Path, n: int, rep: str, prefix: str) -> None:
    marker = tmp_path / "pwned_roving_map.txt"
    setting = f"roving_map{n}_name"
    cmd.load(test_utils.datafile("h2o-elf-nstart.ccp4"), "rovmap")
    session = _roving_session(**_map_reps(rep), **{setting: "rovmap"})
    payload = f"x');{_marker_py(marker)};('"
    _rename(session["names"], "rovmap", payload)
    _replace_setting(session, setting, payload)

    _restore(session, "set_session", tmp_path)

    assert not marker.exists(), f"{setting} ran as Python"
    assert cmd.get_names() == [payload, f"{prefix}{n}"], "map not contoured"


@pytest.mark.parametrize("how", ["set_session", "load"])
def test_roving_updates_reps_after_restore(tmp_path: Path, how: str) -> None:
    cmd.load(test_utils.datafile("1rx1.pdb"), "prot")
    cmd.hide("everything")
    session = _roving_session(
        roving_sticks=6.0, roving_lines=0.0, roving_ribbon=-7.0,
        roving_polar_contacts=7.0, roving_nb_spheres=0.0)

    _restore(session, how, tmp_path)

    near = cmd.count_atoms("enabled & byres (center expand 6.000)")
    far = cmd.count_atoms("enabled & not byres (center expand 7.000)")
    assert 0 < near < cmd.count_atoms("prot")
    assert cmd.count_atoms("rep sticks") == near
    assert cmd.count_atoms("rep ribbon") == far
    assert cmd.count_atoms("rep lines") == 0
    assert "rov_pc" in cmd.get_names()


def test_roving_cleanup_hides_reps() -> None:
    cmd.load(test_utils.datafile("1rx1.pdb"), "prot")
    cmd.hide("everything")
    _roving_session(roving_sticks=6.0, roving_ribbon=0.0, roving_lines=0.0)
    _idle()
    assert cmd.count_atoms("rep sticks") > 0, "precondition: roving showed sticks"

    cmd.set("roving_sticks", 0.0)
    _idle()

    assert cmd.count_atoms("rep sticks") == 0


@pytest.mark.parametrize("rep, obj", [
    ("roving_isomesh", "rov_m1"), ("roving_isosurface", "rov_s1")])
def test_roving_map_after_restore(tmp_path: Path, rep: str, obj: str) -> None:
    cmd.load(test_utils.datafile("h2o-elf-nstart.ccp4"), "rovmap")
    cmd.set("auto_zoom", 1)
    session = _roving_session(
        roving_map1_name="rovmap", roving_map1_level=0.5, **_map_reps(rep))

    _restore(session, "set_session", tmp_path)

    assert cmd.get_names() == ["rovmap", obj]
    assert cmd.get_setting_int("auto_zoom") == 1
