"""Tests for the session unpickling allowlist (PYMOL-5606)."""

import pickle
import subprocess
import sys
from pathlib import Path
from typing import Any

import pytest
from pymol import cmd
from pymol.callback import Callback


def _exec_pickle(marker_path):
    """Return pickle bytes whose reduction calls ``exec``."""
    marker = str(marker_path)

    class Unallowed:
        def __reduce__(self):
            return (exec, (f"open({marker!r}, 'w').write('x')",))

    return pickle.dumps(Unallowed())


class BoxCallback(Callback):
    """Module level, so session loading can find it by name."""

    def get_extent(self) -> list[list[float]]:
        return [[1, 2, 3], [4, 5, 6]]


class PlainCallable:
    """A callback object that does not subclass Callback."""

    def __call__(self) -> None:
        pass


def _session_with_callback(state: bytes) -> dict[str, Any]:
    """Session with an ``ala`` fragment and a callback ``cb`` whose pickled
    state list is replaced by ``state``."""
    cmd.fragment("ala")
    cmd.load_callback(Callback(), "cb")
    session = cmd.get_session()
    entry = next(e for e in session["names"] if e and e[0] == "cb")
    assert entry[4] == 5, "not a cObjectCallback entry"
    entry[5][1] = state
    return session


def test_load_pse_does_not_execute_embedded_code(tmp_path):
    """Loading a .pse must not call an unallowed global from its pickle."""
    marker = tmp_path / "marker_load_pse.txt"
    session = tmp_path / "unallowed.pse"
    session.write_bytes(_exec_pickle(marker))

    # A rejected session should raise, not load silently.
    with pytest.raises(Exception):
        cmd.load(str(session))

    assert not marker.exists(), "unallowed call during .pse load"


def test_fromstring_does_not_execute_embedded_code(tmp_path):
    """The chempy pickle wrapper must reject unallowed globals."""
    from chempy.io import pkl

    marker = tmp_path / "marker_fromstring.txt"
    with pytest.raises(Exception):
        pkl.fromString(_exec_pickle(marker))

    assert not marker.exists(), "unallowed call via io.pkl.fromString"


def test_compressed_set_session_does_not_execute_embedded_code(tmp_path):
    """The zlib-compressed set_session() path uses the same unpickler."""
    import zlib

    marker = tmp_path / "marker_compressed.txt"
    blob = zlib.compress(_exec_pickle(marker))

    with pytest.raises(Exception):
        cmd.set_session(blob)

    assert not marker.exists(), "unallowed call via compressed set_session"


def test_wizard_blob_does_not_execute_embedded_code(tmp_path):
    """The nested wizard pickle is unpickled separately."""
    marker = tmp_path / "marker_wizard.txt"
    session = {"version": 3000000, "wizard": _exec_pickle(marker)}

    # Restoring the wizard blob must not call the unallowed global. The
    # restore task already degrades gracefully on failure, so no exception
    # is required.
    try:
        cmd.set_session(session, partial=1)
    except Exception:
        pass

    assert not marker.exists(), "unallowed call via wizard blob unpickling"


def _stack_global_pickle(module, name, str_arg):
    """Build a protocol-4 STACK_GLOBAL call with a string argument."""
    def uni(s):
        b = s.encode()
        return b"\x8c" + bytes([len(b)]) + b  # SHORT_BINUNICODE

    return (b"\x80\x04"                       # PROTO 4
            + uni(module) + uni(name) + b"\x93"   # STACK_GLOBAL module.name
            + uni(str_arg) + b"\x85"          # TUPLE1 -> (str_arg,)
            + b"R.")                          # REDUCE, STOP


def test_wizard_namespace_dotted_name_traversal_blocked(tmp_path):
    """Dotted names must not reach past an allowed module."""
    from chempy.io import pkl
    from chempy.pkl import WIZARD

    marker = tmp_path / "marker_wizard_os.txt"
    data = _stack_global_pickle(
        "pymol.wizard.filter", "os.system", "touch %s" % marker)

    with pytest.raises(Exception):
        pkl.fromString(data, allowed=WIZARD)

    assert not marker.exists(), "dotted-name traversal reached os.system"


def test_wizarding_loader_module_not_allowlisted():
    """The trailing-dot prefix must exclude ``pymol.wizarding``."""
    from chempy.pkl import WIZARD

    # Test the predicate directly so find_class cannot mask this check.
    assert WIZARD("pymol.wizarding", "Ing") is False
    assert WIZARD("pymol.wizard.measurement", "Measurement") is True
    assert WIZARD("pymol.wizard.filter", "os.system") is False  # dotted name


def test_unallowed_wizard_class_skips_stack_but_keeps_session(capsys):
    """A rejected wizard skips its stack without aborting session load."""
    def uni(s):
        b = s.encode()
        return b"\x8c" + bytes([len(b)]) + b

    # STACK_GLOBAL pmg_qt.builder.CleanWizard, rejected by WIZARD.
    bad_blob = (b"\x80\x04" + uni("pmg_qt.builder") + uni("CleanWizard")
                + b"\x93" + b".")

    cmd.reinitialize()
    cmd.fragment("ala")
    session = cmd.get_session()
    session["wizard"] = bad_blob

    cmd.reinitialize()
    cmd.set_session(session)  # must not raise

    assert cmd.count_atoms("ala") == 10, "session content lost on wizard reject"
    assert cmd.get_wizard_stack() == [], "unallowed wizard was restored"
    out = capsys.readouterr().out
    assert "not restored" in out or "not permitted" in out, \
        "wizard drop was not reported loudly"


def test_legitimate_wizard_roundtrip_still_works():
    """A real wizard must still restore through the tightened predicate."""
    cmd.reinitialize()
    cmd.fragment("ala")
    cmd.wizard("measurement")

    session = cmd.get_session()
    cmd.reinitialize()
    cmd.set_session(session)

    stack = cmd.get_wizard_stack()
    assert [type(w).__name__ for w in stack] == ["Measurement"]


def test_numpy_data_in_session_still_loads():
    """NumPy data stored by plugins and user scripts must still load."""
    np = pytest.importorskip("numpy")
    from chempy.io import pkl

    data = {
        "arr": np.arange(6, dtype=np.float64).reshape(2, 3),
        "scalar": np.float64(3.5),
        "ints": np.array([1, 2, 3], dtype=np.int64),
    }
    blob = pkl.toString(data)
    restored = pkl.fromString(blob)  # default allowed=SESSION

    assert restored["arr"].shape == (2, 3)
    assert restored["arr"].tolist() == [[0.0, 1.0, 2.0], [3.0, 4.0, 5.0]]
    assert float(restored["scalar"]) == 3.5
    assert restored["ints"].tolist() == [1, 2, 3]


def test_numpy_frombuffer_reduce_is_allowlisted():
    """Support the ``_frombuffer`` reduction used by NumPy >= 2.5."""
    np = pytest.importorskip("numpy")
    from numpy._core.numeric import _frombuffer
    from chempy.io import pkl

    arr = np.arange(4, dtype=np.float64)
    reduce_args = (arr.tobytes(), arr.dtype, arr.shape, "C")

    class _Proxy:
        def __reduce__(self):
            return (_frombuffer, reduce_args)

    restored = pkl.fromString(pickle.dumps(_Proxy()))
    assert restored.tolist() == [0.0, 1.0, 2.0, 3.0]


def test_numpy_object_array_respects_allowlist(tmp_path):
    """NumPy object arrays must not bypass the allowlist."""
    np = pytest.importorskip("numpy")
    from chempy.io import pkl

    marker = tmp_path / "marker_numpy_obj.txt"

    class Unallowed:
        def __reduce__(self):
            return (exec, ("open(%r,'w').write('x')" % str(marker),))

    blob = pickle.dumps(np.array([Unallowed()], dtype=object))

    with pytest.raises(Exception):
        pkl.fromString(blob)

    assert not marker.exists(), "object array bypassed find_class"


def test_legitimate_session_roundtrip_still_works():
    """Guard against an over-restrictive allowlist breaking real sessions."""
    cmd.reinitialize()
    cmd.fragment("ala")
    cmd.pseudoatom("marker_atom", pos=[1.0, 2.0, 3.0])
    expected = set(cmd.get_names())

    session = cmd.get_session()
    cmd.reinitialize()
    cmd.set_session(session)

    assert set(cmd.get_names()) == expected
    assert cmd.count_atoms("ala") == 10
    coords = cmd.get_atom_coords("marker_atom")
    assert coords == pytest.approx([1.0, 2.0, 3.0], abs=1e-3)


def test_callback_state_does_not_execute_embedded_code(
        tmp_path: Path, capfd: pytest.CaptureFixture[str]) -> None:
    """Callback state is a nested pickle the outer unpickler cannot see."""
    marker = tmp_path / "marker_callback.txt"
    session = _session_with_callback(_exec_pickle(marker))
    pse = tmp_path / "unallowed_callback.pse"
    pse.write_bytes(pickle.dumps(session, 1))

    cmd.reinitialize()
    capfd.readouterr()
    cmd.load(str(pse))

    assert not marker.exists(), "unallowed call via callback state unpickling"
    assert cmd.count_atoms("ala") == 10, "session content lost on callback reject"
    assert "cb" not in cmd.get_names()
    out = capfd.readouterr().out
    assert "Session-Warning" in out and '"cb"' in out, \
        "callback drop was not reported loudly"


def test_callback_state_blocks_loaded_non_callback_class(
        tmp_path: Path, capfd: pytest.CaptureFixture[str]) -> None:
    """An already imported class such as subprocess.Popen is still rejected."""
    marker = tmp_path / "marker_popen.txt"

    class Unallowed:
        def __reduce__(self) -> tuple[Any, ...]:
            return (subprocess.Popen, (["touch", str(marker)],))

    # Protocol 3+ keeps the module name (protocol 1 writes "commands.Popen").
    session = _session_with_callback(pickle.dumps([Unallowed()]))
    cmd.reinitialize()
    capfd.readouterr()
    cmd.set_session(session)

    assert "cb" not in cmd.get_names(), "Popen callback state was restored"
    assert "'subprocess.Popen' is not allowed" in capfd.readouterr().out
    assert not marker.exists()


def test_callback_subclass_roundtrips_through_session(tmp_path: Path) -> None:
    """A loaded Callback subclass must still restore from a .pse file."""
    cmd.fragment("ala")
    cmd.load_callback(BoxCallback(), "cb")
    pse = tmp_path / "box.pse"
    cmd.save(str(pse))

    cmd.reinitialize()
    cmd.load(str(pse))

    assert "cb" in cmd.get_names()
    assert cmd.get_extent("cb") == [[1, 2, 3], [4, 5, 6]]


def test_non_callback_callable_dropped_but_session_loads(
        tmp_path: Path, capfd: pytest.CaptureFixture[str]) -> None:
    """A callable that does not subclass Callback is skipped with a warning."""
    cmd.fragment("ala")
    cmd.load_callback(PlainCallable(), "cb")
    pse = tmp_path / "plain.pse"
    cmd.save(str(pse))

    cmd.reinitialize()
    capfd.readouterr()
    cmd.load(str(pse))

    assert cmd.count_atoms("ala") == 10, "session content lost on callback reject"
    assert "cb" not in cmd.get_names(), "non-Callback callable was restored"
    out = capfd.readouterr().out
    assert "Session-Warning" in out and '"cb"' in out, \
        "callback drop was not reported loudly"


def test_callback_predicate_allows_only_loaded_callback_classes() -> None:
    """CALLBACK allows SESSION globals and loaded Callback subclasses only."""
    from chempy.pkl import CALLBACK

    assert CALLBACK("pymol.callback", "Callback")
    assert CALLBACK(BoxCallback.__module__, "BoxCallback")
    assert CALLBACK("chempy", "Atom")
    assert not CALLBACK(PlainCallable.__module__, "PlainCallable")
    assert not CALLBACK("subprocess", "Popen")
    assert not CALLBACK("builtins", "exec")

    assert "tabnanny" not in sys.modules, "precondition: tabnanny not imported"
    assert not CALLBACK("tabnanny", "NannyNag")
    assert "tabnanny" not in sys.modules, "predicate imported a module"
