"""Tests for the session unpickling allowlist (PYMOL-5606)."""

import pickle

import pytest
from pymol import cmd


def _exec_pickle(marker_path):
    """Return pickle bytes whose reduction calls ``exec``."""
    marker = str(marker_path)

    class Unallowed:
        def __reduce__(self):
            return (exec, (f"open({marker!r}, 'w').write('x')",))

    return pickle.dumps(Unallowed())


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
