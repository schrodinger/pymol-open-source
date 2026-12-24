"""C-unpickler fast path of the restricted session/model unpickling (PYMOL-5606)."""

import gzip
import io
import pickle
from pathlib import Path
from typing import Any

import pytest
from chempy import pkl as pklmod
from chempy.io import pkl
from pymol import cmd, test_utils

PurePython = pklmod.RestrictedUnpickler


def _dump(obj: Any) -> bytes:
    """Type-strict deep comparison key (str vs bytes, sharing, classes)."""
    return pickle.dumps(obj, protocol=5)


def _pure_load(data: bytes, allowed: Any = pklmod.SESSION) -> Any:
    return PurePython(io.BytesIO(data), allowed=allowed).load()


@pytest.fixture
def slow_loads(monkeypatch: pytest.MonkeyPatch) -> list[Any]:
    """Record pure-Python unpickler runs; clear it after test setup."""
    calls: list[Any] = []

    class Spy(PurePython):
        def load(self) -> Any:
            calls.append(self)
            return super().load()

    monkeypatch.setattr(pklmod, "RestrictedUnpickler", Spy)
    return calls


def test_python3_session_takes_fast_path(tmp_path: Path, slow_loads: list[Any]) -> None:
    cmd.fab("ACDEFGHIKLMNPQRSTVWY", "pep", ss=1)
    cmd.show_as("cartoon")
    cmd.pseudoatom("marker", pos=[1.0, 2.0, 3.0], label="café")
    path = tmp_path / "py3.pse"
    cmd.save(str(path))
    data = path.read_bytes()
    slow_loads.clear()

    result = pkl.fromString(data)

    assert slow_loads == [], "Python 3 session fell back to the slow path"
    assert _dump(result) == _dump(_pure_load(data))


def test_legacy_session_file_falls_back(slow_loads: list[Any]) -> None:
    data = gzip.decompress(Path(test_utils.datafile("1rx1_176.pse.gz")).read_bytes())

    result = pkl.fromString(data)

    assert len(slow_loads) == 1
    assert _dump(result) == _dump(_pure_load(data))


LEGACY_OBJ = {"ascii": "abc", "nonascii": "café", "raw": b"\xff\x00",
              "nested": ["x", ("y", b"\x80")]}
LEGACY_EXPECTED = {"ascii": "abc", "nonascii": "café".encode(),
                   "raw": b"\xff\x00", "nested": ["x", ("y", b"\x80")]}


@pytest.mark.parametrize("protocol", [0, 1, 2])
def test_legacy_strings_fall_back_to_patched_decoding(
        protocol: int, slow_loads: list[Any]) -> None:
    """Python 2 string opcodes: printable ASCII -> str, anything else -> bytes."""
    data = pickle._dumps(LEGACY_OBJ, protocol)

    result = pkl.fromString(data)

    assert len(slow_loads) == 1
    assert _dump(result) == _dump(LEGACY_EXPECTED)


def _stack_global(module: str, name: str, arg: str) -> bytes:
    def uni(s: str) -> bytes:
        b = s.encode()
        return b"\x8c" + bytes([len(b)]) + b

    return (b"\x80\x04" + uni(module) + uni(name) + b"\x93"
            + uni(arg) + b"\x85R.")


def _exec_pickle(marker: Path) -> bytes:
    class Unallowed:
        def __reduce__(self) -> Any:
            return (exec, (f"open({str(marker)!r}, 'w').write('x')",))

    return pickle.dumps(Unallowed())


def _unallowed_pickles(marker: Path) -> dict[str, bytes]:
    cmdline = f"touch {marker}"
    return {
        "global": b"cos\nsystem\n(V" + cmdline.encode() + b"\ntR.",
        "stack_global": _stack_global("os", "system", cmdline),
        "exec": _exec_pickle(marker),
        "dotted": _stack_global("pymol.wizard.filter", "os.system", cmdline),
        "dotted_allowed_module": _stack_global("chempy", "io.os.system", cmdline),
    }


@pytest.mark.parametrize("allowed", [pklmod.SESSION, pklmod.MODEL, pklmod.WIZARD],
                         ids=["SESSION", "MODEL", "WIZARD"])
@pytest.mark.parametrize("kind", ["global", "stack_global", "exec", "dotted",
                                  "dotted_allowed_module"])
def test_fast_unpickler_rejects_unallowed_globals(
        tmp_path: Path, allowed: Any, kind: str) -> None:
    marker = tmp_path / "marker"
    data = _unallowed_pickles(marker)[kind]

    with pytest.raises(pickle.UnpicklingError, match="PYMOL-5606"):
        pklmod.RestrictedCUnpickler(io.BytesIO(data), allowed=allowed,
                                    encoding="undefined").load()

    assert not marker.exists()


@pytest.mark.parametrize("kind", ["global", "stack_global", "exec", "dotted",
                                  "dotted_allowed_module"])
def test_rejection_on_fast_path_does_not_fall_back(
        tmp_path: Path, kind: str, slow_loads: list[Any]) -> None:
    marker = tmp_path / "marker"

    with pytest.raises(pickle.UnpicklingError, match="PYMOL-5606"):
        pkl.fromString(_unallowed_pickles(marker)[kind])

    assert slow_loads == []
    assert not marker.exists()


def _wizard_blob(name: str) -> bytes:
    cmd.fragment("ala")
    cmd.wizard(name)
    blob = cmd.get_session()["wizard"]
    cmd.set_wizard()
    return blob


def test_fast_unpickler_wizard_predicate() -> None:
    blob = _wizard_blob("measurement")
    wizards = pklmod.RestrictedCUnpickler(
        io.BytesIO(blob), allowed=pklmod.WIZARD, encoding="undefined").load()
    assert [type(w).__name__ for w in wizards] == ["Measurement"]

    bad = _stack_global("pmg_qt.builder", "CleanWizard", "x")
    with pytest.raises(pickle.UnpicklingError, match="PYMOL-5606"):
        pklmod.RestrictedCUnpickler(io.BytesIO(bad), allowed=pklmod.WIZARD,
                                    encoding="undefined").load()


def test_legacy_wizard_blob_runs_wizard_init_once(monkeypatch: pytest.MonkeyPatch) -> None:
    """A fallback rerun must not repeat wizard constructor side effects."""
    from pymol.wizard.measurement import Measurement

    cmd.fragment("ala")
    legacy = pickle._dumps([Measurement(_self=cmd)], 1)

    calls = []
    init = Measurement.__init__

    def counting_init(self: Any, *args: Any, **kwargs: Any) -> None:
        calls.append(self)
        init(self, *args, **kwargs)

    monkeypatch.setattr(Measurement, "__init__", counting_init)
    wizards = pkl.fromString(legacy, allowed=pklmod.WIZARD)

    assert [type(w).__name__ for w in wizards] == ["Measurement"]
    assert len(calls) == 1


def _model() -> Any:
    cmd.fragment("ala")
    return cmd.get_model("ala")


def test_from_file_fast_path_and_fallback(tmp_path: Path, slow_loads: list[Any]) -> None:
    model = _model()
    modern = tmp_path / "modern.pkl"
    modern.write_bytes(pickle.dumps(model, 1))
    legacy = tmp_path / "legacy.pkl"
    legacy.write_bytes(pickle._dumps(model, 1))
    legacy_gz = tmp_path / "legacy.pkl.gz"
    legacy_gz.write_bytes(gzip.compress(legacy.read_bytes()))
    slow_loads.clear()

    assert _dump(pkl.fromFile(str(modern))) == _dump(_pure_load(modern.read_bytes()))
    assert slow_loads == []

    expected = _dump(_pure_load(legacy.read_bytes()))
    assert _dump(pkl.fromFile(str(legacy))) == expected
    assert _dump(pkl.fromFile(str(legacy_gz))) == expected
    assert len(slow_loads) == 2


class _NonSeekable(io.RawIOBase):
    def __init__(self, data: bytes) -> None:
        self._buf = io.BytesIO(data)

    def readable(self) -> bool:
        return True

    def readinto(self, b: Any) -> int:
        return self._buf.readinto(b)


@pytest.mark.parametrize("seekable", [True, False])
def test_from_stream_reads_consecutive_pickles(seekable: bool, slow_loads: list[Any]) -> None:
    model = _model()
    modern, legacy = pickle.dumps(model, 1), pickle._dumps(model, 1)
    data = modern + legacy + modern
    stream = io.BytesIO(data) if seekable else io.BufferedReader(_NonSeekable(data))
    slow_loads.clear()

    results = [pkl.fromStream(stream) for _ in range(3)]

    assert pkl.fromStream(stream) is None
    expected = [_pure_load(modern), _pure_load(legacy), _pure_load(modern)]
    assert [_dump(r) for r in results] == [_dump(e) for e in expected]
    assert len(slow_loads) == (1 if seekable else 4)  # + the EOF call
