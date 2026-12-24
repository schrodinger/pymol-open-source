"""ANISOU ellipsoids render as analytic impostors on OpenGL.

The impostor silhouette has to match the CPU ray tracer, which intersects the
same ellipsoids analytically, instead of the faceted triangle mesh that OpenGL
used to draw.
"""

import io
import os
import subprocess
import sys
import textwrap
from pathlib import Path

import numpy
import pytest
from PIL import Image

from pymol import cmd


# OpenGL needs the Qt GUI's context, which only starts reliably on macOS
requires_macos_gui = pytest.mark.skipif(
    sys.platform != "darwin", reason="launches the Qt GUI for OpenGL")

SIZE = 500

# Straight-on camera at the default field of view, where the ray tracer's
# projection matches the raster one.
VIEW = (1., 0., 0.,
        0., 1., 0.,
        0., 0., 1.,
        0., 0., -14.,
        0., 0., 0.,
        10., 18., -20.)


def _rotation(ax: float, ay: float, az: float) -> numpy.ndarray:
    cx, cy, cz = numpy.cos([ax, ay, az])
    sx, sy, sz = numpy.sin([ax, ay, az])
    rx = numpy.array([[1, 0, 0], [0, cx, -sx], [0, sx, cx]])
    ry = numpy.array([[cy, 0, sy], [0, 1, 0], [-sy, 0, cy]])
    rz = numpy.array([[cz, -sz, 0], [sz, cz, 0], [0, 0, 1]])
    return rz @ ry @ rx


def _anisou_pdb(x: float, eigenvalues: tuple[float, float, float],
                angles: tuple[float, float, float]) -> str:
    rot = _rotation(*angles)
    u = rot @ numpy.diag(eigenvalues) @ rot.T
    u11, u22, u33, u12, u13, u23 = (
        int(round(v * 1e4)) for v in
        (u[0, 0], u[1, 1], u[2, 2], u[0, 1], u[0, 2], u[1, 2]))
    return (
        f"ATOM      1  C   ALA A   1    {x:8.3f}{0:8.3f}{0:8.3f}"
        "  1.00 20.00           C  \n"
        f"ANISOU    1  C   ALA A   1  {u11:7d}{u22:7d}{u33:7d}"
        f"{u12:7d}{u13:7d}{u23:7d}       C  \n"
        "END\n")


def _decode(png: bytes) -> numpy.ndarray:
    with Image.open(io.BytesIO(png)) as image:
        return numpy.asarray(image.convert("RGB"), dtype=numpy.uint8)


def _mask(image: numpy.ndarray) -> numpy.ndarray:
    return image.sum(axis=2) > 24


def _interior_holes(mask: numpy.ndarray) -> int:
    """Background pixels enclosed by the silhouette on their own scanline."""
    holes = 0
    for row in mask:
        filled = numpy.nonzero(row)[0]
        if filled.size:
            holes += (filled.max() - filled.min() + 1) - filled.size
    return holes


def _load_scene(x: float, eigenvalues, angles, orthoscopic: bool) -> None:
    cmd.reinitialize()
    cmd.bg_color("black")
    for name, value in (("antialias", 0), ("depth_cue", 0), ("ambient", 1.0),
                        ("specular", 0), ("reflect", 0), ("direct", 0),
                        ("ray_opaque_background", 1)):
        cmd.set(name, value)
    cmd.read_pdbstr(_anisou_pdb(x, eigenvalues, angles), "ell")
    cmd.show_as("ellipsoids")
    cmd.color("white")
    cmd.set_view(VIEW)
    # set_view re-derives orthoscopic, so it has to be applied afterwards
    cmd.set("orthoscopic", 1 if orthoscopic else 0)
    cmd.refresh()


PROLATE = (1.2, 0.12, 0.05)
SMALL_PROLATE = (0.6, 0.06, 0.025)
FLAT = (0.5, 0.3, 0.0)  # non-positive definite: a collapsed semi-axis
TILTED = (0.5, 1.1, 0.3)


# (x offset, U eigenvalues, rotation, orthoscopic, minimum IoU). The faceted
# triangle mesh scores 0.90-0.93 on all of these. The ray tracer's
# perspective camera is ~0.5% wider than the raster one (spheres too).
CASES = [
    (0.0, PROLATE, TILTED, True, 0.97),
    (0.0, PROLATE, TILTED, False, 0.975),
    (0.0, FLAT, (0.4, 0.3, 0.0), True, 0.97),
    (0.0, FLAT, (0.4, 0.3, 0.0), False, 0.975),
    (-1.1, SMALL_PROLATE, TILTED, False, 0.955),
    (1.1, SMALL_PROLATE, (0.2, -1.4, 0.0), False, 0.955),
]


def _assert_matches(impostor: numpy.ndarray, reference: numpy.ndarray,
                    min_iou: float) -> None:
    assert impostor.any(), "impostor rendered nothing"
    assert _interior_holes(impostor) == 0

    intersection = numpy.logical_and(impostor, reference).sum()
    union = numpy.logical_or(impostor, reference).sum()
    assert intersection / union >= min_iou


GUI_READY = "ELLIPSOID-GL-READY"
GUI_DONE = "ELLIPSOID-GL-DONE"


def render_opengl_cases(out_dir: Path) -> None:
    """Runs in the GUI: saves the OpenGL and ray traced image of every case."""
    for i, (x, eigenvalues, angles, orthoscopic, _) in enumerate(CASES):
        _load_scene(x, eigenvalues, angles, orthoscopic)
        cmd.png(str(out_dir / f"{i}_raster.png"), width=SIZE, height=SIZE,
                ray=0)
        cmd.ray(SIZE, SIZE)
        cmd.png(str(out_dir / f"{i}_ray.png"))
    print(GUI_DONE, flush=True)


@pytest.fixture(scope="module")
def opengl_renders(tmp_path_factory: pytest.TempPathFactory) -> Path:
    out_dir = tmp_path_factory.mktemp("ellipsoid_opengl")
    script = out_dir / "render.py"
    script.write_text(textwrap.dedent(f"""
        import sys
        from pathlib import Path
        from pymol import cmd
        print({GUI_READY!r}, flush=True)
        sys.path.insert(0, {str(Path(__file__).parent)!r})
        try:
            import {Path(__file__).stem} as cases
            cases.render_opengl_cases(Path({str(out_dir)!r}))
        finally:
            cmd.quit()
    """))
    # An inherited offscreen platform has no OpenGL context and crashes the GUI
    env = {k: v for k, v in os.environ.items() if k != "QT_QPA_PLATFORM"}
    proc = subprocess.run(
        [sys.executable, "-m", "pymol", "-q", "-W", str(SIZE), "-H",
         str(SIZE), str(script)], env=env, capture_output=True, text=True,
        timeout=300)
    if GUI_READY not in proc.stdout:
        pytest.skip(f"GUI did not start (exit {proc.returncode})")
    assert GUI_DONE in proc.stdout, (
        f"exit code {proc.returncode}\n{proc.stdout[-2000:]}"
        f"\n{proc.stderr[-2000:]}")
    return out_dir


@requires_macos_gui
@pytest.mark.parametrize("index", range(len(CASES)))
def test_opengl_impostor_matches_ray_trace(opengl_renders: Path, index: int):
    def silhouette(kind: str) -> numpy.ndarray:
        png = (opengl_renders / f"{index}_{kind}.png").read_bytes()
        return _mask(_decode(png))

    _assert_matches(silhouette("raster"), silhouette("ray"), CASES[index][-1])
