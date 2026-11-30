'''
The image test helpers must not call Pillow APIs scheduled for removal, such
as Image.getdata (removed in Pillow 14).
'''
import warnings
from collections.abc import Iterator

import pytest
from PIL import Image

from pymol import cmd, test_utils, testing


@pytest.fixture(autouse=True)
def pillow_deprecations_as_errors() -> Iterator[None]:
    cmd.reinitialize()
    with warnings.catch_warnings():
        warnings.filterwarnings("error", r".*Pillow", DeprecationWarning)
        yield
    cmd.reinitialize()


def test_utils_get_imagearray() -> None:
    cmd.bg_color("red")
    img = test_utils.get_imagearray(cmd, width=8, height=6)
    assert img.shape == (6, 8, 4)
    assert img.flags.writeable
    assert (img[..., :3] == (255, 0, 0)).all()


def test_testcase_get_imagearray() -> None:
    img = Image.new("RGB", (8, 6), (0, 0, 255))
    arr = testing.PyMOLTestCase().get_imagearray(img)
    assert arr.shape == (6, 8, 3)
    assert arr.flags.writeable
    assert (arr == (0, 0, 255)).all()
