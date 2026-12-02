from pymol import cmd
from pymol import test_utils
import pytest


def test_map_generate():
    cmd.map_generate('testmap', test_utils.datafile('4rwb.mtz'),
            'cryst_1/data_1/FP', 'cryst_1/data_1/PHIC')

    assert cmd.get_names() == ['testmap']

    extent = cmd.get_extent('testmap')
    assert extent[0] == pytest.approx([0.0, 0.0, 0.0], abs=1e-3)
    assert extent[1] == pytest.approx([37.350, 40.314, 26.867], abs=1e-3)

    mmms = cmd.get_volume_histogram('testmap', 0)
    assert mmms == pytest.approx([-2.4563, 5.0000, 0.0, 1.0], abs=1e-3)


def test_map_generate_with_weights():
    cmd.map_generate('weighted', test_utils.datafile('4rwb.mtz'),
            'cryst_1/data_1/FP', 'cryst_1/data_1/PHIC',
            weights='cryst_1/data_1/FOM')

    assert cmd.get_names() == ['weighted']

    mmms = cmd.get_volume_histogram('weighted', 0)
    assert mmms == pytest.approx([-2.5632, 5.0000, 0.0, 1.0], abs=1e-3)


def test_map_generate_returns_name():
    result = cmd.map_generate('mymap', test_utils.datafile('4rwb.mtz'),
            'cryst_1/data_1/FP', 'cryst_1/data_1/PHIC')

    assert result == 'mymap'
    assert 'mymap' in cmd.get_names()
