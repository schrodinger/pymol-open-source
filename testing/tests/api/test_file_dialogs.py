"""
Tests for the Qt file dialogs (modules/pmg_qt/file_dialogs.py).
"""
import io
import json
from unittest import mock

import pytest

pytest.importorskip('pymol.Qt')

from pmg_qt import file_dialogs


def _run_movie_export(fmt, ray, fname):
    """
    Open the "Export Movie" dialog with a mocked parent and form, select
    `fmt` and the ray/draw option, and click "OK". Returns the mocked parent.
    """
    parent = mock.Mock()
    parent.cmd.get_viewport.return_value = (640, 480)
    parent.cmd.get_setting_int.return_value = 90

    form = parent.load_form.return_value
    form.input_encoder.count.return_value = 2
    form.input_encoder.itemText.return_value = 'ffmpeg'
    form.input_encoder.currentText.return_value = 'ffmpeg'
    form.input_ray.isChecked.return_value = ray
    form.input_width.value.return_value = 640
    form.input_height.value.return_value = 480
    form.input_quality.value.return_value = 90
    for name in ('png', 'mp4', 'mpg', 'mov', 'gif'):
        getattr(form, 'format_' + name).isChecked.return_value = (name == fmt)

    with mock.patch('pymol.movie.find_exe', return_value='ffmpeg'):
        file_dialogs.file_save_mpeg(parent, 'png' if fmt == 'png' else None)

    run = form.button_ok.clicked.connect.call_args[0][0]

    with mock.patch.object(file_dialogs, 'getSaveFileNameWithExt',
                           return_value=fname):
        run()

    return parent


@pytest.mark.parametrize('ray, mode', [(True, 2), (False, 1)])
def test_movie_export_png_is_modal(ray, mode, tmp_path):
    # GitHub #519: modal=-1 made ray-traced export block the GUI event loop
    parent = _run_movie_export('png', ray, str(tmp_path / 'frame.png'))

    parent.cmd.mpng.assert_called_once()
    kwargs = parent.cmd.mpng.call_args.kwargs
    assert kwargs['mode'] == mode
    assert kwargs['modal'] == 1


@pytest.mark.parametrize('ray, mode', [(True, 'ray'), (False, 'draw')])
def test_movie_export_video_is_modal(ray, mode, tmp_path):
    # GitHub #519: same freeze for MP4/GIF/MOV export through movie.produce
    parent = _run_movie_export('mp4', ray, str(tmp_path / 'movie.mp4'))

    parent.cmd.movie.produce.assert_called_once()
    kwargs = parent.cmd.movie.produce.call_args.kwargs
    assert kwargs['mode'] == mode
    assert kwargs['modal'] == 1


@pytest.mark.parametrize('code, expected', [
    ('1oby', 'pdb_00001oby'),
    ('PDB_00001OBY', 'pdb_00001oby'),
    ('00001oby', 'pdb_00001oby'),
    ('pdb_1000axyz', 'pdb_1000axyz'),
    ('1obyA', ''),
    ('pdb_00001oby_A', ''),
    ('1ob', ''),
    ('', ''),
])
def test_parse_pdb_code(code, expected):
    # PYMOL-5267: the fetch dialog accepts extended PDB IDs
    assert file_dialogs._parse_pdb_code(code) == expected


def test_pdbe_lookups_extended_id():
    # PYMOL-5267: PDBe keys its response by the legacy ID (1oby) even when
    # queried with pdb_00001oby
    responses = {
        'summary': {'1oby': [{'assemblies': [{'assembly_id': '1'}]}]},
        'polymer_coverage': {'1oby': {'molecules': [
            {'chains': [{'chain_id': 'A'}, {'chain_id': 'B'}]}]}},
    }
    urls = []

    def fake_urlopen(url):
        urls.append(url)
        return io.StringIO(json.dumps(responses[url.split('/')[-2]]))

    with mock.patch.object(file_dialogs.urllib, 'urlopen', fake_urlopen):
        assert file_dialogs._get_assemblies('pdb_00001oby') == ['1']
        assert file_dialogs._get_chains('pdb_00001oby') == ['A', 'B']

    assert [u.rsplit('/', 1)[1] for u in urls] == ['pdb_00001oby'] * 2


def test_save_molecule_offers_bcif():
    parent = mock.Mock(initialdir='')
    parent.cmd.get_names.return_value = []
    parent.cmd.get_object_list.return_value = []
    parent.cmd.count_states.return_value = 1
    parent.cmd.multifilenamegen.return_value = [('m.cif', 'all', -1)]
    form = parent.load_form.return_value
    form.input_state.currentText.return_value = '-1 (current)'

    file_dialogs.file_save(parent)
    run = form.button_ok.clicked.connect.call_args[0][0]
    with mock.patch.object(file_dialogs, 'getSaveFileNameWithExt',
                           return_value='') as get_name:
        run()

    assert 'BinaryCIF (*.bcif)' in get_name.call_args[1]['filter'].split(';;')
