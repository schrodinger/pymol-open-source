'''
unit tests for the label wizard
'''

from pymol import cmd, testing
from pymol.wizard.label import Label

class TestLabel(testing.PyMOLTestCase):

    def test_restores_mouse_selection_mode(self):
        cmd.set('mouse_selection_mode', 1)

        cmd.set_wizard(Label(_self=cmd))
        self.assertEqual(cmd.get_setting_int('mouse_selection_mode'), 0)

        cmd.set_wizard()
        self.assertEqual(cmd.get_setting_int('mouse_selection_mode'), 1)
