'''
unit tests for the sculpting wizard
'''

from pymol import cmd, testing
from pymol.wizard import sculpting

PICK_PROMPT = 'Please pick the center atom...'
ERROR = 'Error: test message'

class TestSculpting(testing.PyMOLTestCase):

    def _get_prompt(self, status, error):
        wiz = sculpting.Sculpting(cmd)
        try:
            wiz.status = status
            wiz.error = error
            return wiz.get_prompt()
        finally:
            # restores the edit mode and the sculpting settings
            wiz.cleanup()

    def test_prompt_error_with_selections(self):
        # raised AttributeError: 'NoneType' object has no attribute 'append'
        self.assertEqual(
            self._get_prompt(sculpting.HAVE_SELECTIONS, ERROR), [ERROR])

    def test_prompt_error_without_selections(self):
        self.assertEqual(
            self._get_prompt(sculpting.NO_SELECTIONS, ERROR),
            [PICK_PROMPT, ERROR])

    def test_prompt_no_error(self):
        self.assertEqual(
            self._get_prompt(sculpting.NO_SELECTIONS, None), [PICK_PROMPT])
        self.assertIsNone(
            self._get_prompt(sculpting.HAVE_SELECTIONS, None))
