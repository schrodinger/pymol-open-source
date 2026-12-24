import pymol
from pymol import cmd, testing

@testing.requires_version('2.3')
class TestCTest(testing.PyMOLTestCase):

    def test2(self) -> None:
        parser = cmd._parser
        try:
            status = pymol._cmd.test2()
        except NotImplementedError:
            self.skipTest("not compiled with --testing")
        self.assertTrue(status in (0, None))

        # Catch2 fixtures must not leave pymol.cmd bound to their parser
        self.assertIs(cmd._parser, parser)
        cmd.load(self.datafile("embed.p1m"))
        self.assertEqual(cmd.count_atoms(), 6)
