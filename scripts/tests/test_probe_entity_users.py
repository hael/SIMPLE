"""Regression fixtures for the compiler probe's type lookup (scripts/probe_entity_users.py)."""
from pathlib import Path
import sys
import tempfile
from textwrap import dedent
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import probe_entity_users as probe

MODULE = """\
module simple_widget
implicit none
private
public :: widget, gadget

type widget ! declared without the double colon
    integer :: n = 0
  contains
    procedure :: grow
end type widget

type, public :: gadget
    integer :: m = 0
  contains
    procedure :: spin
end type gadget

contains

    subroutine grow( self )
        class(widget), intent(inout) :: self
        self%n = self%n + 1
    end subroutine grow

    subroutine spin( self )
        class(gadget), intent(inout) :: self
        self%m = self%m + 1
    end subroutine spin

end module simple_widget
"""


class TypeLookupTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = self.tmp.name
        path = Path(self.root, "src", "simple_widget.f90")
        path.parent.mkdir(parents=True)
        path.write_text(dedent(MODULE))
        self.files = probe.sources(self.root)

    def tearDown(self):
        self.tmp.cleanup()

    def test_type_without_double_colon_is_found(self):
        self.assertEqual(probe.type_home(self.root, self.files, "widget"), "simple_widget")
        block = probe.type_block(probe.read(self.root, self.files[0]), "widget")
        self.assertIsNotNone(block)
        self.assertIn("procedure :: grow", block.group(0))

    def test_type_with_attributes_is_found(self):
        self.assertEqual(probe.type_home(self.root, self.files, "gadget"), "simple_widget")
        block = probe.type_block(probe.read(self.root, self.files[0]), "gadget")
        self.assertIn("procedure :: spin", block.group(0))

    def test_type_name_prefix_is_not_a_match(self):
        with self.assertRaises(SystemExit):
            probe.type_home(self.root, self.files, "widg")


if __name__ == "__main__":
    unittest.main()
