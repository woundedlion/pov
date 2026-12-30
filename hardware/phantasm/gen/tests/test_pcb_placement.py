import contextlib
import io
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

GEN_DIR = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(GEN_DIR))

import pcb  # noqa: E402
import pcb_model  # noqa: E402
import sexp  # noqa: E402


class OutlineBoundsTests(unittest.TestCase):
    """KiCad DRC flags copper that crosses Edge.Cuts but not copper wholly
    outside the outline, which the fab routs away; these tests check pad bounds
    explicitly."""

    PADS = {"R1": (-2.0, -0.5, 2.0, 0.5)}
    LENGTH = 20.0

    def overflows(self, x, y, rot=0, refs=("R1",)):
        return pcb.outline_overflows({"R1": (x, y, rot)}, self.PADS,
                                     self.LENGTH, refs)

    def test_accepts_a_part_inside_the_outline(self):
        self.assertEqual(self.overflows(10.0, 10.0), [])

    def test_reports_a_part_past_the_far_end(self):
        self.assertEqual(self.overflows(self.LENGTH, 10.0),
                         ["R1 [18.00,9.50]-[22.00,10.50]"])

    def test_reports_a_part_past_the_hub_end(self):
        self.assertEqual(len(self.overflows(1.0, 10.0)), 1)

    def test_reports_a_part_past_the_board_width(self):
        self.assertEqual(len(self.overflows(10.0, pcb.PCB_W)), 1)

    def test_measures_a_rotated_part_rotated(self):
        self.assertEqual(self.overflows(10.0, 1.0), [])
        self.assertEqual(len(self.overflows(10.0, 1.0, rot=90)), 1)

    def test_ignores_refs_outside_the_checked_set(self):
        self.assertEqual(self.overflows(self.LENGTH, 10.0, refs=()), [])


class BoardValidationTests(unittest.TestCase):
    def validate_part(self, x, y):
        placement = pcb_model.Placement({"R1": (x, y, 0)}, 20.0, ["R1"], "", "", {})
        boxes = pcb_model.Boxes({"R1": (-1.0, -0.5, 1.0, 0.5)},
                                {"R1": (-2.0, -1.0, 2.0, 1.0)})
        pcb.validate_placements(placement, boxes)

    def test_accepts_clear_part(self):
        self.validate_part(10.0, 10.0)

    def test_rejects_pad_past_outline(self):
        with self.assertRaisesRegex(SystemExit, "outside the"):
            self.validate_part(19.5, 10.0)

    def test_rejects_courtyard_in_reservation_even_when_pads_clear(self):
        with self.assertRaisesRegex(SystemExit, "mounting-hole reservation"):
            self.validate_part(8.0, 3.5)

    def test_rejects_missing_nets_before_writing_project(self):
        root = sexp.parse_one('(export (design (sheet (name "/") (title_block (rev "1.2")))))')
        with tempfile.TemporaryDirectory() as out, \
                mock.patch.object(pcb, "export_netlist", return_value=root), \
                mock.patch.object(pcb, "kicad_cli", return_value="unused"), \
                contextlib.redirect_stdout(io.StringIO()):
            with self.assertRaisesRegex(SystemExit, "electrical specification"):
                pcb.main(unplaced=True, revision="1.2", output_dir=out)
            self.assertEqual(list(Path(out).iterdir()), [])


class OverwriteAuthorizationTests(unittest.TestCase):
    """The board overwrite and the Teensy footprint library overwrite are
    unrelated destructive writes and take separate opt-ins."""

    def test_board_force_does_not_authorize_the_footprint_library(self):
        args = pcb.parse_args(["--unplaced", "--force"])
        self.assertTrue(args.force)
        self.assertFalse(args.force_teensy_library)

    def test_footprint_library_force_does_not_authorize_the_board(self):
        args = pcb.parse_args(["--force-teensy-library"])
        self.assertFalse(args.force)
        self.assertTrue(args.force_teensy_library)


if __name__ == "__main__":
    unittest.main()
