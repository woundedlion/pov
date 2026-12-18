"""Final-link drift and ownership checks."""

import copy
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import hot_layout as hl
from layout_audit import compare, identity


class LayoutAudit(unittest.TestCase):
    def setUp(self):
        row = dict(address=32, size=8, owners=["A"], sha256="abc")
        self.old = dict(schema=1, inputs={"object": row}, veneers={"stub": row.copy()},
                        gates={"A.columns": ["object"]}, playlist=["A", "B", "C"],
                        regions={".text.code": [32, 64, "def"]})
        self.new = copy.deepcopy(self.old)

    def test_path_independent(self):
        self.assertEqual(identity((hl.Origin(r"C:\a\lib.a", "m.o"), ".text.f")),
                         identity((hl.Origin("b/lib.a", "m.o"), ".text.f")))
        self.assertFalse(compare(self.old, self.new)["changed"])

    def test_content_without_movement(self):
        self.new["inputs"]["object"]["sha256"] = "ghi"
        self.assertEqual(compare(self.old, self.new)["affected"], ["A"])

    def test_veneer_move_keeps_old_and_new_callers(self):
        self.new["veneers"]["stub"].update(address=64, owners=["B"])
        delta = compare(self.old, self.new)
        self.assertTrue(delta["changed"])
        self.assertEqual(delta["affected"], ["A", "B"])

    def test_removed_gate(self):
        self.new["gates"].clear()
        self.assertEqual(compare(self.old, self.new)["affected"], ["A"])

    def test_unknown_owner_and_roster(self):
        self.new["inputs"]["new"] = dict(owners=[])
        self.assertEqual(compare(self.old, self.new)["affected"], ["A", "B", "C"])
        self.new["playlist"].append("D")
        self.assertEqual(compare(self.old, self.new)["affected"], ["A", "B", "C", "D"])

    def test_unattributed_or_itcm_change(self):
        self.new["regions"][".text.itcm"] = [0, 8, "abc"]
        self.assertEqual(compare(self.old, self.new)["affected"], ["A", "B", "C"])

    def test_unknown_schema(self):
        self.new["schema"] = 2
        with self.assertRaises(ValueError):
            compare(self.old, self.new)
