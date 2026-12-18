"""Final-link drift and ownership checks."""

import copy
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import hot_layout as hl
from layout_audit import _veneer_name, compare


class FlashIslands(unittest.TestCase):
    def setUp(self):
        self.name = "___Z6helperv_veneer"
        self.text = hl.Section(hl.FLASH_OUTPUT, ".text.draw.__stub", hl.Origin("linker stubs"), 100, 16)
        self.fini = hl.Section(hl.FLASH_OUTPUT, ".fini.__stub", hl.Origin("linker stubs"), 200, 16)

    def key(self, address, *islands):
        return _veneer_name(hl.Function(self.name, address, 8), islands)

    def test_distinguishes_duplicate_names_without_encoding_their_addresses(self):
        self.assertEqual(self.key(100, self.text), self.name)
        self.assertEqual(self.key(100, self.text, self.fini), self.key(108, self.fini, self.text))
        self.assertNotEqual(self.key(100, self.text, self.fini), self.key(200, self.text, self.fini))

    def test_refuses_unknown_or_ambiguous_islands(self):
        with self.assertRaises(hl.LayoutError):
            self.key(112, self.text, self.fini)
        with self.assertRaises(hl.LayoutError):
            self.key(108, self.text, self.text)


class LayoutAudit(unittest.TestCase):
    def setUp(self):
        row = dict(address=32, size=8, owners=["A"], sha256="abc")
        self.old = dict(schema=1, inputs={"object": row}, veneers={"stub": row.copy()},
                        gates={"A.columns": ["object"]}, playlist=["A", "B", "C"],
                        regions={".text.code": [32, 64, "def"]})
        self.new = copy.deepcopy(self.old)

    def test_path_independent(self):
        self.assertEqual(hl.input_name((hl.Origin(r"C:\a\lib.a", "m.o"), ".text.f")),
                         hl.input_name((hl.Origin("b/lib.a", "m.o"), ".text.f")))
        self.assertFalse(compare(self.old, self.new)["changed"])

    def test_content_without_movement(self):
        self.new["inputs"]["object"]["sha256"] = "ghi"
        self.assertEqual(compare(self.old, self.new)["affected"], ["A"])

    def test_same_object_basename_under_different_effects(self):
        def name(path):
            return hl.input_name((hl.Origin(path), ".text.f"))
        a = name("C:/first/.pio/build/phantasm/src/A/file.o")
        self.assertEqual(a, name(".pio/build/other/src/A/file.o"))
        self.assertNotEqual(a, name("C:/first/.pio/build/phantasm/src/B/file.o"))
        self.assertEqual(name(".pio/build/env/lib31e/FastLED/FastLED.cpp.o"),
                         name(".pio/build/env/lib796/FastLED/FastLED.cpp.o"))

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
