"""Final-link drift and ownership checks."""

from contextlib import redirect_stderr
import copy
import hashlib
from io import StringIO
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import hot_layout as hl
from fixtures import TempDirCase, build_minimal_elf32
from layout_audit import _veneer_name, compare, main, manifest, placement_digest


class LinkedManifest(TempDirCase):
    def test_compare_reports_a_non_object_as_an_audit_failure(self):
        path = self.root / "records.json"
        path.write_text("[]", encoding="utf-8")
        argv = ["audit", "compare", str(path), str(path), "--strict", "--output", str(self.root / "diff.json")]
        with patch.object(sys, "argv", argv), redirect_stderr(StringIO()) as errors:
            self.assertEqual(main(), 2)
        self.assertIn(f"{path}: expected top-level JSON object", errors.getvalue())

    def test_flash_owners_and_instruction_hashes(self):
        base = hl.FLASH_START
        a, b, driver, stub, leaf = range(base, base + 20, 4)
        origin = hl.Origin("src/main.o")
        sections = [
            hl.Section(hl.FLASH_OUTPUT, ".text.hot.a", origin, a, 4),
            hl.Section(hl.FLASH_OUTPUT, ".text.hot.b", origin, b, 4),
            hl.Section(hl.FLASH_OUTPUT, ".text.hot.driver", origin, driver, 4),
            hl.Section(hl.FLASH_OUTPUT, ".text.__stub", hl.Origin("linker stubs"), stub, 4),
            hl.Section(hl.FLASH_OUTPUT, ".text.unlikely.leaf", origin, leaf, 4),
        ]
        functions = [
            hl.Function("_ZN1A4drawEv", a, 4),
            hl.Function("_ZN1B4drawEv", b, 4),
            hl.Function("_ZN12POVSegmented4drawEv", driver, 4),
            hl.Function("__leaf_veneer", stub, 4),
            hl.Function("_Z4leafv", leaf, 4),
        ]
        program = hl.Program(functions, sections, [(a, stub), (driver, stub), (stub, leaf)])
        elf = self.root / "app.elf"
        code = bytes(range(20))
        elf.write_bytes(build_minimal_elf32([(hl.FLASH_OUTPUT, base, code)]))
        image = manifest(program, {}, {}, elf, ["A", "B"])
        owners = {a: ["A"], b: ["B"], driver: ["A", "B"], stub: ["A", "B"], leaf: ["A", "B"]}
        for section in sections:
            with self.subTest(section=section.name):
                if section.origin.is_stub:
                    entry = image["veneers"]["__leaf_veneer"]
                else:
                    entry = image["inputs"][hl.input_name(section.key)]
                self.assertEqual(entry["owners"], owners[section.address])
                offset = section.address - base
                data = code[offset:offset + section.size]
                self.assertEqual(entry["sha256"], hashlib.sha256(data).hexdigest())

    def test_duplicate_flash_input_is_refused(self):
        base = hl.FLASH_START
        elf = self.root / "app.elf"
        elf.write_bytes(build_minimal_elf32([(hl.FLASH_OUTPUT, base, b"abcdefgh")]))
        first = hl.Section(hl.FLASH_OUTPUT, ".text.f", hl.Origin("src/main.o"), base, 4)
        second = hl.Section(hl.FLASH_OUTPUT, ".text.f", hl.Origin("C:/build/src/main.o"), base + 4, 4)
        manifest(hl.Program([], [first], []), {}, {}, elf, [])
        with self.assertRaisesRegex(hl.LayoutError, "ambiguous final flash input"):
            manifest(hl.Program([], [first, second], []), {}, {}, elf, [])


class PlacementLock(unittest.TestCase):
    def test_address_lock_includes_all_stubs(self):
        original = {"inputs": {"a": {"address": 4, "size": 8}},
                    "veneers": {"b": {"address": 32, "size": 8}}}
        expected = placement_digest(original, {"a": (16, 8)})
        self.assertNotEqual(expected, placement_digest(original))
        linked = copy.deepcopy(original)
        linked["inputs"]["a"]["address"] = 16
        self.assertEqual(expected, placement_digest(linked))
        linked["veneers"]["b"]["address"] += 8
        self.assertNotEqual(expected, placement_digest(linked))
        with self.assertRaises(hl.LayoutError):
            placement_digest(original, {"z": (8, 8)})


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
        delta = compare(self.old, self.new)
        self.assertEqual(delta["affected"], ["A"])
        self.assertFalse(delta["full_roster"])

    def test_unknown_owner_and_roster(self):
        self.new["inputs"]["new"] = dict(address=64, size=8, owners=[])
        delta = compare(self.old, self.new)
        self.assertEqual(delta["affected"], ["A", "B", "C"])
        self.assertTrue(delta["full_roster"])
        self.new["playlist"].append("D")
        self.assertEqual(compare(self.old, self.new)["affected"], ["A", "B", "C", "D"])

    def test_unattributed_flash_change_requires_full_roster(self):
        self.new["regions"][".text.code"][2] = "ghi"
        delta = compare(self.old, self.new)
        self.assertEqual(delta["affected"], ["A", "B", "C"])
        self.assertTrue(delta["full_roster"])

    def test_itcm_change_requires_full_roster_even_with_known_input_change(self):
        self.new["inputs"]["object"]["sha256"] = "ghi"
        self.new["regions"][".text.itcm"] = [0, 8, "abc"]
        delta = compare(self.old, self.new)
        self.assertEqual(delta["affected"], ["A", "B", "C"])
        self.assertTrue(delta["full_roster"])

    def test_unknown_schema(self):
        self.new["schema"] = 2
        with self.assertRaises(ValueError):
            compare(self.old, self.new)

    def test_lost_ownership_widens_despite_known_old_owner(self):
        self.new["inputs"]["object"]["owners"] = []
        delta = compare(self.old, self.new)
        self.assertTrue(delta["changed"])
        self.assertTrue(delta["unknown_owners"])
        self.assertEqual(delta["affected"], ["A", "B", "C"])

    def test_shared_physical_line_revalidates_unmoved_boundary_neighbor(self):
        self.old["veneers"].clear()
        self.old["inputs"] = {
            "moved": dict(address=32, size=16, owners=["A"], sha256="abc"),
            "boundary": dict(address=48, size=16, owners=["B"], sha256="def"),
        }
        self.new = copy.deepcopy(self.old)
        self.new["inputs"]["moved"]["address"] = 96
        delta = compare(self.old, self.new)
        self.assertEqual(delta["shared_line_neighbors"], ["boundary"])
        self.assertEqual(delta["affected"], ["A", "B"])

        self.old["inputs"]["boundary"]["owners"] = []
        self.new["inputs"]["boundary"]["owners"] = []
        widened = compare(self.old, self.new)
        self.assertTrue(widened["unknown_owners"])
        self.assertEqual(widened["affected"], ["A", "B", "C"])

    def test_same_set_neighbors_report_way_aliased_sections(self):
        self.old["veneers"].clear()
        self.old["inputs"] = {
            "moved": dict(address=32, size=8, owners=["A"], sha256="abc"),
            "aliased": dict(address=32 + hl.CACHE_WAY_BYTES, size=8, owners=["C"], sha256="xyz"),
            "unrelated": dict(address=64 + hl.CACHE_WAY_BYTES, size=8, owners=["B"], sha256="uvw"),
        }
        self.new = copy.deepcopy(self.old)
        self.new["inputs"]["moved"]["sha256"] = "ghi"
        delta = compare(self.old, self.new)
        self.assertEqual(delta["shared_line_neighbors"], [])
        self.assertEqual(delta["same_set_neighbors"], ["aliased"])
        self.assertEqual(delta["same_set_effects"], ["C"])
        self.assertEqual(delta["affected"], ["A"])


if __name__ == "__main__":
    unittest.main()
