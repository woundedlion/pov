"""Self-tests for the schematic short-detection gate.

Run:  python -m unittest discover -s hardware/phantasm/gen/tests
Synthetic fragments exercise the scanner. Committed cases cover the rev 1.1
schematic.
"""
import contextlib
import io
import sys
import tempfile
import unittest
from pathlib import Path

GEN_DIR = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(GEN_DIR))

import sexp        # noqa: E402
import shorts      # noqa: E402
from kicad_common import F, property_value  # noqa: E402
from kicad_env import read  # noqa: E402
from committed_boards import committed_project  # noqa: E402


# The scan anchors power names at the placed symbol origin.
LIB = {name: f'(symbol "{name}" (power global))'
       for name in ("power:GND", "power:+5V", "power:PWR_FLAG")}


def power(lib_id, x, y, rot=0, mirror=None):
    """A power/flag symbol: its Value is the net it names."""
    return dict(lib_id=lib_id, ref="#PWR", x=x, y=y, rot=rot, mirror=mirror,
                value=lib_id.split(":")[1])


def build(symbols=(), wires=(), labels=(), global_labels=(),
          hierarchical_labels=(), junctions=(), sheets=(), buses=(),
          bus_entries=()):
    """Parse a minimal schematic holding exactly the given geometry."""
    out = ["(kicad_sch (version 20250114) (paper \"A3\")", "(lib_symbols"]
    for lib_id in sorted({s["lib_id"] for s in symbols}):
        out.append(LIB[lib_id])
    out.append(")")
    for (a, b) in wires:
        out.append(f"(wire (pts (xy {a[0]} {a[1]}) (xy {b[0]} {b[1]})))")
    for (p, text) in labels:
        out.append(f'(label "{text}" (at {p[0]} {p[1]} 0))')
    for (p, text) in global_labels:
        out.append(f'(global_label "{text}" (at {p[0]} {p[1]} 0))')
    for (p, text) in hierarchical_labels:
        out.append(f'(hierarchical_label "{text}" (at {p[0]} {p[1]} 0))')
    for p in junctions:
        out.append(f"(junction (at {p[0]} {p[1]}))")
    for name in sheets:
        out.append(f'(sheet (at 0 0) (property "Sheetname" "{name}" (at 0 0 0)))')
    for (a, b) in buses:
        out.append(f"(bus (pts (xy {a[0]} {a[1]}) (xy {b[0]} {b[1]})))")
    for p in bus_entries:
        out.append(f"(bus_entry (at {p[0]} {p[1]} 0) (size 2.54 2.54))")
    for s in symbols:
        out.append(f'(symbol (lib_id "{s["lib_id"]}") '
                   f'(at {s["x"]} {s["y"]} {s["rot"]})')
        if s["mirror"]:
            out.append(f'(mirror {s["mirror"]})')
        out.append('(unit 1)')
        out.append(f'(property "Reference" "{s["ref"]}" (at 0 0 0))')
        out.append(f'(property "Value" "{s["value"] or s["ref"]}" (at 0 0 0))')
        out.append(")")
    out.append(")")
    return sexp.parse(" ".join(out))[0]


def conflicts(**kwargs):
    return shorts.analyze(build(**kwargs))[0]


class PowerFlagTests(unittest.TestCase):
    def test_rotated_mirrored_power_names_anchor_at_placed_origin(self):
        for rotation, mirror in ((90, "x"), (270, "y")):
            with self.subTest(rotation=rotation, mirror=mirror):
                found = conflicts(
                    symbols=[power("power:GND", 100, 100),
                             power("power:+5V", 120, 100, rot=rotation, mirror=mirror)],
                    wires=[((100, 100), (120, 100))])
                self.assertEqual([nets for nets, _ in found], [["+5V", "GND"]])
                self.assertIn(("+5V", (120, 100)), found[0][1])

    def test_flag_on_a_single_rail_passes(self):
        """A PWR_FLAG shares its rail's net by design -- not a short."""
        self.assertEqual(conflicts(
            symbols=[power("power:GND", 100, 100),
                     power("power:PWR_FLAG", 110, 100)],
            wires=[((100, 100), (110, 100))]), [])

    def test_flag_bridging_two_rails_fails(self):
        """A wire down the flag row merges +5V into GND: rail-to-rail short."""
        found = conflicts(
            symbols=[power("power:GND", 100, 100),
                     power("power:PWR_FLAG", 110, 100),
                     power("power:+5V", 120, 100)],
            wires=[((100, 100), (110, 100)), ((110, 100), (120, 100))])
        self.assertEqual([nets for nets, _ in found], [["+5V", "GND"]])
        self.assertIn(("PWR_FLAG", (110, 100)), found[0][1])

    def test_two_rails_without_a_flag_fails(self):
        found = conflicts(
            symbols=[power("power:GND", 100, 100), power("power:+5V", 120, 100)],
            wires=[((100, 100), (120, 100))])
        self.assertEqual([nets for nets, _ in found], [["+5V", "GND"]])

    def test_separate_rails_pass(self):
        self.assertEqual(conflicts(
            symbols=[power("power:GND", 100, 100), power("power:+5V", 100, 120)],
            wires=[((100, 100), (110, 100)), ((100, 120), (110, 120))]), [])

    def test_global_label_bridging_local_label_fails(self):
        found = conflicts(
            labels=[((100, 100), "GND")],
            global_labels=[((120, 100), "+5V")],
            wires=[((100, 100), (120, 100))])

        self.assertEqual([nets for nets, _ in found], [["+5V", "GND"]])

    def test_hierarchical_label_bridging_power_fails(self):
        found = conflicts(
            symbols=[power("power:GND", 100, 100)],
            hierarchical_labels=[((120, 100), "+5V")],
            wires=[((100, 100), (120, 100))])

        self.assertEqual([nets for nets, _ in found], [["+5V", "GND"]])

    def test_incomplete_geometry_is_ignored(self):
        root = sexp.parse(
            '(kicad_sch (label "GND") (global_label) '
            '(symbol (at 1 2)) (wire (pts (xy 1 2))) (junction (at 1)))'
        )[0]

        self.assertEqual(shorts.geometry(root), ({}, [], []))


class SegmentGeometryTests(unittest.TestCase):
    def test_midspan_power_pin_does_not_join_the_wire(self):
        self.assertEqual(conflicts(
            symbols=[power("power:GND", 105, 100)],
            labels=[((110, 100), "NET_A")],
            wires=[((100, 100), (110, 100))]), [])

    def test_midspan_label_connects_a_coincident_power_pin(self):
        found = conflicts(
            symbols=[power("power:GND", 105, 100)],
            labels=[((105, 100), "NET_A")],
            wires=[((100, 100), (110, 100))])
        self.assertEqual([nets for nets, _ in found], [["GND", "NET_A"]])

    def test_nearby_point_is_not_connected(self):
        self.assertFalse(shorts.on_seg((5.0, 0.019), (0.0, 0.0), (10.0, 0.0)))

    def test_exact_grid_point_is_connected(self):
        self.assertTrue(shorts.on_seg((5.0, 0.0), (0.0, 0.0), (10.0, 0.0)))

    def test_junction_connects_crossing_wires(self):
        crossing = dict(
            labels=[((90, 100), "GND"), ((100, 90), "+5V")],
            wires=[((90, 100), (110, 100)), ((100, 90), (100, 110))],
        )
        self.assertEqual(conflicts(**crossing), [])
        found = conflicts(**crossing, junctions=[(100, 100)])
        self.assertEqual([nets for nets, _ in found], [["+5V", "GND"]])

    def test_wire_end_connects_midspan_without_a_junction(self):
        labels = [((90, 100), "GND"), ((100, 90), "+5V")]
        self.assertEqual(conflicts(labels=labels, wires=[
            ((90, 100), (110, 100)), ((100, 90), (100, 99))]), [])
        found = conflicts(labels=labels, wires=[
            ((90, 100), (110, 100)), ((100, 90), (100, 100))])
        self.assertEqual([nets for nets, _ in found], [["+5V", "GND"]])


class StackedNameTests(unittest.TestCase):
    """Two names at one coordinate are a short with no wire between them."""

    def test_stacked_labels_fail(self):
        found = conflicts(
            labels=[((100, 100), "GND"), ((100, 100), "+5V")],
            wires=[((100, 100), (110, 100))])

        self.assertEqual([nets for nets, _ in found], [["+5V", "GND"]])
        self.assertEqual(found[0][1],
                         [("+5V", (100.0, 100.0)), ("GND", (100.0, 100.0))])

    def test_label_stacked_on_a_power_symbol_fails(self):
        found = conflicts(
            symbols=[power("power:GND", 100, 100)],
            labels=[((100, 100), "+5V")],
            wires=[((100, 100), (110, 100))])

        self.assertEqual([nets for nets, _ in found], [["+5V", "GND"]])

    def test_stacked_label_pulls_its_whole_wire_group_in(self):
        """The second name at the point joins the group the point already had."""
        found = conflicts(
            symbols=[power("power:GND", 100, 100)],
            labels=[((120, 100), "+5V")],
            wires=[((100, 100), (120, 100))],
            global_labels=[((100, 100), "VBUS")])

        self.assertEqual([nets for nets, _ in found], [["+5V", "GND", "VBUS"]])

    def test_stacked_duplicate_of_the_same_net_passes(self):
        self.assertEqual(conflicts(
            labels=[((100, 100), "GND"), ((100, 100), "GND")],
            wires=[((100, 100), (110, 100))]), [])

    def test_flag_stacked_on_a_rail_passes(self):
        self.assertEqual(conflicts(
            symbols=[power("power:GND", 100, 100),
                     power("power:PWR_FLAG", 100, 100)],
            wires=[((100, 100), (110, 100))]), [])

    def test_named_points_keeps_every_name(self):
        named = shorts.named_points(build(
            labels=[((100, 100), "GND"), ((100, 100), "+5V")],
            wires=[((100, 100), (110, 100))]))

        self.assertEqual(named, {(100.0, 100.0): {"GND", "+5V"}})


class EmptyScanTests(unittest.TestCase):
    """An empty scan is a broken input, never a clean bill of health."""

    def test_main_reports_missing_schematic_as_input_error(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "missing.kicad_sch"
            error = io.StringIO()
            with contextlib.redirect_stderr(error):
                self.assertEqual(shorts.main([str(path)]), 2)
            self.assertIn(str(path), error.getvalue())
            self.assertNotIn("Traceback", error.getvalue())

    def test_empty_schematic_fails(self):
        with self.assertRaises(ValueError):
            shorts.analyze(sexp.parse("(kicad_sch)")[0])

    def test_geometry_without_names_fails(self):
        with self.assertRaises(ValueError):
            shorts.analyze(build(wires=[((100, 100), (110, 100))]))

    def test_names_without_wires_fail(self):
        with self.assertRaises(ValueError):
            shorts.analyze(build(labels=[((100, 100), "GND")]))

    def test_main_distinguishes_empty_clean_and_conflicting_schematics(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "empty.kicad_sch"
            path.write_text("(kicad_sch)", encoding="utf-8")
            with contextlib.redirect_stderr(io.StringIO()):
                self.assertEqual(shorts.main([str(path)]), 2)
            wire = [((100, 100), (110, 100))]
            for labels, status in (([((100, 100), "GND")], 0),
                                   ([((100, 100), "GND"), ((110, 100), "+5V")], 1)):
                path.write_text(sexp.dumps(build(wires=wire, labels=labels)), encoding="utf-8")
                with self.subTest(status=status), contextlib.redirect_stdout(io.StringIO()):
                    self.assertEqual(shorts.main([str(path)]), status)

    def test_main_reports_missing_or_empty_revision_as_input_error(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "unversioned.kicad_sch"
            for title in ("", "(title_block)", "(title_block (rev))", '(title_block (rev ""))'):
                path.write_text(f"(kicad_sch {title})", encoding="utf-8")
                with self.subTest(title=title), contextlib.redirect_stderr(io.StringIO()) as stderr:
                    self.assertEqual(shorts.main(["--revision", "1.2", str(path)]), 2)
                    self.assertIn("no title_block rev", stderr.getvalue())

    def test_main_exits_two_on_a_file_holding_no_document(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "blank.kicad_sch"
            path.write_text("   ", encoding="utf-8")
            with contextlib.redirect_stderr(io.StringIO()):
                self.assertEqual(shorts.main([str(path)]), 2)


class UnscannedConnectivityTests(unittest.TestCase):
    """The scan reads top-level wires only, so connectivity it cannot follow
    must hard-fail rather than read clean."""

    def clean_top_level(self, **extra):
        return build(symbols=[power("power:GND", 100, 100)],
                     wires=[((100, 100), (110, 100))], **extra)

    def test_sheet_fails_even_when_the_top_level_is_clean(self):
        with self.assertRaisesRegex(ValueError, "sheet present"):
            shorts.analyze(self.clean_top_level(sheets=["power"]))

    def test_bus_fails_even_when_the_top_level_is_clean(self):
        with self.assertRaisesRegex(ValueError, "bus present"):
            shorts.analyze(self.clean_top_level(buses=[((120, 100), (140, 100))]))

    def test_bus_entry_fails_even_when_the_top_level_is_clean(self):
        with self.assertRaisesRegex(ValueError, "bus_entry present"):
            shorts.analyze(self.clean_top_level(bus_entries=[(120, 100)]))


class CommittedSchematicTests(unittest.TestCase):
    def setUp(self):
        path = committed_project() / "phantasm.kicad_sch"
        self.root = read(path)

    def test_committed_schematic_scan_sees_every_element(self):
        named, wires, junctions = shorts.geometry(self.root)
        names = {label[1] for kind in ("label", "global_label", "hierarchical_label")
                 for label in F(self.root, kind)}
        names |= {property_value(symbol, "Value") for symbol in F(self.root, "symbol")
                  if sexp.val(symbol, "lib_id")[0].startswith(("power:", "phantasm:+"))}

        self.assertEqual(set().union(*named.values()), names)
        self.assertEqual(len(wires), len(F(self.root, "wire")))
        self.assertEqual(len(junctions), len(F(self.root, "junction")))

    def test_committed_schematic_has_no_conflicts(self):
        conflicts, bridges = shorts.analyze(self.root)

        self.assertEqual(conflicts, [])
        self.assertTrue(bridges)


if __name__ == "__main__":
    unittest.main()
