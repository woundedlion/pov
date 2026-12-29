"""Revision selection, electrical partitions and current revision generator provenance."""
import contextlib
import copy
import math
import io
import shutil
import subprocess
import sys
import tempfile
import unittest
from collections import defaultdict
from dataclasses import replace
from pathlib import Path
from unittest import mock
from types import SimpleNamespace

GEN = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(GEN))

import analyze_candidates  # noqa: E402
import board  # noqa: E402
import check  # noqa: E402
import fab  # noqa: E402
import pcb  # noqa: E402
import pcb_emit  # noqa: E402
import pcb_footprints  # noqa: E402
import pcb_model  # noqa: E402
import revision_policy  # noqa: E402
import sexp  # noqa: E402
import shorts  # noqa: E402
from kicad_common import F, export_netlist, footprint_pose, kicad_cli  # noqa: E402
from committed_boards import committed_board, committed_project  # noqa: E402
from constraints import (  # noqa: E402
    GENERATION_REVISIONS, GROUND_PLANE_LAYERS, NEW_LAYOUT_RULES, SCHEMATIC_REVISIONS,
)
from courtyard_bounds import courtyard_box, courtyard_overlaps  # noqa: E402
from pin_landing import dangling_pins, pin_positions  # noqa: E402
from kicad_env import (  # noqa: E402
    GENERATES, GENERATES_REASON, STOCK_SYMBOLS, assert_board_id_label, committed_board_nets,
    footprints_by_ref, generate, pad_position, parity_context, read,
    refill_board, zone_polygon,
)

PROTOTYPE = committed_project("1.3")
GENERATED_PROJECT_FILES = (
    "fp-lib-table",
    "phantasm.kicad_pcb",
    "phantasm.kicad_pro",
    "phantasm.kicad_sch",
    "phantasm.kicad_sym",
    "phantasm.pretty/Teensy4.0.kicad_mod",
    "phantasm.pretty/Teensy4.0.wrl",
    "phantasm.pretty/TerminalBlock_GCT_TBC05-02-1-G-G.kicad_mod",
    "phantasm.pretty/TerminalBlock_GCT_TBC05-03-1-G-G.kicad_mod",
    "sym-lib-table",
)

REV13_GENERATED_PROJECT_FILES = GENERATED_PROJECT_FILES + (
    "phantasm.pretty/TerminalBlock_GCT_TBC05-04-1-G-G.kicad_mod",
)


class ClippedSilkscreenTests(unittest.TestCase):
    def test_clipped_silkscreen_moves_connected_linework(self):
        node = sexp.parse_one('''(footprint "fixture" (at 0 10 0)
          (fp_line (start 0.5 0) (end 0.5 0.2) (stroke (width 0.12)) (layer "F.SilkS"))
          (fp_line (start 0.3 0) (end 0.5 0) (stroke (width 0.12)) (layer "F.SilkS"))
          (fp_line (start 0.1 0) (end 0.3 0) (stroke (width 0.12)) (layer "F.SilkS"))
          (fp_line (start 0.25 1) (end 0.5 1) (stroke (width 0.12)) (layer "F.SilkS"))
          (fp_line (start 0.5 2) (end 0.5 3) (stroke (width 0.12)) (layer "F.Fab"))
          (fp_line (start 0.5 3) (end 0.5 4) (stroke (width 0.12)) (layer "F.SilkS")))''')
        pcb_footprints.move_clipped_silkscreen_to_fab(node, 50)
        self.assertEqual([sexp.val(line, "layer")[0] for line in F(node, "fp_line")],
                         ["F.Fab", "F.Fab", "F.Fab", "F.SilkS", "F.Fab", "F.SilkS"])

    def test_clipped_silkscreen_follows_shared_far_endpoints(self):
        node = sexp.parse_one('''(footprint "fixture" (at 2.5 10 0)
          (fp_line (start -2.5 0.3) (end 0.1 0.3) (stroke (width 0.12)) (layer "F.SilkS"))
          (fp_line (start 0.1 -2.5) (end 0.1 0.3) (stroke (width 0.12)) (layer "F.SilkS")))''')
        pcb_footprints.move_clipped_silkscreen_to_fab(node, 50)
        self.assertEqual([sexp.val(line, "layer")[0] for line in F(node, "fp_line")],
                         ["F.Fab", "F.Fab"])

    def test_clipped_silkscreen_uses_legacy_line_width(self):
        node = sexp.parse_one('''(footprint "fixture" (at 0 10 0)
          (fp_line (start 0.20 0) (end 0.20 0.2) (width 0.12) (layer "F.SilkS"))
          (fp_line (start 0.22 1) (end 0.22 1.2) (width 0.12) (layer "F.SilkS")))''')
        pcb_footprints.move_clipped_silkscreen_to_fab(node, 50)
        self.assertEqual([sexp.val(line, "layer")[0] for line in F(node, "fp_line")],
                         ["F.Fab", "F.SilkS"])


class TerminalEdgeTests(unittest.TestCase):
    def test_terminal_library_edges_follow_each_reference_pose(self):
        layout = SimpleNamespace(
            edge_placements={"J1": (10, 3.43, 270), "J2": (4.2, 20, 0)},
            terminal_by_ref={"J1": "terminal:two", "J2": "terminal:three"},
        )
        self.assertEqual(pcb.terminal_edge_distances(layout),
                         {"terminal:two": 3.43, "terminal:three": 4.2})
        layout.edge_placements["J3"] = (30, 3.43, 270)
        layout.terminal_by_ref["J3"] = "terminal:two"
        self.assertEqual(pcb.terminal_edge_distances(layout)["terminal:two"], 3.43)
        layout.edge_placements["J3"] = (30, 5, 270)
        with self.assertRaisesRegex(ValueError, "terminal:two.*conflicting"):
            pcb.terminal_edge_distances(layout)


class SchematicLegibilityTests(unittest.TestCase):
    def test_connector_ground_glyphs_clear_adjacent_wires(self):
        for revision in ("1.1", *GENERATION_REVISIONS):
            path = committed_project(revision) / "phantasm.kicad_sch"
            schematic = read(path)
            rows = {58.42, 165.1, 204.47, 232.41} if revision == "1.3" else {58.42, 165.1, 205.74, 233.68}
            if revision == "1.1":
                rows.add(266.7)
            wires = [[tuple(map(float, xy[1:])) for xy in F(F(wire, "pts")[0], "xy")]
                     for wire in F(schematic, "wire")]
            checked = set()
            for symbol in F(schematic, "symbol"):
                if sexp.val(symbol, "lib_id") != ["power:GND"]:
                    continue
                x, y, rotation = map(float, sexp.val(symbol, "at"))
                if y not in rows or 40 < x < 240:
                    continue
                checked.add(y)
                low, high = sorted((y, y + (-2.54 if rotation == 180 else 2.54)))
                for a, b in wires:
                    if (x, y) in (a, b):
                        continue
                    with self.subTest(revision=revision, ground=(x, y), wire=(a, b)):
                        self.assertTrue(max(a[0], b[0]) < x - 1.27 or min(a[0], b[0]) > x + 1.27
                                        or max(a[1], b[1]) < low or min(a[1], b[1]) > high)
            self.assertEqual(checked, rows)

    def test_teensy_supply_values_clear_adjacent_rows(self):
        for revision in ("1.1", *GENERATION_REVISIONS):
            path = committed_project(revision) / "phantasm.kicad_sch"
            schematic = read(path)
            supplies = {}
            for symbol in F(schematic, "symbol"):
                x, y = map(float, sexp.val(symbol, "at")[:2])
                if x == 82.55 and y in (160.02, 165.1, 170.18):
                    properties = {p[1]: p for p in F(symbol, "property")}
                    reference = properties["Reference"]
                    self.assertEqual(sexp.val(F(reference, "effects")[0], "hide"), ["yes"])
                    value = properties["Value"]
                    supplies[value[2]] = tuple(map(float, sexp.val(value, "at")[:2]))
            with self.subTest(revision=revision):
                x, y = supplies["+3V3"]
                self.assertGreater(x, 86.36)
                self.assertTrue(161.29 < y < 163.83)
                self.assertGreater(supplies["GND"][1], 171.45)
                if revision == "1.1":
                    self.assertLess(supplies["+5V_LOGIC"][1], 158.75)


class RevisionSelectionTests(unittest.TestCase):
    def test_default_generation_target_is_1_2(self):
        self.assertEqual(board.parse_args([]).revision, "1.2")
        self.assertEqual(pcb.parse_args([]).revision, "1.2")

    def test_positional_schematic_revision_mismatch_is_rejected(self):
        root = sexp.parse_one('(export (design (sheet (name "/") (title_block (rev "1.2")))))')
        with mock.patch.object(check, "export_netlist", return_value=root), \
                mock.patch.object(check, "kicad_cli", return_value="unused"), \
                contextlib.redirect_stderr(io.StringIO()) as error:
            result = check.main(["--revision", "1.3", "rev_12.kicad_sch"])
        self.assertEqual(result, 2)
        self.assertIn("rev_12.kicad_sch: schematic revision 1.2 does not match requested 1.3",
                      error.getvalue())
        with contextlib.redirect_stderr(io.StringIO()) as error:
            result = shorts.main(["--revision", "1.3", str(committed_project("1.2") / "phantasm.kicad_sch")])
        self.assertEqual(result, 2)
        self.assertIn("schematic revision 1.2 does not match requested 1.3", error.getvalue())

    def test_shorts_accepts_matching_schematic_revisions(self):
        for revision in SCHEMATIC_REVISIONS:
            with self.subTest(revision=revision), contextlib.redirect_stdout(io.StringIO()):
                path = committed_project(revision) / "phantasm.kicad_sch"
                self.assertEqual(shorts.main(["--revision", revision, str(path)]), 0)

    def test_schematic_revision_mismatch_is_rejected_before_placement(self):
        root = sexp.parse_one('(export (design (sheet (name "/") (title_block (rev "1.2")))))')
        with tempfile.TemporaryDirectory() as out, \
                mock.patch.object(pcb, "export_netlist", return_value=root), \
                mock.patch.object(pcb, "kicad_cli", return_value="unused"):
            with self.assertRaisesRegex(SystemExit, "schematic revision 1.2.*revision 1.3"):
                pcb.main(unplaced=True, revision="1.3", output_dir=out)


class BoardRevisionTests(unittest.TestCase):
    def test_led_resistors_follow_their_output_channels(self):
        for revision, data_pin, clock_pin in (("1.2", "3", "6"), ("1.3", "6", "3")):
            footprints = footprints_by_ref(read(committed_board(revision)))
            nets = committed_board_nets(revision)
            for ref, pin, net in (("R_D1", data_pin, "DATA_SRC"), ("R_D2", clock_pin, "CLK_SRC")):
                with self.subTest(revision=revision, net=net):
                    self.assertIn(f"U1.{pin}", nets[net])
                    source_pad = next(p for p in F(footprints[ref], "pad") if str(p[1]) == "2")
                    self.assertEqual(sexp.val(source_pad, "net")[-1], f"/{net}")
                    self.assertLess(math.dist(pad_position(footprints[ref], "2"),
                                              pad_position(footprints["U1"], pin)), 3)

    def test_rev_12_board_fails_differential_gate(self):
        output = io.StringIO()
        with contextlib.redirect_stdout(output):
            self.assertFalse(check.check(committed_board_nets("1.2"), "1.3"))
        self.assertIn("FAIL SYNC_DE", output.getvalue())
        self.assertIn("FAIL SYNC_P", output.getvalue())


class PrototypeContractTests(unittest.TestCase):
    BYPASS_PINS = (("C_DEC1", "U_MCU", "VIN"), ("C_DEC2", "U1", "14"), ("C_DEC3", "U_SYNC", "8"))

    @classmethod
    def setUpClass(cls):
        cls.schematic = read(PROTOTYPE / "phantasm.kicad_sch")
        cls.board = read(PROTOTYPE / "phantasm.kicad_pcb")

    def test_input_capacitor_polarity_strokes_share_fab_layer(self):
        footprint = footprints_by_ref(self.board)["C_IN"]
        for start, end in (((-2.659698, -2.315), (-1.859698, -2.315)),
                           ((-2.259698, -2.715), (-2.259698, -1.915))):
            with self.subTest(start=start, end=end):
                matching = [line for line in F(footprint, "fp_line")
                            if tuple(map(float, sexp.val(line, "start"))) == start
                            and tuple(map(float, sexp.val(line, "end"))) == end]
                self.assertEqual(len(matching), 1)
                self.assertEqual(sexp.val(matching[0], "layer"), ["F.Fab"])

    def test_power_properties_and_signal_labels_clear_the_symbol_bodies(self):
        for revision in GENERATION_REVISIONS:
            with self.subTest(revision=revision):
                path = committed_project(revision) / "phantasm.kicad_sch"
                schematic = read(path)
                self.assertEqual(sexp.val(schematic, "paper"), ["A2"])
                for symbol in F(schematic, "symbol"):
                    properties = {prop[1]: prop for prop in F(symbol, "property")}
                    reference = properties["Reference"][2]
                    if not reference.startswith("#"):
                        continue
                    self.assertEqual(sexp.val(F(properties["Reference"], "effects")[0], "hide"), ["yes"])
                    value_y = float(sexp.val(properties["Value"], "at")[1])
                    symbol_y = float(sexp.val(symbol, "at")[1])
                    if properties["Value"][2] == "GND" and sexp.val(symbol, "at")[2] == "0":
                        self.assertGreater(value_y, symbol_y)
                    else:
                        self.assertLess(value_y, symbol_y)
        for net in ("FRAME_SYNC", "SYNC_DE", "SYNC_TX"):
            labels = [label for label in F(self.schematic, "label") if label[1] == net]
            self.assertTrue(labels)
            transceiver = max(labels, key=lambda label: float(sexp.val(label, "at")[0]))
            self.assertEqual(float(sexp.val(transceiver, "at")[2]), 180)

    def test_transceiver_protection_library_symbol_carries_placement_properties(self):
        root = read(PROTOTYPE / "phantasm.kicad_sym")
        symbol, = [node for node in F(root, "symbol") if node[1] == "CDSOT23-SM712"]
        properties = {prop[1]: prop for prop in F(symbol, "property")}
        self.assertEqual(properties["Footprint"][2], "Package_TO_SOT_SMD:SOT-23")
        self.assertEqual(properties["ki_fp_filters"][2], "SOT?23*")
        self.assertTrue(properties["Description"][2])
        self.assertEqual(sexp.val(F(properties["Footprint"], "effects")[0], "hide"), ["yes"])
        self.assertEqual(list(map(float, sexp.val(properties["Value"], "at")[:2])), [2.54, -7.62])

    def test_teensy_usb_end_has_a_fabricated_orientation_mark(self):
        for source, footprint in (
                ("generator", None),
                ("library", read(PROTOTYPE / "phantasm.pretty" / "Teensy4.0.kicad_mod")),
                ("board", footprints_by_ref(self.board)["U_MCU"])):
            with self.subTest(source=source):
                if footprint is None:
                    ctx = pcb.generation_context("1.3")
                    footprint = pcb.teensy_footprint(ctx)
                marks = [text for text in F(footprint, "fp_text")
                         if text[1:3] == ["user", "USB"]
                         and sexp.val(text, "layer") == ["F.SilkS"]]
                self.assertTrue(marks)
                left_pad = min(float(sexp.val(pad, "at")[0])
                               for pad in F(footprint, "pad"))
                self.assertTrue(any(float(sexp.val(mark, "at")[0]) < left_pad
                                    for mark in marks))

    def test_committed_board_matches_differential_electrical_partition(self):
        self.assertTrue(check.check(committed_board_nets("1.3"), "1.3"))

    def test_front_layout_preserves_full_terminal_approaches(self):
        footprints = footprints_by_ref(self.board)
        self.assertTrue(all(sexp.val(f, "layer") == ["F.Cu"] for f in footprints.values()))
        for ref, count in (("J1", 2), ("J2", 3), ("J3A", 4), ("J3B", 4)):
            footprint = footprints[ref]
            self.assertEqual(float(sexp.val(footprint, "at")[2]), 270)
            zones = {str(sexp.val(z, "name", [""])[0]): z for z in F(footprint, "zone")}
            for pin in range(1, count + 1):
                zone = zones[f"Terminal wire access pin {pin}"]
                xs, ys = zip(*zone_polygon(zone))
                self.assertAlmostEqual(max(xs) - min(xs), 2.4)
                self.assertAlmostEqual(max(ys) - min(ys), 10)
                px, py = pad_position(footprint, str(pin))
                self.assertAlmostEqual((min(xs) + max(xs)) / 2, px)
                self.assertAlmostEqual(max(ys), py - 3.25)
        pcb_footprints.validate_front_access(list(footprints.values()), pcb.QUILTER_LENGTH)

    def test_ground_and_shield_approaches_reject_off_center_obstruction(self):
        for pin in ("3", "4"):
            footprints = footprints_by_ref(copy.deepcopy(self.board))
            x, _ = pad_position(footprints["J3B"], pin)
            probe = sexp.parse_one(
                f'(footprint "probe" (layer "F.Cu") (at {x + 1.15} -5 0) '
                '(property "Reference" "R_PROBE") '
                '(fp_rect (start -0.025 -0.025) (end 0.025 0.025) '
                '(stroke (width 0.01) (type solid)) (fill none) (layer "F.CrtYd")))')
            with self.assertRaisesRegex(ValueError, f"J3B Terminal wire access pin {pin} obstructed"):
                pcb_footprints.validate_front_access([*footprints.values(), probe], pcb.QUILTER_LENGTH)

    def test_usb_mating_volume_rejects_front_obstruction(self):
        footprints = footprints_by_ref(copy.deepcopy(self.board))
        probe = sexp.parse_one(
            '(footprint "probe" (layer "F.Cu") (at 0 20 0) '
            '(property "Reference" "R_PROBE") '
            '(fp_rect (start -0.1 -0.1) (end 0.1 0.1) '
            '(stroke (width 0.01) (type solid)) (fill none) (layer "F.CrtYd")))')
        with self.assertRaisesRegex(ValueError, "U_MCU USB mating plug obstructed by R_PROBE"):
            pcb_footprints.validate_front_access([*footprints.values(), probe], pcb.QUILTER_LENGTH)

    def test_bypass_pads_remain_within_three_mm_of_supply_pins(self):
        footprints = footprints_by_ref(self.board)
        for cap, ic, pin in self.BYPASS_PINS:
            self.assertLess(math.dist(pad_position(footprints[cap], "1"),
                                      pad_position(footprints[ic], pin)), 3)

    def test_termination_legend_is_revision_specific(self):
        self.assertIn("TERM=CABLE ENDS", [text[1] for text in F(self.board, "gr_text")])
        mark, = [text for text in F(self.board, "gr_text") if text[1] == "TERM"]
        jumper = footprints_by_ref(self.board)["JP_TERM"]
        self.assertEqual(sexp.val(mark, "layer"), ["B.SilkS"])
        self.assertEqual(sexp.val(mark, "at")[:2], sexp.val(jumper, "at")[:2])
        legacy = read(committed_board("1.2"))
        self.assertNotIn("TERM=CABLE ENDS", [text[1] for text in F(legacy, "gr_text")])
        self.assertNotIn("TERM", [text[1] for text in F(legacy, "gr_text")])

    def test_jumper_legends_follow_moved_origins(self):
        ctx = pcb.generation_context("1.3", unplaced=True)
        fixed = {**ctx.layout.fixed, **ctx.layout.edge_placements}
        labels = ("ID0", "ID1", "ID2", "SHLD", "TERM")
        for i, label in enumerate(labels):
            ref = f"JP_{label}"
            fixed[ref] = (21 + i, 10 + i, fixed[ref][2])
        placement = SimpleNamespace(note="", fixed=fixed, positions=fixed)
        lines = pcb_emit.annotations(ctx, placement, F(self.board, "footprint"))
        marks = [sexp.parse_one(line) for line in lines]
        for label in labels:
            with self.subTest(label=label):
                mark, = [text for text in marks if text[1] == label]
                self.assertEqual(sexp.val(mark, "layer"), ["B.SilkS"])
                self.assertEqual(tuple(map(float, sexp.val(mark, "at")[:2])), fixed[f"JP_{label}"][:2])

    def test_usb_keepout_label_tracks_the_teensy(self):
        legacy = read(committed_board("1.2"))
        for revision, root in (("1.2", legacy), ("1.3", self.board)):
            with self.subTest(revision=revision):
                label, = [text for text in F(root, "gr_text") if text[1] == "USB PLUG KEEP-OUT"]
                teensy = footprints_by_ref(root)["U_MCU"]
                self.assertAlmostEqual(float(sexp.val(label, "at")[1]),
                                       float(sexp.val(teensy, "at")[1]) - 0.2)

    def test_sync_parts_have_orderable_manufacturer_fields(self):
        expected = {
            "U_SYNC": "THVD2410DR",
            "D_SYNC": "CDSOT23-SM712",
            "R_A": "CRCW060310R0FKEAHP",
            "R_B": "CRCW060310R0FKEAHP",
            "R_TERM": "CRCW0805120RFKEAHP",
            "C_DEC3": "CC0603KRX7R9BB104",
            "C_BULK3": "CC0603KRX7R8BB105",
            "C_IN": "UPW1H101MPD",
        }
        symbols = {props["Reference"]: props for symbol in F(self.schematic, "symbol")
                   if (props := {p[1]: p[2] for p in F(symbol, "property")})}
        footprints = {ref: {p[1]: p[2] for p in F(footprint, "property")}
                      for ref, footprint in footprints_by_ref(self.board).items()}
        for ref, mpn in expected.items():
            self.assertEqual(symbols[ref]["MPN"], mpn, ref)
            self.assertTrue(symbols[ref]["Manufacturer"], ref)
            self.assertTrue(symbols[ref]["Datasheet"].startswith("https://"), ref)
            for field in ("MPN", "Manufacturer", "Datasheet"):
                self.assertEqual(footprints[ref][field], symbols[ref][field], (ref, field))

    def test_led_reset_pulldown_open_is_rejected(self):
        nets = committed_board_nets("1.3")
        for ref, net in (("R_DATA_PD", "DATA_IN"), ("R_CLK_PD", "CLK_IN")):
            nets[net].remove(ref)
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertFalse(check.check(nets, "1.3"))
            nets[net].add(ref)

    def test_schematic_has_no_shorts_or_unconnected_pins(self):
        self.assertEqual(shorts.analyze(self.schematic)[0], [])
        self.assertEqual(dangling_pins(self.schematic), [])

    def test_bypass_caps_are_wired_directly_to_their_parent_pins(self):
        positions = pin_positions(self.schematic)
        _, wires, _ = shorts.geometry(self.schematic)
        neighbors = defaultdict(set)
        for a, b in wires:
            neighbors[a].add(b)
            neighbors[b].add(a)
        for cap, parent, pin in self.BYPASS_PINS:
            with self.subTest(cap=cap):
                pending = {positions[cap, "1"]}
                reached = set()
                while pending:
                    point = pending.pop()
                    reached.add(point)
                    pending.update(neighbors[point] - reached)
                self.assertIn(positions[parent, pin], reached)

    def test_connector_pad_swap_is_rejected(self):
        nets = committed_board_nets("1.3")
        nets["SYNC_P"].remove("J3B.1")
        nets["SYNC_P"].add("J3B.2")
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertFalse(check.check(nets, "1.3"))

    def test_fixed_parts_are_locked_and_clear_each_other_and_mounting_reservations(self):
        positions, bounds, courtyards = {}, {}, {}
        for ref, footprint in footprints_by_ref(self.board).items():
            if ref.startswith("H"):
                continue
            self.assertEqual(sexp.val(footprint, "locked"), ["yes"], ref)
            positions[ref] = footprint_pose(footprint)
            bounds[ref] = pcb.fp_bbox(footprint, graphic_layers=pcb.COURTYARD_LAYERS)
            courtyards[ref] = courtyard_box(footprint)
            self.assertIsNotNone(courtyards[ref], ref)
        self.assertEqual(pcb.keepout_clashes(positions, bounds, pcb.QUILTER_LENGTH), [])
        self.assertEqual(courtyard_overlaps(courtyards), [])

    def test_revision_13_requires_fixed_placement(self):
        with tempfile.TemporaryDirectory() as out:
            with self.assertRaisesRegex(SystemExit, "revision 1.3.*requires --unplaced"):
                pcb.main(revision="1.3", output_dir=out)
            self.assertEqual(list(Path(out).iterdir()), [])

    def test_revision_13_rejects_a_component_without_fixed_placement(self):
        ctx = pcb.generation_context("1.3", unplaced=True)
        components = {
            ref: pcb_model.Component(ref, libid, "", False)
            for ref, libid in ctx.layout.terminal_by_ref.items()
        }
        components["R_UNMAPPED"] = pcb_model.Component("R_UNMAPPED", "", "", False)
        footprint = footprints_by_ref(self.board)["C_IN"]
        with mock.patch.object(pcb, "embedded_footprint", return_value=footprint):
            with self.assertRaisesRegex(SystemExit, "fixed layout has no placement for: R_UNMAPPED"):
                pcb.place_components(ctx, SimpleNamespace(components=components))

    def test_prototype_cannot_be_exported_with_rev_11_bom(self):
        result = subprocess.run([sys.executable, str(GEN / "fab.py"), "--revision", "1.3"],
                                capture_output=True, text=True, check=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("fab.py exports rev 1.1 only", result.stderr)

    def test_prototype_cannot_receive_single_ended_si_score(self):
        with self.assertRaisesRegex(ValueError, "no validated differential-bus scoring model"):
            analyze_candidates.analyze(str(PROTOTYPE / "phantasm.kicad_pcb"))

    def test_board_id_has_large_legible_digits(self):
        assert_board_id_label(self, self.board, (20.0, 14.8))


@unittest.skipUnless(STOCK_SYMBOLS,
                     f"KiCad stock symbol libraries not found ({sexp.KICAD_SHARE})")
class LogicBlockPolicyTests(unittest.TestCase):
    def draw(self, revision, **changes):
        policy = replace(revision_policy.circuit_policy(revision), **changes)
        with mock.patch.dict(revision_policy.CIRCUIT_POLICIES, {revision: policy}):
            ctx = board.Circuit(board.B.Builder("fixture", revision=revision), revision)
            board.logic_block(ctx)
        return ctx.b

    def test_series_resistors_follow_the_channel_order(self):
        for revision in GENERATION_REVISIONS:
            for channels in (("DATA", "CLK"), ("CLK", "DATA")):
                with self.subTest(revision=revision, channels=channels):
                    drawn = self.draw(revision, channels=channels)
                    placed = {(s.ref, s.unit): s for s in drawn.symbols}
                    labels = {(text, at) for at, text, _, _ in drawn.labels}
                    for unit, output, net in ((1, "3", channels[0]), (2, "6", channels[1])):
                        driver = placed["U1", unit].pin(output)
                        resistor = placed[{"DATA": "R_D1", "CLK": "R_D2"}[net], 1]
                        near, far = sorted((resistor.pin("1"), resistor.pin("2")))
                        self.assertEqual(near[1], driver[1])
                        self.assertIn((f"{net}_SRC", driver), labels)
                        self.assertIn((net, (round(far[0] + 3.81, 4), far[1])), labels)

    def test_enable_net_name_reaches_every_logic_pin(self):
        original = [text for _, text, _, _ in self.draw("1.2").labels]
        renamed = [text for _, text, _, _ in self.draw("1.2", enable_net="RENAMED").labels]
        self.assertEqual(renamed, ["RENAMED" if text == "MASTER_EN" else text for text in original])


@unittest.skipUnless(GENERATES, GENERATES_REASON)
class RevisionGenerationTests(unittest.TestCase):
    PARITY_WARNINGS = {("lib_footprint_mismatch", "C_IN"): 1}

    @classmethod
    def setUpClass(cls):
        cls.directory = tempfile.TemporaryDirectory()
        cls.addClassCleanup(cls.directory.cleanup)
        cls.rev_12 = Path(cls.directory.name) / "1.2"
        cls.prototype = Path(cls.directory.name) / "1.3"
        cls.terminal_source = (GEN / "footprints"
                               / "TerminalBlock_GCT_TBC05-04-1-G-G.kicad_mod")
        cls.terminal_before = cls.terminal_source.read_bytes()
        generate(cls.rev_12, unplaced=True, revision="1.2")
        cls.before = {path: (cls.rev_12 / path).read_bytes() for path in GENERATED_PROJECT_FILES}
        generate(cls.prototype, unplaced=True, revision="1.3")
        generate(cls.rev_12, unplaced=True, revision="1.2")

    def test_four_pin_terminal_source_remains_pristine(self):
        self.assertEqual(self.terminal_source.read_bytes(), self.terminal_before)
        source = sexp.parse_one(self.terminal_before.decode("utf-8"))
        rectangle, = [shape for shape in F(source, "fp_rect")
                       if sexp.val(shape, "layer") == ["F.SilkS"]]
        stroke = float(sexp.val(F(rectangle, "stroke")[0], "width")[0])
        trimmed = copy.deepcopy(source)
        with mock.patch.dict(NEW_LAYOUT_RULES, min_silk_clearance=0.3):
            pcb.trim_terminal_silkscreen(trimmed, 3.43)
        starts = [float(sexp.val(line, "start")[0]) for line in F(trimmed, "fp_line")
                  if sexp.val(line, "layer") == ["F.SilkS"]]
        self.assertAlmostEqual(min(starts), 0.3 + stroke / 2 - 3.43)
        output = Path("phantasm.pretty") / self.terminal_source.name
        self.assertEqual((self.prototype / output).read_bytes(),
                         (PROTOTYPE / output).read_bytes())

    def test_prototype_passes_schematic_parity(self):
        with tempfile.TemporaryDirectory() as directory:
            project = Path(directory) / "1.3"
            shutil.copytree(self.prototype, project)
            board_path = project / "phantasm.kicad_pcb"
            refill_board(board_path)
            context = parity_context(board_path, self.PARITY_WARNINGS)
            self.assertEqual(fab.run_parity(str(project / "parity.json"), context=context),
                             len(fab.KNOWN_PARITY_ITEMS))

    def test_current_schematics_pass_real_erc(self):
        for revision in GENERATION_REVISIONS:
            with self.subTest(revision=revision), tempfile.TemporaryDirectory() as directory:
                project = Path(directory) / revision
                shutil.copytree(committed_project(revision), project,
                                ignore=shutil.ignore_patterns("routed", "candidates"))
                report = str(Path(directory) / "erc.json")
                context = replace(fab.default_context(), sch=str(project / "phantasm.kicad_sch"))
                self.assertEqual(fab.run_erc(report, context=context), 0)

    def test_inner_planes_pass_between_teensy_header_pads(self):
        for project in (self.rev_12, self.prototype):
            root = read(project / "phantasm.kicad_pcb")
            teensy = footprints_by_ref(root)["U_MCU"]
            rows = {}
            for pad in F(teensy, "pad"):
                x, y = map(float, sexp.val(pad, "at")[:2])
                rows.setdefault(y, []).append((x, float(sexp.val(pad, "size")[0])))
            planes = [zone for zone in F(root, "zone")
                      if sexp.val(zone, "layer") in (["In1.Cu"], ["In2.Cu"])]
            self.assertEqual(sorted(sexp.val(zone, "layer")[0] for zone in planes),
                             sorted(GROUND_PLANE_LAYERS), project.name)
            for zone in planes:
                clearance = float(sexp.val(F(zone, "connect_pads")[0], "clearance")[0])
                thickness = float(sexp.val(zone, "min_thickness")[0])
                for pads in rows.values():
                    pads.sort()
                    for (x0, width0), (x1, width1) in zip(pads, pads[1:]):
                        with self.subTest(revision=project.name, layer=sexp.val(zone, "layer")):
                            self.assertGreaterEqual(x1 - x0 - (width0 + width1) / 2
                                                    - 2 * clearance, thickness)

    def test_rev_12_output_is_byte_identical_after_revision_switch(self):
        for path in GENERATED_PROJECT_FILES:
            actual = (self.rev_12 / path).read_bytes()
            self.assertEqual(actual, self.before[path], path)
            self.assertEqual(actual, (committed_project("1.2") / path).read_bytes(), path)

    def test_prototype_schematic_exports_expected_pin_partition(self):
        root = export_netlist(kicad_cli(), str(self.prototype / "phantasm.kicad_sch"))
        self.assertEqual(check.netlist_revision(root), "1.3")
        self.assertTrue(check.check(check.netlist_nets(root), "1.3"))

    def test_rev_13_generation_reproduces_committed_project(self):
        for path in REV13_GENERATED_PROJECT_FILES:
            self.assertEqual((self.prototype / path).read_bytes(),
                             (PROTOTYPE / path).read_bytes(), path)


if __name__ == "__main__":
    unittest.main()
