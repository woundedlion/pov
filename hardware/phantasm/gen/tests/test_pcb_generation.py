"""Self-tests for the board generator.

Generating needs KiCad's stock symbol and footprint libraries plus a kicad-cli
on the pin for the netlist export; without them classes gated on GENERATES are
skipped.
"""
import contextlib
import io
import json
import math
import os
import runpy
import subprocess
import sys
import tempfile
import unittest
import unittest.mock as mock
from dataclasses import replace
from decimal import Decimal
from pathlib import Path

GEN = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(GEN))

import board_metadata   # noqa: E402
import check            # noqa: E402
import fab              # noqa: E402
import connectivity     # noqa: E402
import constraints  # noqa: E402
import pcb_footprints  # noqa: E402
import pcb_layouts  # noqa: E402
import pcb_model  # noqa: E402
import pcb_pack  # noqa: E402
import pcb              # noqa: E402
from revision_policy import DEFAULT_REVISION  # noqa: E402
import sexp             # noqa: E402
from committed_boards import committed_board  # noqa: E402
from kicad_env import (  # noqa: E402
    GENERATES, GENERATES_REASON, assert_board_id_label, board_nets,
    footprints_by_ref, generate, generate_schematic, pad_position, parity_context, read,
    refill_board, zone_polygon,
)
from courtyard_bounds import courtyard_box, courtyard_overlaps  # noqa: E402
from kicad_common import (  # noqa: E402
    F, export_netlist, footprint_pose, is_copper_pour, kicad_cli, rotate_point,
)

COMMITTED_PCB = committed_board()

LEGACY_CONNECTOR_FOOTPRINTS = {
    **{ref: "Connector_PinHeader_2.54mm:PinHeader_1x03_P2.54mm_Vertical"
       for ref in ("J2", "J3A", "J3B")},
    "J1": "Connector_PinHeader_2.54mm:PinHeader_1x02_P2.54mm_Vertical",
}


def assembly_exclusions(root):
    """{ref: sorted attr flags} for every footprint kept off the assembly."""
    excluded = {}
    for ref, footprint in footprints_by_ref(root).items():
        flags = [str(flag) for attr in F(footprint, "attr") for flag in attr[1:]]
        if "exclude_from_bom" in flags:
            excluded[ref] = sorted(flags)
    return excluded


class TerminalBodyChecks:
    def test_terminal_bodies_have_component_reservations(self):
        footprints = footprints_by_ref(self.root)
        for ref, count in (("J1", 2), ("J2", 3), ("J3A", 3), ("J3B", 3)):
            with self.subTest(ref=ref):
                fp = footprints[ref]
                name = f"TerminalBlock_GCT_TBC05-0{count}-1-G-G"
                self.assertEqual(str(fp[1]), f"phantasm:{name}")
                pads = F(fp, "pad")
                self.assertEqual([str(p[1]) for p in pads],
                                 [str(i + 1) for i in range(count)])
                for i, pad in enumerate(pads):
                    self.assertEqual([float(v) for v in sexp.val(pad, "at")[:2]],
                                     [0.0, i * 2.54])
                    self.assertEqual(float(sexp.val(pad, "drill")[0]), 1.3)
                reservation = (-3.75, -1.97, 3.75, (count - 1) * 2.54 + 1.97)
                self.assertEqual(pcb.fp_bbox(fp, graphic_layers=("F.CrtYd",)),
                                 reservation)
                zones = F(fp, "zone")
                expected_zones = 1 + count if self.unplaced else 1
                self.assertEqual(len(zones), expected_zones)
                zone = zones[0]
                self.assertEqual(sexp.val(zone, "layer"), ["F.Cu"])
                x0, y0, x1, y1 = reservation
                local_points = {(x0, y0), (x1, y0), (x1, y1), (x0, y1)}
                module = pcb_footprints.load_mod(f"phantasm:{name}")
                self.assertEqual(set(zone_polygon(F(module, "zone")[0])), local_points)
                x, y, angle = footprint_pose(fp)
                angle = math.radians(angle)
                placed_points = {
                    (round(x + px * math.cos(angle) + py * math.sin(angle), 6),
                     round(y - px * math.sin(angle) + py * math.cos(angle), 6))
                    for px, py in local_points}
                self.assertEqual(set(zone_polygon(zone)), placed_points)
                keepout = F(zone, "keepout")[0]
                self.assertEqual(sexp.val(keepout, "footprints"), ["not_allowed"])
                for item in ("tracks", "vias", "pads", "copperpour"):
                    self.assertEqual(sexp.val(keepout, item), ["allowed"])
                self.assertIn(ref, assembly_exclusions(self.root))

    def test_terminal_libraries_are_available_in_generated_project(self):
        for count in (2, 3):
            name = f"TerminalBlock_GCT_TBC05-0{count}-1-G-G"
            path = Path(self.out.name) / "phantasm.pretty" / f"{name}.kicad_mod"
            self.assertEqual(str(read(path)[1]), name)


class GeneratorCliTests(unittest.TestCase):
    def test_loaders_report_the_path_and_document_count(self):
        root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.enterContext(mock.patch.object(sexp, "KICAD_SHARE", str(root)))
        self.enterContext(mock.patch.object(pcb_footprints, "FOOTPRINT_SOURCE_DIR", str(root)))
        schematic = root / "sample.kicad_sch"
        for path, load, arg in (
            (root / "sample.kicad_sym", sexp.load_lib, "sample"),
            (root / "sample.kicad_mod", pcb_footprints.load_mod, "phantasm:sample"),
            (schematic, pcb_model.schematic_components, schematic),
        ):
            for source, count in (("", 0), ("(a) (b)", 2)):
                with self.subTest(path=path, count=count):
                    path.write_text(source, encoding="utf-8")
                    with self.assertRaisesRegex(ValueError, f"expected one document, found {count}") as error:
                        load(arg)
                    self.assertIn(str(path), str(error.exception))

    def test_missing_symbol_library_or_symbol_reports_the_override_or_file(self):
        with tempfile.TemporaryDirectory() as directory, \
                mock.patch("revision_policy.DEFAULT_OUT", directory), \
                mock.patch("revision_policy.DEFAULT_SCH", str(Path(directory) / "phantasm.kicad_sch")), \
                mock.patch.object(sexp, "_LIB_CACHE", {}), \
                mock.patch.object(sys, "argv", ["board.py"]):
            stale = Path(directory) / "stale"
            stale.mkdir()
            (stale / "power.kicad_sym").write_text("(kicad_symbol_lib)", encoding="utf-8")
            for path, message in ((Path(directory) / "missing", "KICAD_SYMBOL_DIR"),
                                  (Path(directory), r"\.kicad_sym"),
                                  (stale, r"power:\S+ not found in .*stale")):
                with self.subTest(path=path), mock.patch.object(sexp, "KICAD_SHARE", str(path)), \
                        self.assertRaisesRegex(SystemExit, "^ERROR .*" + message):
                    runpy.run_path(str(GEN / "board.py"), run_name="__main__")

    @unittest.skipUnless(GENERATES, GENERATES_REASON)
    def test_missing_footprint_library_reports_the_override_or_file(self):
        with tempfile.TemporaryDirectory() as directory, \
                mock.patch.object(pcb.schematic_generator, "OUT", directory), \
                mock.patch.object(sys, "argv", ["pcb.py", "--unplaced"]):
            for path, message in ((Path(directory) / "missing", "KICAD_FOOTPRINT_DIR"),
                                  (Path(directory), r"\.kicad_mod")):
                with self.subTest(path=path), mock.patch.object(pcb_footprints, "FP_DIR", str(path)), \
                        self.assertRaisesRegex(SystemExit, "^ERROR .*" + message):
                    runpy.run_path(str(GEN / "pcb.py"), run_name="__main__")


class OverwriteProtectionTests(unittest.TestCase):
    def test_existing_board_is_preserved_without_kicad(self):
        for unplaced in (False, True):
            with self.subTest(unplaced=unplaced), tempfile.TemporaryDirectory() as directory:
                target = Path(directory) / (pcb.UNPLACED_FILE if unplaced else pcb.DRAFT_FILE)
                target.parent.mkdir(parents=True, exist_ok=True)
                target.write_bytes(b"existing routed board\n")
                with mock.patch.object(pcb.schematic_generator, "OUT", directory), \
                        mock.patch.object(pcb, "kicad_cli", side_effect=AssertionError("KiCad called")):
                    with self.assertRaisesRegex(SystemExit, "refusing to overwrite"):
                        pcb.main(unplaced=unplaced)
                self.assertEqual(target.read_bytes(), b"existing routed board\n")

    @unittest.skipUnless(GENERATES, GENERATES_REASON)
    def test_malformed_project_preserves_existing_outputs(self):
        with tempfile.TemporaryDirectory() as directory:
            generate_schematic(directory)
            root = Path(directory)
            board_path = root / pcb.UNPLACED_FILE
            footprint = root / "phantasm.pretty" / "Teensy4.0.kicad_mod"
            footprint.parent.mkdir()
            original = {
                board_path: b"existing board\n",
                board_path.with_suffix(".kicad_pro"): b"{",
                footprint: b"existing footprint\n",
            }
            for path, data in original.items():
                path.write_bytes(data)
            with self.assertRaises(json.JSONDecodeError):
                pcb.main(unplaced=True, force=True, force_teensy_library=True,
                         output_dir=directory)
            for path, data in original.items():
                self.assertEqual(path.read_bytes(), data, str(path))
            self.assertFalse((root / "fp-lib-table").exists())


class TerminalFootprintTests(unittest.TestCase):
    def test_terminal_library_follows_first_use_in_layout(self):
        layout = replace(pcb_layouts.REVISION_LAYOUTS["1.2"], terminal_by_ref={
            "J1": "Fixture:B", "J2": "Fixture:A", "J3": "Fixture:B",
        })
        self.assertEqual(layout.terminal_libids, ("Fixture:B", "Fixture:A"))

    def test_teensy_model_is_copied_from_generator_sources(self):
        with tempfile.TemporaryDirectory() as directory:
            pretty = Path(directory) / "phantasm.pretty"
            ctx = pcb.generation_context("1.3", output_dir=directory)
            pcb.write_footprint_library(ctx, pretty, pretty / "Teensy4.0.kicad_mod", "", "")
            source = GEN / "footprints" / "Teensy4.0.wrl"
            self.assertEqual((pretty / source.name).read_bytes(), source.read_bytes())

    def test_stock_library_discovery_reports_the_override_and_keeps_local_loading(self):
        with tempfile.TemporaryDirectory() as directory:
            stock = Path(directory) / "stock"
            library = stock / "Fixture.pretty"
            library.mkdir(parents=True)
            (library / "sample.kicad_mod").write_text('(footprint "sample")', encoding="utf-8")
            local = Path(directory) / "local"
            local.mkdir()
            (local / "custom.kicad_mod").write_text('(footprint "custom")', encoding="utf-8")
            with mock.patch.object(pcb_footprints, "_MOD_CACHE", {}), \
                    mock.patch.object(pcb_footprints, "FP_DIR", str(stock)), \
                    mock.patch.object(pcb_footprints, "FOOTPRINT_SOURCE_DIR", str(local)):
                self.assertEqual(str(pcb_footprints.load_mod("Fixture:sample")[1]), "sample")
                with mock.patch.object(pcb_footprints, "FP_DIR", str(stock / "missing")):
                    with self.assertRaisesRegex(RuntimeError, "KICAD_FOOTPRINT_DIR") as caught:
                        pcb_footprints.load_mod("Fixture:sample")
                    for pattern in sexp.kicad_data_dir_patterns("footprints"):
                        self.assertIn(pattern, str(caught.exception))
                    self.assertEqual(str(pcb_footprints.load_mod("phantasm:custom")[1]), "custom")

    def test_terminal_keepout_rotates_and_moves_with_footprint(self):
        local_points = [(-3.75, -1.97), (3.75, -1.97), (3.75, 4.51), (-3.75, 4.51)]
        transforms = {0: lambda x, y: (x, y), 90: lambda x, y: (y, -x),
                      180: lambda x, y: (-x, -y), 270: lambda x, y: (-y, x)}
        ctx = pcb.generation_context("1.2")
        for angle, transform in transforms.items():
            with self.subTest(angle=angle):
                fp = pcb_footprints.embed(pcb_model.TERMINAL_LIBIDS[0], "J1", "power", 20, 30,
                                          angle, {}, {"": 0}, ctx=ctx)
                expected = {(round(20 + x, 6), round(30 + y, 6))
                            for x, y in map(lambda point: transform(*point), local_points)}
                self.assertEqual(set(zone_polygon(F(fp, "zone")[0])), expected)

    def test_footprint_text_angles_rotate_with_footprint(self):
        def text_angles(node):
            return {(text[0], str(text[1] if text[0] == "property" else text[2])):
                    float(at[3]) if len(at) > 3 else 0.0
                    for text in F(node, "property") + F(node, "fp_text")
                    for at in F(text, "at")}

        libid = pcb_model.TERMINAL_LIBIDS[0]
        ctx = pcb.generation_context("1.2")
        local = text_angles(pcb.embedded_footprint("J1", libid, ctx))
        self.assertIn(("fp_text", "+"), local)
        for angle in (0, 90, 180, 270):
            with self.subTest(angle=angle):
                placed = text_angles(pcb_footprints.embed(libid, "J1", "power", 20, 30,
                                                          angle, {}, {"": 0}, ctx=ctx))
                self.assertEqual({key: placed[key] for key in local},
                                 {key: (value + angle) % 360 for key, value in local.items()})

    def test_revision_13_rejects_legacy_connector_footprints(self):
        ctx = pcb.generation_context("1.3")
        comps = {ref: pcb_model.Component(ref, ctx.layout.terminal_by_ref[ref], "", False)
                 for ref in pcb_layouts.TERMINAL_EDGE_PLACEMENTS_1_3}
        self.assertEqual(pcb_layouts.fixed_placements(comps, ctx), pcb_layouts.TERMINAL_EDGE_PLACEMENTS_1_3)
        comps = {ref: pcb_model.Component(ref, LEGACY_CONNECTOR_FOOTPRINTS[ref], "", False)
                 for ref in pcb_layouts.TERMINAL_EDGE_PLACEMENTS_1_3}
        self.assertFalse(pcb_layouts.TERMINAL_EDGE_PLACEMENTS_1_3.keys() &
                         pcb_layouts.fixed_placements(comps, ctx).keys())


@unittest.skipUnless(GENERATES, GENERATES_REASON)
class GeneratedBoardTests(TerminalBodyChecks, unittest.TestCase):
    """The placed draft `pcb.py` emits by default."""

    unplaced = False

    @classmethod
    def setUpClass(cls):
        cls.out = tempfile.TemporaryDirectory()
        cls.addClassCleanup(cls.out.cleanup)
        cls.path = generate(cls.out.name)
        cls.root = read(cls.path)
        cls.metadata = board_metadata.load_board(Path(cls.path))
        cls.length = float(cls.metadata.width_mm)

    def test_placed_draft_preserves_the_quilter_board_and_rules(self):
        with tempfile.TemporaryDirectory() as directory:
            upload = Path(generate(directory, unplaced=True))
            project = upload.with_suffix(".kicad_pro")
            libraries = sorted((Path(directory) / "phantasm.pretty").glob("TerminalBlock*.kicad_mod"))
            original = {path: path.read_bytes() for path in (upload, project, *libraries)}
            draft = Path(generate(directory))
            self.assertNotEqual(draft, upload)
            self.assertEqual(draft.name, "phantasm-draft.kicad_pcb")
            for path, data in original.items():
                self.assertEqual(path.read_bytes(), data)
            self.assertEqual(json.loads(project.read_text())["text_variables"]["PHANTASM_LAYOUT"], "unplaced")
            draft_project = json.loads(draft.with_suffix(".kicad_pro").read_text())
            self.assertEqual(draft_project["text_variables"]["PHANTASM_LAYOUT"], "placed")

    def test_drc_rejects_a_component_under_the_terminal_body(self):
        root = read(self.path)
        footprints = footprints_by_ref(root)
        terminal = footprints["J1"]
        resistor = footprints["R_MEN"]
        x, y = map(float, sexp.val(terminal, "at")[:2])
        at = F(resistor, "at")[0]
        at[1:] = [x + 2.0, y + 1.27, 0]
        board_path = Path(self.out.name) / "blocked.kicad_pcb"
        report_path = Path(self.out.name) / "blocked-drc.json"
        board_path.write_text(sexp.dumps(root), encoding="utf-8")
        result = subprocess.run(
            [kicad_cli(), "pcb", "drc", "--format", "json", "-o",
             str(report_path), str(board_path)], capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        report = json.loads(report_path.read_text(encoding="utf-8"))
        resistor_uuid = str(sexp.val(resistor, "uuid")[0])
        self.assertTrue(any(
            violation["type"] == "items_not_allowed" and
            any(item["uuid"] == resistor_uuid for item in violation["items"])
            for violation in report["violations"]), report["violations"])

    def test_generated_pair_passes_parity_until_terminal_pad_is_resized(self):
        with tempfile.TemporaryDirectory() as directory:
            board_path = generate(directory, unplaced=True)
            refill_board(board_path)
            context = parity_context(board_path, pcb_model.GENERATED_LAND_DEVIATIONS)
            report = str(Path(directory) / "parity.json")
            self.assertEqual(fab.run_parity(report, context=context), len(fab.KNOWN_PARITY_ITEMS))

            root = read(board_path)
            terminal = footprints_by_ref(root)["J1"]
            pad = next(pad for pad in F(terminal, "pad") if str(pad[1]) == "1")
            F(pad, "size")[0][1:] = [1.0, 1.0]
            Path(board_path).write_text(sexp.dumps(root), encoding="utf-8")
            with self.assertRaisesRegex(fab.SchematicParityError, "lib_footprint_mismatch: J1"):
                fab.run_parity(report, context=context)

    def test_refused_library_overwrite_preserves_existing_board(self):
        with tempfile.TemporaryDirectory() as directory:
            board = Path(generate(directory))
            board.write_bytes(b"routed board source of truth\r\n")
            library = Path(directory) / "phantasm.pretty" / "Teensy4.0.kicad_mod"
            library.write_bytes(b"hand-maintained footprint\n")
            before = board.read_bytes()
            with mock.patch.object(pcb.schematic_generator, "OUT", directory), \
                    mock.patch.object(pcb.schematic_generator, "SCH", str(Path(directory) / "phantasm.kicad_sch")), \
                    contextlib.redirect_stdout(io.StringIO()):
                with self.assertRaises(SystemExit):
                    pcb.main(force=True)
            self.assertEqual(board.read_bytes(), before)
            self.assertEqual(library.read_bytes(), b"hand-maintained footprint\n")

    def test_writes_the_board_and_the_teensy_library(self):
        for name in (pcb.DRAFT_FILE, "fp-lib-table",
                     os.path.join("phantasm.pretty", "Teensy4.0.kicad_mod")):
            with self.subTest(artifact=name):
                self.assertTrue(
                    os.path.exists(os.path.join(self.out.name, name)), name)

    def test_the_teensy_library_parses_as_a_footprint(self):
        module = read(os.path.join(self.out.name, "phantasm.pretty",
                                   "Teensy4.0.kicad_mod"))
        self.assertEqual(str(module[0]), "footprint")
        self.assertEqual(str(module[1]), "Teensy4.0")

    def test_emits_the_declared_stackup(self):
        self.assertEqual(self.metadata.height_mm, Decimal(str(pcb.PCB_W)))
        self.assertEqual(self.metadata.thickness_mm, Decimal("1.6"))
        self.assertEqual(self.metadata.copper_layers, pcb_model.copper_layer_names())
        self.assertEqual(self.metadata.copper_finish, "ENIG")

    def test_the_draft_carries_no_routing(self):
        self.assertEqual(self.metadata.track_segments, 0)
        self.assertEqual(self.metadata.vias, 0)

    def test_sync_transmit_is_isolated_and_pulled_low_on_every_board(self):
        nets = board_nets(self.root)
        self.assertEqual(nets["FRAME_SYNC"], {"U_MCU.3", "R1", "R2", "C_SYNC"})
        self.assertEqual(nets["SYNC_TX"], {"U_MCU.4", "U1.9", "R_TX"})
        self.assertIn("R_TX", nets["GND"])
        self.assertEqual(nets["MASTER_EN"], check.EXPECT_REV_1_2["MASTER_EN"])
        resistor = footprints_by_ref(self.root)["R_TX"]
        self.assertIn(["property", "Value", "10k"],
                      [p[:3] for p in F(resistor, "property")])
        self.assertNotIn("R_TX", assembly_exclusions(self.root))

    def test_generated_assembly_has_all_revision_parts(self):
        root = export_netlist(kicad_cli(), str(Path(self.out.name) / "phantasm.kicad_sch"))
        revision = check.netlist_revision(root)
        self.assertEqual(fab.validate_netlist_spec(root, revision), len(check.EXPECT_REV_1_2))
        components = fab.parse_components(root)
        fab.validate_assembled_refs(
            [ref for ref, component in components.items() if fab.is_assembled(component)],
            DEFAULT_REVISION)

    def test_old_schematic_cannot_be_stamped_with_the_new_revision(self):
        with tempfile.TemporaryDirectory() as directory, \
                mock.patch.object(pcb.schematic_generator, "OUT", directory), \
                mock.patch.object(pcb.schematic_generator, "SCH", str(COMMITTED_PCB.with_suffix(".kicad_sch"))):
            with self.assertRaisesRegex(SystemExit, "regenerate the schematic first"):
                pcb.main()

    def test_places_every_footprint_on_the_front(self):
        self.assertEqual(self.metadata.footprint_sides[1], ("B.Cu", 0))
        self.assertGreater(self.metadata.footprint_sides[0][1], 0)

    def test_every_padded_net_resolves_to_a_declaration(self):
        _, pads = connectivity.board_copper(self.root)
        names = {str(net[2]).lstrip("/") for net in F(self.root, "net") if len(net) > 2}
        self.assertTrue(pads)
        self.assertEqual(sorted(pads.keys() - names), [])

    def test_net_ids_are_unique_and_dense(self):
        ids = [int(node[1]) for node in F(self.root, "net")]
        self.assertEqual(sorted(ids), list(range(len(ids))))

    def test_pours_both_inner_reference_planes(self):
        self.assertEqual(self.metadata.copper_pours,
                         len(constraints.GROUND_PLANE_LAYERS))
        self.assertEqual(
            self.metadata.pour_layers,
            tuple((layer, 1) for layer in constraints.GROUND_PLANE_LAYERS))
        outline = [(0.0, 0.0), (self.length, 0.0),
                   (self.length, pcb.PCB_W), (0.0, pcb.PCB_W)]
        for zone in F(self.root, "zone"):
            if is_copper_pour(zone):
                with self.subTest(zone=str(sexp.val(zone, "name")[0])):
                    self.assertEqual(str(sexp.val(zone, "net_name")[0]),
                                     constraints.GROUND_NET)
                    self.assertEqual(zone_polygon(zone), outline)

    def test_reserves_a_rule_area_at_every_mounting_hole(self):
        expected = pcb_pack.keepout_rects(self.length)
        self.assertEqual(self.metadata.rule_areas, len(expected))
        self.assertEqual(
            self.metadata.rule_area_layers,
            tuple((layer, len(expected)) for layer in pcb_model.copper_layer_names()))
        found = {}
        for zone in F(self.root, "zone"):
            if is_copper_pour(zone):
                continue
            xs = [x for x, _ in zone_polygon(zone)]
            ys = [y for _, y in zone_polygon(zone)]
            found[str(sexp.val(zone, "name")[0]).split()[0]] = (
                min(xs), min(ys), max(xs), max(ys))
        for ref, rect in expected.items():
            with self.subTest(hole=ref):
                self.assertEqual(
                    tuple(round(value, 3) for value in found[ref]),
                    tuple(round(value, 3) for value in rect))

    def test_back_silkscreen_marks_the_required_teensy_power_cut(self):
        labels = [node for node in F(self.root, "gr_text")
                  if str(node[1]) == "CUT TEENSY VIN-VUSB"]
        self.assertEqual(len(labels), 1)
        self.assertEqual(str(sexp.val(labels[0], "layer")[0]), "B.SilkS")

    def test_stamps_the_revision_on_the_back_silkscreen(self):
        texts = [str(node[1]) for node in F(self.root, "gr_text")
                 if str(sexp.val(node, "layer")[0]) == "B.SilkS"]
        self.assertIn(pcb_model.silk_revision(DEFAULT_REVISION), texts)

    def test_board_id_has_large_legible_digits(self):
        assert_board_id_label(self, self.root, (None, 14.8))

    def test_reproduces_the_routed_board_assembly_exclusions(self):
        expected = assembly_exclusions(read(COMMITTED_PCB))
        del expected["J4"]
        self.assertEqual(assembly_exclusions(self.root), expected)

    def test_stamps_the_revision_in_the_title_block(self):
        blocks = F(self.root, "title_block")
        self.assertEqual(len(blocks), 1)
        self.assertEqual(str(sexp.val(blocks[0], "rev")[0]), DEFAULT_REVISION)

    def test_no_two_courtyards_overlap(self):
        boxes = {}
        for ref, footprint in footprints_by_ref(self.root).items():
            box = courtyard_box(footprint)
            self.assertIsNotNone(box, ref)
            boxes[ref] = box
        self.assertEqual(courtyard_overlaps(boxes), [])


class TerminalEdgePlacementChecks:
    def locked_front_track_length(self, footprints, ref, pad_number):
        net_id = sexp.val(next(pad for pad in F(footprints[ref], "pad")
                              if pad[1] == pad_number), "net")[0]
        tracks = [track for track in F(self.root, "segment")
                  if sexp.val(track, "net") == [net_id]]
        self.assertTrue(tracks)
        length = 0.0
        for track in tracks:
            self.assertEqual(sexp.val(track, "locked"), ["yes"])
            self.assertEqual(sexp.val(track, "layer"), ["F.Cu"])
            a = tuple(map(float, sexp.val(track, "start")))
            b = tuple(map(float, sexp.val(track, "end")))
            length += math.dist(a, b)
        return length

    def test_vin_bypass_has_a_direct_locked_connection(self):
        footprints = footprints_by_ref(self.root)
        self.assertLess(self.locked_front_track_length(footprints, "C_DEC1", "1"), 3.0)
        groups = connectivity.opens(self.root)["+5V_LOGIC"]
        self.assertTrue(any({("C_DEC1", "1"), ("U_MCU", "VIN")} <= set(group)
                            for group in groups), groups)

    def test_receive_filter_is_locked_and_prerouted_at_d3(self):
        footprints = footprints_by_ref(self.root)
        for ref in ("R1", "R2", "C_SYNC"):
            self.assertEqual(sexp.val(footprints[ref], "locked"), ["yes"], ref)
        self.assertNotIn("FRAME_SYNC", connectivity.opens(self.root))
        self.assertLess(self.locked_front_track_length(footprints, "C_SYNC", "1"), 10.0)

    def test_local_ground_returns_have_distinct_locked_vias(self):
        footprints = footprints_by_ref(self.root)
        ground = next(net[1] for net in F(self.root, "net")
                      if len(net) > 2 and net[2] == constraints.GROUND_NET)

        def locked_ground(item):
            return (sexp.val(item, "net") == [ground] and
                    sexp.val(item, "locked") == ["yes"])

        def point(xy):
            return tuple(round(float(value), 6) for value in xy)

        vias = {point(sexp.val(via, "at")) for via in F(self.root, "via")
                if locked_ground(via) and "F.Cu" in sexp.val(via, "layers")}
        neighbors = {}
        for track in F(self.root, "segment"):
            if locked_ground(track) and sexp.val(track, "layer") == ["F.Cu"]:
                a = point(sexp.val(track, "start"))
                b = point(sexp.val(track, "end"))
                neighbors.setdefault(a, set()).add(b)
                neighbors.setdefault(b, set()).add(a)

        used = set()
        for ref in ("C_DEC1", "C_SYNC", "R2"):
            footprint = footprints[ref]
            pads = [pad for pad in F(footprint, "pad")
                    if sexp.val(pad, "net")[:1] == [ground]]
            self.assertEqual(len(pads), 1, ref)
            pending = {point(pad_position(footprint, str(pads[0][1])))}
            reached = set()
            while pending:
                here = pending.pop()
                reached.add(here)
                pending.update(neighbors.get(here, set()) - reached)
            local = vias & reached
            self.assertEqual(len(local), 1, ref)
            self.assertTrue(used.isdisjoint(local), ref)
            used.update(local)

    def test_locked_decouplers_are_within_three_mm_of_supply_pins(self):
        footprints = footprints_by_ref(self.root)

        for cap, parent, pin in (("C_DEC1", "U_MCU", "VIN"), ("C_DEC2", "U1", "14")):
            with self.subTest(cap=cap):
                self.assertEqual(sexp.val(footprints[cap], "locked"), ["yes"])
                self.assertEqual(sexp.val(footprints[cap], "layer"),
                                 sexp.val(footprints[parent], "layer"))
                self.assertLess(math.dist(pad_position(footprints[cap], "1"),
                                          pad_position(footprints[parent], pin)), 3.0)

    def test_debug_header_and_serial_connection_are_absent(self):
        footprints = footprints_by_ref(self.root)
        self.assertNotIn("J4", footprints)
        nets = {sexp.val(pad, "net")[-1]
                for fp in footprints.values() for pad in F(fp, "pad")
                if sexp.val(pad, "net")}
        self.assertNotIn("/SERIAL1_TX", nets)
        tx = next(pad for pad in F(footprints["U_MCU"], "pad") if pad[1] == "1")
        tx_net = sexp.val(tx, "net")[-1]
        self.assertTrue(tx_net.startswith("unconnected-"), tx_net)
        self.assertEqual(sum(sexp.val(pad, "net", [""])[-1] == tx_net
                             for fp in footprints.values() for pad in F(fp, "pad")), 1)

    def test_connectors_are_locked_inside_the_outline(self):
        footprints = footprints_by_ref(self.root)
        edge = F(self.root, "gr_rect")[0]
        length, width = map(float, sexp.val(edge, "end"))
        self.assertEqual((length, width), (58.28, 32.0))
        for ref in ("J1", "J2", "J3A", "J3B"):
            with self.subTest(ref=ref):
                fp = footprints[ref]
                self.assertEqual(sexp.val(fp, "locked"), ["yes"])
                x, y, angle = footprint_pose(fp)
                self.assertEqual(angle, 0 if ref == "J1" else 270)
                for pad in F(fp, "pad"):
                    px, py = pad_position(fp, str(pad[1]))
                    self.assertTrue(0 < px < length and 0 < py < width)
                body = pcb.fp_bbox(fp, graphic_layers=("F.Fab",))
                self.assertGreaterEqual((x if ref == "J1" else y) + body[0], 0)
                for line in F(fp, "fp_line"):
                    if sexp.val(line, "layer") == ["F.SilkS"]:
                        stroke = float(sexp.val(F(line, "stroke")[0], "width")[0])
                        for endpoint in ("start", "end"):
                            self.assertGreaterEqual(
                                (x if ref == "J1" else y) + float(sexp.val(line, endpoint)[0]) - stroke / 2,
                                constraints.NEW_LAYOUT_RULES["min_silk_clearance"] - 1e-6)

    def test_mounting_centers_match_the_routed_revision(self):
        routed = {ref: sexp.val(fp, "at")[:2] for ref, fp in footprints_by_ref(read(COMMITTED_PCB)).items()}
        current = {ref: sexp.val(fp, "at")[:2] for ref, fp in footprints_by_ref(self.root).items()}
        for ref in ("H1", "H2", "H3", "H4"):
            self.assertEqual(list(map(float, current[ref])),
                             list(map(float, routed[ref])), ref)

    def test_terminal_body_and_wire_access_keepouts_are_clear(self):
        footprints = footprints_by_ref(self.root)
        boxes = {ref: courtyard_box(fp) for ref, fp in footprints.items()}
        for ref in ("J1", "J2", "J3A", "J3B"):
            zones = {sexp.val(zone, "name")[0]: zone
                     for zone in F(footprints[ref], "zone")}
            self.assertIn("Terminal body and assembly clearance", zones)
            for pad in F(footprints[ref], "pad"):
                pin = str(pad[1])
                key = f"Terminal wire access pin {pin}"
                self.assertIn(key, zones)
                points = zone_polygon(zones[key])
                axis = int(ref != "J1")
                self.assertLess(min(point[axis] for point in points), 0)
                self.assertGreater(max(point[axis] for point in points), 0)
                self.assertAlmostEqual(sum(point[1 - axis] for point in points) / len(points),
                                       pad_position(footprints[ref], pin)[1 - axis])
            for zone in zones.values():
                self.assertEqual(sexp.val(F(zone, "keepout")[0], "footprints"),
                                 ["not_allowed"])
                points = zone_polygon(zone)
                xs, ys = zip(*points)
                area = (min(xs), min(ys), max(xs), max(ys))
                for other, box in boxes.items():
                    if other != ref and box is not None:
                        self.assertFalse(pcb_pack.boxes_overlap(area, box),
                                         f"{ref} access / {other}")


def silk_text_box(node):
    """Estimated extent of a centred `gr_text`, as (min x, min y, max x, max y)."""
    x, y, angle = (float(v) for v in sexp.val(node, "at"))
    effects = F(node, "effects")[0]
    font = F(effects, "font")[0]
    assert set(sexp.val(effects, "justify", [])) <= {"mirror"}
    height, width = (float(v) for v in sexp.val(font, "size"))
    stroke = float(sexp.val(font, "thickness")[0])
    half_x = len(str(node[1])) * width * 0.6 + stroke / 2
    half_y = (height + stroke) / 2
    if angle % 180 == 90:
        half_x, half_y = half_y, half_x
    return x - half_x, y - half_y, x + half_x, y + half_y


class CommittedTerminalEdgeTests(TerminalEdgePlacementChecks, unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.root = read(committed_board("1.2"))

    def test_silk_text_clears_mounting_reservations(self):
        for revision in pcb.GENERATION_REVISIONS:
            board_path = committed_board(revision)
            root = read(board_path)
            checked = 0
            for node in F(root, 'gr_text'):
                if str(sexp.val(node, 'layer')[0]) not in {'F.SilkS', 'B.SilkS'}:
                    continue
                checked += 1
                box = silk_text_box(node)
                for ref, reservation in pcb_pack.mounting_reserve_rects(pcb.QUILTER_LENGTH).items():
                    with self.subTest(revision=revision, label=str(node[1]), hole=ref):
                        self.assertFalse(pcb_pack.boxes_overlap(box, reservation))
            self.assertGreater(checked, 0, f"rev {revision} has no silk labels")

    def test_terminal_pin_legends_are_visible_and_readable(self):
        for revision in ("1.2", "1.3"):
            root = read(committed_board(revision))
            footprints = footprints_by_ref(root)
            marks = [(str(node[1]), node) for node in F(root, "gr_text")]
            for ref, labels in (("J1", "+-"), ("J2", "DGC"),
                                ("J3A", "SGH" if revision == "1.2" else "ABGH"),
                                ("J3B", "SGH" if revision == "1.2" else "ABGH")):
                x, y, rotation = footprint_pose(footprints[ref])
                for pin, label in enumerate(labels):
                    dx, dy = rotate_point((2.2, pin * 2.54), rotation)
                    hits = [node for text, node in marks if text == label
                            and math.dist(tuple(map(float, sexp.val(node, "at")[:2])), (x + dx, y + dy)) < 1e-6]
                    with self.subTest(revision=revision, ref=ref, pin=pin, label=label):
                        self.assertEqual(len(hits), 1)
                        node = hits[0]
                        self.assertEqual(sexp.val(node, "layer"), ["B.SilkS"])
                        self.assertEqual(float(sexp.val(node, "at")[2]), 0)
                        self.assertEqual(sexp.val(F(node, "effects")[0], "justify"), ["mirror"])


@unittest.skipUnless(GENERATES, GENERATES_REASON)
class UnplacedBoardTests(TerminalBodyChecks, TerminalEdgePlacementChecks, unittest.TestCase):
    """The autoplacer upload `pcb.py --unplaced` emits."""

    unplaced = True

    @classmethod
    def setUpClass(cls):
        cls.out = tempfile.TemporaryDirectory()
        cls.addClassCleanup(cls.out.cleanup)
        cls.root = read(generate(cls.out.name, unplaced=True))

    def test_locks_the_mechanical_placements(self):
        placed = {}
        comps = {}
        locked = set()
        for ref, footprint in footprints_by_ref(self.root).items():
            comps[ref] = pcb_model.Component(ref, str(footprint[1]), "", False)
            if sexp.val(footprint, "locked", []) == ["yes"]:
                locked.add(ref)
            placed[ref] = footprint_pose(footprint)
        fixed = pcb_layouts.fixed_placements(comps, pcb.generation_context("1.2"))
        self.assertEqual(locked - {"H1", "H2", "H3", "H4"}, set(fixed))
        for ref, (x, y, rot) in fixed.items():
            with self.subTest(ref=ref):
                self.assertEqual(placed[ref], (float(x), float(y), float(rot)))
        for ref in placed.keys() - locked:
            with self.subTest(staged=ref):
                self.assertGreater(placed[ref][1], pcb.PCB_W)

    def test_labels_the_id_straps_and_terminal_blocks_on_the_back_silkscreen(self):
        texts = {str(node[1]) for node in F(self.root, "gr_text")
                 if sexp.val(node, "layer") == ["B.SilkS"]}
        self.assertLessEqual({"ID0", "ID1", "ID2", "SHLD", "SYNC IN", "SYNC OUT", "LED OUT"}, texts)


@unittest.skipUnless(GENERATES, GENERATES_REASON)
class ConnectorEdgePlacementGateTests(unittest.TestCase):
    """Connector placement and footprint gates."""

    def test_missing_connector_placement_is_rejected(self):
        fixed_placements = pcb_layouts.fixed_placements

        def without_led(comps, ctx=None):
            fixed = fixed_placements(comps, ctx)
            fixed.pop("J2")
            return fixed

        out = self.enterContext(tempfile.TemporaryDirectory())
        with mock.patch.object(pcb_layouts, "fixed_placements", without_led), \
                self.assertRaisesRegex(SystemExit, "connectors require verified edge placements: J2"):
            generate(out, unplaced=True)

    def test_legacy_connector_coordinates_are_rejected(self):
        fixed_placements = pcb_layouts.fixed_placements

        def legacy_led(comps, ctx=None):
            fixed = fixed_placements(comps, ctx)
            fixed["J2"] = footprint_pose(footprints_by_ref(read(COMMITTED_PCB))["J2"])
            return fixed

        out = self.enterContext(tempfile.TemporaryDirectory())
        with mock.patch.object(pcb_layouts, "fixed_placements", legacy_led), \
                self.assertRaisesRegex(SystemExit, "connectors require verified edge placements: J2"):
            generate(out, unplaced=True)

    def test_legacy_connector_footprints_are_rejected(self):
        components = pcb_model.schematic_components

        def legacy_led(schematic):
            return [part._replace(footprint=LEGACY_CONNECTOR_FOOTPRINTS["J2"]) if part.ref == "J2" else part
                    for part in components(schematic)]

        out = self.enterContext(tempfile.TemporaryDirectory())
        with mock.patch.object(pcb_model, "schematic_components", legacy_led), \
                self.assertRaisesRegex(SystemExit, "connectors require verified edge placements: J2"):
            generate(out, unplaced=True)

@unittest.skipUnless(GENERATES, GENERATES_REASON)
class OrphanPadTests(unittest.TestCase):
    """A netlist pin must have a matching pad."""

    def test_a_netlist_pin_with_no_pad_is_refused(self):
        build_nets = pcb_model.build_nets

        def with_a_ghost_pin(nlroot):
            pad_net, netid = build_nets(nlroot)
            return pad_net | {("U_MCU", "999"): constraints.GROUND_NET}, netid

        out = self.enterContext(tempfile.TemporaryDirectory())
        with mock.patch.object(pcb_model, "build_nets", with_a_ghost_pin), \
                self.assertRaises(SystemExit) as caught:
            generate(out)
        self.assertIn("U_MCU.999", str(caught.exception))


if __name__ == "__main__":
    unittest.main()
