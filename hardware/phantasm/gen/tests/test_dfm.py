"""Mask export regressions and placement constraints for regenerated projects."""
import contextlib
import io
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

GEN = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(GEN))

import board  # noqa: E402
import fab  # noqa: E402
import pcb_layouts  # noqa: E402
import pcb_model  # noqa: E402
import sexp  # noqa: E402
from kicad_common import F, kicad_cli  # noqa: E402
from kicad_env import GENERATES, GENERATES_REASON, generate, read  # noqa: E402


MASK_BOARD = """(kicad_pcb
    (title_block (rev "1.1"))
    (setup
        (pad_to_mask_clearance 0)
        (solder_mask_min_width 0.1)
        (allow_soldermask_bridges_in_footprints no)
        (tenting (front yes) (back yes)))
    (via (at 1 2) (size 0.45) (drill 0.2) (layers "F.Cu" "B.Cu")))"""


class SolderMaskTests(unittest.TestCase):
    def check(self, text):
        fab.validate_solder_mask("fixture.kicad_pcb", board=sexp.parse_one(text))

    def test_corrected_board_and_inherited_via_tenting_pass(self):
        self.check(MASK_BOARD)
        fab.validate_solder_mask(fab.PCB)

    def test_requires_zero_pad_mask_expansion(self):
        for expansion in ("0.01", "-0.01", "nan", ""):
            with self.subTest(expansion=expansion):
                replacement = f"(pad_to_mask_clearance {expansion})" if expansion else ""
                with self.assertRaisesRegex(fab.SolderMaskError, "pad solder mask expansion"):
                    self.check(MASK_BOARD.replace("(pad_to_mask_clearance 0)", replacement))

    def test_local_solder_mask_margins_must_be_zero(self):
        board = MASK_BOARD[:-1] + """
            (footprint "Test" (property "Reference" "U1")
                (solder_mask_margin {footprint})
                (pad "2" smd rect (solder_mask_margin {pad}))))"""
        self.check(board.format(footprint=0, pad=0))
        for footprint, pad, label in (("0.2", "0", "U1"), ("0", "-0.1", "U1 pad 2"),
                                      ("nan", "0", "U1"), ("0", "", "U1 pad 2")):
            with self.subTest(footprint=footprint, pad=pad):
                with self.assertRaisesRegex(fab.SolderMaskError, f"{label}: solder mask margin"):
                    self.check(board.format(footprint=footprint, pad=pad))

    def test_missing_or_small_mask_web_fails(self):
        for replacement in ("", "(solder_mask_min_width 0.09)",
                            "(solder_mask_min_width nan)"):
            with self.subTest(replacement=replacement):
                with self.assertRaisesRegex(fab.SolderMaskError, "web"):
                    self.check(MASK_BOARD.replace("(solder_mask_min_width 0.1)", replacement))

    def test_missing_or_enabled_bridge_exception_fails(self):
        for replacement in ("", "(allow_soldermask_bridges_in_footprints yes)"):
            with self.subTest(replacement=replacement):
                with self.assertRaisesRegex(fab.SolderMaskError, "bridges"):
                    self.check(MASK_BOARD.replace(
                        "(allow_soldermask_bridges_in_footprints no)", replacement))

    def test_only_solder_jumpers_can_allow_mask_bridges(self):
        board = MASK_BOARD[:-1] + """
            (footprint "{library_id}" (property "Reference" "{ref}")
                (attr smd allow_soldermask_bridges)))"""
        with self.assertRaisesRegex(fab.SolderMaskError, "U1: solder mask bridges"):
            self.check(board.format(library_id="Package_SO:SOIC-8", ref="U1"))
        self.check(board.format(library_id="Jumper:SolderJumper-2", ref="JP1"))

    def test_missing_or_open_via_tenting_fails(self):
        for replacement in ("", "(tenting (front no) (back yes))",
                            "(tenting (front yes) (back no))"):
            with self.subTest(replacement=replacement):
                with self.assertRaisesRegex(fab.SolderMaskError, "tenting"):
                    self.check(MASK_BOARD.replace(
                        "(tenting (front yes) (back yes))", replacement))

    def test_a_via_cannot_override_board_tenting(self):
        root = sexp.parse_one(MASK_BOARD)
        F(root, "via")[0].append(sexp.parse_one("(tenting (back no))"))
        with self.assertRaisesRegex(fab.SolderMaskError, "via at 1,2: back"):
            fab.validate_solder_mask("fixture.kicad_pcb", board=root)

    def run_main(self, root, message):
        with tempfile.TemporaryDirectory() as directory, \
                mock.patch.object(fab, "OUT", directory), \
                mock.patch.object(fab, "JLC", str(Path(directory) / "jlc")), \
                mock.patch.object(fab, "kicad_cli", return_value="fixture-cli"), \
                mock.patch.object(fab, "read_board", return_value=root), \
                mock.patch.object(fab, "run_export") as export, \
                contextlib.redirect_stdout(io.StringIO()):
            with self.assertRaisesRegex(SystemExit, message):
                fab.main()
        export.assert_not_called()

    def test_failed_mask_gate_stops_before_exports(self):
        root = sexp.parse_one(MASK_BOARD.replace("(solder_mask_min_width 0.1)", ""))
        self.run_main(root, "solder mask web")

    def test_board_without_exactly_one_rev_1_1_title_block_stops_before_exports(self):
        title = '(title_block (rev "1.1"))'
        for replacement in ("", '(title_block (rev "1.2"))', title + " " + title):
            with self.subTest(replacement=replacement):
                root = sexp.parse_one(MASK_BOARD.replace(title, replacement))
                self.run_main(root, "board revision does not match requested 1.1")


class NewProjectMarginsTests(unittest.TestCase):
    def test_seed_sets_clearances_and_rejects_silk_on_pads(self):
        settings = json.loads(board.project_seed("root"))["board"]["design_settings"]
        self.assertEqual(settings["rules"]["min_hole_clearance"], 0.1016)
        self.assertEqual(settings["rules"]["min_silk_clearance"], 0.15)
        self.assertEqual(settings["rules"]["solder_mask_to_copper_clearance"], 0.1)
        self.assertEqual(settings["rule_severities"]["silk_over_copper"], "error")

    def test_regeneration_updates_floors_and_preserves_other_settings(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "phantasm.kicad_pro"
            board.atomic_write_text(path, board.project_text(path, "root", None))
            project = json.loads(path.read_text(encoding="utf-8"))
            settings = project["board"]["design_settings"]
            self.assertEqual(settings["rule_severities"]["silk_over_copper"], "error")
            settings["rules"]["min_silk_clearance"] = 0
            settings["rules"]["min_track_width"] = 0.4
            settings["rule_severities"]["silk_over_copper"] = "ignore"
            project["text_variables"] = {"CUSTOM": "preserved", "PHANTASM_LAYOUT": "unplaced"}
            path.write_text(json.dumps(project), encoding="utf-8")
            board.atomic_write_text(path, board.project_text(path, "new-root", None))
            updated = json.loads(path.read_text(encoding="utf-8"))
            rules = updated["board"]["design_settings"]["rules"]
            self.assertEqual(rules["min_silk_clearance"], 0.15)
            self.assertEqual(rules["min_track_width"], 0.4)
            self.assertEqual(updated["board"]["design_settings"]
                             ["rule_severities"]["silk_over_copper"], "error")
            self.assertEqual(updated["text_variables"],
                         {"CUSTOM": "preserved", "PHANTASM_LAYOUT": "unplaced"})
            self.assertEqual(updated["sheets"], [["new-root", "Root"]])

    def test_changed_footprints_do_not_inherit_fixed_placements(self):
        comps = {ref: pcb_model.Component(ref, libid, "", False)
                 for ref, libid in pcb_layouts.REVISION_LAYOUTS["1.2"].terminal_by_ref.items()}
        ctx = pcb_layouts.generation_context("1.2")
        self.assertEqual(set(pcb_layouts.fixed_placements(comps, ctx)), set(comps))
        for ref in comps:
            changed = {**comps, ref: comps[ref]._replace(footprint="Different:Footprint")}
            self.assertNotIn(ref, pcb_layouts.fixed_placements(changed, ctx))


@unittest.skipUnless(GENERATES, GENERATES_REASON)
class GeneratedMaskTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.directory = tempfile.TemporaryDirectory()
        cls.addClassCleanup(cls.directory.cleanup)
        cls.paths = {}
        for revision, unplaced in (("1.2", False), ("1.2", True), ("1.3", True)):
            target = Path(cls.directory.name) / revision / str(unplaced)
            target.mkdir(parents=True)
            cls.paths[revision, unplaced] = Path(generate(
                str(target), unplaced=unplaced, revision=revision))

    def test_placed_and_unplaced_boards_preserve_mask_policy(self):
        for (revision, unplaced), path in self.paths.items():
            with self.subTest(revision=revision, unplaced=unplaced):
                root = read(path)
                fab.validate_solder_mask("generated.kicad_pcb", board=root)
                setup = F(root, "setup")[0]
                self.assertEqual(float(sexp.val(setup, "pad_to_mask_clearance")[0]), 0)
                self.assertEqual(float(sexp.val(setup, "solder_mask_min_width")[0]), 0.1)

    def test_generated_projects_carry_new_layout_rules(self):
        for (revision, unplaced), path in self.paths.items():
            with self.subTest(revision=revision, unplaced=unplaced):
                project = json.loads(path.with_suffix(".kicad_pro").read_text(encoding="utf-8"))
                self.assertEqual(project["meta"]["filename"], path.with_suffix(".kicad_pro").name)
                self.assertTrue(project["sheets"][0][0])
                rules = project["board"]["design_settings"]["rules"]
                self.assertEqual(rules["min_silk_clearance"], 0.15)
                self.assertEqual(rules["solder_mask_to_copper_clearance"], 0.1)
                self.assertEqual(rules["min_hole_clearance"], 0.25 if unplaced else 0.1016)

    def test_generated_placements_have_no_physical_drc_violations(self):
        for (revision, unplaced), path in self.paths.items():
            with self.subTest(revision=revision, unplaced=unplaced):
                report = path.with_suffix(".drc.json")
                result = subprocess.run(
                    [kicad_cli(), "pcb", "drc", "--refill-zones", "--format", "json",
                     "--severity-error", "--severity-warning", "-o", str(report), str(path)],
                    capture_output=True, text=True, timeout=300)
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                findings = json.loads(report.read_text(encoding="utf-8"))
                self.assertIn("violations", findings)
                physical = [item for item in findings["violations"]
                            if item["type"] not in {"lib_footprint_issues", "lib_footprint_mismatch"}]
                self.assertEqual(physical, [])


if __name__ == "__main__":
    unittest.main()
