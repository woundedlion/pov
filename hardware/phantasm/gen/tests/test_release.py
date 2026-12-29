"""Candidate provenance and fabrication release contracts."""

from copy import deepcopy
from decimal import Decimal
import contextlib
import hashlib
import io
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
import zipfile
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import connectivity
import fab
from fab_gates import MIN_COPPER_POURS
import pcb_model
import release
import sexp
from kicad_common import F, net_name_resolver
from kicad_env import GENERATES, GENERATES_REASON, refill_board
from committed_boards import committed_project


class ReleaseTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.project = self.root / "1.2" / "routed"
        self.project.mkdir(parents=True)
        for suffix in (".kicad_pcb", ".kicad_pro", ".kicad_sch"):
            (self.project / ("phantasm" + suffix)).write_text("source", encoding="utf-8")
        self.destination = self.root / "package"

    def status(self):
        release.write_json(self.project / "candidate.json", {
            "revision": "1.2", "status": "unvalidated", "ordered": False,
            "producer": "Quilter", "provenance": "fixture import",
            "source_sha256": release.sources(self.project),
        })

    def test_sources_exclude_nested_routing_projects(self):
        original = release.sources(self.project)
        for location in ("routed", "candidates/imported"):
            candidate = self.project / location
            candidate.mkdir(parents=True)
            (candidate / "phantasm.kicad_pcb").write_text("nested", encoding="utf-8")
        self.assertEqual(release.sources(self.project), original)

    def test_candidate_requires_unchanged_sources_and_unordered_status(self):
        self.status()
        self.assertFalse(release.check_candidate(self.project)["ordered"])
        (self.project / "phantasm.kicad_pro").write_text("changed", encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "source hashes changed"):
            release.check_candidate(self.project)
        self.status()
        status_path = self.project / "candidate.json"
        status = json.loads(status_path.read_text())
        status["ordered"] = True
        release.write_json(status_path, status)
        with self.assertRaisesRegex(ValueError, "ordered=false"):
            release.check_candidate(self.project)

    def test_candidate_requires_an_object(self):
        release.write_json(self.project / "candidate.json", [])
        with self.assertRaisesRegex(ValueError, "candidate status must be a JSON object"):
            release.check_candidate(self.project)

    def test_candidate_rejects_each_invalid_status_clause(self):
        self.status()
        release.check_candidate(self.project)
        for field, value in (("revision", "1.3"), ("status", "validated"),
                             ("producer", "Other"), ("provenance", ""),
                             ("provenance", "   "), ("provenance", True)):
            with self.subTest(field=field):
                self.status()
                path = self.project / "candidate.json"
                status = json.loads(path.read_text(encoding="utf-8"))
                status[field] = value
                release.write_json(path, status)
                with self.assertRaisesRegex(ValueError, "candidate must declare revision"):
                    release.check_candidate(self.project)

    @unittest.skipUnless(os.name == "posix", "requires POSIX symbolic links")
    def test_candidate_rejects_symbolic_link_sources(self):
        self.status()
        target = self.root / "board-source"
        target.write_text("source", encoding="utf-8")
        board = self.project / "phantasm.kicad_pcb"
        board.unlink()
        board.symlink_to(target)
        with self.assertRaisesRegex(ValueError, "project sources must not be symbolic links"):
            release.check_candidate(self.project)

    def test_candidate_rejects_symbolic_link_source_directories(self):
        self.status()
        target = self.root / "footprints"
        target.mkdir()
        (target / "test.kicad_mod").touch()
        try:
            (self.project / "phantasm.pretty").symlink_to(target, target_is_directory=True)
        except OSError as exc:
            if os.name == "nt" and exc.winerror == 1314:
                self.skipTest("requires Windows symbolic link permission")
            raise
        with self.assertRaisesRegex(ValueError, "project sources must not be symbolic links"):
            release.check_candidate(self.project)

    def test_order_details_are_checked_before_package_verification(self):
        with mock.patch.object(release, "verify") as verify:
            with self.assertRaisesRegex(ValueError, "order details must be a JSON object"):
                release.record_order(self.destination, "digest", [], self.root / "order.json")
            verify.assert_not_called()

    def test_candidate_check_forbids_final_directories(self):
        self.status()
        stderr = io.StringIO()
        with mock.patch.object(release, "PHANTASM_ROOT", self.project.parents[1]), \
                contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(stderr):
            self.assertIsNone(release.main(["check-candidates"]))
            (self.project.parent / "final").mkdir()
            with self.assertRaises(SystemExit) as caught:
                release.main(["check-candidates"])
        self.assertEqual(caught.exception.code, 1)
        self.assertIn("final directories are forbidden", stderr.getvalue())

    def test_cli_reports_index_and_key_errors_without_a_traceback(self):
        for error in (IndexError("missing stackup"), KeyError("revision")):
            with self.subTest(error=type(error).__name__), \
                    mock.patch.object(release, "verify", side_effect=error), \
                    contextlib.redirect_stderr(io.StringIO()) as stderr:
                with self.assertRaises(SystemExit) as caught:
                    release.main(["verify", str(self.destination)])
                self.assertEqual(caught.exception.code, 1)
                self.assertEqual(stderr.getvalue(), f"{error}\n")

    def test_cli_prints_the_verified_release_digest(self):
        with mock.patch.object(release, "verify", return_value="verified-digest"), \
                contextlib.redirect_stdout(io.StringIO()) as stdout:
            self.assertIsNone(release.main(["verify", str(self.destination)]))
        self.assertEqual(stdout.getvalue(), "Release SHA256: verified-digest\n")

    def test_preflight_rejects_real_copper_open(self):
        project = self.root / "copper-open"
        release.snapshot(committed_project(), project)
        settings = release.preflight(project, "1.1", check_copper=False)
        self.assertIn("fabrication_options", settings)
        self.assertEqual(release.preflight(project, "1.1"), [*settings, "connectivity"])
        path = project / "phantasm.kicad_pcb"
        board = fab.read_board(path)
        net_name = net_name_resolver(board)
        tracks = [node for node in board if isinstance(node, list) and node
                  and node[0] in ("segment", "arc") and net_name(node) == "DATA"]
        self.assertTrue(tracks)
        for node in tracks:
            board.remove(node)
        path.write_text(sexp.dumps(board), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "OPEN DATA"):
            release.preflight(project, "1.1")

    def test_snapshot_includes_libraries_and_rules_excludes_history(self):
        library = self.project / "phantasm.pretty"
        library.mkdir()
        (library / "part.kicad_mod").write_text("land", encoding="utf-8")
        (self.project / "phantasm.kicad_dru").write_text("rule", encoding="utf-8")
        history = self.project / ".history"
        history.mkdir()
        (history / "old.kicad_pcb").write_text("old", encoding="utf-8")
        hashes = release.snapshot(self.project, self.root / "snapshot")
        self.assertIn("phantasm.pretty/part.kicad_mod", hashes)
        self.assertIn("phantasm.kicad_dru", hashes)
        self.assertNotIn(".history/old.kicad_pcb", hashes)
        self.assertEqual(release.sources(self.root / "snapshot"), hashes)

    def test_snapshot_excludes_kicad_autosaves(self):
        original = release.sources(self.project)
        autosaves = ("_autosave-phantasm.kicad_pcb", "_autosave-phantasm.kicad_sch")
        for name in autosaves:
            (self.project / name).write_text("unsaved edit", encoding="utf-8")

        destination = self.root / "snapshot"
        self.assertEqual(release.sources(self.project), original)
        self.assertEqual(release.snapshot(self.project, destination), original)
        for name in autosaves:
            self.assertFalse((destination / name).exists())

    def test_real_candidate_reports_finish_and_zone_failures_without_mutation(self):
        candidate = release.PHANTASM_ROOT / "1.2" / "routed"
        before = release.sources(candidate)
        release.check_candidate(candidate)
        with self.assertRaises(ValueError) as caught:
            release.preflight(candidate, "1.2")
        self.assertIn("requires ENIG", str(caught.exception))
        self.assertIn("min_thickness 0.0254", str(caught.exception))
        self.assertEqual(release.sources(candidate), before)

    def test_revision_context_does_not_leak_historical_allowances(self):
        original = fab.KNOWN_PARITY_WARNING_COUNTS
        context = release.fabrication_context(self.project, self.root, "1.2")
        self.assertEqual(context.pro, str(self.project / "phantasm.kicad_pro"))
        self.assertEqual(context.known_parity_warning_counts,
                         {("lib_footprint_mismatch", "D_BUS"): 1})
        self.assertIs(fab.KNOWN_PARITY_WARNING_COUNTS, original)

    def test_export_contexts_are_independent_when_interleaved(self):
        first = release.fabrication_context(self.project, self.root / "first", "1.2")
        second = release.fabrication_context(self.root / "other", self.root / "second", "1.1")
        defaults = (fab.PCB, fab.SCH, fab.PRO, fab.OUT, fab.JLC)
        with mock.patch.object(fab, "run", return_value=subprocess.CompletedProcess([], 0)) as run, \
                mock.patch.object(fab, "kicad_cli", return_value="fixture-cli"), \
                mock.patch.object(fab, "require_clean_erc", return_value=0):
            for context in (first, second, first):
                self.assertEqual(fab.run_erc(str(self.root / "report.json"), context=context), 0)
                self.assertEqual(run.call_args.args[0][0], "fixture-cli")
                self.assertEqual(run.call_args.args[0][-1], context.sch)
                self.assertEqual((fab.PCB, fab.SCH, fab.PRO, fab.OUT, fab.JLC), defaults)

    @unittest.skipUnless(GENERATES, GENERATES_REASON)
    def test_real_revision_11_release_exports_and_verifies_package(self):
        stage = self.root / "stage"
        release.snapshot(committed_project(), stage)
        package = self.root / "real-package"
        result = subprocess.run([
            sys.executable, release.__file__, "release", "--revision", "1.1",
            "--project", str(stage), "--output", str(package),
        ], capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        release.verify(package)
        with zipfile.ZipFile(package / "output" / "jlc" / fab.ARCHIVE) as archive:
            self.assertEqual(set(archive.namelist()),
                             fab.board_zip_members(fab.read_board(stage / "phantasm.kicad_pcb")))

    def write_package(self, context):
        jlc = Path(context.jlc)
        jlc.mkdir()
        for name in fab.ZIP_MEMBERS | set(fab.ASSEMBLY_MEMBERS):
            (jlc / name).write_text(name, encoding="utf-8")
        fab.write_upload_zip(str(jlc), sorted(fab.ZIP_MEMBERS), str(jlc / fab.ARCHIVE))
        (jlc / fab.SUMS_FILE).write_text(
            fab.package_manifest(str(jlc), sorted(fab.ZIP_MEMBERS), fab.ARCHIVE), encoding="utf-8")

    def pipeline(self, stack, fail=None, revision="1.2", evaluated_checks=()):
        events = []
        def preflight(project, revision, check_copper=True):
            events.append("copper" if check_copper else "settings")
            if check_copper:
                self.assertEqual((project / "phantasm.kicad_pcb").read_text(), "refilled")
                if fail == "copper":
                    raise ValueError("injected copper failure")
                return list(evaluated_checks)
            return ["settings-only-fixture-check"]
        def refill(args, check):
            events.append("refill")
            self.assertIn("--refill-zones", args)
            self.assertIn("--save-board", args)
            Path(args[-1]).write_text("refilled", encoding="utf-8")
        expected_revision = revision
        def fabricate(revision, validate_only, refill_zones, context):
            events.append("fabricate")
            self.assertEqual(revision, expected_revision)
            self.assertFalse(refill_zones)
            self.assertEqual(Path(context.pcb).read_text(), "refilled")
            if fail == "gate":
                (Path(context.out) / "phantasm-drc.json").write_text("failed DRC")
                raise SystemExit("injected gate failure")
            changed = {"source_change": self.project,
                       "evaluated_change": Path(context.pcb).parent,
                       "snapshot_change": Path(context.pcb).parent.parent / "source"}.get(fail)
            if changed is not None:
                (changed / "phantasm.kicad_pro").write_text(f"edit-{fail}", encoding="utf-8")
            if not validate_only:
                self.write_package(context)
        for name, replacement in (("preflight", preflight), ("fabrication_options", lambda *args: {"finish": "ENIG"})):
            stack.enter_context(mock.patch.object(release, name, side_effect=replacement))
        stack.enter_context(mock.patch.object(release.subprocess, "run", side_effect=refill))
        stack.enter_context(mock.patch.object(release.subprocess, "check_output", return_value="10.0.4"))
        stack.enter_context(mock.patch.object(fab, "kicad_cli", return_value="fixture-cli"))
        stack.enter_context(mock.patch.object(fab, "fabricate", side_effect=fabricate))
        self.stdout = stack.enter_context(contextlib.redirect_stdout(io.StringIO()))
        stack.enter_context(contextlib.redirect_stderr(io.StringIO()))
        return events

    def test_release_binds_input_evaluated_copper_and_artifacts(self):
        before = release.sources(self.project)
        with contextlib.ExitStack() as stack:
            events = self.pipeline(stack)
            release.build(self.project, "1.2", self.destination)
        self.assertEqual(events, ["settings", "refill", "copper", "fabricate"])
        record = json.loads((self.destination / "release.json").read_text())
        self.assertEqual(record["source_sha256"], before)
        self.assertNotEqual(record["source_sha256"], record["evaluated_source_sha256"])
        self.assertEqual(record["tools"]["kicad_cli"], "10.0.4")
        self.assertEqual(release.sources(self.project), before)
        self.assertEqual(
            release.verify(self.destination),
            hashlib.sha256((self.destination / "release.json").read_bytes()).hexdigest())
        (self.destination / "output" / "jlc" / "phantasm-BOM.csv").write_text("tampered")
        with self.assertRaisesRegex(ValueError, "contents do not match"):
            release.verify(self.destination)

    def test_release_reports_the_published_package_paths(self):
        with contextlib.ExitStack() as stack:
            self.pipeline(stack)
            release.build(self.project, "1.2", self.destination)
        for name in (fab.ARCHIVE, fab.SUMS_FILE):
            path = self.destination / "output" / "jlc" / name
            self.assertIn(str(path), self.stdout.getvalue())
            self.assertTrue(path.is_file())

    def test_manifest_records_evaluated_preflight_checks(self):
        for revision, checks in (("1.1", ["fixture-check"]),
                                 ("1.2", ["fixture-check", "extra-fixture-check"])):
            with self.subTest(revision=revision), contextlib.ExitStack() as stack:
                self.pipeline(stack, revision=revision, evaluated_checks=checks)
                destination = self.root / ("package-" + revision)
                release.build(self.project, revision, destination)
                record = json.loads((destination / "release.json").read_text())
                self.assertEqual(record["validation"],
                                 [*checks, "ERC", "DRC", "parity", "netlist", "assembly", "export_content"])

    def test_failures_never_publish(self):
        for failure in ("copper", "gate", "source_change", "evaluated_change", "snapshot_change"):
            with self.subTest(failure=failure), contextlib.ExitStack() as stack:
                self.pipeline(stack, fail=failure)
                with self.assertRaisesRegex((ValueError, SystemExit), "injected|sources changed"):
                    release.build(self.project, "1.2", self.destination)
                self.assertFalse(self.destination.exists())

    def test_early_failures_leave_no_stage_or_report_notice(self):
        cases = ((self.root / "missing", ValueError, "project requires"),
                 (committed_project("1.2"), SystemExit, "missing KiCad"))
        with mock.patch.object(tempfile, "tempdir", str(self.root)), \
                mock.patch.object(fab, "kicad_cli", side_effect=SystemExit("missing KiCad")):
            for project, error, message in cases:
                for destination in (None, self.destination):
                    with self.subTest(project=project, destination=destination), \
                            contextlib.redirect_stderr(io.StringIO()) as stderr:
                        with self.assertRaisesRegex(error, message):
                            release.build(project, "1.2", destination)
                        self.assertEqual(list(self.root.glob("phantasm-release-*")), [])
                        self.assertNotIn("Reports kept", stderr.getvalue())

    def test_failed_validation_retains_reports_and_evaluated_board(self):
        for publish in (False, True):
            with self.subTest(publish=publish), contextlib.ExitStack() as stack:
                self.pipeline(stack, fail="gate")
                stage = self.root / ("publish-stage" if publish else "validate-stage")
                stage.mkdir()
                stack.enter_context(mock.patch.object(release.tempfile, "mkdtemp", return_value=str(stage)))
                stderr = stack.enter_context(contextlib.redirect_stderr(io.StringIO()))
                with self.assertRaisesRegex(SystemExit, "injected gate failure"):
                    release.build(self.project, "1.2", self.destination if publish else None)
                self.assertEqual((stage / "output" / "phantasm-drc.json").read_text(), "failed DRC")
                self.assertEqual((stage / "evaluated" / "phantasm.kicad_pcb").read_text(), "refilled")
                self.assertIn(f"Reports kept in {stage}", stderr.getvalue())
                self.assertFalse(self.destination.exists())

    def test_validation_creates_no_release(self):
        with contextlib.ExitStack() as stack:
            self.pipeline(stack)
            stage = self.root / "validate-stage"
            stage.mkdir()
            stack.enter_context(mock.patch.object(release.tempfile, "mkdtemp", return_value=str(stage)))
            self.assertIsNone(release.main([
                "validate", "--revision", "1.2", "--project", str(self.project),
            ]))
        self.assertFalse(stage.exists())
        self.assertFalse(self.destination.exists())

    def test_release_enforces_cross_arm_width(self):
        shipped = committed_project()
        for width, accepted in (("32", True), ("35", True), ("35.001", False), ("40", False)):
            with self.subTest(width=width), contextlib.ExitStack() as stack:
                project = self.root / ("width-" + width)
                release.snapshot(shipped, project)
                board = project / "phantasm.kicad_pcb"
                source = board.read_text(encoding="utf-8")
                outline = "(end 58.28 32)"
                # Keep the existing clearance between both GND pour outlines and the moved edge.
                plane_edge = "(xy 57.973119 31.693118) (xy 0.306881 31.693118)"
                plane_limit = Decimal(width) - Decimal("0.306882")
                self.assertEqual(source.count(outline), 1)
                self.assertEqual(source.count(plane_edge), 2)
                source = source.replace(outline, f"(end 58.28 {width})")
                source = source.replace(plane_edge, f"(xy 57.973119 {plane_limit}) (xy 0.306881 {plane_limit})")
                board.write_text(source, encoding="utf-8")
                stack.enter_context(mock.patch.object(release.subprocess, "run"))
                stack.enter_context(mock.patch.object(release.subprocess, "check_output", return_value="10.0.4"))
                stack.enter_context(mock.patch.object(fab, "kicad_cli", return_value="fixture-cli"))
                stack.enter_context(mock.patch.object(
                    fab, "fabricate",
                    side_effect=lambda revision, validate_only, refill_zones, context: self.write_package(context)))
                stack.enter_context(contextlib.redirect_stdout(io.StringIO()))
                stderr = stack.enter_context(contextlib.redirect_stderr(io.StringIO()))
                destination = self.root / ("package-" + width)
                arguments = ["release", "--revision", "1.1", "--project", str(project),
                             "--output", str(destination)]
                if accepted:
                    release.main(arguments)
                    record = json.loads((destination / "release.json").read_text())
                    self.assertIn("mechanical_width", record["validation"])
                else:
                    with self.assertRaises(SystemExit) as caught:
                        release.main(arguments)
                    self.assertEqual(caught.exception.code, 1)
                    self.assertIn(f"mechanical_width: R-MECH-6: cross-arm width {width} mm exceeds 35 mm",
                                  stderr.getvalue())
                    self.assertFalse(destination.exists())

    def test_release_refuses_existing_or_nested_destination(self):
        with self.assertRaisesRegex(ValueError, "outside"):
            release.build(self.project, "1.2", self.project / "package")
        self.destination.mkdir()
        with self.assertRaisesRegex(ValueError, "already exists"):
            release.build(self.project, "1.2", self.destination)

    def test_nested_manifest_is_hashed(self):
        nested = self.root / "nested"
        nested.mkdir()
        (nested / "release.json").write_text("nested")
        self.assertIn("nested/release.json", release.inventory(self.root))

    def test_order_record_requires_exact_reviewed_package_and_options(self):
        with contextlib.ExitStack() as stack:
            self.pipeline(stack)
            release.build(self.project, "1.2", self.destination)
        digest = release.verify(self.destination)
        details = {"vendor": "fixture", "order_id": "123", "ordered_at": "2026-10-13",
                   "assembly_preview_reviewed": True, "mechanical_access_reviewed": True,
                   "fabrication_options": {"finish": "ENIG"}}
        output = self.root / "order.json"
        for field in ("vendor", "order_id", "ordered_at", "assembly_preview_reviewed",
                      "mechanical_access_reviewed"):
            invalid = details.copy()
            if field.endswith("_reviewed"):
                invalid[field] = False
            else:
                del invalid[field]
            with self.subTest(field=field), self.assertRaisesRegex(ValueError, f"require {field}"):
                release.record_order(self.destination, digest, invalid, output)
            self.assertFalse(output.exists())
        with self.assertRaisesRegex(ValueError, "outside the release"):
            release.record_order(self.destination, digest, details, self.destination / "order.json")
        with self.assertRaisesRegex(ValueError, "reviewed package"):
            release.record_order(self.destination, "bad", details, output)
        self.assertFalse(output.exists())
        with self.assertRaisesRegex(ValueError, "options differ"):
            release.record_order(self.destination, digest, {**details, "fabrication_options": {}}, output)
        with self.assertRaisesRegex(ValueError, "require ISO ordered_at"):
            release.record_order(self.destination, digest,
                                 {**details, "ordered_at": "last Tuesday"}, output)
        self.assertFalse(output.exists())
        release.record_order(self.destination, digest, details, output)
        self.assertEqual(json.loads(output.read_text())["release_sha256"], digest)
        with self.assertRaises(FileExistsError):
            release.record_order(self.destination, digest, details, output)

        details_path = self.root / "details.json"
        release.write_json(details_path, details)
        cli_output = self.root / "cli-order.json"
        self.assertIsNone(release.main([
            "record-order", "--package", str(self.destination), "--release-sha256", digest,
            "--details", str(details_path), "--output", str(cli_output),
        ]))
        self.assertEqual(json.loads(cli_output.read_text(encoding="utf-8"))["release_sha256"], digest)

    @unittest.skipUnless(GENERATES, GENERATES_REASON)
    def test_kicad_refill_preserves_rev_1_2_fabrication_options(self):
        project = self.root / "refilled"
        release.snapshot(committed_project("1.2"), project)
        before = release.fabrication_options(project, "1.2")
        refill_board(project / "phantasm.kicad_pcb")
        self.assertEqual(release.fabrication_options(project, "1.2"), before)

    def test_generator_fabrication_options_match_vendor_stack(self):
        self.assertEqual(pcb_model.BOARD_THICKNESS_MM, 1.6)
        self.assertEqual(release.GENERATOR_COPPER_FINISH, "ENIG")
        self.assertEqual(release.GENERATOR_COPPER_STACKUP,
                         (("F.Cu", Decimal("0.035")), ("In1.Cu", Decimal("0.0152")),
                          ("In2.Cu", Decimal("0.0152")), ("B.Cu", Decimal("0.035"))))
        self.assertEqual(release.GENERATOR_DIELECTRICS,
                         [["dielectric 1", "prepreg", "0.2104", "FR4"],
                          ["dielectric 2", "core", "1.065", "FR4"],
                          ["dielectric 3", "prepreg", "0.2104", "FR4"]])

    def fabrication_board(self):
        board = self.project / "phantasm.kicad_pcb"
        shutil.copyfile(committed_project("1.2") / "phantasm.kicad_pcb", board)
        return board

    def test_valid_finish_and_stackup_fixture(self):
        self.fabrication_board()
        self.assertEqual(release.fabrication_options(self.project, "1.2")["copper_finish"], "ENIG")

    def test_ground_pours_without_net_name_are_accepted(self):
        board = self.fabrication_board()
        board.write_text(board.read_text(encoding="utf-8").replace('(net_name "GND")', ''), encoding="utf-8")
        self.assertEqual(fab.validate_zone_geometry(board), MIN_COPPER_POURS)

    def test_rev_1_2_rejects_header_at_terminal_position(self):
        board = fab.read_board(self.fabrication_board())
        terminal = next(fp for fp in F(board, "footprint")
                        if connectivity.footprint_reference(fp) == "J2")
        terminal[1] = "Connector_PinHeader_2.54mm:PinHeader_1x03_P2.54mm_Vertical"
        with self.assertRaisesRegex(ValueError, "J2: expected terminal"):
            release.validate_fixed_placements(board)

    def test_rev_1_2_checks_terminal_rotation_modulo_full_turn(self):
        board = fab.read_board(self.fabrication_board())
        terminal = next(fp for fp in F(board, "footprint")
                        if connectivity.footprint_reference(fp) == "J2")
        at = F(terminal, "at")[0]
        at[3] = 90
        with self.assertRaisesRegex(ValueError, "J2 at"):
            release.validate_fixed_placements(board)
        at[3] = -90
        release.validate_fixed_placements(board)

    def test_rev_1_2_checks_mounting_pad_centers(self):
        board = fab.read_board(self.fabrication_board())
        hole = next(fp for fp in F(board, "footprint")
                    if connectivity.footprint_reference(fp) == "H1")
        F(hole, "at")[0][1:] = [3.1, 3.5, 90]
        with self.assertRaisesRegex(ValueError, "H1 at"):
            release.validate_fixed_placements(board)
        F(F(hole, "pad")[0], "at")[0][1:] = [0, 0.4]
        release.validate_fixed_placements(board)

    def test_rev_1_2_rejects_resized_outline(self):
        board = fab.read_board(self.fabrication_board())
        outline = next(rect for rect in F(board, "gr_rect")
                       if sexp.val(rect, "layer") == ["Edge.Cuts"])
        end = F(outline, "end")[0]
        end[1] = "58.29"
        release.validate_fixed_placements(board)
        end[1] = "59.2"
        with self.assertRaisesRegex(ValueError, "Edge.Cuts bounds"):
            release.validate_fixed_placements(board)

    def test_preflight_checks_fabrication_and_width_on_the_same_board(self):
        project = committed_project("1.2")
        path = project / "phantasm.kicad_pcb"
        board = fab.read_board(path)
        with mock.patch.object(fab, "read_board", return_value=board) as read:
            release.preflight(project, "1.2", check_copper=False)
            read.assert_called_once_with(path)
            F(F(board, "general")[0], "thickness")[0][1] = "0.8"
            outline = next(rect for rect in F(board, "gr_rect")
                           if sexp.val(rect, "layer") == ["Edge.Cuts"])
            F(outline, "end")[0][2] = "36"
            with self.assertRaises(ValueError) as raised:
                release.preflight(project, "1.2", check_copper=False)
        self.assertIn("fabrication_options: rev 1.2 requires", str(raised.exception))
        self.assertIn("mechanical_width: R-MECH-6", str(raised.exception))

    def test_preflight_reports_all_back_side_footprints_before_refill(self):
        project = committed_project("1.2")
        board = fab.read_board(project / "phantasm.kicad_pcb")
        flipped = {"C_IN", "J1"}
        for footprint in F(board, "footprint"):
            if connectivity.footprint_reference(footprint) in flipped:
                F(footprint, "layer")[0][1] = "B.Cu"
        with mock.patch.object(fab, "read_board", return_value=board):
            with self.assertRaisesRegex(ValueError, "front_footprints:") as raised:
                release.preflight(project, "1.2", check_copper=False)
        for ref in flipped:
            self.assertIn(f"{ref} layer is B.Cu", str(raised.exception))

    def test_rev_1_2_preflight_rejects_displaced_sync_filter(self):
        project = self.root / "moved-filter"
        release.snapshot(committed_project("1.2"), project)
        board_path = project / "phantasm.kicad_pcb"
        board = fab.read_board(board_path)
        release.preflight(project, "1.2", check_copper=False)

        moved = {"C_SYNC": [27.8, 22.8, 90], "R1": [27.92, 28.89], "R2": [9.26, 30.04]}
        for footprint in F(board, "footprint"):
            ref = connectivity.footprint_reference(footprint)
            if ref in moved:
                F(footprint, "at")[0][1:] = moved[ref]
        with mock.patch.object(fab, "read_board", return_value=board):
            with self.assertRaisesRegex(ValueError, "fixed_placements") as raised:
                release.preflight(project, "1.2", check_copper=False)
        for ref in moved:
            self.assertIn(f"{ref} at", str(raised.exception))

    def test_rev_1_2_preflight_requires_local_ground_vias_and_tracks(self):
        project = committed_project("1.2")
        board = fab.read_board(project / "phantasm.kicad_pcb")
        resolve = net_name_resolver(board)
        via = next(node for node in F(board, "via")
                   if list(map(float, sexp.val(node, "at"))) == [22.65, 30.6])
        track = next(node for node in F(board, "segment") if resolve(node) == "+5V_LOGIC")
        with mock.patch.object(fab, "read_board", return_value=board):
            self.assertIn("local_routes", release.preflight(project, "1.2", check_copper=False))
            for item, reason in ((via, "C_SYNC.2: missing GND via"), (track, "C_DEC1.1 to U_MCU.VIN")):
                with self.subTest(reason=reason):
                    board.remove(item)
                    with self.assertRaisesRegex(ValueError, "local_routes: .*" + reason):
                        release.preflight(project, "1.2", check_copper=False)
                    board.append(item)

    def test_local_via_must_be_grounded_and_within_tolerance(self):
        board = fab.read_board(self.fabrication_board())
        via = F(board, "via")[0]
        at = F(via, "at")[0]
        x = float(at[1])
        at[1] = x + 0.01
        release.validate_local_routes(board)
        at[1] = x + 0.011
        with self.assertRaisesRegex(ValueError, "missing GND via"):
            release.validate_local_routes(board)
        at[1] = x
        F(via, "net")[0][1] = "FRAME_SYNC"
        with self.assertRaisesRegex(ValueError, "missing GND via"):
            release.validate_local_routes(board)

    def test_receive_filter_accepts_split_tracks_only_on_the_same_front_net(self):
        board = fab.read_board(self.fabrication_board())
        resolve = net_name_resolver(board)
        track = next(node for node in F(board, "segment") if resolve(node) == "FRAME_SYNC")
        second = deepcopy(track)
        board.append(second)
        start = F(second, "start")[0]
        end = F(track, "end")[0]
        start[1:] = end[1:] = [(float(x) + float(y)) / 2 for x, y in zip(start[1:], end[1:])]
        F(second, "net")[0][1] = "/FRAME_SYNC"
        release.validate_local_routes(board)
        for key, value in (("layer", "B.Cu"), ("net", "GND")):
            field = F(second, key)[0]
            previous, field[1] = field[1], value
            with self.subTest(key=key), self.assertRaisesRegex(ValueError, "missing F.Cu track"):
                release.validate_local_routes(board)
            field[1] = previous

    def test_preflight_rejects_partial_ground_plane(self):
        project = committed_project()
        board = fab.read_board(project / "phantasm.kicad_pcb")
        zone = next(z for z in F(board, "zone") if sexp.val(z, "layer") == ["In2.Cu"])
        points = F(F(zone, "polygon")[0], "pts")[0]
        for point in F(points, "xy"):
            point[1] = float(point[1]) / 2
        with mock.patch.object(fab, "read_board", return_value=board):
            with self.assertRaisesRegex(ValueError, r"ground_planes: In2\.Cu: no GND pour covers"):
                release.preflight(project, "1.1", check_copper=False)

    def test_preflight_rejects_power_pour_inside_ground_plane(self):
        project = committed_project("1.2")
        board = fab.read_board(project / "phantasm.kicad_pcb")
        board.append(sexp.parse_one("""
            (zone (net "+5V_LOGIC") (layer "In2.Cu") (priority 1)
                  (connect_pads (clearance 0.2)) (min_thickness 0.25)
                  (fill yes (thermal_gap 0.5) (thermal_bridge_width 0.5))
                  (polygon (pts (xy 10 10) (xy 12 10) (xy 12 12) (xy 10 12))))
        """))
        with mock.patch.object(fab, "read_board", return_value=board):
            with self.assertRaisesRegex(ValueError, r"ground_planes: \+5V_LOGIC pour on ground plane In2\.Cu"):
                release.preflight(project, "1.2", check_copper=False)

    def test_preflight_rejects_tracks_on_inner_layers(self):
        project = committed_project("1.2")
        board = fab.read_board(project / "phantasm.kicad_pcb")
        for kind, layer in (("segment", "In1.Cu"), ("arc", "In2.Cu")):
            with self.subTest(kind=kind), mock.patch.object(fab, "read_board", return_value=board):
                board.append([kind, ["layer", layer]])
                with self.assertRaisesRegex(ValueError, f"ground_planes: {kind} on ground plane {layer}"):
                    release.preflight(project, "1.2", check_copper=False)
                board.pop()

    def test_plane_outline_may_touch_the_inset_but_not_cut_into_it(self):
        limits = ((1, 9), (1, 9))
        rectangle = [(1, 1), (9, 1), (9, 9), (1, 9)]
        notch = [(2, 1), (3, 3), (4, 1)]
        covers = connectivity.polygon_covers_rectangle
        self.assertTrue(covers([rectangle], limits))
        self.assertFalse(covers([rectangle[:1] + notch + rectangle[1:]], limits))
        self.assertFalse(covers([rectangle, notch], limits))
        self.assertFalse(covers([[(0, 3), (3, 0), (10, 0), (10, 10), (0, 10)]], limits))

    def test_preflight_rejects_non_ground_pours_on_the_rev_1_1_board(self):
        project = self.root / "wrong-plane-net"
        release.snapshot(committed_project(), project)
        release.preflight(project, "1.1", check_copper=False)
        board = project / "phantasm.kicad_pcb"
        source = board.read_text(encoding="utf-8")
        ground_plane = '(net "GND")\n\t\t(layer "In2.Cu")'
        self.assertEqual(source.count(ground_plane), 1)
        board.write_text(source.replace(ground_plane, ground_plane.replace("GND", "+5V_LOGIC")),
                         encoding="utf-8")
        with self.assertRaisesRegex(ValueError, r"required plane In2\.Cu has no GND pour"):
            release.preflight(project, "1.1", check_copper=False)

    def test_rejects_wrong_board_thickness(self):
        board = self.fabrication_board()
        board.write_text(board.read_text(encoding="utf-8").replace('(thickness 1.6)', '(thickness 0.8)'),
                         encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "stackup"):
            release.fabrication_options(self.project, "1.2")

    def test_equivalent_dielectric_thickness_spelling_is_accepted(self):
        board = self.fabrication_board()
        source = board.read_text(encoding="utf-8")
        equivalent = source.replace("(thickness 1.065)", "(thickness 1.0650)")
        self.assertNotEqual(equivalent, source)
        board.write_text(equivalent, encoding="utf-8")
        options = release.fabrication_options(self.project, "1.2")
        self.assertEqual(options["dielectric_stackup_mm"], release.GENERATOR_DIELECTRICS)

    def test_rejects_wrong_dielectric(self):
        board = self.fabrication_board()
        board.write_text(board.read_text(encoding="utf-8").replace('(thickness 0.2104)', '(thickness 0.2105)', 1),
                         encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "dielectric stackup"):
            release.fabrication_options(self.project, "1.2")


if __name__ == "__main__":
    unittest.main()
