import contextlib
import io
import json
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import heal_clearance
from constraints import (DEFAULT_CLASS_MINIMUMS, NEW_LAYOUT_RULES, RULE_MINIMUMS,
                         UNPLACED_DEFAULT_CLASS, UNPLACED_RULES)


class MainTests(unittest.TestCase):
    ZEROED = json.dumps(
        {"board": {"design_settings": {"rules": {"min_clearance": 0}}},
         "net_settings": {"classes": [{"name": "Default"}]}},
        indent=2)

    def write_project(self, root, text):
        project = root / "phantasm.kicad_pro"
        project.parent.mkdir(parents=True, exist_ok=True)
        project.write_text(text, encoding="utf-8")
        return project

    def test_routed_project_gets_the_routed_constraints(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            project = self.write_project(root / "1.2", self.ZEROED)
            with mock.patch.object(heal_clearance, "PHANTASM_ROOT", directory):
                self.assertEqual(heal_clearance.project_files(), [str(project)])
                with contextlib.redirect_stdout(io.StringIO()):
                    self.assertEqual(heal_clearance.main([]), 0)
            result = json.loads(project.read_text(encoding="utf-8"))
            self.assertEqual(result["board"]["design_settings"]["rules"],
                             {**RULE_MINIMUMS, **NEW_LAYOUT_RULES})
            default = result["net_settings"]["classes"][0]
            for field, expected in DEFAULT_CLASS_MINIMUMS.items():
                self.assertEqual(default[field], expected)

    def test_overflowed_project_limits_are_repaired(self):
        text = self.ZEROED.replace('"min_clearance": 0', '"min_clearance": 1e999').replace(
            '"name": "Default"', '"name": "Default", "via_diameter": 1e999')
        with tempfile.TemporaryDirectory() as directory:
            project = self.write_project(Path(directory) / "1.2", text)
            with mock.patch.object(heal_clearance, "PHANTASM_ROOT", directory):
                with contextlib.redirect_stdout(io.StringIO()):
                    self.assertEqual(heal_clearance.main([]), 0)
            data = json.loads(project.read_text(encoding="utf-8"))
            self.assertEqual(data["board"]["design_settings"]["rules"]["min_clearance"],
                             RULE_MINIMUMS["min_clearance"])
            self.assertEqual(data["net_settings"]["classes"][0]["via_diameter"],
                             DEFAULT_CLASS_MINIMUMS["via_diameter"])

    def test_missing_projects_fails(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            with mock.patch.object(heal_clearance, "PHANTASM_ROOT", temp_dir):
                stderr = io.StringIO()
                with contextlib.redirect_stderr(stderr):
                    self.assertEqual(heal_clearance.main([]), 1)
        self.assertIn("no uploadable project files", stderr.getvalue())

    def test_malformed_project_fails_cleanly(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            self.write_project(Path(temp_dir) / "1.2", "{")
            with mock.patch.object(heal_clearance, "PHANTASM_ROOT", temp_dir):
                stderr = io.StringIO()
                with contextlib.redirect_stderr(stderr):
                    self.assertEqual(heal_clearance.main([]), 1)
        self.assertIn(f"cannot process {Path('1.2') / 'phantasm.kicad_pro'}", stderr.getvalue())

    def test_wrong_project_shapes_fail_cleanly(self):
        for text, field in (("[1]", "project"), ("null", "project"),
                            ('{"text_variables": null}', "text_variables")):
            with self.subTest(text=text), tempfile.TemporaryDirectory() as directory:
                project = self.write_project(Path(directory) / "1.2", text)
                with mock.patch.object(heal_clearance, "PHANTASM_ROOT", directory), \
                        contextlib.redirect_stderr(io.StringIO()) as errors:
                    self.assertEqual(heal_clearance.main([]), 1)
                self.assertIn(f"cannot process {project.relative_to(directory)}: "
                              f"{field} must be a JSON object", errors.getvalue())

    def test_missing_default_net_class_fails(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            self.write_project(Path(temp_dir) / "1.2", "{}")
            with mock.patch.object(heal_clearance, "PHANTASM_ROOT", temp_dir):
                stderr = io.StringIO()
                with contextlib.redirect_stderr(stderr):
                    self.assertEqual(heal_clearance.main([]), 1)
        self.assertIn("missing Default net class", stderr.getvalue())

    def test_manifested_snapshot_is_left_untouched(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            self.write_project(root / "1.2", self.ZEROED)
            snapshot = root / "1.1"
            protected = self.write_project(snapshot, self.ZEROED)
            (snapshot / "SHA256SUMS.txt").write_text("", encoding="utf-8")

            with mock.patch.object(heal_clearance, "PHANTASM_ROOT", temp_dir):
                self.assertEqual(
                    heal_clearance.project_files(), [str(root / "1.2" / "phantasm.kicad_pro")])
                with contextlib.redirect_stdout(io.StringIO()):
                    self.assertEqual(heal_clearance.main([]), 0)

            self.assertEqual(protected.read_text(encoding="utf-8"), self.ZEROED)
            healed = json.loads((root / "1.2" / "phantasm.kicad_pro").read_text(encoding="utf-8"))
            self.assertGreater(
                healed["board"]["design_settings"]["rules"]["min_clearance"], 0)

    def healed_bytes(self, source):
        """Heal a one-project tree from raw bytes; return the rewritten bytes."""
        with tempfile.TemporaryDirectory() as temp_dir:
            project = Path(temp_dir) / "1.2" / "phantasm.kicad_pro"
            project.parent.mkdir()
            project.write_bytes(source)
            with mock.patch.object(heal_clearance, "PHANTASM_ROOT", temp_dir):
                with contextlib.redirect_stdout(io.StringIO()):
                    self.assertEqual(heal_clearance.main([]), 0)
            return project.read_bytes()

    def test_crlf_project_stays_crlf(self):
        healed = self.healed_bytes(
            self.ZEROED.replace("\n", "\r\n").encode("utf-8"))

        self.assertTrue(healed.endswith(b"}\r\n"))
        self.assertNotIn(b"\n", healed.replace(b"\r\n", b""))

    def test_lf_project_stays_lf(self):
        healed = self.healed_bytes(self.ZEROED.encode("utf-8"))

        self.assertTrue(healed.endswith(b"}\n"))
        self.assertNotIn(b"\r", healed)

    def test_unplaced_project_gets_the_unplaced_constraints(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            data = json.loads(self.ZEROED)
            data["text_variables"] = {"PHANTASM_LAYOUT": "unplaced"}
            project = self.write_project(root / "1.2", json.dumps(data))

            with mock.patch.object(heal_clearance, "PHANTASM_ROOT", temp_dir):
                with contextlib.redirect_stdout(io.StringIO()):
                    self.assertEqual(heal_clearance.main([]), 0)

            healed = json.loads(project.read_text(encoding="utf-8"))
            self.assertEqual(healed["board"]["design_settings"]["rules"],
                             {**UNPLACED_RULES, **NEW_LAYOUT_RULES})
            default = healed["net_settings"]["classes"][0]
            for field, expected in UNPLACED_DEFAULT_CLASS.items():
                self.assertEqual(default[field], expected)

    def test_dry_run_and_explicit_path_leave_project_unchanged(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            project = Path(temp_dir) / "custom.kicad_pro"
            original = self.ZEROED.encode("utf-8")
            project.write_bytes(original)
            with mock.patch.object(heal_clearance, "PHANTASM_ROOT", temp_dir):
                with contextlib.redirect_stdout(io.StringIO()) as stdout:
                    self.assertEqual(
                        heal_clearance.main(["--dry-run", str(project)]), 0)
            self.assertEqual(project.read_bytes(), original)
            self.assertIn("would heal", stdout.getvalue())

    def test_candidate_and_release_projects_are_unchanged(self):
        for manifest, nested in (("candidate.json", False), ("release.json", False), ("release.json", True)):
            with self.subTest(manifest=manifest, nested=nested), tempfile.TemporaryDirectory() as directory:
                root = Path(directory)
                project = root / "source" / "phantasm.kicad_pro" if nested else root / "phantasm.kicad_pro"
                project.parent.mkdir(exist_ok=True)
                project.write_text(self.ZEROED, encoding="utf-8")
                with contextlib.redirect_stdout(io.StringIO()):
                    self.assertEqual(heal_clearance.main([str(project)]), 0)
                project.write_text(self.ZEROED, encoding="utf-8")
                original = project.read_bytes()
                (root / manifest).touch()
                with contextlib.redirect_stderr(io.StringIO()) as stderr:
                    self.assertEqual(heal_clearance.main([str(project)]), 1)
                self.assertIn("hash-manifested", stderr.getvalue())
                self.assertEqual(project.read_bytes(), original)

    def test_named_manifested_project_is_reported_by_path(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            snapshot = Path(temp_dir) / "quilter_incremental"
            snapshot.mkdir()
            project = snapshot / "phantasm.kicad_pro"
            project.write_text(self.ZEROED, encoding="utf-8")
            (snapshot / "SHA256SUMS.txt").write_text("", encoding="utf-8")
            with mock.patch.object(heal_clearance, "PHANTASM_ROOT", temp_dir):
                stderr = io.StringIO()
                with contextlib.redirect_stderr(stderr):
                    self.assertEqual(heal_clearance.main([str(project)]), 1)
        message = stderr.getvalue()
        self.assertIn("quilter_incremental", message)
        self.assertIn("hash-manifested", message)
        self.assertNotIn("no uploadable project files found", message)


if __name__ == "__main__":
    unittest.main()
