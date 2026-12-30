import contextlib
import io
import os
import stat
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

GEN = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(GEN))

import kicad_common  # noqa: E402
import sexp  # noqa: E402

MAJOR, MINOR, PATCH = kicad_common.KICAD_VERSION.split(".")
ADJACENT_PATCH = f"{MAJOR}.{MINOR}.{int(PATCH) + 1}"


class PropertyValueTests(unittest.TestCase):
    def test_property_lookup_skips_incomplete_nodes_and_preserves_defaults(self):
        node = ["footprint", [], ["property"], ["property", "Reference"],
                ["property", "Value", "LED"], ["property", "Reference", "D1"]]
        self.assertEqual(kicad_common.property_value(node, "Reference"), "D1")
        self.assertEqual(kicad_common.property_value(node, "Value"), "LED")
        self.assertIsNone(kicad_common.property_value(node, "Missing"))
        self.assertEqual(kicad_common.property_value(node, "Missing", "?"), "?")


class FindKicadCliTests(unittest.TestCase):
    def test_version_agrees_with_pinned_major_and_minor(self):
        self.assertEqual(tuple(map(int, kicad_common.KICAD_VERSION.split(".")[:2])),
                         (sexp.KICAD_MAJOR, sexp.KICAD_MINOR))

    def resolve(self, reported, installs=None):
        with mock.patch.dict(os.environ, {}, clear=True), \
                mock.patch.object(kicad_common.glob, "glob",
                                  return_value=installs or []), \
                mock.patch.object(kicad_common.shutil, "which", return_value="kicad-cli"), \
                mock.patch.object(kicad_common.subprocess, "run",
                                  return_value=subprocess.CompletedProcess(
                                      [], 0, stdout=reported)) as run:
            result = kicad_common.find_kicad_cli()
        self.assertEqual(run.call_args.args[0][-1], "--version")
        return result

    def test_exact_release_on_path(self):
        self.assertEqual(self.resolve(kicad_common.KICAD_VERSION), "kicad-cli")

    def test_missing_path_binary_reports_not_found(self):
        with mock.patch.dict(os.environ, {}, clear=True), \
                mock.patch.object(kicad_common.glob, "glob", return_value=[]), \
                mock.patch.object(kicad_common.shutil, "which", return_value=None), \
                mock.patch.object(kicad_common, "kicad_cli_version") as version, \
                self.assertRaisesRegex(SystemExit, "no kicad-cli found"):
            kicad_common.find_kicad_cli()
        version.assert_not_called()

    def test_adjacent_patch_is_rejected(self):
        with self.assertRaises(SystemExit):
            self.resolve(ADJACENT_PATCH)

    def test_windows_directory_does_not_substitute_for_reported_version(self):
        cli = r"C:\Program Files\KiCad\10.0\bin\kicad-cli.exe"
        with self.assertRaises(SystemExit):
            self.resolve(ADJACENT_PATCH, [cli])
        self.assertEqual(self.resolve(kicad_common.KICAD_VERSION, [cli]), cli)

    def test_env_override_requires_exact_release(self):
        with tempfile.TemporaryDirectory() as directory:
            cli = Path(directory) / "kicad-cli"
            cli.touch()
            with mock.patch.dict(os.environ, {"KICAD_CLI": str(cli)}), \
                    mock.patch.object(kicad_common, "kicad_cli_version",
                                      return_value=ADJACENT_PATCH), \
                    self.assertRaisesRegex(SystemExit, "KICAD_CLI reports KiCad"):
                kicad_common.find_kicad_cli()

    def test_pinned_env_override_precedes_discovery(self):
        with tempfile.TemporaryDirectory() as directory:
            cli = Path(directory) / "kicad-cli"
            cli.touch()
            with mock.patch.dict(os.environ, {"KICAD_CLI": str(cli)}), \
                    mock.patch.object(kicad_common.glob, "glob") as discover, \
                    mock.patch.object(kicad_common, "kicad_cli_version",
                                      return_value=kicad_common.KICAD_VERSION) as version:
                self.assertEqual(kicad_common.find_kicad_cli(), str(cli))
            version.assert_called_once_with(str(cli))
            discover.assert_not_called()

    def test_pinned_path_binary_survives_an_unpinned_stock_install(self):
        stock = r"C:\Program Files\KiCad\9.0\bin\kicad-cli.exe"
        with mock.patch.dict(os.environ, {}, clear=True), \
                mock.patch.object(kicad_common.glob, "glob", return_value=[stock]), \
                mock.patch.object(kicad_common.shutil, "which", return_value="kicad-cli"), \
                mock.patch.object(kicad_common, "kicad_cli_version",
                                  side_effect=lambda path: kicad_common.KICAD_VERSION
                                  if path == "kicad-cli" else "9.0.0"):
            self.assertEqual(kicad_common.find_kicad_cli(), "kicad-cli")

    def test_missing_override_fails_without_discovery(self):
        with tempfile.TemporaryDirectory() as directory:
            cli = str(Path(directory) / "missing-kicad-cli")
            with mock.patch.dict(os.environ, {"KICAD_CLI": cli}), \
                    mock.patch.object(kicad_common.glob, "glob") as discover, \
                    mock.patch.object(kicad_common, "kicad_cli_version") as version, \
                    self.assertRaises(SystemExit) as caught:
                kicad_common.find_kicad_cli()
            self.assertIn(cli, str(caught.exception))
            self.assertIn("KICAD_CLI", str(caught.exception))
            discover.assert_not_called()
            version.assert_not_called()

    def test_unreadable_release(self):
        for error in (OSError(), subprocess.CalledProcessError(1, ["kicad-cli", "--version"])):
            with self.subTest(error=error), mock.patch.object(
                    kicad_common.subprocess, "run", side_effect=error):
                self.assertIsNone(kicad_common.kicad_cli_version("kicad-cli"))

    def test_release_candidate_retains_its_version_suffix(self):
        with mock.patch.object(kicad_common.subprocess, "run") as run:
            run.return_value.stdout = kicad_common.KICAD_VERSION + "-rc1\n"
            self.assertEqual(kicad_common.kicad_cli_version("cli"), kicad_common.KICAD_VERSION + "-rc1")

    def test_release_without_a_patch_is_rejected(self):
        with self.assertRaises(SystemExit):
            self.resolve(f"{MAJOR}.{MINOR}")


class KicadCliTests(unittest.TestCase):
    """Resolution is deferred to first use: find_kicad_cli() exits when no
    install is the pinned release."""

    def setUp(self):
        patcher = mock.patch.object(kicad_common, "_KCLI", None)
        patcher.start()
        self.addCleanup(patcher.stop)

    def test_resolves_once_and_memoizes(self):
        with mock.patch.object(kicad_common, "find_kicad_cli",
                               return_value="kicad-cli") as find:
            self.assertEqual(kicad_common.kicad_cli(), "kicad-cli")
            self.assertEqual(kicad_common.kicad_cli(), "kicad-cli")
        find.assert_called_once_with()

    def test_importing_a_gate_module_resolves_nothing(self):
        code = (f"import sys;sys.path.insert(0,{str(GEN)!r});"
                "import analyze_candidates,check,fab,pcb")
        with tempfile.TemporaryDirectory() as directory:
            env = {**os.environ, "KICAD_CLI": str(Path(directory) / "missing-kicad-cli")}
            result = subprocess.run([sys.executable, "-c", code], cwd=directory,
                                    env=env, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)


class ExportNetlistTests(unittest.TestCase):
    """The netlist gates run from a shell; a failed export must read as one."""

    def export(self, error):
        with mock.patch.object(kicad_common.subprocess, "run",
                               side_effect=error), \
                self.assertRaises(SystemExit) as caught:
            kicad_common.export_netlist("kicad-cli", "phantasm.kicad_sch")
        return str(caught.exception)

    def test_reports_a_missing_kicad_cli(self):
        message = self.export(FileNotFoundError())
        self.assertIn("kicad-cli not found: kicad-cli", message)
        self.assertIn("KICAD_CLI", message)

    def test_reports_a_failed_export(self):
        with contextlib.redirect_stderr(io.StringIO()) as stderr:
            message = self.export(subprocess.CalledProcessError(
                2, [], stderr="schematic is broken\n"))
        self.assertIn("schematic is broken", stderr.getvalue())
        self.assertIn("kicad-cli exited 2", message)
        self.assertIn("phantasm.kicad_sch", message)

    def test_rejects_unannotated_power_symbols_on_success(self):
        result = subprocess.CompletedProcess([], 0, stdout="", stderr="")
        schematic = '(kicad_sch (symbol (property "Reference" "#PWR") (unit 1)))'
        with mock.patch.object(kicad_common.subprocess, "run", return_value=result), \
                mock.patch("builtins.open", mock.mock_open(read_data=schematic)), \
                self.assertRaisesRegex(SystemExit, "unannotated or duplicate"):
            kicad_common.export_netlist("kicad-cli", "phantasm.kicad_sch")

    def test_surfaces_annotation_warnings_from_either_stream(self):
        schematic = '(kicad_sch (symbol (property "Reference" "U1") (unit 1)))'
        warning = "Warning: schematic has annotation errors"
        for stream in ("stdout", "stderr"):
            with self.subTest(stream=stream):
                result = subprocess.CompletedProcess([], 0, stdout="", stderr="")
                setattr(result, stream, warning)
                captured = io.StringIO()
                with mock.patch("builtins.open", mock.mock_open(read_data=schematic)), \
                        contextlib.redirect_stderr(captured):
                    kicad_common.require_annotated_export(result, "board.sch")
                self.assertIn(warning, captured.getvalue())

    def test_allows_descriptive_refs_and_distinct_units(self):
        schematic = '(kicad_sch (symbol (property "Reference" "U_MCU") (unit 1)) (symbol (property "Reference" "U1") (unit 1)) (symbol (property "Reference" "U1") (unit 2)))'
        with mock.patch("builtins.open", mock.mock_open(read_data=schematic)):
            kicad_common.require_annotated_export(
                subprocess.CompletedProcess([], 0, stdout="", stderr=""), "board.sch")

    def test_parse_failure_names_the_schematic(self):
        with mock.patch("builtins.open", mock.mock_open(read_data="(kicad_sch")), \
                self.assertRaisesRegex(ValueError, r"board\.sch: "):
            kicad_common.require_annotated_export(
                subprocess.CompletedProcess([], 0, stdout="", stderr=""), "board.sch")

    def test_implicit_unit_one_matches_explicit_spellings(self):
        for unit in ("1", "01"):
            schematic = ('(kicad_sch (symbol (property "Reference" "U1")) '
                         f'(symbol (property "Reference" "U1") (unit {unit})))')
            with mock.patch("builtins.open", mock.mock_open(read_data=schematic)), \
                    self.assertRaisesRegex(SystemExit, "duplicate"):
                kicad_common.require_annotated_export(
                    subprocess.CompletedProcess([], 0, stdout="", stderr=""), "board.sch")

    def test_rejects_duplicate_ref_and_unit(self):
        schematic = '(kicad_sch (symbol (property "Reference" "#PWR001") (unit 1)) (symbol (property "Reference" "#PWR001") (unit 1)))'
        with mock.patch("builtins.open", mock.mock_open(read_data=schematic)), \
                self.assertRaisesRegex(SystemExit, "duplicate"):
            kicad_common.require_annotated_export(
                subprocess.CompletedProcess([], 0, stdout="", stderr=""), "board.sch")


class RequireWritableTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.path = Path(directory.name) / "phantasm.kicad_pcb"

    def refusal(self, **kwargs):
        with self.assertRaises(SystemExit) as caught:
            kicad_common.require_writable(self.path, False, **kwargs)
        return str(caught.exception)

    def test_allows_an_absent_target(self):
        self.assertIsNone(kicad_common.require_writable(self.path, False))

    def test_allows_a_forced_overwrite(self):
        self.path.write_text("routed", encoding="utf-8")

        self.assertIsNone(kicad_common.require_writable(self.path, True))

    def test_refuses_an_existing_target(self):
        self.path.write_text("routed", encoding="utf-8")

        message = self.refusal()
        self.assertIn(f"refusing to overwrite {self.path}", message)
        self.assertIn("routing, vias, silk, hand edits", message)
        self.assertIn("--force", message)

    def test_states_the_caller_reason(self):
        self.path.write_text("routed", encoding="utf-8")

        message = self.refusal(reason="It is the fabrication source.")
        self.assertIn("It is the fabrication source.", message)
        self.assertNotIn("routing, vias, silk, hand edits", message)

    def test_names_the_authorizing_flag(self):
        self.path.write_text("routed", encoding="utf-8")

        message = self.refusal(flag="--force-teensy-library")
        self.assertIn("Re-run with --force-teensy-library", message)


class FormatCoordinateTests(unittest.TestCase):
    def test_six_decimal_coordinates_and_canonical_zero(self):
        self.assertEqual(kicad_common.fmt(1.234567), "1.234567")
        self.assertEqual(kicad_common.fmt(-0.0000001), "0")
        self.assertEqual(kicad_common.fmt(1.9999999), "2")
        self.assertEqual(kicad_common.fmt(12.5), "12.5")


class AtomicWriteTests(unittest.TestCase):
    def test_failed_replace_keeps_original(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "board.kicad_sch"
            path.write_text("original", encoding="utf-8")
            with mock.patch.object(kicad_common.os, "replace", side_effect=OSError("failed")):
                with self.assertRaises(OSError):
                    kicad_common.atomic_write_text(path, "replacement")
            self.assertEqual(path.read_text(encoding="utf-8"), "original")
            self.assertEqual(list(Path(directory).iterdir()), [path])
            kicad_common.atomic_write_text(path, "complete\n")
            self.assertEqual(path.read_bytes(), b"complete\n")

    def test_replacement_takes_the_target_mode(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "board.kicad_sch"
            path.write_text("original", encoding="utf-8")
            with mock.patch.object(kicad_common, "replacement_mode",
                                   return_value=0o640) as mode, \
                    mock.patch.object(kicad_common.os, "chmod") as chmod:
                kicad_common.atomic_write_text(path, "replacement")
            mode.assert_called_once_with(path)
            self.assertEqual(chmod.call_args.args[1], 0o640)
            self.assertNotEqual(Path(chmod.call_args.args[0]), path)

    @unittest.skipUnless(os.name == "posix", "POSIX permission bits")
    def test_rewrite_keeps_permission_bits(self):
        self.addCleanup(os.umask, os.umask(0o022))
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "board.kicad_sch"
            path.write_text("original", encoding="utf-8")
            path.chmod(0o640)
            kicad_common.atomic_write_text(path, "replacement")
            self.assertEqual(stat.S_IMODE(path.stat().st_mode), 0o640)
            fresh = Path(directory) / "fresh.kicad_sch"
            kicad_common.atomic_write_text(fresh, "new")
            self.assertEqual(stat.S_IMODE(fresh.stat().st_mode), 0o644)

    def test_replacement_mode_reads_the_existing_target(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "board.kicad_sch"
            path.write_text("original", encoding="utf-8")
            self.assertEqual(kicad_common.replacement_mode(path),
                             stat.S_IMODE(path.stat().st_mode))
            umask = os.umask(0)
            os.umask(umask)
            self.assertEqual(kicad_common.replacement_mode(Path(directory) / "absent"),
                             0o666 & ~umask)


class UidTests(unittest.TestCase):
    def test_comprehensions_and_generators_use_the_enclosing_function(self):
        kicad_common.reset_uid_sequence()
        self.addCleanup(kicad_common.reset_uid_sequence)
        direct = kicad_common.uid()
        kicad_common.reset_uid_sequence()
        self.assertEqual([kicad_common.uid() for _ in range(1)], [direct])
        kicad_common.reset_uid_sequence()
        self.assertEqual(next(kicad_common.uid() for _ in range(1)), direct)


if __name__ == "__main__":
    unittest.main()
