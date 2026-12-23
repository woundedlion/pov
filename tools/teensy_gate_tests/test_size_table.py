#!/usr/bin/env python3
"""Host tests for the `just teensy-size` summary table (tools/teensy_size_table.py).

Covers attributing teensy_size lines to the right env in a multi-env `pio run`
log and rendering them side-by-side.

Run:  python -m unittest discover -s tools/teensy_gate_tests
"""

import contextlib
import io
import runpy
import sys
import unittest
from unittest import mock
from pathlib import Path

TOOLS = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(TOOLS))

import teensy_size_table as tst   # noqa: E402

FIX = Path(__file__).resolve().parent / "fixtures"


def _env_chunk(env, teensy_size_fixture=None, extra=()):
    lines = [f"Processing {env} (board: teensy40; framework: arduino; "
             f"platform: teensy@5.0.0)",
             "Building in release mode"]
    if teensy_size_fixture:
        lines += (FIX / teensy_size_fixture).read_text(
            encoding="utf-8").splitlines()
    lines += list(extra)
    return lines


class SplitByEnv(unittest.TestCase):
    def test_attributes_size_lines_to_the_emitting_env(self):
        log = (["PlatformIO Core 6.1.19"]
               + _env_chunk("holosphere", "good_teensy_size.txt")
               + _env_chunk("phantasm", "broken_over_cap_teensy_size.txt"))
        sizes = tst.collect_sizes(tst.split_by_env(log))
        self.assertEqual(list(sizes), ["holosphere", "phantasm"])
        # good fixture: FLASH code 158,788 / broken fixture: 1,958,788
        self.assertEqual(sizes["holosphere"]["flash"]["components"]["code"],
                         158788)
        self.assertEqual(sizes["phantasm"]["flash"]["components"]["code"],
                         1958788)

    def test_preamble_before_first_env_is_dropped(self):
        # A teensy_size-shaped line before any "Processing" banner must not be
        # attributed to the first env (there is nothing to attribute it to).
        stray = "teensy_size:   RAM2: variables:1   free for malloc/new: 2"
        log = [stray] + _env_chunk("holosphere", "good_teensy_size.txt")
        sizes = tst.collect_sizes(tst.split_by_env(log))
        self.assertEqual(sizes["holosphere"]["ram2"]["components"]["variables"],
                         497920)

    def test_env_without_size_output_still_listed(self):
        log = (_env_chunk("holosphere", "good_teensy_size.txt")
               + _env_chunk("phantasm8", extra=["*** [link] Error 1"]))
        sizes = tst.collect_sizes(tst.split_by_env(log))
        self.assertEqual(list(sizes), ["holosphere", "phantasm8"])
        self.assertEqual(sizes["phantasm8"], {})

    def test_repeated_env_banner_joins_one_chunk(self):
        log = (_env_chunk("holosphere")
               + _env_chunk("phantasm")
               + _env_chunk("holosphere", "good_teensy_size.txt"))
        sizes = tst.collect_sizes(tst.split_by_env(log))
        self.assertEqual(list(sizes), ["holosphere", "phantasm"])
        self.assertEqual(sizes["holosphere"]["ram1"]["components"]["code"],
                         62240)
        self.assertEqual(sizes["phantasm"], {})


class RenderTable(unittest.TestCase):
    def test_renders_all_regions_and_dashes_for_failed_env(self):
        log = (_env_chunk("holosphere", "good_teensy_size.txt")
               + _env_chunk("phantasm8"))
        sizes = tst.collect_sizes(tst.split_by_env(log))
        table = tst.render_table(sizes)
        header = table.splitlines()[0]
        self.assertIn("holosphere", header)
        self.assertIn("phantasm8", header)
        rows = {line.split("  ")[0].strip(): line
                for line in table.splitlines()[2:]}
        self.assertEqual(set(rows), {label for _, _, label in tst._ROWS})
        code = sizes["holosphere"]["ram1"]["components"]["code"]
        self.assertIn(f"{code:,}", rows["RAM1 code (teensy_size)"])
        self.assertIn("444,016", rows["RAM1 used (gate total)"])
        self.assertIn("26,368", rows["RAM2 free (malloc/new)"])
        # phantasm8 produced no size output -> '-' cells, not a dropped column.
        self.assertTrue(rows["FLASH code"].rstrip().endswith("-"))


class Main(unittest.TestCase):
    def setUp(self):
        self.enterContext(mock.patch.dict(tst.os.environ))
        for name in tst.teensy_size_trail.BUILD_OVERRIDES:
            tst.os.environ.pop(name, None)

    class _FakePio:
        def __init__(self, lines, rc):
            self.stdout = io.StringIO("".join(f"{line}\n" for line in lines))
            self.rc = rc

        def wait(self):
            return self.rc

    def _run(self, lines, rc):
        for target, name, value in (
                (tst.shutil, "which", "pio"),
                (tst.subprocess, "Popen", self._FakePio(lines, rc))):
            patcher = mock.patch.object(target, name, return_value=value)
            patcher.start()
            self.addCleanup(patcher.stop)
        err = io.StringIO()
        with contextlib.redirect_stdout(io.StringIO()):
            with contextlib.redirect_stderr(err):
                return tst.main(["holosphere"]), err.getvalue()

    def test_malformed_size_line_still_propagates_the_pio_exit_code(self):
        log = _env_chunk("holosphere", extra=[
            "teensy_size:   FLASH: unavailable   free for files: 1883136"])
        rc, err = self._run(log, 3)
        self.assertEqual(rc, 3)
        self.assertIn("unparsable teensy_size output", err)

    def test_each_build_line_reaches_a_redirected_stdout_before_the_next(self):
        raw = io.BytesIO()
        pio = self._FakePio([], 0)

        def lines():
            for index in range(3):
                yield f"compiling {index}\n"
                self.assertIn(f"compiling {index}\n".encode(), raw.getvalue())

        pio.stdout = lines()
        with (mock.patch.object(tst.shutil, "which", return_value="pio"),
              mock.patch.object(tst.subprocess, "Popen", return_value=pio),
              mock.patch.object(sys, "argv", [tst.__file__, "holosphere"]),
              mock.patch.object(sys, "stdout", io.TextIOWrapper(raw, encoding="utf-8", newline="")),
              self.assertRaises(SystemExit) as done):
            runpy.run_path(tst.__file__, run_name="__main__")
        self.assertEqual(done.exception.code, 0)

    def test_a_clean_run_returns_the_pio_exit_code(self):
        log = _env_chunk("holosphere", "good_teensy_size.txt")
        self.assertEqual(self._run(log, 0)[0], 0)

    def test_record_trail_runs_after_a_successful_build_and_is_nonfatal(self):
        for build_status in (0, 3):
            with self.subTest(build_status=build_status):
                events = []
                process = self._FakePio(_env_chunk("phantasm"), build_status)
                process.wait = lambda: events.append("built") or build_status
                with mock.patch.object(tst.shutil, "which", return_value="pio"), \
                        mock.patch.object(tst.teensy_size_trail, "working_tree",
                                          side_effect=lambda: events.append("snapshot") or "pre-build") as snapshot, \
                        mock.patch.object(tst.subprocess, "Popen", return_value=process) as build, \
                        mock.patch.object(tst.subprocess, "call", side_effect=lambda argv: events.append(argv) or 1), \
                        contextlib.redirect_stdout(io.StringIO()):
                    self.assertEqual(tst.main(["--record-trail"]), build_status)
                self.assertEqual(build.call_args.args[0], ["pio", "run"])
                snapshot.assert_called_once_with()
                expected = ["snapshot", "built"]
                if build_status == 0:
                    expected.append([sys.executable, str(TOOLS / "teensy_size_trail.py"),
                                     "record", "--built", "--tree", "pre-build", "--env=phantasm"])
                self.assertEqual(events, expected)

    def test_build_overrides_build_without_recording(self):
        for variable in tst.teensy_size_trail.BUILD_OVERRIDES:
            with self.subTest(variable=variable):
                errors = io.StringIO()
                with mock.patch.dict(tst.os.environ, {variable: "override"}, clear=True), \
                        mock.patch.object(tst.shutil, "which", return_value="pio"), \
                        mock.patch.object(tst.teensy_size_trail, "working_tree") as snapshot, \
                        mock.patch.object(tst.subprocess, "Popen", return_value=self._FakePio([], 0)) as build, \
                        mock.patch.object(tst.subprocess, "call") as record, \
                        contextlib.redirect_stderr(errors):
                    self.assertEqual(tst.main(["--record-trail"]), 0)
                build.assert_called_once()
                snapshot.assert_not_called()
                record.assert_not_called()
                self.assertIn(f"{variable} overrides build inputs", errors.getvalue())

    def test_failed_snapshot_builds_without_recording(self):
        errors = io.StringIO()
        with mock.patch.object(tst.shutil, "which", return_value="pio"), \
                mock.patch.object(tst.teensy_size_trail, "working_tree",
                                  side_effect=tst.teensy_size_trail.GitError("no git tree")), \
                mock.patch.object(tst.subprocess, "Popen", return_value=self._FakePio([], 0)) as build, \
                mock.patch.object(tst.subprocess, "call") as record, \
                contextlib.redirect_stderr(errors):
            self.assertEqual(tst.main(["--record-trail"]), 0)
        build.assert_called_once()
        record.assert_not_called()
        self.assertIn("recording skipped", errors.getvalue())

    def test_record_uses_the_snapshot_from_before_the_build(self):
        source_tree = "pre-build"

        def build(*args, **kwargs):
            nonlocal source_tree
            source_tree = "edited-during-build"
            return self._FakePio(_env_chunk("bench"), 0)

        with mock.patch.object(tst.shutil, "which", return_value="pio"), \
                mock.patch.object(tst.teensy_size_trail, "working_tree",
                                  side_effect=lambda: source_tree) as snapshot, \
                mock.patch.object(tst.subprocess, "Popen", side_effect=build), \
                mock.patch.object(tst.subprocess, "call", return_value=0) as record, \
                contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(tst.main(["--record-trail"]), 0)
        snapshot.assert_called_once_with()
        self.assertEqual(source_tree, "edited-during-build")
        self.assertEqual(record.call_args.args[0], [
            sys.executable, str(TOOLS / "teensy_size_trail.py"),
            "record", "--built", "--tree", "pre-build", "--env=bench"])

    def test_bare_run_leaves_environment_selection_to_platformio(self):
        with mock.patch.object(tst.shutil, "which", return_value="pio"), \
                mock.patch.object(tst.subprocess, "Popen", return_value=self._FakePio([], 0)) as build:
            self.assertEqual(tst.main([]), 0)
        self.assertEqual(build.call_args.args[0], ["pio", "run"])

    def test_default_build_without_environment_banners_skips_recording(self):
        with mock.patch.object(tst.shutil, "which", return_value="pio"), \
                mock.patch.object(tst.subprocess, "Popen", return_value=self._FakePio([], 0)) as build, \
                mock.patch.object(tst.subprocess, "call") as record, \
                mock.patch.object(tst.teensy_size_trail, "working_tree", return_value="pre-build"):
            self.assertEqual(tst.main(["--record-trail"]), 0)
        self.assertEqual(build.call_args.args[0], ["pio", "run"])
        record.assert_not_called()

    def test_record_trail_records_only_the_requested_environments(self):
        lines = _env_chunk("phantasm") + _env_chunk("bench") + _env_chunk("phantasm")
        with mock.patch.object(tst.shutil, "which", return_value="pio"), \
                mock.patch.object(tst.subprocess, "Popen", return_value=self._FakePio(lines, 0)) as build, \
                mock.patch.object(tst.subprocess, "call", return_value=0) as record, \
                mock.patch.object(tst.teensy_size_trail, "working_tree", return_value="pre-build"), \
                contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(tst.main(["--record-trail", "phantasm", "bench"]), 0)
        self.assertEqual(build.call_args.args[0], ["pio", "run", "-e", "phantasm", "-e", "bench"])
        self.assertEqual(record.call_args.args[0],
                         [sys.executable, str(TOOLS / "teensy_size_trail.py"),
                          "record", "--built", "--tree", "pre-build", "--env=phantasm", "--env=bench"])

    def test_record_trail_survives_a_malformed_size_summary(self):
        lines = _env_chunk("phantasm", extra=[
            "teensy_size:   FLASH: unavailable   free for files: 1883136"])
        errors = io.StringIO()
        with mock.patch.object(tst.shutil, "which", return_value="pio"), \
                mock.patch.object(tst.subprocess, "Popen", return_value=self._FakePio(lines, 0)), \
                mock.patch.object(tst.subprocess, "call", return_value=0) as record, \
                mock.patch.object(tst.teensy_size_trail, "working_tree", return_value="pre-build"), \
                contextlib.redirect_stdout(io.StringIO()), \
                contextlib.redirect_stderr(errors):
            self.assertEqual(tst.main(["--record-trail", "phantasm"]), 0)
        record.assert_called_once_with([
            sys.executable, str(TOOLS / "teensy_size_trail.py"),
            "record", "--built", "--tree", "pre-build", "--env=phantasm"])
        self.assertIn("table omitted", errors.getvalue())


if __name__ == "__main__":
    unittest.main()
