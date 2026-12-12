"""Behavioral checks for tracked Python suite discovery."""

from pathlib import Path

import subprocess
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from git_test_env import git_run, isolated_env

LIVE = ("import unittest\nclass Live(unittest.TestCase):\n"
        "    def test_live(self): self.assertTrue(True)\n")

RUNNER = Path(__file__).resolve().parents[1] / "run_python_tests.py"


class PythonRunner(unittest.TestCase):
    def run_fixture(self, source=None, extra=None, excluded=None, args=(), deleted=False,
                    timeout=None, workers=None, io_encoding=None, root_test=None):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            git_run(root, "init", "--quiet")
            def track(name, text):
                path = root / name
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text(text, encoding="utf-8")
                git_run(root, "add", "--", name)

            if root_test is not None:
                track("test_example.py", root_test)
            if source is not None:
                track("new_suite/test_sample.py", source)
            if extra is not None:
                track("new_suite/test_extra.py", extra)
                if deleted:
                    (root / "new_suite/test_extra.py").unlink()
            if excluded is not None:
                track("excluded_suite/test_excluded.py", excluded)
            env = isolated_env()
            if timeout is not None:
                env["HS_PYTHON_TEST_TIMEOUT"] = str(timeout)
            if workers is not None:
                env["HS_PYTHON_TEST_WORKERS"] = workers
            if io_encoding is not None:
                env["PYTHONIOENCODING"] = io_encoding
                env["PYTHONUTF8"] = "0"
            return subprocess.run([sys.executable, str(RUNNER), "--root", str(root), *args],
                                  capture_output=True, encoding="utf-8", check=False, env=env,
                                  timeout=60 if timeout is not None else None)

    def test_worker_output_survives_a_legacy_stdio_encoding(self):
        source = ("import sys, unittest\n"
                  "class UnicodeOutput(unittest.TestCase):\n"
                  "    def test_output(self):\n"
                  "        print('\\u6f22')\n"
                  "        print('\\u5b57', file=sys.stderr)\n")
        result = self.run_fixture(source, io_encoding="cp1252")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("\u6f22", result.stdout)
        self.assertIn("\u5b57", result.stderr)

    def test_timeout_identifies_the_worker_and_keeps_partial_output(self):
        hung = ("import sys, time, unittest\n"
                "class Hung(unittest.TestCase):\n"
                "    def test_hung(self):\n"
                "        print('partial stdout')\n"
                "        print('partial stderr', file=sys.stderr)\n"
                "        time.sleep(60)\n")
        result = self.run_fixture(hung, extra=LIVE, timeout=12)
        self.assertEqual(result.returncode, 1)
        self.assertIn("timed out: new_suite/test_sample.py (12s)", result.stderr)
        self.assertIn("partial stdout", result.stdout, result.stderr)
        self.assertIn("partial stderr", result.stderr)
        self.assertIn("test_live", result.stderr)

    def test_workers_must_be_a_positive_integer(self):
        for workers in ("bad", "0", "-1"):
            with self.subTest(workers=workers):
                result = self.run_fixture(LIVE, workers=workers)
                self.assertEqual(result.returncode, 2)
                self.assertIn("HS_PYTHON_TEST_WORKERS must be a positive integer", result.stderr)
                self.assertNotIn("Traceback", result.stderr)
        result = self.run_fixture(LIVE, workers="1")
        self.assertEqual(result.returncode, 0, result.stderr)

    def test_windows_abort_status_is_a_failure(self):
        result = self.run_fixture("import os\nos._exit(3)\n", extra=LIVE)
        self.assertNotEqual(result.returncode, 0)

    def test_failing_root_test_is_discovered_alongside_nested_suite(self):
        result = self.run_fixture(LIVE, root_test=LIVE.replace("True(True)", "True(False)"))
        self.assertEqual(result.returncode, 1, result.stderr)
        self.assertIn("test_example.py", result.stderr)

    def test_empty_suite_fails(self):
        result = self.run_fixture("# no cases\n")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("no test cases discovered in", result.stderr)
        self.assertIn("test_sample.py", result.stderr)
        self.assertNotIn("Traceback", result.stderr)

    def test_unstaged_deleted_test_is_not_discovered(self):
        result = self.run_fixture(LIVE, extra=LIVE, deleted=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertNotIn("test_extra.py", result.stderr)

    def test_entirely_skipped_suite_fails(self):
        skipped = ("import unittest\n@unittest.skip('fixture')\n"
                   "class Skipped(unittest.TestCase):\n"
                   "    def test_skipped(self): pass\n")
        result = self.run_fixture(skipped, extra=skipped)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("no unskipped test cases in new_suite", result.stderr)

    def test_setup_skips_require_an_executed_case(self):
        skipped = ("import unittest\nclass Skipped(unittest.TestCase):\n"
                   "    @classmethod\n    def setUpClass(cls): raise unittest.SkipTest('fixture')\n"
                   "    def test_skipped(self): pass\n")
        result = self.run_fixture(skipped)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("no unskipped test cases", result.stderr)
        result = self.run_fixture(skipped + LIVE)
        self.assertEqual(result.returncode, 0, result.stderr)

    def test_an_excluded_suite_does_not_run(self):
        failing = ("import unittest\nclass Failing(unittest.TestCase):\n"
                   "    def test_fails(self): self.fail('ran')\n")
        self.assertNotEqual(self.run_fixture(LIVE, excluded=failing).returncode, 0)
        result = self.run_fixture(LIVE, excluded=failing, args=("--exclude", "excluded_suite"))
        self.assertEqual(result.returncode, 0, result.stderr)

    def test_new_suite_is_discovered_and_failure_propagates(self):
        source = ("import unittest\nclass Sample(unittest.TestCase):\n"
                  "    def test_value(self):\n        self.assertEqual(1, VALUE)\n")
        result = self.run_fixture(source.replace("VALUE", "1"))
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertNotEqual(self.run_fixture(source.replace("VALUE", "2")).returncode, 0)


if __name__ == "__main__":
    unittest.main()
