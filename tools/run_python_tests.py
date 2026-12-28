#!/usr/bin/env python3
"""Run every tracked Python unittest suite, rejecting empty discovery."""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryFile
import unittest

from git_files import git_nul_list

# Exit status of a --only run whose cases all skipped; a directory fails when
# every one of its files reports it.
ALL_SKIPPED = 77
# A hang guard: subprocess-heavy files run for minutes beside the other
# local CI lanes.
FILE_TIMEOUT = 900


class CaseResult(unittest.TextTestResult):
    executed = False

    def addSuccess(self, test):
        self.executed = True
        super().addSuccess(test)

    def addExpectedFailure(self, test, err):
        self.executed = True
        super().addExpectedFailure(test, err)

    def addSubTest(self, test, subtest, err):
        self.executed = True
        super().addSubTest(test, subtest, err)


def run_suite(parser, root, suite, only):
    paths = sorted((root / suite).glob(only or "test*.py"))
    if not paths:
        parser.error(f"no test files discovered in {suite}")
    failed = False
    executed = False
    for path in paths:
        tests = unittest.defaultTestLoader.discover(str(path.parent), pattern=path.name)
        if tests.countTestCases() == 0:
            parser.error(f"no test cases discovered in {path}")
        result = unittest.TextTestRunner(verbosity=2, resultclass=CaseResult).run(tests)
        executed |= result.executed
        failed |= not result.wasSuccessful()
    if failed:
        return 1
    if not executed:
        if only:
            return ALL_SKIPPED
        print(f"no unskipped test cases in {suite}", file=sys.stderr)
        return 1
    return 0


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        epilog="HS_PYTHON_TEST_TIMEOUT overrides the per-file timeout "
               f"(default: {FILE_TIMEOUT} seconds). "
               "HS_PYTHON_TEST_WORKERS sets the worker count "
               "(default: up to 8 available CPUs).")
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--suite", type=Path, help="Run only the test*.py files directly in this directory, relative to --root.")
    parser.add_argument("--only", help="With --suite, run only this test file of the directory.")
    parser.add_argument("--exclude", action="append", default=[], type=Path,
                        help="Skip this suite directory, relative to --root; repeatable.")
    args = parser.parse_args()
    if args.only is not None and args.suite is None:
        parser.error("--only requires --suite")
    if args.exclude and args.suite is not None:
        parser.error("--exclude cannot be combined with --suite")
    root = args.root.resolve()
    if args.suite is not None:
        return run_suite(parser, root, args.suite, args.only)

    paths = git_nul_list(root, "ls-files", "-z", "--", ":(glob)**/test*.py", timeout=None)
    excluded = {str(directory) for directory in args.exclude}
    files = sorted({(str(Path(path).parent), Path(path).name) for path in paths
                    if Path(path).name.startswith("test")
                    and (root / path).is_file()
                    and str(Path(path).parent) not in excluded})
    if not files:
        parser.error("no tracked Python test suites discovered")

    override = os.environ.get("HS_PYTHON_TEST_TIMEOUT")
    try:
        timeout = int(override) if override is not None else None
        if timeout is not None and timeout <= 0:
            raise ValueError
    except ValueError:
        parser.error("HS_PYTHON_TEST_TIMEOUT must be a positive integer (seconds)")

    try:
        workers = int(os.environ.get("HS_PYTHON_TEST_WORKERS", min(8, os.cpu_count() or 1)))
        if workers <= 0:
            raise ValueError
    except ValueError:
        parser.error("HS_PYTHON_TEST_WORKERS must be a positive integer")

    child_env = {**os.environ, "PYTHONIOENCODING": "utf-8"}

    def run_file(entry):
        directory, name = entry
        file_timeout = timeout or FILE_TIMEOUT
        command = [sys.executable, "-u", str(Path(__file__).resolve()), "--root",
                   str(root), "--suite", directory, "--only", name]
        # Descendants can inherit output handles when a timed-out worker exits.
        with (TemporaryFile(mode="w+t", encoding="utf-8", errors="replace") as stdout,
              TemporaryFile(mode="w+t", encoding="utf-8", errors="replace") as stderr):
            try:
                result = subprocess.run(command, cwd=root, check=False,
                                        stdout=stdout, stderr=stderr, timeout=file_timeout,
                                        env=child_env)
                status, diagnostic = result.returncode, ""
            except subprocess.TimeoutExpired:
                status = 1
                diagnostic = f"timed out: {(Path(directory) / name).as_posix()} ({file_timeout}s)\n"
            stdout.seek(0)
            stderr.seek(0)
            return directory, status, stdout.read(), diagnostic + stderr.read()

    failed = False
    unskipped = {directory: False for directory, _ in files}
    for stream in (sys.stdout, sys.stderr):
        if not stream.isatty():
            stream.reconfigure(encoding="utf-8")
    # One process per file; more workers than this oversubscribe the
    # subprocess-heavy suites until their timeouts trip.
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for completed in as_completed(pool.submit(run_file, entry) for entry in files):
            directory, status, stdout, stderr = completed.result()
            sys.stdout.write(stdout)
            sys.stderr.write(stderr)
            if status != ALL_SKIPPED:
                unskipped[directory] = True
                failed |= status != 0
    for directory, ran in unskipped.items():
        if not ran:
            print(f"no unskipped test cases in {directory}", file=sys.stderr)
            failed = True
    return int(failed)


if __name__ == "__main__":
    raise SystemExit(main())
