#!/usr/bin/env python3
"""End-to-end tests for commit_checks.sh over a commit range."""

import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from git_test_env import (git_run, isolated_env, require_tool, write_formatter_stub,
                          write_gate_stubs)

REPO = Path(__file__).resolve().parents[2]
CHECKS = REPO / "tools" / "commit_checks.sh"


class CommitRangeChecks(unittest.TestCase):
    def setUp(self):
        self.shell = require_tool(self, "sh")
        tmp = tempfile.TemporaryDirectory(ignore_cleanup_errors=True)
        self.addCleanup(tmp.cleanup)
        self.repo = Path(tmp.name) / "repo"
        self.repo.mkdir()
        self.env = isolated_env()
        self.git("init", "--quiet", "-b", "main")
        (self.repo / "README.md").write_bytes(b"valid\n")
        write_gate_stubs(self.repo)
        (self.repo / ".clang-format").write_bytes(b"BasedOnStyle: LLVM\n")
        self.formatter = write_formatter_stub(Path(tmp.name) / "clang-format")
        self.commit("base", "README.md", "tools", "tests", ".clang-format")

    def git(self, *args: str) -> subprocess.CompletedProcess[str]:
        return git_run(self.repo, *args, env=self.env)

    def commit(self, message: str, *paths: str) -> str:
        self.git("add", "--", *paths)
        self.git("commit", "--quiet", "-m", message)
        return self.git("rev-parse", "HEAD").stdout.strip()

    def write(self, name: str, text: str) -> str:
        (self.repo / name).write_text(text, encoding="utf-8", newline="\n")
        return name

    def check(self, *args: str) -> subprocess.CompletedProcess[str]:
        return subprocess.run(
            [self.shell, CHECKS.as_posix(), *args], cwd=self.repo,
            env=dict(self.env, CLANG_FORMAT=self.formatter.as_posix()),
            capture_output=True, text=True, check=False)

    def test_an_unformatted_file_in_the_range_fails(self):
        self.commit("good", self.write("good.cpp", "int good;\n"))
        self.commit("bad", self.write("bad.cpp", "int UNFORMATTED;\n"))
        done = self.check("main~2..main")
        self.assertNotEqual(done.returncode, 0)
        self.assertIn("clang-format failed: bad.cpp", done.stdout + done.stderr)
        self.assertIn("format violation", done.stderr)
        self.assertNotIn("good.cpp", done.stdout + done.stderr)

    def test_files_are_checked_as_of_the_tip(self):
        self.commit("bad", self.write("sample.cpp", "int UNFORMATTED;\n"))
        self.commit("fixed", self.write("sample.cpp", "int fixed;\n"))
        done = self.check("main~2..main")
        self.assertEqual(done.returncode, 0, done.stdout + done.stderr)

    def test_the_index_and_working_tree_are_ignored(self):
        self.commit("good", self.write("sample.cpp", "int good;\n"))
        self.write("sample.cpp", "int UNFORMATTED;\n")
        self.git("add", "sample.cpp")
        self.write("README.md", "BROKEN\n")
        done = self.check("main~1..main")
        self.assertEqual(done.returncode, 0, done.stdout + done.stderr)
        self.assertEqual(self.git("diff", "--cached", "--name-only").stdout, "sample.cpp\n")

    def test_whitespace_errors_in_the_range_fail(self):
        self.commit("trailing", self.write("notes.md", "trailing  \n"))
        done = self.check("main~1..main")
        self.assertNotEqual(done.returncode, 0)
        self.assertIn("range main~1..main whitespace errors", done.stdout + done.stderr)

    def test_malformed_ranges_are_rejected(self):
        for spec in ("main", "main..", "..main", "main...main", "main..absent"):
            with self.subTest(spec=spec):
                done = self.check(spec)
                self.assertEqual(done.returncode, 2, done.stdout + done.stderr)


if __name__ == "__main__":
    unittest.main()
