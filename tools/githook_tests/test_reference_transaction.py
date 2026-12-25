#!/usr/bin/env python3
"""Host tests for .githooks/reference-transaction fast-forward enforcement.

The hook refuses every non-fast-forward move of refs/heads/master unless a
one-shot token names the target commit (full or abbreviated SHA), the current
commit for deletion, or ANY.

Run:  python -m unittest discover -s tools/githook_tests
"""

import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from git_test_env import git_run, isolated_env, require_tool

REPO = Path(__file__).resolve().parents[2]
HOOK = REPO / ".githooks" / "reference-transaction"
ZERO = "0" * 40
MASTER = "refs/heads/master"


class ReferenceTransactionHook(unittest.TestCase):
    def setUp(self):
        self.shell = require_tool(self, "sh")
        tmp = tempfile.TemporaryDirectory(ignore_cleanup_errors=True)
        self.addCleanup(tmp.cleanup)
        self.repo = Path(tmp.name)
        self.git("init", "--quiet", "-b", "master")

        # base <- one <- two (branch ahead); side branches from base.
        self.git("commit", "--allow-empty", "--quiet", "-m", "base")
        self.base = self.rev("HEAD")
        self.git("commit", "--allow-empty", "--quiet", "-m", "one")
        self.one = self.rev("HEAD")
        self.git("checkout", "--quiet", "-b", "ahead")
        self.git("commit", "--allow-empty", "--quiet", "-m", "two")
        self.two = self.rev("HEAD")
        self.git("checkout", "--quiet", "-b", "other", self.base)
        self.git("commit", "--allow-empty", "--quiet", "-m", "side")
        self.side = self.rev("HEAD")
        self.git("checkout", "--quiet", "master")

        # Installed last: the fixture commits above must not be gated.
        hooks = self.repo / ".git" / "hooks"
        hooks.mkdir(exist_ok=True)
        self.installed = hooks / "reference-transaction"
        shutil.copy(HOOK, self.installed)
        os.chmod(self.installed, 0o755)
        self.git("config", "core.hooksPath", str(hooks))
        self.token = self.repo / ".git" / "hs-allow-nonff"
        self.log = self.repo / ".git" / "hs-nonff.log"

    def git(self, *args, check=True):
        return git_run(self.repo, *args, check=check)

    def rev(self, ref: str) -> str:
        return self.git("rev-parse", "--verify", ref).stdout.strip()

    def hook(self, *lines: str, phase: str = "prepared"):
        """Feed transaction lines to the hook the way git does.

        stdin is written as bytes: text mode rewrites each newline to CRLF on
        Windows, which leaves a stray CR on the ref name the hook matches.
        """
        done = subprocess.run(
            [self.shell, HOOK.as_posix(), phase], cwd=self.repo,
            env=isolated_env(),
            input="".join(f"{line}\n" for line in lines).encode("utf-8"),
            capture_output=True)
        return subprocess.CompletedProcess(
            done.args, done.returncode,
            done.stdout.decode("utf-8", "replace"),
            done.stderr.decode("utf-8", "replace"))

    def log_text(self) -> str:
        return self.log.read_text(encoding="utf-8") if self.log.exists() else ""

    # ── End to end, through git's own transaction ────────────────────────────

    def test_other_branches_can_rewind_and_delete(self):
        self.git("update-ref", "refs/heads/ahead", self.base)
        self.assertEqual(self.rev("refs/heads/ahead"), self.base)
        self.git("update-ref", "-d", "refs/heads/other")
        self.assertNotEqual(self.git("rev-parse", "--verify", "refs/heads/other",
                                     check=False).returncode, 0)
        self.assertEqual(self.log_text(), "")

    def test_fast_forward_of_master_is_allowed(self):
        self.assertEqual(self.git("update-ref", MASTER, self.two,
                                  check=False).returncode, 0)
        self.assertEqual(self.rev(MASTER), self.two)
        self.assertEqual(self.log_text(), "")

    def test_deletion_of_packed_master_is_refused(self):
        self.git("pack-refs", "--all")
        done = self.git("update-ref", "-d", MASTER, check=False)
        self.assertNotEqual(done.returncode, 0)
        self.assertIn("REFUSED deletion", done.stderr)
        self.assertEqual(self.rev(MASTER), self.one)

    def test_rewind_of_master_is_refused(self):
        done = self.git("update-ref", MASTER, self.base, check=False)
        self.assertNotEqual(done.returncode, 0)
        self.assertIn("non-fast-forward", done.stderr)
        self.assertEqual(self.rev(MASTER), self.one)
        self.assertIn(f"REFUSED master {self.one} -> {self.base}",
                      self.log_text())

    def test_an_exact_token_authorizes_one_rewind(self):
        self.token.write_text(f"{self.base}\n", encoding="utf-8")
        self.assertEqual(self.git("update-ref", MASTER, self.base,
                                  check=False).returncode, 0)
        self.assertEqual(self.rev(MASTER), self.base)
        self.assertFalse(self.token.exists(), "the token must be consumed")
        self.assertIn(f"OVERRIDE master {self.one} -> {self.base}",
                      self.log_text())
        # Consumed: the next non-fast-forward move is refused again.
        self.assertNotEqual(self.git("update-ref", "-d", MASTER,
                                     check=False).returncode, 0)

    def test_seven_character_token_floor(self):
        line = f"{self.one} {self.base} {MASTER}"
        self.token.write_text(self.base[:6], encoding="utf-8")
        self.assertEqual(self.hook(line).returncode, 1)
        self.assertTrue(self.token.exists())
        self.token.write_text(self.base[:7], encoding="utf-8")
        self.assertEqual(self.hook(line).returncode, 0)
        self.assertFalse(self.token.exists())

    def test_failed_token_removal_refuses_the_rewind(self):
        self.token.write_text("ANY", encoding="utf-8")
        remover = self.repo / "rm"
        remover.write_text("#!/bin/sh\nexit 1\n", encoding="utf-8", newline="\n")
        remover.chmod(0o755)
        done = subprocess.run(
            [self.shell, "-c", 'PATH="$PWD:$PATH"; exec sh "$1" prepared', "fixture", HOOK.as_posix()],
            cwd=self.repo, env=isolated_env(), capture_output=True,
            input=f"{self.one} {self.base} {MASTER}\n".encode())
        self.assertEqual(done.returncode, 1)
        self.assertIn(b"cannot consume", done.stderr)
        self.assertTrue(self.token.exists())
        self.assertIn("REFUSED master", self.log_text())
        self.assertNotIn("OVERRIDE", self.log_text())

    def test_any_token_authorizes_a_rewind(self):
        self.token.write_text("ANY", encoding="utf-8")
        self.assertEqual(self.hook(f"{self.one} {self.base} {MASTER}").returncode, 0)
        self.assertFalse(self.token.exists())

    def test_deletion_token_names_current_commit(self):
        line = f"{self.one} {ZERO} {MASTER}"
        self.token.write_text(ZERO[:7], encoding="utf-8")
        self.assertEqual(self.hook(line).returncode, 1)
        self.assertTrue(self.token.exists())
        self.token.write_text(self.one, encoding="utf-8")
        self.assertEqual(self.hook(line).returncode, 0)
        self.assertFalse(self.token.exists())

    # ── Directly, for the lines git will not produce on demand ───────────────

    def test_a_token_for_another_commit_does_not_authorize(self):
        self.token.write_text(self.side, encoding="utf-8")
        done = self.hook(f"{ZERO} {self.base} {MASTER}")
        self.assertEqual(done.returncode, 1)
        self.assertTrue(self.token.exists(), "an unused token must survive")
        self.assertIn("REFUSED master", self.log_text())

    def test_master_requires_canonical_spelling(self):
        self.token.write_text("ANY", encoding="utf-8")
        for ref in ("refs/heads/MASTER", "Refs/Heads/Master"):
            with self.subTest(ref=ref):
                done = self.hook(f"{self.one} {self.two} {ref}")
                self.assertEqual(done.returncode, 1)
                self.assertIn(f"REFUSED non-canonical master ref {ref}", done.stderr)
                self.assertIn(f"REFUSED non-canonical master ref {ref}", self.log_text())
        self.assertTrue(self.token.exists())
        self.assertEqual(self.hook(f"{self.one} {self.two} {MASTER}").returncode, 0)

    def test_the_stdin_old_field_is_not_trusted(self):
        # git reports a zero old OID to this hook, and a caller could report any
        # value; the fast-forward check reads the ref itself.
        self.assertEqual(
            self.hook(f"{self.base} {self.base} {MASTER}").returncode, 1)


if __name__ == "__main__":
    unittest.main()
