"""Behavioral fixtures for shell selection, build, and profiling gates."""

from pathlib import Path

import re
import shutil
import subprocess
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from git_test_env import git_run, isolated_env, require_tool
from build_pins import INLINE_PINS

REPO = Path(__file__).resolve().parents[2]


class ShellGateTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory(ignore_cleanup_errors=True)
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        (self.root / "stubs").mkdir()
        self.env = isolated_env()
        self.git("init", "--quiet")
        self.git("config", "core.autocrlf", "false")

    def git(self, *args):
        return git_run(self.root, *args, env=self.env, text=False)

    def stub(self, name, body):
        path = self.root / "stubs" / name
        path.write_text("#!/usr/bin/env bash\n" + body + "\n", encoding="utf-8", newline="\n")
        path.chmod(0o755)

    def gate(self, name, *args, script=None):
        return subprocess.run(
            ["bash", "-c", 'export PATH="$PWD/stubs:$PATH"; exec bash "$@"',
             "fixture", str(script or REPO / "tools" / name), *args],
            cwd=self.root, env=self.env, capture_output=True, encoding="utf-8", timeout=30)

    def cold_build_script(self):
        script = self.root / "tools" / "teensy_cold_build.sh"
        script.parent.mkdir()
        for name in (script.name, "device_lock.sh", "device_lock_guard.py",
                     "find_python.sh", "profile_variants.sh"):
            shutil.copyfile(REPO / "tools" / name, script.parent / name)
        return script

    def test_invalid_explicit_python_does_not_fall_back_to_path(self):
        self.stub("python3", "exit 0")
        (self.root / ".gitattributes").write_text(".gitattributes text eol=lf\n", encoding="utf-8", newline="\n")
        self.git("add", "--", ".gitattributes")
        self.env["HS_PYTHON"] = ""
        self.assertEqual(self.gate("eol_gate.sh", "--fix-worktree").returncode, 0)
        self.env["HS_PYTHON"] = "./missing python"
        result = self.gate("eol_gate.sh", "--fix-worktree")
        self.assertEqual(result.returncode, 1)
        self.assertIn("HS_PYTHON=./missing python does not run", result.stderr)

    def test_whitespace_gate_checks_unstaged_contents(self):
        payload = self.root / "payload.txt"
        payload.write_text("clean\n", encoding="utf-8", newline="\n")
        self.git("add", "--", "payload.txt")
        self.assertEqual(self.gate("whitespace_gate.sh").returncode, 0)
        payload.write_text("dirty \n", encoding="utf-8", newline="\n")
        self.assertNotEqual(self.gate("whitespace_gate.sh").returncode, 0)

    def test_eol_checks_worktree_bytes_and_refuses_an_empty_selection(self):
        empty = self.gate("eol_gate.sh")
        self.assertNotEqual(empty.returncode, 0)
        self.assertIn("no tracked file", empty.stderr)
        (self.root / ".gitattributes").write_text("*.txt text eol=lf\n", encoding="utf-8")
        payload = self.root / "payload.txt"
        payload.write_bytes(b"line\n")
        self.git("add", "--", ".gitattributes", "payload.txt")
        good = self.gate("eol_gate.sh")
        self.assertEqual(good.returncode, 0, good.stdout + good.stderr)
        payload.write_bytes(b"line\r\n")
        bad = self.gate("eol_gate.sh")
        self.assertNotEqual(bad.returncode, 0)
        self.assertIn("worktree line endings are crlf", bad.stdout)

    def test_crlf_attribute_requires_lf_index_and_crlf_checkout(self):
        (self.root / ".gitattributes").write_text("*.txt text eol=crlf\n", encoding="utf-8")
        payload = self.root / "payload.txt"
        payload.write_bytes(b"line\r\n")
        self.git("add", "--", ".gitattributes", "payload.txt")
        self.assertEqual(self.git("show", ":payload.txt").stdout, b"line\n")
        good = self.gate("eol_gate.sh")
        self.assertEqual(good.returncode, 0, good.stdout + good.stderr)
        blob = self.git("hash-object", "-w", "--no-filters", "payload.txt").stdout.decode().strip()
        self.git("update-index", "--cacheinfo", f"100644,{blob},payload.txt")
        bad = self.gate("eol_gate.sh")
        self.assertNotEqual(bad.returncode, 0)
        self.assertIn("index line endings are crlf, expected lf", bad.stdout)

    def test_eol_repair_preserves_unstaged_edits_and_index(self):
        (self.root / ".gitattributes").write_text("*.txt text eol=lf\n", encoding="utf-8")
        payload = self.root / "payload.txt"
        payload.write_bytes(b"staged\n")
        self.git("add", "--", ".gitattributes", "payload.txt")
        payload.write_bytes(b"staged\r\nuser edit\n")
        repaired = self.gate("eol_gate.sh", "--fix-worktree")
        self.assertEqual(repaired.returncode, 0, repaired.stdout + repaired.stderr)
        self.assertEqual(payload.read_bytes(), b"staged\nuser edit\n")
        self.assertEqual(self.git("show", ":payload.txt").stdout, b"staged\n")

    def test_ruff_selection_includes_failed_lints_but_not_empty_reports(self):
        (self.root / "source.py").touch()
        self.git("add", "--", "source.py")
        self.stub("ruff", "exit 1")
        self.assertNotEqual(self.gate("ruff_selection_guard.sh").returncode, 0)
        self.stub("ruff", "echo source.py; exit 1")
        selected = self.gate("ruff_selection_guard.sh")
        self.assertEqual(selected.returncode, 0, selected.stdout + selected.stderr)
        self.stub("ruff", "echo unrelated.py; exit 1")
        self.assertNotEqual(self.gate("ruff_selection_guard.sh").returncode, 0)
        self.stub("ruff", "echo source.py; exit 1")
        (self.root / "omitted.py").touch()
        self.git("add", "--", "omitted.py")
        self.assertNotEqual(self.gate("ruff_selection_guard.sh").returncode, 0)
        (self.root / "omitted.py").unlink()
        deleted = self.gate("ruff_selection_guard.sh")
        self.assertEqual(deleted.returncode, 0, deleted.stdout + deleted.stderr)

    def test_eslint_selection_requires_a_file_path(self):
        (self.root / "source.js").touch()
        self.git("add", "--", "source.js")
        self.stub("npx", "echo '[]'")
        self.assertNotEqual(self.gate("eslint_selection_guard.sh").returncode, 0)

        self.stub("npx", "echo '[{\"filePath\":\"source.js\"}]'; exit 1")
        selected = self.gate("eslint_selection_guard.sh")
        self.assertEqual(selected.returncode, 0, selected.stdout + selected.stderr)
        self.stub("npx", "echo '[{\"filePath\":\"unrelated.js\"}]'; exit 1")
        self.assertNotEqual(self.gate("eslint_selection_guard.sh").returncode, 0)
        self.stub("npx", "echo '[{\"filePath\":\"source.js\"}]'; exit 1")
        (self.root / "omitted.js").touch()
        self.git("add", "--", "omitted.js")
        self.assertNotEqual(self.gate("eslint_selection_guard.sh").returncode, 0)
        (self.root / "omitted.js").unlink()
        deleted = self.gate("eslint_selection_guard.sh")
        self.assertEqual(deleted.returncode, 0, deleted.stdout + deleted.stderr)

    def test_clang_format_requires_version_sources_and_success(self):
        major = int(INLINE_PINS["clang-format"].split(".")[0])
        self.stub("clang-format", f"echo 'clang-format version {major - 1}.0.0'")
        wrong = self.gate("clang_format_gate.sh")
        self.assertNotEqual(wrong.returncode, 0)
        self.assertIn(f"clang-format {major} is required", wrong.stderr)
        self.stub("clang-format", f"if [ \"$1\" = --version ]; then echo 'clang-format version {major}.0.0'; else printf '%s\\n' \"$@\"; fi")
        empty = self.gate("clang_format_gate.sh")
        self.assertNotEqual(empty.returncode, 0)
        self.assertIn("no files selected", empty.stdout)
        generated = self.root / "core" / "color" / "gamut_lut.h"
        generated.parent.mkdir(parents=True)
        generated.touch()
        (self.root / "selected café.cpp").touch()
        self.git("add", "--", ".")
        selected = self.gate("clang_format_gate.sh")
        self.assertEqual(selected.returncode, 0, selected.stderr)
        self.assertIn("selected café.cpp", selected.stdout)
        self.assertNotIn("gamut_lut.h", selected.stdout)
        self.assertIn("--dry-run\n--Werror\n--style=file", selected.stdout)
        self.stub("clang-format", f"if [ \"$1\" = --version ]; then echo 'clang-format version {major}.0.0'; else exit 9; fi")
        self.assertNotEqual(self.gate("clang_format_gate.sh").returncode, 0)

    def test_islamic_profile_shape_lookup_stays_inside_names_array(self):
        self.env["HS_PROFILE_TREE"] = self.root.as_posix()
        tools = self.root / "tools"
        tools.mkdir()
        script = tools / "profile_islamic_big.sh"
        shutil.copyfile(REPO / "tools" / script.name, script)
        (tools / "profile_one.sh").write_text('printf "%s\\n" "$@"\n',
                                              encoding="utf-8", newline="\n")
        effects = self.root / "effects"
        effects.mkdir()
        wanted = "truncatedIcosidodecahedron_truncate50d_ambo_dual"
        for present in (True, False):
            with self.subTest(present=present):
                names = f'  "{wanted}",\n' if present else ""
                (effects / "IslamicStars.h").write_text(
                    'inline constexpr std::string_view SHAPE_NAMES[] = {\n'
                    '  "first",\n' + names + '};\n' + f'  "{wanted}",\n',
                    encoding="utf-8", newline="\n")
                result = self.gate(script.name, script=script)
                if present:
                    self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                    self.assertIn("-D HS_ISLAMICSTARS_PROFILE_SHAPE=1", result.stdout.splitlines())
                    self.assertNotIn("2", result.stdout.splitlines())
                else:
                    self.assertNotEqual(result.returncode, 0)
                    self.assertIn("profile shape is absent", result.stderr)

    def test_shellcheck_refuses_empty_selection_and_propagates_lint_failure(self):
        empty = self.gate("shellcheck_gate.sh")
        self.assertNotEqual(empty.returncode, 0)
        self.assertIn("no shell files selected", empty.stdout)
        (self.root / "selected.sh").write_text("#!/bin/sh\nexit 0\n", encoding="utf-8", newline="\n")
        (self.root / "café.sh").write_text("#!/bin/sh\nexit 0\n", encoding="utf-8", newline="\n")
        self.git("add", "--", "selected.sh", "café.sh")
        self.stub("shellcheck", "printf '%s\\n' \"$*\"; exit 9")
        bad = self.gate("shellcheck_gate.sh")
        self.assertNotEqual(bad.returncode, 0)
        self.assertIn("selected.sh", bad.stdout)
        self.assertIn("café.sh", bad.stdout)

    def test_composite_steps_are_isolated_and_unsupported_scalars_fail(self):
        require_tool(self, "shellcheck")
        (self.root / "selected.sh").write_text("#!/bin/sh\nexit 0\n", encoding="utf-8", newline="\n")
        action = self.root / ".github/actions/café/action.yml"
        action.parent.mkdir(parents=True)
        self.git("add", "--", "selected.sh")
        for run, diagnostic in (('|\n        echo ok', None),
                                ('|\n        echo "$value"', "SC2154"),
                                ('echo ok', "unsupported run scalar"),
                                ('>\n        echo ok', "unsupported run scalar")):
            action.write_text('runs:\n  using: composite\n  steps:\n'
                              '    - shell: bash\n      run: |\n'
                              '        value=ok; echo "$value"\n'
                              '    - shell: sh\n      run: ' + run + '\n',
                              encoding="utf-8", newline="\n")
            self.git("add", "--", ".github/actions/café/action.yml")
            result = self.gate("shellcheck_gate.sh")
            if diagnostic is None:
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            else:
                self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)
                self.assertIn(diagnostic, result.stdout + result.stderr)

    def test_cold_build_removes_only_fixture_caches_and_preserves_pio_failure(self):
        script = self.cold_build_script()
        for name in ("build", "build_cache"):
            directory = self.root / ".pio" / name
            directory.mkdir(parents=True)
            (directory / "stale").write_text("cached", encoding="utf-8")
        sentinel = self.root / ".pio" / "keep"
        sentinel.write_text("keep", encoding="utf-8")
        self.stub("pio", "test -f .profile-lock/info || exit 99; echo fixture-build-failure; exit 7")
        failed = self.gate(script.name, "capture.log", script=script)
        self.assertEqual(failed.returncode, 7, failed.stdout + failed.stderr)
        self.assertFalse((self.root / ".pio" / "build").exists())
        self.assertFalse((self.root / ".pio" / "build_cache").exists())
        self.assertFalse((self.root / ".profile-lock").exists())
        self.assertEqual(sentinel.read_text(encoding="utf-8"), "keep")
        self.assertIn("fixture-build-failure", (self.root / "capture.log").read_text())

    def test_cold_build_gates_profile_variants_and_preserves_their_failures(self):
        script = self.cold_build_script()
        calls = self.root / "calls.log"
        flags = ['-D HS_PROFILE_TARGET=MindSplatter -D HS_PROFILE_PC']
        flags += re.findall(
            r"^\s*'(-D HS_PROFILE_TARGET=[^']*)'",
            (self.root / "tools" / "profile_variants.sh").read_text(), re.MULTILINE)
        self.assertTrue(flags[1:], "no variants parsed from profile_variants.sh")
        expected = ["|run -v"] + [f"{flag}|run -v -e profile" for flag in flags]
        for failure in range(len(expected) + 1):
            with self.subTest(failure=failure):
                calls.unlink(missing_ok=True)
                self.stub("pio", 'test -f .profile-lock/info || exit 99; '
                          'printf "%s|%s\\n" "${PLATFORMIO_BUILD_FLAGS:-}" "$*" >> calls.log; '
                          'echo fixture-variant; '
                          f'[ "$(wc -l < calls.log)" != {failure} ] || exit 7')
                result = self.gate(script.name, "capture.log", script=script)
                self.assertEqual(result.returncode, 7 if failure else 0,
                                 result.stdout + result.stderr)
                self.assertEqual(calls.read_text().splitlines(), expected[:failure or len(expected)])
                self.assertEqual((self.root / "capture.log").read_text().count("fixture-variant"),
                                 failure or len(expected))
                self.assertFalse((self.root / ".profile-lock").exists())


if __name__ == "__main__":
    unittest.main()
