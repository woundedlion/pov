#!/usr/bin/env python3
"""Host tests for the build-pin gate (tools/build_pins.py).

Run:  python -m unittest discover -s tools/build_pins_tests
"""

import contextlib
import io
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
import unittest.mock
from pathlib import Path
from types import SimpleNamespace

TOOLS = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(TOOLS))

from git_test_env import git_run, isolated_env, require_tool  # noqa: E402
import build_pins as bp  # noqa: E402


@contextlib.contextmanager
def mutated_read(relative, original, replacement):
    """Make `bp.read_scanned` replace `original` in the file at `relative`."""
    path = bp.ROOT / relative
    read = bp.read_scanned

    def changed(candidate, errors):
        text = read(candidate, errors)
        return text.replace(original, replacement) if candidate == path else text

    with unittest.mock.patch.object(bp, "read_scanned", side_effect=changed):
        yield


class AuthorityPresence(unittest.TestCase):
    def test_justfile_requires_exact_check_command(self):
        recipe = "{{ python_command }} tools/build_pins.py --check\n"
        with (mutated_read("justfile", f"    {recipe}", ""),
              contextlib.redirect_stdout(io.StringIO()) as output):
            self.assertEqual(bp.check_consumers(), 1)
        self.assertIn(f"justfile: missing {recipe!r}", output.getvalue().splitlines())

    def test_justfile_must_check_every_tool(self):
        self.assertLessEqual({f"build_pins.py --check-tool {name}" for name in bp.CHECK_TOOLS},
                             set(bp.CONSUMERS[bp.ROOT / "justfile"]))

    def test_missing_spelling_in_one_authority_is_rejected(self):
        for check, relative, original, replacement in (
                (bp.check_shared_literals, 'tools/commit_checks.sh',
                 "grep -vE '", "grep -v -E '"),
                (bp.check_shared_literals, 'tools/commit_checks.sh',
                 'core.whitespace=', 'core.whitespace '),
                (bp.check_shared_literals, 'tools/local_ci.sh',
                 'HS_SMOKE_FRAMES=120', 'HS_SMOKE_FRAMES="$frames"'),
                *((bp.check_shared_literals, f'tools/ci/{script}.sh',
                   'HS_SMOKE_FRAMES=120', 'HS_SMOKE_FRAMES="$frames"')
                  for script in ('native_suite', 'optimized', 'p1_plot_scan', 'render_hash_report')),
                (bp.check_shared_literals, 'tools/local_ci.sh',
                 'HS_BUFFER_FREE_WATCHDOG_US=30000000', 'HS_BUFFER_FREE_WATCHDOG_US="$timeout"'),
                (bp.check_shared_literals, 'tools/local_ci.sh',
                 'WASM_SMOKE_STACK_CEILING=6144', 'WASM_SMOKE_STACK_CEILING="$ceiling"'),
                (bp.check_doxygen_excludes, 'Doxyfile',
                 'core/color/color_luts.h', 'core/color/other_lut.h'),
                (bp.check_inline_pins, 'requirements/ruff.in',
                 'ruff==', 'ruff >= ')):
            with self.subTest(path=relative), mutated_read(relative, original, replacement):
                self.assertTrue(any('missing' in error and relative in error
                                    for error in check()))

    def test_wasm_release_options_must_keep_the_shared_math_flags(self):
        text = (bp.ROOT / "CMakeLists.txt").read_text(encoding="utf-8")
        self.assertEqual(bp.check_wasm_float_flags(text), [])
        for target, command, name in (
                ("${TARGET_NAME}", "compile", "HS_WASM_RELEASE_FP_FLAGS"),
                ("${TARGET_NAME}", "link", "HS_WASM_RELEASE_FP_FLAGS"),
                ("pullback_capture_wasm", "compile", "HS_WASM_RELEASE_FP_FLAGS"),
                ("pullback_capture_wasm", "link", "HS_WASM_RELEASE_FP_FLAGS"),
                ("engine_catalog_wasm", "compile", "HS_WASM_FAST_FP_FLAGS")):
            args = rf"(target_{command}_options\({re.escape(target)}\s+[^)]*?)"
            change = re.sub(args + re.escape(f"${{{name}}}"), r"\1", text)
            with self.subTest(target=target, command=command):
                self.assertIn(f"CMakeLists.txt: missing release float flags for {target} {command}",
                              bp.check_wasm_float_flags(change))

    def test_changed_shared_literal_is_rejected(self):
        for relative, original, replacement in (
                ("tools/commit_checks.sh", "blank-at-eol,blank-at-eof", "blank-at-eol"),
                ("tools/local_ci.sh", "HS_SMOKE_FRAMES=120", "HS_SMOKE_FRAMES=121"),
                (".github/workflows/ci.yml", "*deep_smoke_frames", "60"),
                (".github/workflows/ci.yml", "*deep_smoke_frames", "'60'"),
                (".github/workflows/ci.yml", "deep_smoke_watchdog 30000000", "deep_smoke_watchdog 1"),
                (".github/workflows/ci.yml", "*deep_smoke_watchdog", "1"),
                (".github/workflows/ci.yml", "*deep_smoke_watchdog", '"1"'),
                ("justfile", 'HS_BUFFER_FREE_WATCHDOG_US="30000000"', 'HS_BUFFER_FREE_WATCHDOG_US="1"'),
                ("tests/CMakeLists.txt", "HS_BUFFER_FREE_WATCHDOG_US=30000000", "HS_BUFFER_FREE_WATCHDOG_US=1"),
                ("tools/local_ci.sh", "WASM_SMOKE_STACK_CEILING=6144", "WASM_SMOKE_STACK_CEILING=6145"),
                ("CMakeLists.txt", '"-ffast-math" "-fno-finite-math-only"',
                 '"-ffast-math" "-ffinite-math-only"'),
                ("tests/contract_checks.cmake", "-ffast-math -fno-finite-math-only",
                 "-ffast-math -ffinite-math-only"),
                ("platformio.ini", "-ffast-math -fno-finite-math-only",
                 "-ffast-math -fno-finite-math-only -fno-math-errno")):
            with self.subTest(path=relative), mutated_read(relative, original, replacement):
                errors = bp.check_shared_literals()
                self.assertTrue(any(error.startswith(f"{relative}:")
                                    and "differs from build_pins.py" in error
                                    for error in errors), errors)


class DoxygenTheme(unittest.TestCase):
    def test_theme_without_origin_fetches_once_and_reuses_the_pin_offline(self):
        bash = require_tool(self, "bash")
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source = root / "source"
            theme = root / ".doxygen-awesome"
            git_run(root, "init", "-q", str(source))
            git_run(source, "commit", "-q", "--allow-empty", "-m", "theme")
            pin = git_run(source, "rev-parse", "HEAD").stdout.strip()
            git_run(root, "init", "-q", str(theme))
            git_run(theme, "config", f"url.{source.as_uri()}.insteadOf",
                    "https://github.com/jothepro/doxygen-awesome-css.git")
            (root / "tools").mkdir()
            (root / "tools/build_pins.py").write_text(f"print('{pin}')\n", encoding="utf-8")
            (root / "docs").mkdir()
            (root / "docs/doxygen-theme.cfg").write_text("theme\n", encoding="utf-8")
            for protocol in ("file", "none"):
                result = subprocess.run(
                    [bash, TOOLS / "ci/apply_doxygen_theme.sh", protocol],
                    cwd=root, env=dict(isolated_env(), GIT_ALLOW_PROTOCOL=protocol),
                    capture_output=True, text=True)
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertEqual(git_run(theme, "rev-parse", "HEAD").stdout.strip(), pin)
                self.assertEqual((root / protocol).read_text(encoding="utf-8"), "theme\n")


class ClangPackagePins(unittest.TestCase):
    def test_native_compilers_and_coverage_tools_install_the_exact_package(self):
        workflow = (bp.ROOT / ".github/workflows/ci.yml").read_text(encoding="utf-8")
        major = bp.INLINE_PINS["clang"]
        installs = [line for line in workflow.splitlines()
                    if "apt-get install" in line and f"clang-{major}" in line]
        self.assertTrue(installs)
        for line in installs:
            packages = re.findall(rf"\b(?:clang|llvm)-{major}[^ ]*", line)
            self.assertTrue(packages)
            self.assertTrue(all(value.endswith('="$LLVM_APT_VERSION"')
                                for value in packages), line)
        self.assertEqual(workflow.count(
            'LLVM_APT_VERSION="$(python tools/build_pins.py clang-package)"'), len(installs))


class RequirementPins(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        (self.root / "tools").mkdir()
        (self.root / "requirements").mkdir()
        for name in ("build_pins.py", "doc_coverage.py", "generated_paths.py",
                     "git_files.py", "teensy_budget_schema.py", "teensy_memory.py"):
            shutil.copyfile(TOOLS / name, self.root / "tools" / name)
        for path in (bp.ROOT / "requirements").glob("*.in"):
            shutil.copyfile(path, self.root / "requirements" / path.name)
        self.source = self.root / "requirements/ruff.in"
        self.lock = self.root / "requirements/ruff.txt"

    def test_import_does_not_load_the_firmware_gate(self):
        code = (f"import sys;sys.path.insert(0,{str(self.root / 'tools')!r});"
                "import build_pins;assert 'teensy_gate' not in sys.modules")
        result = subprocess.run([sys.executable, "-c", code], cwd=self.root,
                                capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)

    def _run(self, *args, **kwargs):
        return subprocess.run(
            [sys.executable, str(self.root / "tools/build_pins.py"), *args],
            capture_output=True, text=True, **kwargs)

    def _check_pair(self):
        uses = tuple(use for use in bp.INLINE_USES if use[1] == "ruff")
        with unittest.mock.patch.object(bp, "ROOT", self.root), \
                unittest.mock.patch.object(bp, "INLINE_SCAN",
                                           (self.source, self.lock)), \
                unittest.mock.patch.object(bp, "INLINE_USES", uses), \
                unittest.mock.patch.dict(bp.PINS,
                                         ruff=self._run("ruff").stdout.strip()):
            return bp.check_inline_pins()

    def test_a_coordinated_dependency_bump_needs_no_script_edit(self):
        self.source.write_text("ruff==99.0.0\n", encoding="utf-8")
        self.lock.write_text("ruff==99.0.0 \\\n    --hash=sha256:abc\n",
                             encoding="utf-8")
        result = self._run("ruff")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stdout.strip(), "99.0.0")
        self.assertEqual(self._check_pair(), [])
        output = self.root / "github-output"
        result = self._run("--github-output",
                           env=dict(os.environ, GITHUB_OUTPUT=str(output)))
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("ruff=99.0.0\n", output.read_text(encoding="utf-8"))

    def test_a_stale_lock_still_fails(self):
        self.source.write_text("ruff==99.0.0\n", encoding="utf-8")
        self.lock.write_text("ruff==98.0.0\n", encoding="utf-8")
        errors = self._check_pair()
        self.assertEqual(len(errors), 1)
        self.assertIn("requirements/ruff.txt", errors[0])
        self.assertIn("99.0.0", errors[0])
        self.assertIn("98.0.0", errors[0])


class DuplicatesPin(unittest.TestCase):
    """An injected pin re-spelled in a build file is a second source of truth."""

    def test_value_on_the_naming_line_is_a_duplicate(self):
        self.assertTrue(bp.duplicates_pin(
            "        node-version: 24.13.0\n", "node", "24.13.0"))

    def test_checkout_ref_after_repository_is_a_duplicate(self):
        sha = "a" * 40
        self.assertTrue(bp.duplicates_pin(
            f"repository: woundedlion/daydream\nref: {sha}\n", "daydream", sha))

    def test_version_under_action_with_is_a_duplicate(self):
        self.assertTrue(bp.duplicates_pin(
            "uses: emscripten-core/setup-emsdk@v14\nwith:\n  version: 5.0.0\n",
            "emsdk", "5.0.0"))

    def test_a_commented_out_value_is_not_a_duplicate(self):
        self.assertFalse(bp.duplicates_pin(
            "        node: latest   # was 24.13.0\n", "node", "24.13.0"))


class EngineRanges(unittest.TestCase):
    """package.json declares the floor; the pin is what CI installs."""

    def _check(self, engines, pin):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            manifest = root / "package.json"
            manifest.write_text(json.dumps({"engines": engines}),
                                encoding="utf-8")
            with unittest.mock.patch.object(bp, "ROOT", root), \
                    unittest.mock.patch.object(bp, "ENGINE_RANGES", ((manifest, ("engines", "node"), "node"),)), \
                    unittest.mock.patch.object(bp, "PINS", dict(bp.PINS, node=pin)):
                return bp.check_engine_ranges()

    def test_pin_above_the_floor_passes(self):
        self.assertEqual(self._check({"node": ">=22"}, "24.13.0"), [])

    def test_pin_below_the_floor_is_reported(self):
        errors = self._check({"node": ">=26"}, "24.13.0")
        self.assertEqual(len(errors), 1)
        self.assertIn("24.13.0", errors[0])

    def test_disjoint_engine_ranges_include_only_their_supported_versions(self):
        engines = {"node": "^22.15.0 || >=24"}
        for pin in ("22.15.0", "22.20.0", "24.0.0", "26.1.0"):
            with self.subTest(pin=pin):
                self.assertEqual(self._check(engines, pin), [])
        for pin in ("22.14.0", "23.0.0"):
            with self.subTest(pin=pin):
                self.assertEqual(len(self._check(engines, pin)), 1)

    def test_a_range_the_gate_cannot_compare_is_reported(self):
        for spec in ("^22", "~24.13.0", ">=22 <25", "*", ">=22 || *"):
            errors = self._check({"node": spec}, "24.13.0")
            self.assertEqual(len(errors), 1, spec)
            self.assertIn("expected '>=X'", errors[0])


class FastMathFlags(unittest.TestCase):
    def test_fast_math_axis_marks_its_test_contract(self):
        definitions = [match.groups() for flag in bp.FAST_MATH_TEST_FLAGS
                       if (match := re.fullmatch(r"-D(\w+)=(\d+)", flag))]
        self.assertTrue(definitions)
        harness = (bp.ROOT / "tests/test_harness.h").read_text(encoding="utf-8")
        for name, value in definitions:
            self.assertNotEqual(int(value), 0)
            self.assertRegex(harness, rf"defined\s*\(\s*{re.escape(name)}\s*\)")


class InlinePins(unittest.TestCase):
    def test_stale_tool_major_in_prose_is_rejected(self):
        for relative, tool in (("CONTRIBUTING.md", "Clang"),
                               ("hardware/phantasm/1.2/README.md", "KiCad")):
            name = tool.lower()
            major = bp.INLINE_PINS[name]
            with self.subTest(path=relative), \
                    mutated_read(relative, f"{tool} {major}", f"{tool} 0"):
                errors = bp.check_inline_pins()
                self.assertTrue(any(error.startswith(f"{relative}:")
                                    and f"{name} pinned to {major!r} but written '0'" in error
                                    for error in errors), errors)

    def test_repeated_consistent_pins_need_no_count_update(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            path = root / "ci.yml"
            pattern = next(row for row in bp.INLINE_USES if row[1] == "python")
            with unittest.mock.patch.object(bp, "ROOT", root), \
                    unittest.mock.patch.object(bp, "INLINE_SCAN", (path,)), \
                    unittest.mock.patch.object(bp, "INLINE_USES", (pattern,)), \
                    unittest.mock.patch.dict(bp.INLINE_PINS, python="3.12"):
                for count in (1, 3):
                    path.write_text("python-version: '3.12'\n" * count,
                                    encoding="utf-8")
                    self.assertEqual(bp.check_inline_pins(), [])
                path.write_text("python-version: '3.13'\n", encoding="utf-8")
                self.assertIn("written '3.13'", bp.check_inline_pins()[0])
                path.write_text("", encoding="utf-8")
                self.assertIn("was not found", bp.check_inline_pins()[0])


class CheckTool(unittest.TestCase):
    """--check-tool holds PATH to the pin, so it must be able to reach it."""

    def _check(self, name, stdout):

        def run(command, **kwargs):
            if stdout is None:
                raise OSError("not found")
            return subprocess.CompletedProcess(command, 0, stdout, "")

        with unittest.mock.patch.object(bp.subprocess, "run", run):
            with contextlib.redirect_stdout(io.StringIO()) as out:
                status = bp.check_tool(name)
        return status, out.getvalue()

    def test_clang_format_honors_the_binary_override(self):

        with unittest.mock.patch.dict(bp.os.environ, CLANG_FORMAT="/custom/clang-format"), \
                unittest.mock.patch.object(bp.subprocess, "run") as run:
            run.return_value = SimpleNamespace(stdout="clang-format version " + bp.INLINE_PINS["clang-format"])
            self.assertEqual(bp.check_tool("clang-format"), 0)
        self.assertEqual(run.call_args.args[0], ["/custom/clang-format", "--version"])

    def test_a_dependency_bump_updates_the_runtime_version_check(self):
        with unittest.mock.patch.dict(bp.PINS, ruff="99.0.0"):
            self.assertEqual(self._check("ruff", "ruff 99.0.0")[0], 0)
            status, message = self._check("ruff", "ruff 98.0.0")
        self.assertEqual(status, 1)
        self.assertIn("pip install --require-hashes -r requirements/ruff.txt",
                      message)

    def test_a_missing_tool_reports_how_to_install_that_tool(self):
        for name, want in (("just",
                            "pip install --require-hashes -r requirements/just.txt"),
                           ("shellcheck",
                            "pip install --require-hashes -r "
                            "requirements/shellcheck.txt"),
                           ("node", f"install Node {bp.PINS['node']}"),
                           ("doxygen", f"install Doxygen {bp.INLINE_PINS['doxygen']}")):
            status, message = self._check(name, None)
            self.assertEqual(status, 1, name)
            self.assertIn("nothing runnable", message)
            self.assertIn(want, message)


class InstallSet(unittest.TestCase):
    """Repository sources copied into the sibling Daydream checkout."""

    def test_installed_sources_preserves_quoted_regex_groups(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            for name in ("README.md", "other.txt", "data/keep.json", "data/keep.mjs",
                         "data/skip.json", "data/a.json", "data/b.json",
                         "data/nested/keep.json"):
                path = root / name
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text("fixture", encoding="utf-8")
            (root / "CMakeLists.txt").write_text(r'''
install(FILES "${CMAKE_CURRENT_SOURCE_DIR}/README.md"
        DESTINATION "${DAYDREAM_DIR}")
install(DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/data/"
        DESTINATION "${DAYDREAM_DIR}/data"
        FILES_MATCHING PATTERN "*.json"
        PATTERN "skip.json" EXCLUDE REGEX "/(a|b)\.json$" EXCLUDE)
install(FILES "${CMAKE_CURRENT_SOURCE_DIR}/other.txt"
        DESTINATION "${CMAKE_INSTALL_PREFIX}")
''', encoding="utf-8")
            with unittest.mock.patch.object(bp, "ROOT", root):
                self.assertEqual(bp.installed_sources(), [
                    "README.md", "data/keep.json", "data/nested/keep.json"])

    def test_an_unpinned_file_is_reported(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            git_run(root, 'init', '--quiet')
            attributes = root / ".gitattributes"
            attributes.write_text(
                "* text=auto eol=lf\nunpinned/file.txt !eol !binary\n",
                encoding="utf-8", newline="\n")
            with unittest.mock.patch.object(bp, "ROOT", root), \
                    unittest.mock.patch.dict(os.environ, isolated_env(), clear=True):
                self.assertEqual(bp.check_install_eol(["pinned/file.txt"]), [])
                self.assertEqual(len(bp.check_install_eol(["unpinned/file.txt"])), 1)
                attributes.write_text("* text=auto eol=lf\n", encoding="utf-8", newline="\n")
                self.assertEqual(bp.check_install_eol(["unpinned/file.txt"]), [])

    def test_an_empty_set_fails_instead_of_passing_vacuously(self):
        self.assertTrue(bp.check_install_eol([]))


class FlexRamGeometry(unittest.TestCase):
    """The budgets, gate and linker script spell one FlexRAM bank geometry."""

    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        (self.root / "tools").mkdir()
        for name in ("teensy_memory.py", "teensy_budgets.json", "phantasm.ld"):
            shutil.copyfile(bp.ROOT / "tools" / name, self.root / "tools" / name)
        self.linker = self.root / "tools/phantasm.ld"
        self.gate = self.root / "tools/teensy_memory.py"

    def check(self):
        with unittest.mock.patch.object(bp, "ROOT", self.root):
            return bp.check_flexram_geometry()

    def rewrite(self, path, text):
        path.write_text(text, encoding="utf-8", newline="")

    def test_the_committed_tree_agrees(self):
        self.assertEqual(self.check(), [])

    def test_a_lowercased_hex_literal_is_the_same_geometry(self):
        text = self.linker.read_text(encoding="utf-8")
        self.rewrite(self.linker, re.sub(
            r"0[xX][0-9A-Fa-f]+", lambda found: found.group(0).lower(), text))
        self.assertEqual(self.check(), [])

    def test_a_reflowed_expression_is_the_same_geometry(self):
        text = self.linker.read_text(encoding="utf-8")
        self.rewrite(self.linker, text.replace(") >> ", ")\n\t>> "))
        self.assertEqual(self.check(), [])

    def test_a_linker_script_without_the_geometry_is_reported(self):
        self.rewrite(self.linker, "MEMORY { }\n")
        errors = self.check()
        self.assertEqual(len(errors), 2)
        self.assertTrue(all("phantasm.ld" in error for error in errors), errors)

    def test_a_gate_bank_size_that_disagrees_is_reported(self):
        text = self.gate.read_text(encoding="utf-8")
        self.rewrite(self.gate, re.sub(
            r"^FLEXRAM_BANK_BYTES = .*$", "FLEXRAM_BANK_BYTES = 1", text,
            flags=re.MULTILINE))
        errors = self.check()
        self.assertTrue(any("FlexRAM bank size differs" in error
                            for error in errors), errors)


if __name__ == "__main__":
    unittest.main()
