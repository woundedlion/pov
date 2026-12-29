"""Contract checks for canonical first-party include paths."""

import contextlib
import io
import subprocess
from unittest import mock
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import include_paths
from git_test_env import git_run, isolated_env


class IncludePathsTests(unittest.TestCase):
    def setUp(self):
        self.scratch = tempfile.TemporaryDirectory()
        self.addCleanup(self.scratch.cleanup)
        self.root = Path(self.scratch.name)
        self.files = ["core/math/vector.h", "effects/sample.h"]
        (self.root / "core/math").mkdir(parents=True)
        (self.root / "effects").mkdir()
        (self.root / "core/math/vector.h").write_text("#pragma once\n", encoding="utf-8")

    def check(self, source):
        (self.root / "effects/sample.h").write_text(source, encoding="utf-8")
        return include_paths.check_includes(self.root, self.files)

    def test_canonical_external_and_generated_includes_are_accepted(self):
        self.assertEqual(self.check('#include "core/math/vector.h"\n'
                                    '#include "Arduino.h"\n'
                                    '#include "generated_fixture.h"\n'), [])

    def test_angle_includes_resolve_only_at_the_repository_root(self):
        self.assertEqual(self.check('#include <core/math/vector.h>\n#include <vector>\n'), [])
        self.assertEqual(self.check('#include <./core/math/vector.h>\n'), [
            'effects/sample.h:1: include "core/math/vector.h" instead of "./core/math/vector.h"'])
        (self.root / "effects/local.h").write_text("#pragma once\n", encoding="utf-8")
        self.files.append("effects/local.h")
        self.assertEqual(self.check('#include <local.h>\n'), [])

    def test_angle_first_party_include_cannot_bypass_layering(self):
        (self.root / "effects/sample.h").write_text("#pragma once\n", encoding="utf-8")
        (self.root / "core/math/vector.h").write_text(
            '#include <effects/sample.h>\n', encoding="utf-8")
        self.assertEqual(include_paths.check_includes(self.root, self.files), [
            'core/math/vector.h:1: forbidden include "effects/sample.h" from core/'])

    def test_continued_includes_and_comments_keep_physical_lines(self):
        source, target = self.files
        (self.root / target).write_bytes(b"")
        for newline in (b"\n", b"\r\n"):
            with self.subTest(newline=newline):
                data = newline.join([b"// ignored \\", b'#include "effects/sample.h"',
                                     b"#include \\", b'"effects/sample.h"',
                                     b'#include "effects/sample.h"'])
                (self.root / source).write_bytes(data)
                expected = [f'{source}:{line}: forbidden include "{target}" from core/'
                            for line in (3, 5)]
                for sources in (None, {source: data}):
                    self.assertEqual(include_paths.check_includes(self.root, self.files, sources),
                                     expected)

    def test_quoted_and_raw_literals_do_not_hide_or_add_includes(self):
        (self.root / "effects/sample.h").write_text("#pragma once\n", encoding="utf-8")
        (self.root / "core/math/vector.h").write_text(
            'const char *glob = "core/*";\n'
            '#include "effects/sample.h"\n'
            '// end */\n'
            'const char *raw = R"tag(\n'
            '#include "effects/sample.h"\n'
            ')tag";\n', encoding="utf-8")
        self.assertEqual(include_paths.check_includes(self.root, self.files), [
            'core/math/vector.h:2: forbidden include "effects/sample.h" from core/'])

    def test_forbidden_dependency_directions(self):
        rules = {
            "core/": ("effects/", "targets/", "workbench/", "hardware/", "tests/", "tools/"),
            "hardware/": ("effects/", "targets/", "workbench/", "tests/"),
            "effects/": ("targets/", "workbench/", "hardware/", "tests/"),
            "workbench/": ("effects/", "targets/", "tests/"),
        }
        for prefix, forbidden in rules.items():
            for target_prefix in forbidden:
                with self.subTest(source=prefix, target=target_prefix):
                    source, target = prefix + "fixture.h", target_prefix + "fixture.h"
                    for name in (source, target):
                        (self.root / name).parent.mkdir(parents=True, exist_ok=True)
                        (self.root / name).write_text("#pragma once\n", encoding="utf-8")
                    self.assertEqual(include_paths.check_includes(self.root, [source, target]), [])
                    (self.root / source).write_text(f'#include "{target}"\n', encoding="utf-8")
                    self.assertEqual(include_paths.check_includes(self.root, [source, target]), [
                        f'{source}:1: forbidden include "{target}" from {prefix}'])

    def test_sampling_surface_rejects_direct_and_indirect_canvas_dependencies(self):
        surface = "core/render/spacetime/surface.h"
        adapter = "core/render/spacetime/adapter.h"
        canvas = "core/render/canvas.h"
        files = [surface, adapter, canvas]
        for name in files:
            path = self.root / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text("#pragma once\n", encoding="utf-8")
        (self.root / surface).write_text(f'#include "{adapter}"\n', encoding="utf-8")
        self.assertEqual(include_paths.check_includes(self.root, files), [])
        (self.root / adapter).write_text(f'#include "{canvas}"\n', encoding="utf-8")
        self.assertEqual(include_paths.check_includes(self.root, files), [
            f'{surface}:1: forbidden dependency "{canvas}" via {surface} -> {adapter} -> {canvas}'])
        (self.root / surface).write_text(f'#include "{canvas}"\n', encoding="utf-8")
        self.assertEqual(include_paths.check_includes(self.root, files), [
            f'{surface}:1: forbidden dependency "{canvas}" via {surface} -> {canvas}'])

    def test_legacy_effect_and_vendor_dependency_exemptions(self):
        target = "effects/sample.h"
        self.check("#pragma once\n")
        for source in ("core/engine/effects_legacy.h", "core/vendor/upstream.h"):
            (self.root / source).parent.mkdir(parents=True, exist_ok=True)
            (self.root / source).write_text(f'#include "{target}"\n', encoding="utf-8")
            self.assertEqual(include_paths.check_includes(self.root, [source, target]), [])

    def test_pattern_and_modulation_dependency_directions(self):
        rules = {
            "core/pattern/": ("core/color/", "core/render/", "core/control/", "core/animation/"),
            "core/pattern/types.h": ("core/pattern/field.h", "core/pattern/sources.h",
                                     "core/pattern/noise.h", "core/pattern/sphere_lut.h",
                                     "core/vendor/FastNoiseLite.h", "core/math/noise_field.h"),
            "core/pattern/field.h": ("core/pattern/sources.h", "core/pattern/noise.h",
                                     "core/pattern/sphere_lut.h", "core/vendor/FastNoiseLite.h",
                                     "core/math/noise_field.h"),
            "core/pattern/sources.h": ("core/pattern/noise.h", "core/vendor/FastNoiseLite.h",
                                       "core/math/noise_field.h"),
            "core/pattern/sphere_lut.h": ("core/pattern/noise.h", "core/pattern/sources.h",
                                          "core/vendor/FastNoiseLite.h", "core/math/noise_field.h"),
            "core/color/modulation.h": ("core/pattern/field.h", "core/pattern/sources.h",
                                        "core/pattern/noise.h", "core/pattern/sphere_lut.h",
                                        "core/vendor/FastNoiseLite.h", "core/math/noise_field.h",
                                        "core/render/", "core/control/"),
            "core/color/modulation_types.h": ("core/pattern/field.h", "core/pattern/sources.h",
                                              "core/pattern/noise.h", "core/pattern/sphere_lut.h",
                                              "core/vendor/FastNoiseLite.h", "core/math/noise_field.h",
                                              "core/render/", "core/control/", "core/color/"),
        }
        for source, forbidden in rules.items():
            origin = source + "fixture.h" if source.endswith("/") else source
            for prefix in forbidden:
                target = prefix + "fixture.h" if prefix.endswith("/") else prefix
                with self.subTest(source=origin, target=target):
                    for name in (origin, target):
                        path = self.root / name
                        path.parent.mkdir(parents=True, exist_ok=True)
                        path.write_text("#pragma once\n", encoding="utf-8")
                    files = [origin, target, "core/math/vector.h"]
                    path = self.root / origin
                    path.write_text('#include "core/math/vector.h"\n', encoding="utf-8")
                    self.assertEqual(include_paths.check_includes(self.root, files), [])
                    path.write_text(f'#include "{target}"\n', encoding="utf-8")
                    self.assertEqual(include_paths.check_includes(self.root, files), [
                        f'{origin}:1: forbidden include "{target}" from {source}'])

    def test_project_config_obeys_core_dependency_direction(self):
        source = include_paths.CONFIG_HEADER
        target = "effects/sample.h"
        self.check("#pragma once\n")
        (self.root / source).parent.mkdir(parents=True, exist_ok=True)
        (self.root / source).write_text('#include "core/math/vector.h"\n', encoding="utf-8")
        files = [*self.files, source]
        self.assertEqual(include_paths.check_includes(self.root, files), [])
        (self.root / source).write_text(f'#include "{target}"\n', encoding="utf-8")
        self.assertEqual(include_paths.check_includes(self.root, files), [
            f'{source}:1: forbidden include "{target}" from core/'])

    def test_profile_firmware_headers_obey_hardware_direction(self):
        self.check("#pragma once\n")
        for source in ("tools/pc_sampler.h", "tools/profile_isr_window.h", "tools/profile_clock.h"):
            with self.subTest(source=source):
                path = self.root / source
                path.parent.mkdir(exist_ok=True)
                files = [*self.files, source]
                path.write_text('#include "core/math/vector.h"\n', encoding="utf-8")
                self.assertEqual(include_paths.check_includes(self.root, files), [])
                path.write_text('#include "effects/sample.h"\n', encoding="utf-8")
                self.assertEqual(include_paths.check_includes(self.root, files), [
                    f'{source}:1: forbidden include "effects/sample.h" from {source}'])

    def test_linker_imports_use_gnu_syntax_and_hardware_direction(self):
        source = "tools/phantasm.ld"
        files = [source, "tools/shared.ld", "tests/forbidden.ld"]
        for name in files:
            path = self.root / name
            path.parent.mkdir(exist_ok=True)
            path.write_text("SECTIONS {}\n", encoding="utf-8")
        path = self.root / source
        for target in ('tools/shared.ld', '"tools/shared.ld"'):
            path.write_text(f"INCLUDE {target}\n", encoding="utf-8")
            self.assertEqual(include_paths.check_includes(self.root, files), [])
        path.write_text('INCLUDE "tools/../tools/shared.ld"\n', encoding="utf-8")
        self.assertEqual(include_paths.check_includes(self.root, files), [
            f'{source}:1: include "tools/shared.ld" instead of "tools/../tools/shared.ld"'])
        path.write_text('INCLUDE tests/forbidden.ld\n', encoding="utf-8")
        self.assertEqual(include_paths.check_includes(self.root, files), [
            f'{source}:1: forbidden include "tests/forbidden.ld" from {source}'])
        path.write_text('/* INCLUDE tests/forbidden.ld */\n', encoding="utf-8")
        self.assertEqual(include_paths.check_includes(self.root, files), [])

    def test_non_utf8_tracked_source_is_diagnosed(self):
        (self.root / "effects/sample.h").write_bytes(b"// caf\xe9\n")
        diagnostics = include_paths.check_includes(self.root, self.files)
        self.assertEqual(len(diagnostics), 1)
        self.assertTrue(diagnostics[0].startswith("effects/sample.h:1: cannot read source"))

    def test_missing_tracked_source_is_diagnosed(self):
        diagnostics = include_paths.check_includes(self.root, self.files)
        self.assertEqual(len(diagnostics), 1)
        self.assertTrue(diagnostics[0].startswith("effects/sample.h:1: cannot read source"))

    def test_core_relative_alias_is_rejected(self):
        self.assertEqual(self.check('#include "math/vector.h"\n'), [
            'effects/sample.h:1: include "core/math/vector.h" instead of "math/vector.h"'])

    def test_parent_relative_alias_is_rejected(self):
        self.assertEqual(self.check('#include "../core/math/vector.h"\n'), [
            'effects/sample.h:1: include "core/math/vector.h" instead of "../core/math/vector.h"'])

    def test_includes_resolve_only_to_tracked_paths(self):
        (self.root / "core/untracked.h").write_text("#pragma once\n", encoding="utf-8")
        self.assertEqual(self.check('#include "untracked.h"\n#include "../core/untracked.h"\n'), [])

    def test_given_sources_are_checked_instead_of_the_tree(self):
        self.check('#include "core/math/vector.h"\n')
        sources = {"effects/sample.h": b'#include "math/vector.h"\n', "README.md": b""}
        self.assertEqual(include_paths.check_includes(self.root, self.files, sources), [
            'effects/sample.h:1: include "core/math/vector.h" instead of "math/vector.h"'])
        self.assertEqual(include_paths.check_includes(self.root, self.files, {}), [])

    def test_comments_do_not_count_as_includes(self):
        self.assertEqual(self.check('/*\n#include "math/vector.h"\n*/\n'
                                    '// #include "math/vector.h"\n'), [])

    def test_vendor_body_is_exempt_but_project_config_is_checked(self):
        vendor = self.root / "core/vendor"
        vendor.mkdir()
        files = [*self.files, "core/vendor/upstream.h", include_paths.CONFIG_HEADER]
        (vendor / "upstream.h").write_text('#include "math/vector.h"\n', encoding="utf-8")
        (self.root / include_paths.CONFIG_HEADER).write_text(
            '#include "math/vector.h"\n', encoding="utf-8")
        self.check('#include "core/math/vector.h"\n')
        self.assertEqual(include_paths.check_includes(self.root, files), [
            f'{include_paths.CONFIG_HEADER}:1: include "core/math/vector.h" instead of "math/vector.h"'])


class TestMain(unittest.TestCase):
    def setUp(self):
        self.scratch = tempfile.TemporaryDirectory()
        self.addCleanup(self.scratch.cleanup)
        self.root = Path(self.scratch.name)
        self.files = ["core/math/vector.h", "effects/sample.h", "tools/helper.h"]
        for name in self.files:
            path = self.root / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text("#pragma once\n", encoding="utf-8")

    def run_main(self, files):
        with mock.patch.object(include_paths, "git_nul_list", return_value=files), \
                contextlib.redirect_stdout(io.StringIO()) as out, \
                contextlib.redirect_stderr(io.StringIO()) as err:
            result = include_paths.main(["--root", str(self.root)])
        return result, out.getvalue(), err.getvalue()

    def test_clean_and_bad_include_exit_codes(self):
        with mock.patch.object(include_paths, "FORBIDDEN_PREFIXES", {"core/": ("effects/",)}), \
             mock.patch.object(include_paths, "FORBIDDEN_REACHABLE", {}):
            source = self.root / "effects/sample.h"
            source.write_text('#include "core/math/vector.h"\n', encoding="utf-8")
            self.assertEqual(self.run_main(self.files)[0], 0)
            source.write_text('#include "math/vector.h"\n', encoding="utf-8")
            result, out, _ = self.run_main(self.files)
        self.assertEqual(result, 1)
        self.assertIn('instead of "math/vector.h"', out)

    def test_full_scan_rejects_untracked_layer_rule_paths(self):
        source = "core/direct-source.h"
        target = "core/direct-target.h"
        transitive_source = "core/transitive-source.h"
        transitive_target = "core/transitive-target.h"
        rule_paths = [source, target, transitive_source, transitive_target]
        for name in rule_paths:
            (self.root / name).write_text("#pragma once\n", encoding="utf-8")
        with mock.patch.object(include_paths, "FORBIDDEN_PREFIXES",
                               {source: (target, "tools/")}), \
             mock.patch.object(include_paths, "FORBIDDEN_REACHABLE",
                               {transitive_source: {transitive_target}}):
            self.assertEqual(self.run_main([*self.files, *rule_paths])[0], 0)
            result, out, _ = self.run_main(self.files)
        self.assertEqual(result, 1)
        self.assertEqual(out.splitlines(), [
            f'{path}:1: include-layer rule names an untracked file'
            for path in sorted(rule_paths)
        ])

    def test_full_scan_rejects_missing_layer_directories(self):
        with mock.patch.object(include_paths, "FORBIDDEN_PREFIXES",
                               {"core/mat/": ("tool/", "effects/")}), \
             mock.patch.object(include_paths, "FORBIDDEN_REACHABLE", {}):
            result, out, _ = self.run_main(self.files)
        self.assertEqual(result, 1)
        self.assertEqual(out.splitlines(), [
            "core/mat/:1: include-layer rule matches no tracked files",
            "tool/:1: include-layer rule matches no tracked files",
        ])

    def test_staged_mode_reads_the_index(self):
        git_run(self.root, "init", "-q")
        name = "core/math/vector.h"
        source = self.root / name
        forbidden = '#include "effects/sample.h"\n'
        source.write_text(forbidden, encoding="utf-8")
        git_run(self.root, "add", "--", *self.files)
        source.write_text("#pragma once\n", encoding="utf-8")

        def staged():
            return subprocess.run(
                [sys.executable, include_paths.__file__, "--root", str(self.root), "--staged"],
                input=f"{name}\n".encode("utf-8"), capture_output=True, env=isolated_env())

        result = staged()
        self.assertEqual(result.returncode, 1, result.stderr)
        self.assertIn(b'forbidden include "effects/sample.h" from core/', result.stdout)
        git_run(self.root, "add", "--", name)
        source.write_text(forbidden, encoding="utf-8")
        result = staged()
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

    def test_empty_or_non_source_listing_is_a_tooling_error(self):
        for files in ([], ["README.md"]):
            with self.subTest(files=files):
                result, out, err = self.run_main(files)
                self.assertEqual(result, 2)
                self.assertNotIn("PASS", out)
                self.assertIn("no tracked C/C++ sources", err)

    def test_failed_or_undecodable_listing_is_a_tooling_error(self):
        for error in (subprocess.CalledProcessError(128, "git"),
                      UnicodeDecodeError("utf-8", b"\xff", 0, 1, "invalid"),
                      FileNotFoundError("git")):
            with self.subTest(error=type(error).__name__), \
                    mock.patch.object(include_paths, "git_nul_list", side_effect=error), \
                    contextlib.redirect_stderr(io.StringIO()) as err:
                self.assertEqual(include_paths.main(["--root", str(self.root)]), 2)
                self.assertIn("tooling error", err.getvalue())


if __name__ == "__main__":
    unittest.main()
