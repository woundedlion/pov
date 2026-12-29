#!/usr/bin/env python3
"""Host tests for the PlatformIO build hooks (platformio.ini extra_scripts).

Each hook is executed against a fake SCons construction environment and its
build effects asserted directly. No ARM toolchain or PlatformIO is required.

Run:  python -m unittest discover -s tools/teensy_hook_tests
"""

import configparser
import contextlib
import io
import json
import os
import re
import sys
import tempfile
import types
import unittest
from pathlib import Path
from unittest import mock

REPO = Path(__file__).resolve().parents[2]
TOOLS = REPO / "tools"
PIO_INI = REPO / "platformio.ini"

sys.path.insert(0, str(TOOLS))

import layout_pipeline  # noqa: E402
import teensy_gate as tg   # noqa: E402
import teensy_size_trail as size_trail  # noqa: E402
from git_files import git_nul_list  # noqa: E402
from include_paths import INCLUDE, SOURCE_SUFFIXES  # noqa: E402
from scons_hook_test_env import FakeEnv, load_hook  # noqa: E402

GATE_SCRIPT = "post:tools/teensy_gate_extra.py"

# Hooks every environment needs.
REQUIRED_SCRIPTS = (
    "pre:tools/teensy_pre.py",
    "pre:tools/teensy_map.py",
    "post:tools/teensy_isystem.py",
)


def setUpModule():
    unittest.enterModuleContext(mock.patch.dict(os.environ))
    for name in ("HS_HOT_LAYOUT_RECIPE", "HS_HOT_LAYOUT_FORCE_PROBE"):
        os.environ.pop(name, None)


def _abs(*parts):
    """An absolute-looking path with this platform's separator."""
    return os.path.join(os.sep + parts[0], *parts[1:])


LIBDEPS = _abs("work", "Holosphere", ".pio", "libdeps", "phantasm", "FastLED", "src")
FRAMEWORK = _abs("home", "runner", ".platformio", "packages",
                 "framework-arduinoteensy", "cores", "teensy4")
RELOCATED = _abs("opt", "pio-core", "packages", "framework-arduinoteensy",
                 "libraries", "SPI")
FIRST_PARTY = [".", "core", "effects", "hardware"]
COMPILE_COMMANDS = {"CCCOM": "$CC -c", "CXXCOM": "$CXX -c", "ASPPCOM": "$CC -x"}


def _hot_layout_hook(**kw):
    kw = {"BUILD_DIR": os.path.join(".pio", "build", "phantasm"), "PIOENV": "phantasm", **kw}
    env = FakeEnv(PROJECT_DIR=str(REPO),
                  LDSCRIPT_PATH="tools/phantasm.ld", **kw)
    return load_hook("teensy_hot_layout.py", env=env), env


def _pio_config():
    """platformio.ini merged with the files its `extra_configs` names."""
    cfg = configparser.RawConfigParser()
    cfg.read(PIO_INI, encoding="utf-8")
    cfg.read([REPO / path for path in _extra_configs(cfg)], encoding="utf-8")
    return cfg


def _extra_configs(cfg):
    """Repo-relative paths in platformio.ini's `[platformio] extra_configs`."""
    return cfg.get("platformio", "extra_configs", fallback="").split()


def _pio_envs():
    return [s.split(":", 1)[1] for s in _pio_config().sections()
            if s.startswith("env:")]


_INTERP = re.compile(r"\$\{([^.}]+)\.([^}]+)\}")


def _option_lines(cfg, section, option, depth=0):
    """Resolve inherited options and ${section.option} references without merging lists."""
    if depth > 8:
        raise RecursionError(f"[{section}] {option} interpolates cyclically")
    sections = [("env", depth), (section, depth)] if section.startswith("env:") else [(section, depth)]
    while sections:
        section, inherited_depth = sections.pop()
        if inherited_depth > 8:
            raise RecursionError(f"[{section}] extends cyclically")
        if cfg.has_option(section, option):
            break
        parents = cfg.get(section, "extends", fallback="")
        sections.extend((parent.strip(), inherited_depth + 1)
                        for parent in re.split(r"[,\n]", parents) if parent.strip())
    else:
        return []
    out = []
    for line in cfg.get(section, option, fallback="").splitlines():
        line = line.strip()
        if not line:
            continue
        expanded = _INTERP.sub(
            lambda ref: " ".join(_option_lines(cfg, ref.group(1), ref.group(2), depth + 1)),
            line)
        out.extend(expanded.split())
    return out


class TestFirmwareBuildInputs(unittest.TestCase):
    def test_firmware_build_inputs_cover_every_image_changing_hook(self):
        config = _pio_config()
        excluded = {"tools/pio_ccache.py"}
        inputs = set(size_trail.BUILD_INPUTS)
        for environment in _pio_envs():
            section = f"env:{environment}"
            scripts = _option_lines(config, section, "extra_scripts")
            linker = _option_lines(config, section, "board_build.ldscript")
            paths = {item.split(":", 1)[-1] for item in scripts} | set(linker)
            for path in paths - excluded:
                if path.startswith("tools/"):
                    with self.subTest(environment=environment, path=path):
                        self.assertIn(path, inputs)

    def test_firmware_build_inputs_cover_relink_dependencies(self):
        _, hot_env = _hot_layout_hook()
        gate_env = FakeEnv(PROJECT_DIR=str(REPO))
        load_hook("teensy_gate_extra.py", env=gate_env)
        for env in (hot_env, gate_env):
            dependencies = {Path(path).resolve()
                            for _, paths in env.dependencies for path in paths}
            tools = {path.relative_to(REPO).as_posix() for path in dependencies
                     if path.is_relative_to(TOOLS)}
            self.assertTrue(tools)
            for path in tools:
                with self.subTest(path=path):
                    self.assertIn(path, size_trail.BUILD_INPUTS)

    def test_firmware_build_inputs_cover_every_extra_config(self):
        extra = _extra_configs(_pio_config())
        self.assertIn("cmake/engine_sources.ini", extra)
        for path in extra:
            with self.subTest(path=path):
                self.assertTrue((REPO / path).is_file())
                self.assertIn(path, size_trail.BUILD_INPUTS)

    def test_firmware_build_inputs_cover_included_tool_headers(self):
        sources = git_nul_list(REPO, "ls-files", "-z", "--", "core", "effects",
                               "targets", ":(exclude)targets/wasm", ":(glob)hardware/*.h")
        for source in sources:
            path = REPO / source
            if path.suffix not in SOURCE_SUFFIXES:
                continue
            text = path.read_text(encoding="utf-8")
            for match in INCLUDE.finditer(text):
                header = match.group(1) or match.group(2)
                if header.startswith("tools/"):
                    with self.subTest(source=source, header=header):
                        self.assertIn(header, size_trail.BUILD_INPUTS)


class TestEngineSources(unittest.TestCase):
    def test_every_env_builds_every_engine_source(self):
        cfg = _pio_config()
        engine = _option_lines(cfg, "engine", "sources")
        self.assertTrue(engine, "[engine] sources lists no translation units")
        for term in engine:
            with self.subTest(term=term):
                self.assertRegex(term, r"^\+<[^*?\[>]+\.cpp>$")
                self.assertTrue((REPO / term[2:-1]).is_file(), term)
        for name in _pio_envs():
            with self.subTest(env=name):
                resolved = _option_lines(cfg, f"env:{name}", "build_src_filter")
                self.assertEqual(resolved[:len(engine) + 1], ["-<*>", *engine])


class TestOptionInterpolation(unittest.TestCase):
    def test_inline_source_references_include_shared_and_local_filters(self):
        cfg = configparser.RawConfigParser()
        cfg.read_dict({
            "env": {"build_src_filter": "-<*>\n+<core/memory.cpp>"},
            "shared": {"sources": "${env.build_src_filter} +<core/engine/static_storage.cpp>"},
            "env:fixture": {"build_src_filter": "${shared.sources} +<targets/Profile/Profile.ino.cpp>"},
        })
        self.assertEqual(_option_lines(cfg, "env:fixture", "build_src_filter"), [
            "-<*>", "+<core/memory.cpp>", "+<core/engine/static_storage.cpp>",
            "+<targets/Profile/Profile.ino.cpp>"])

    def test_inline_script_references_include_shared_and_local_hooks(self):
        cfg = configparser.RawConfigParser()
        cfg.read_dict({
            "env": {"extra_scripts": "pre:tools/teensy_pre.py\npre:tools/teensy_map.py"},
            "env:fixture": {"extra_scripts": "${env.extra_scripts} pre:tools/teensy_nano.py"},
        })
        self.assertEqual(_option_lines(cfg, "env:fixture", "extra_scripts"), [
            "pre:tools/teensy_pre.py", "pre:tools/teensy_map.py", "pre:tools/teensy_nano.py"])


class TestOptionInheritance(unittest.TestCase):
    def test_inherited_option_overrides_env_and_last_parent_wins(self):
        cfg = configparser.RawConfigParser()
        cfg.read_dict({
            "env": {"extra_scripts": "post:gate.py"},
            "first": {"extra_scripts": "pre:first.py"},
            "second": {"extra_scripts": "pre:second.py"},
            "shared": {"extends": "first, second"},
            "env:fixture": {"extends": "shared"},
        })
        self.assertEqual(_option_lines(cfg, "env:fixture", "extra_scripts"),
                         ["pre:second.py"])
        cfg.set("env:fixture", "extra_scripts", "pre:local.py")
        self.assertEqual(_option_lines(cfg, "env:fixture", "extra_scripts"),
                         ["pre:local.py"])


class TestExtraScriptsExist(unittest.TestCase):
    """Every hook platformio.ini names must be a real file."""

    def test_every_extra_script_resolves(self):
        cfg = _pio_config()
        seen = 0
        for section in cfg.sections():
            for script in _option_lines(cfg, section, "extra_scripts"):
                rel = script.split(":", 1)[-1]
                self.assertTrue((REPO / rel).is_file(),
                                f"[{section}] extra_scripts names missing {rel}")
                seen += 1
        self.assertGreater(seen, 0, "parsed no extra_scripts from platformio.ini")


class TestBudgetedEnvsWireTheGate(unittest.TestCase):
    """The size/layout gate hook is wired to exactly the budgeted envs."""

    def test_every_budgeted_env_resolves_the_gate_hook(self):
        budgets = tg.load_budgets(TOOLS / "teensy_budgets.json")
        self.assertTrue(budgets, "teensy_budgets.json names no environments")
        cfg = _pio_config()
        for name in budgets:
            with self.subTest(env=name):
                self.assertIn(f"env:{name}", cfg.sections(),
                              f"budgeted env '{name}' has no platformio.ini section")
                self.assertIn(GATE_SCRIPT,
                              _option_lines(cfg, f"env:{name}", "extra_scripts"),
                              f"budgeted env '{name}' does not wire {GATE_SCRIPT}")

    def test_gate_hook_never_runs_without_a_budget(self):
        # teensy_gate_extra.py looks its env up in teensy_budgets.json by name.
        budgets = tg.load_budgets(TOOLS / "teensy_budgets.json")
        cfg = _pio_config()
        for name in _pio_envs():
            if GATE_SCRIPT in _option_lines(cfg, f"env:{name}", "extra_scripts"):
                self.assertIn(name, budgets,
                              f"env '{name}' wires the gate but has no budget entry")


class TestRequiredHooksReachEveryEnv(unittest.TestCase):
    """Every env carries the required hooks, including envs that re-type
    extra_scripts (list options do not merge)."""

    def test_every_base_hook_but_the_gate_reaches_every_env(self):
        # Derived from [env]; the gate hook is the one line envs may drop.
        cfg = _pio_config()
        base = [s for s in _option_lines(cfg, "env", "extra_scripts")
                if s != GATE_SCRIPT]
        self.assertTrue(base, "[env] declares no extra_scripts besides the gate")
        for name in _pio_envs():
            resolved = _option_lines(cfg, f"env:{name}", "extra_scripts")
            for script in base:
                with self.subTest(env=name, script=script):
                    self.assertIn(script, resolved,
                                  f"env '{name}' re-types extra_scripts and "
                                  f"drops {script}, which [env] declares")

    def test_shipping_family_resolves_nano_specs(self):
        cfg = _pio_config()
        matched = set()
        for name in _pio_envs():
            sources = " ".join(_option_lines(cfg, f"env:{name}", "build_src_filter"))
            if any(f"targets/{target}/" in sources for target in ("Phantasm", "Profile", "Bench")):
                matched.add(name)
                with self.subTest(env=name):
                    self.assertIn("pre:tools/teensy_nano.py",
                                  _option_lines(cfg, f"env:{name}", "extra_scripts"))

        self.assertTrue({"phantasm", "phantasm8", "profile", "profile_o3", "bench"} <= matched,
                        f"shipping environments missing from source selection: {matched}")

    def test_base_env_declares_every_required_hook(self):
        declared = _option_lines(_pio_config(), "env", "extra_scripts")
        for script in REQUIRED_SCRIPTS:
            self.assertIn(script, declared, f"[env] does not declare {script}")

    def test_no_env_wires_a_hook_twice(self):
        # ${env.extra_scripts} plus a hand-listed copy double-appends its flags.
        cfg = _pio_config()
        for name in _pio_envs():
            resolved = _option_lines(cfg, f"env:{name}", "extra_scripts")
            self.assertEqual(len(resolved), len(set(resolved)),
                             f"env '{name}' lists a hook more than once: {resolved}")


class TestHooksRegisterNoBuildActions(unittest.TestCase):
    """Non-gate hooks set flags, compile and link commands, dependencies and sketch handling."""

    def test_firmware_hooks_register_no_build_actions(self):
        cfg = _pio_config()
        for name in _pio_envs():
            with self.subTest(env=name):
                projenv = FakeEnv(CPPPATH=list(FIRST_PARTY))
                env = FakeEnv(
                    PIOENV=name, PROJECT_DIR=str(REPO),
                    BUILD_DIR=os.path.join(".pio", "build", name),
                    CPPPATH=FIRST_PARTY + [FRAMEWORK],
                    PROJECT_PACKAGES_DIR=_abs("home", "runner", ".platformio", "packages"),
                    PROJECT_LIBDEPS_DIR=_abs("work", "Holosphere", ".pio", "libdeps"),
                    ENV={"PATH": ""}, **COMPILE_COMMANDS)
                linker_scripts = _option_lines(cfg, f"env:{name}", "board_build.ldscript")
                if linker_scripts:
                    env["LDSCRIPT_PATH"] = linker_scripts[0]
                hooks = [s.split(":", 1)[1]
                         for s in _option_lines(cfg, f"env:{name}", "extra_scripts")
                         if s != GATE_SCRIPT]
                self.assertTrue(hooks)
                for rel in hooks:
                    self.assertEqual(Path(rel).parent, Path("tools"), rel)
                    load_hook(Path(rel).name, env=env, projenv=projenv,
                              COMMAND_LINE_TARGETS=[])
                for build_env in (env, projenv):
                    self.assertEqual(build_env.pre_actions, [])
                    self.assertEqual(build_env.post_actions, [])
                self.assertEqual(set(env.methods), {"FindInoNodes", "ConvertInoToCpp"})


class TestSketchSelection(unittest.TestCase):
    """teensy_pre.py selects each env's sketch."""

    def _run(self, pioenv):
        env = FakeEnv(PIOENV=pioenv, PROJECT_DIR=str(REPO))
        return load_hook("teensy_pre.py", env=env), env

    def test_cpp_only_flag_is_removed_before_shared_flag_processing(self):
        for flags in (["-O3 -fno-use-cxa-atexit", "-D FLAG=-fno-use-cxa-atexit"],
                      "-O3 -fno-use-cxa-atexit -fno-exceptions"):
            with self.subTest(flags=flags):
                env = FakeEnv(PIOENV="holosphere", PROJECT_DIR=str(REPO),
                              BUILD_FLAGS=flags, CXXFLAGS=["-std=gnu++20"])
                load_hook("teensy_pre.py", env=env)
                shared = " ".join(env["BUILD_FLAGS"]).split()
                self.assertNotIn("-fno-use-cxa-atexit", shared)
                self.assertIn("-O3", shared)
                self.assertEqual(env["CXXFLAGS"], ["-std=gnu++20", "-fno-use-cxa-atexit"])
                if isinstance(flags, list):
                    self.assertIn("FLAG=-fno-use-cxa-atexit", shared)

    def test_mapped_sketches_exist(self):
        mod, _ = self._run("phantasm")
        for name, rel in mod.SKETCH.items():
            self.assertTrue((REPO / rel).is_file(), f"{name} -> missing {rel}")

    def test_find_ino_nodes_returns_only_this_envs_sketch(self):
        for pioenv, leaf in (("holosphere", "Holosphere.ino"),
                             ("phantasm8", "Phantasm.ino"),
                             ("profile_o3", "Profile.ino")):
            with self.subTest(env=pioenv):
                _, env = self._run(pioenv)
                nodes = env.methods["FindInoNodes"](env)
                self.assertEqual(len(nodes), 1)
                self.assertEqual(os.path.basename(nodes[0]), leaf)
                self.assertTrue(os.path.isabs(nodes[0]))

    def test_each_mapping_names_the_sketch_that_env_compiles(self):
        # A mapping to the other target's sketch links the wrong setup()/loop()
        # and still builds green.
        mod, _ = self._run("phantasm")
        cfg = _pio_config()
        for name in _pio_envs():
            with self.subTest(env=name):
                compiled = re.findall(
                    r"\+<([^>]+\.ino)\.cpp>",
                    "\n".join(_option_lines(cfg, f"env:{name}",
                                            "build_src_filter")))
                self.assertEqual(len(compiled), 1, compiled)
                self.assertEqual(mod.SKETCH[name].replace(os.sep, "/"),
                                 compiled[0])

    def test_unknown_env_fails_loud(self):
        with self.assertRaises(SystemExit):
            self._run("not_an_env")


class TestSketchConversion(unittest.TestCase):
    """teensy_pre.py: the converted sketch is identical across checkouts."""

    @staticmethod
    def _convert(project, temp_name):
        sketch = f"{Path(project).as_posix()}/targets/Phantasm/Phantasm.ino"
        os.makedirs(os.path.join(project, "targets", "Phantasm"))
        env = FakeEnv(PIOENV="phantasm", PROJECT_DIR=project, CONVERTED_SKETCH=(
            f'# 1 "C:\\\\Temp\\\\{temp_name}"\r\n'
            "#include <Arduino.h>\r\n"
            f'# 1 "{sketch}"\r\n'
            f'# 23 "{sketch}"\r\n'
            "void loop();\r\n"
            f'#line 30 "{sketch}"\r\n'
            "void loop() {}\r\n"))
        load_hook("teensy_pre.py", env=env)
        env.methods["ConvertInoToCpp"](env)
        with open(sketch + ".cpp", encoding="utf-8", newline="") as cpp:
            return cpp.read()

    def test_markers_name_the_sketch_by_relative_path_without_the_temp_file(self):
        with tempfile.TemporaryDirectory() as first, \
                tempfile.TemporaryDirectory() as second:
            converted = self._convert(first, "tmpa1b2")
            self.assertEqual(converted, self._convert(second, "tmpz9y8"))
        self.assertEqual(converted, (
            "#include <Arduino.h>\r\n"
            '# 1 "targets/Phantasm/Phantasm.ino"\r\n'
            '# 23 "targets/Phantasm/Phantasm.ino"\r\n'
            "void loop();\r\n"
            '#line 30 "targets/Phantasm/Phantasm.ino"\r\n'
            "void loop() {}\r\n"))


class TestCcacheLauncher(unittest.TestCase):
    """pio_ccache.py: compiles run through ccache only when it is on PATH."""

    def _run(self, path, targets=()):
        env = FakeEnv(ENV={"PATH": path}, LINKCOM="$LINK", ASCOM="$AS",
                      **COMPILE_COMMANDS)
        load_hook("pio_ccache.py", env=env, COMMAND_LINE_TARGETS=list(targets))
        return env

    def _with_ccache(self, targets=()):
        with tempfile.TemporaryDirectory() as bin_dir:
            for name in ("ccache", "ccache.exe"):
                tool = Path(bin_dir) / name
                tool.write_bytes(b"")
                tool.chmod(0o755)
            return self._run(bin_dir, targets)

    def test_compiles_are_prefixed_outside_the_signature(self):
        env = self._with_ccache()
        for com, command in COMPILE_COMMANDS.items():
            self.assertEqual(env[com], "$( ccache $) " + command)
        self.assertEqual((env["LINKCOM"], env["ASCOM"]), ("$LINK", "$AS"))

    def test_commands_are_unchanged_without_ccache(self):
        with tempfile.TemporaryDirectory() as empty:
            env = self._run(empty)
        for com, command in COMPILE_COMMANDS.items():
            self.assertEqual(env[com], command)

    def test_compile_database_keeps_plain_commands(self):
        env = self._with_ccache(targets=["compiledb"])
        for com, command in COMPILE_COMMANDS.items():
            self.assertEqual(env[com], command)


class TestLinkerMap(unittest.TestCase):
    """teensy_map.py: the per-symbol source the size investigations read."""

    def test_map_lands_in_this_envs_build_dir(self):
        env = FakeEnv(BUILD_DIR=os.path.join(".pio", "build", "phantasm"))
        load_hook("teensy_map.py", env=env)
        self.assertEqual(
            env["LINKFLAGS"],
            ["-Wl,-Map," + os.path.join(".pio", "build", "phantasm") + "/firmware.map"])

    def test_elf_is_relinked_with_its_map_instead_of_restored_from_cache(self):
        env = FakeEnv(BUILD_DIR=os.path.join(".pio", "build", "phantasm"))
        load_hook("teensy_map.py", env=env)
        self.assertEqual(env.uncached, ["$BUILD_DIR/firmware.elf"])


class TestHotLayoutLink(unittest.TestCase):
    """teensy_hot_layout.py: a phantasm.ld link becomes probe, plan, link, stub order, gate."""

    HOOK = "pre:tools/teensy_hot_layout.py"

    def test_exactly_the_phantasm_script_envs_wire_the_hook(self):
        cfg = _pio_config()
        for name in _pio_envs():
            with self.subTest(env=name):
                script = _option_lines(cfg, f"env:{name}", "board_build.ldscript")
                wired = self.HOOK in _option_lines(cfg, f"env:{name}", "extra_scripts")
                self.assertEqual(wired, script == ["tools/phantasm.ld"])

    def test_link_runs_probe_plan_final_link_stub_order_and_gate(self):
        hook, env = _hot_layout_hook()
        steps = env["LINKCOM"]
        self.assertEqual([step[0] == "action" for step in steps],
                         [True, False, True, False, True, True])
        self.assertIs(steps[4][1], hook._order_stubs)
        self.assertIs(steps[5][1], hook._gate)
        probe, final = steps[1], steps[3]
        for part in ("$HS_HOT_LAYOUT_PROBE_OUTPUT", "$HS_HOT_LAYOUT_PROBE_FLAGS"):
            self.assertIn(part, probe)
        self.assertIn("-o $TARGET", final)
        self.assertIn("$HS_HOT_LAYOUT_FINAL_FLAGS", final)
        self.assertNotIn("PROBE", final)
        depends = {Path(d).name for _, deps in env.dependencies for d in deps}
        self.assertLessEqual(
            {"cpp_roster.py", "elf32.py", "hot_layout.py", "layout_audit.py", "teensy_gate.py",
             "teensy_budget_schema.py", "teensy_memory.py",
             "teensy_hot_layout.py", "stub_order.py", "phantasm_layout.json", "phantasm.ld"}, depends)
        for target, _ in env.dependencies:
            self.assertEqual(target, "$BUILD_DIR/firmware.elf")
            self.assertNotIn("PROGNAME", target)

    def test_relink_cache_key_covers_the_hooks_sources(self):
        _, env = _hot_layout_hook()
        depends = {Path(d).name for _, deps in env.dependencies for d in deps}
        self.assertLessEqual(depends - {"phantasm_layout.json"}, set(layout_pipeline.RELINK_CODE))

    def test_link_paths_with_spaces_are_list_arguments(self):
        build = Path("release builds", "phantasm")
        recipe = TOOLS / "phantasm_layout.json"
        group_bytes = json.loads(recipe.read_text(encoding="utf-8"))["stub_group_bytes"]
        with mock.patch.dict(os.environ, HS_HOT_LAYOUT_RECIPE=str(recipe)):
            _, env = _hot_layout_hook(BUILD_DIR=str(build))
        probe = build / "hot_layout" / "probe"
        final = build / "hot_layout" / "final"
        self.assertEqual(env["HS_HOT_LAYOUT_PROBE_OUTPUT"], ["-o", str(probe / "probe.elf")])
        self.assertEqual(env["HS_HOT_LAYOUT_PROBE_FLAGS"],
                         [f"-Wl,-Map,{probe / 'probe.map'}", f"-L{probe}"])
        self.assertEqual(env["HS_HOT_LAYOUT_FINAL_FLAGS"],
                         [f"-L{final}", f"-Wl,--stub-group-size=-{group_bytes}"])

    def test_recipe_override_sets_stub_group_and_reaches_planner(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "recipe.json"
            path.write_text('{"schema":1,"stub_group_bytes":1500000}', encoding="utf-8-sig")
            with mock.patch.dict(os.environ, HS_HOT_LAYOUT_RECIPE=str(path)):
                hook, env = _hot_layout_hook()
                self.assertIn("-Wl,--stub-group-size=-1500000", env["HS_HOT_LAYOUT_FINAL_FLAGS"])
                self.assertIn(str(path), [dep for _, deps in env.dependencies for dep in deps])
                with mock.patch.object(hook, "_toolchain"), \
                        mock.patch.object(hook.hot_layout, "roster"), \
                        mock.patch.object(hook.hot_layout, "write_plan") as plan:
                    self.assertEqual(hook._plan([], [], env), 0)
                plan.assert_called_once()
                self.assertEqual(plan.call_args.kwargs.get("recipe_path"), str(path))

    def _stub_order_hook(self, directory, **recipe):
        path = Path(directory) / "recipe.json"
        path.write_text(json.dumps({"schema": 1, "stub_group_bytes": 1500000, **recipe}), encoding="utf-8")
        with mock.patch.dict(os.environ, HS_HOT_LAYOUT_RECIPE=str(path)):
            return _hot_layout_hook()

    def test_call_stubs_follow_the_recipes_order(self):
        order = [["00112233"], ["44556677"]]
        with tempfile.TemporaryDirectory() as directory:
            hook, env = self._stub_order_hook(directory, stub_order=order)
            for error, status in ((None, 0), (hook.stub_order.StubOrderError("sentinel"), 2),
                                  (hook.hot_layout.LayoutError("sentinel"), 2), (OSError("sentinel"), 2)):
                with self.subTest(error=error), \
                        mock.patch.object(hook, "_toolchain", return_value="tools"), \
                        mock.patch.object(hook.stub_order, "apply", return_value=3, side_effect=error) as apply, \
                        contextlib.redirect_stdout(io.StringIO()) as output:
                    self.assertEqual(hook._order_stubs(["firmware.elf"], [], env), status)
                    apply.assert_called_once_with("tools", "firmware.elf", order)
                    self.assertEqual("sentinel" in output.getvalue(), error is not None)

    def test_misspelled_recipe_key_stops_the_build(self):
        with tempfile.TemporaryDirectory() as directory, \
                self.assertRaisesRegex(Exception, "unknown recipe keys: placement_sha"):
            self._stub_order_hook(directory, placement_sha="0" * 64)

    def test_recipe_without_a_stub_order_keeps_the_linkers(self):
        with tempfile.TemporaryDirectory() as directory:
            hook, env = self._stub_order_hook(directory)
            with mock.patch.object(hook.stub_order, "apply") as apply:
                self.assertEqual(hook._order_stubs(["firmware.elf"], [], env), 0)
            apply.assert_not_called()

    def test_force_probe_rebuilds_the_link(self):
        with mock.patch.dict(os.environ, HS_HOT_LAYOUT_FORCE_PROBE="1"), \
                mock.patch.object(FakeEnv, "AlwaysBuild", create=True) as force:
            _hot_layout_hook()
            force.assert_called_once_with("$BUILD_DIR/firmware.elf")

    def test_only_shipping_image_sets_the_veneer_group_size(self):
        env = FakeEnv(PIOENV="profile", BUILD_DIR=str(Path(".pio/build/profile")), PROJECT_DIR=str(REPO),
                      LDSCRIPT_PATH="tools/phantasm.ld")
        load_hook("teensy_hot_layout.py", env=env)
        self.assertEqual(env["HS_HOT_LAYOUT_FINAL_FLAGS"],
                         [f"-L{Path('.pio/build/profile/hot_layout/final')}"])

    def test_other_phantasm_images_report_the_recipe_parts_they_skip(self):
        for pioenv, status, noted in (("phantasm_rev12", "applied", True), ("phantasm", "applied", False),
                                      ("phantasm_rev12", "reference layout, requalify: sentinel", False)):
            with self.subTest(pioenv=pioenv, status=status), tempfile.TemporaryDirectory() as directory:
                hook, env = _hot_layout_hook(BUILD_DIR=directory, PIOENV=pioenv)
                hook._write_probe_fragment([], [], env)
                recorded = Path(directory, "hot_layout", "final", "recipe.txt")
                recorded.write_text(status + "\n", encoding="utf-8")
                with mock.patch.object(hook, "_toolchain"), mock.patch.object(hook.hot_layout, "roster"), \
                        mock.patch.object(hook.hot_layout, "write_plan", return_value=status), \
                        contextlib.redirect_stdout(io.StringIO()) as output:
                    self.assertEqual(hook._plan([], [], env), 0)
                lines = recorded.read_text(encoding="utf-8").splitlines()
                self.assertEqual(lines[0], status)
                for part in ("stub_group_bytes", "stub_order", "placement_sha256"):
                    self.assertEqual(any(part in line for line in lines[1:]), noted)
                    self.assertEqual(part in output.getvalue(), noted)

    def test_other_linker_scripts_keep_their_link(self):
        env = FakeEnv(PIOENV="holosphere", PROJECT_DIR=str(REPO),
                      LDSCRIPT_PATH="imxrt1062.ld", LINKCOM="link")
        load_hook("teensy_hot_layout.py", env=env)
        self.assertEqual(env["LINKCOM"], "link")

    def test_probe_link_reads_an_empty_fragment(self):
        with tempfile.TemporaryDirectory() as tmp:
            _, env = _hot_layout_hook(BUILD_DIR=tmp)
            self.assertEqual(env["LINKCOM"][0][1]([], [], env), 0)
            fragment = Path(tmp, "hot_layout", "probe", "phantasm_hot_layout.ld")
            self.assertNotIn("*(", fragment.read_text(encoding="utf-8"))
            self.assertNotIn("*(", fragment.with_name("phantasm_cold_layout.ld").read_text(encoding="utf-8"))
            self.assertTrue(Path(tmp, "hot_layout", "final").is_dir())

    def test_gate_error_leaves_no_stale_report(self):
        with tempfile.TemporaryDirectory() as directory:
            hook, env = _hot_layout_hook(BUILD_DIR=directory, HS_FIRMWARE_MAP_PATH="firmware.map")
            report = Path(directory, "hot_layout", "report.txt")
            report.parent.mkdir()
            report.write_text("previous pass", encoding="utf-8")
            hook._write_probe_fragment([], [], env)
            self.assertFalse(report.exists())
            with mock.patch.object(hook, "_toolchain", return_value=None), \
                    mock.patch.object(hook.hot_layout, "check", side_effect=hook.hot_layout.LayoutError("bad map")), \
                    contextlib.redirect_stdout(io.StringIO()) as output:
                self.assertEqual(hook._gate(["firmware.elf"], ["Bench.ino.cpp.o"], env), 2)
            self.assertIn("bad map", output.getvalue())
            self.assertFalse(report.exists())

    def test_placement_drift_retains_the_current_report(self):
        with tempfile.TemporaryDirectory() as directory:
            hook, env = _hot_layout_hook(BUILD_DIR=directory, HS_FIRMWARE_MAP_PATH="firmware.map")
            hook._write_probe_fragment([], [], env)
            root = Path(directory, "hot_layout")
            (root / "manifest.json").write_text('{"inputs": {}, "veneers": {}}', encoding="utf-8")
            with mock.patch.object(hook, "_toolchain", return_value=None), \
                    mock.patch.object(hook, "_expected_placement", "other"), \
                    mock.patch.object(hook.hot_layout, "check", return_value=(["current"], True)), \
                    contextlib.redirect_stdout(io.StringIO()) as output:
                self.assertEqual(hook._gate(["firmware.elf"], ["Phantasm.ino.cpp.o"], env), 2)
            self.assertIn("placement drifted", output.getvalue())
            self.assertEqual((root / "report.txt").read_text(),
                             "current\nFAIL placement: isolated flash placement drifted on relink\n")

    def test_failing_gate_writes_a_report_and_returns_failure(self):
        with tempfile.TemporaryDirectory() as directory:
            hook, env = _hot_layout_hook(BUILD_DIR=directory, HS_FIRMWARE_MAP_PATH="firmware.map")
            hook._write_probe_fragment([], [], env)
            with mock.patch.object(hook, "_toolchain", return_value=None), \
                    mock.patch.object(hook.hot_layout, "check", return_value=(["gate sentinel"], False)), \
                    contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(hook._gate(["firmware.elf"], ["Bench.ino.cpp.o"], env), 1)
            self.assertEqual(Path(directory, "hot_layout", "report.txt").read_text(), "gate sentinel\n")

    def test_gate_rejects_missing_or_unknown_sketch(self):
        hook, env = _hot_layout_hook(HS_FIRMWARE_MAP_PATH="firmware.map")
        for source in ([], ["Unknown.ino.cpp.o"], ["src/Other_Bench.ino.cpp.o"]):
            with self.subTest(source=source), \
                    mock.patch.object(hook, "_toolchain", return_value=None), \
                    mock.patch.object(hook.hot_layout, "check") as check, \
                    contextlib.redirect_stdout(io.StringIO()) as output:
                self.assertEqual(hook._gate(["firmware.elf"], source, env), 2)
                self.assertIn("no expected effects for sketch", output.getvalue())
                check.assert_not_called()

    def test_layout_errors_fail_plan_and_gate(self):
        with tempfile.TemporaryDirectory() as directory:
            hook, env = _hot_layout_hook(BUILD_DIR=directory, HS_FIRMWARE_MAP_PATH="firmware.map")
            for action, target in ((hook._gate, "check"), (hook._plan, "write_plan")):
                for failure in (hook.hot_layout.LayoutError, OSError):
                    with self.subTest(action=target, failure=failure), \
                            mock.patch.object(hook, "_toolchain", return_value=None), \
                            mock.patch.object(hook.hot_layout, target, side_effect=failure("sentinel")), \
                            contextlib.redirect_stdout(io.StringIO()) as output:
                        self.assertEqual(action(["firmware.elf"], ["Bench.ino.cpp.o"], env), 2)
                        self.assertIn("sentinel", output.getvalue())

    def test_final_gate_uses_the_map_hook_path_with_spaces(self):
        with tempfile.TemporaryDirectory(prefix="release builds ") as directory:
            hook, env = _hot_layout_hook(BUILD_DIR=directory)
            load_hook("teensy_map.py", env=env)
            hook._write_probe_fragment([], [], env)
            with mock.patch.object(hook, "_toolchain", return_value=None), \
                    mock.patch.object(hook, "_expected_placement", None), \
                    mock.patch.object(hook.hot_layout, "check", return_value=([], True)) as check, \
                    contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(hook._gate(["firmware.elf"], ["Bench.ino.cpp.o"], env), 0)
            expected = directory + "/firmware.map"
            self.assertEqual(env["LINKFLAGS"], ["-Wl,-Map," + expected])
            self.assertEqual(check.call_args.args[2], expected)

    def test_final_map_requires_an_explicit_linker_output(self):
        hook, env = _hot_layout_hook(LINKFLAGS="-Os")
        with self.assertRaisesRegex(hook.hot_layout.LayoutError, "no -Wl,-Map"):
            hook._final_map(env)

    def test_expected_effects_follow_the_sketch(self):
        sources = lambda sketch: [os.path.join("src", "targets", sketch, sketch + ".ino.cpp.o")]
        for target in (("HS_PROFILE_TARGET", "HopfFibration"), ["HS_PROFILE_TARGET", "HopfFibration"]):
            with self.subTest(target=target):
                hook, env = _hot_layout_hook(CPPDEFINES=["HS_PROFILE", ("HS_OTHER", "OtherEffect"),
                                                  target, ("HS_AFTER", 1)])
                self.assertEqual(hook._expected(env, sources("Profile")), ["HopfFibration"])
        self.assertEqual(hook._expected(env, sources("Phantasm")),
                         hook.hot_layout.phantasm_playlist(str(REPO)))
        bench_effects = hook._expected(env, sources("Bench"))
        self.assertEqual(bench_effects, ["BenchPattern"])
        self.assertIn(bench_effects[0], hook.hot_layout.roster(str(REPO)))
        default = re.search(r"(?m)^#define HS_PROFILE_TARGET (\w+)$",
                            (REPO / "targets/Profile/Profile.ino").read_text(encoding="utf-8"))
        self.assertIsNotNone(default)
        self.assertEqual(hook._expected(FakeEnv(), sources("Profile")), [default.group(1)])

    def test_successful_plan_and_gate_return_zero(self):
        with tempfile.TemporaryDirectory() as directory:
            hook, env = _hot_layout_hook(BUILD_DIR=directory, HS_FIRMWARE_MAP_PATH="firmware.map",
                                   CPPDEFINES=[("HS_PROFILE_TARGET", "HopfFibration")])
            hook._write_probe_fragment([], [], env)
            toolchain = mock.sentinel.toolchain
            roster = [mock.sentinel.effect]
            source = [os.path.join("src", "targets", "Profile", "Profile.ino.cpp.o")]
            with mock.patch.object(hook, "_toolchain", return_value=toolchain), \
                    mock.patch.object(hook, "_expected_placement", None), \
                    mock.patch.object(hook.hot_layout, "roster", return_value=roster), \
                    mock.patch.object(hook.hot_layout, "write_plan") as plan, \
                    mock.patch.object(hook.hot_layout, "check", return_value=(["gate sentinel"], True)) as check, \
                    contextlib.redirect_stdout(io.StringIO()) as output:
                self.assertEqual(hook._plan([], source, env), 0)
                self.assertEqual(hook._gate(["firmware.elf"], source, env), 0)
            probe = Path(directory, "hot_layout", "probe")
            plan.assert_called_once_with(toolchain, str(probe / "probe.elf"),
                                         str(probe / "probe.map"), roster,
                                         os.path.join(directory, "hot_layout", "final", hook.hot_layout.FRAGMENT_NAME),
                                         str(REPO))
            check.assert_called_once_with(toolchain, "firmware.elf", "firmware.map", roster,
                                          ["HopfFibration"], "phantasm")
            self.assertEqual(output.getvalue(), "gate sentinel\n")
            self.assertEqual(Path(directory, "hot_layout", "report.txt").read_text(), "gate sentinel\n")


class TestNanoSpecs(unittest.TestCase):
    """teensy_nano.py: --specs=nano.specs must reach the LINK step, and appear
    exactly once per command (gcc fatals on a repeated spec)."""

    def test_reaches_compile_and_link_exactly_once(self):
        env = FakeEnv(CCFLAGS=["-O3"], CXXFLAGS=["-std=gnu++20"], LINKFLAGS=["-Os"])
        load_hook("teensy_nano.py", env=env)
        self.assertEqual(env["CCFLAGS"].count("--specs=nano.specs"), 1)
        self.assertEqual(env["LINKFLAGS"].count("--specs=nano.specs"), 1)

    def test_not_added_to_cxxflags(self):
        # A C++ command is `$CXXFLAGS $CCFLAGS`; a spec in both makes gcc fatal.
        env = FakeEnv(CCFLAGS=[], CXXFLAGS=[], LINKFLAGS=[])
        load_hook("teensy_nano.py", env=env)
        self.assertNotIn("--specs=nano.specs", env["CXXFLAGS"])


class TestIsystemDemotion(unittest.TestCase):
    """teensy_isystem.py: vendored include dirs must move from -I to -isystem."""

    def _run(self, cpppath, lib_builders=0, packages=None):
        projenv = FakeEnv(CPPPATH=list(cpppath))
        env = FakeEnv(
            CPPPATH=list(cpppath),
            PROJECT_PACKAGES_DIR=packages or _abs("home", "runner", ".platformio", "packages"),
            PROJECT_LIBDEPS_DIR=_abs("work", "Holosphere", ".pio", "libdeps"))
        env.lib_builders = [types.SimpleNamespace(env=FakeEnv())
                            for _ in range(lib_builders)]
        load_hook("teensy_isystem.py", env=env, projenv=projenv)
        return projenv, env

    def test_vendored_dirs_move_out_of_cpppath(self):
        for packages, include in [
                (_abs("home", "runner", ".platformio", "packages"), FRAMEWORK),
                (_abs("opt", "pio-core", "packages"), RELOCATED)]:
            with self.subTest(packages=packages):
                projenv, env = self._run(FIRST_PARTY + [LIBDEPS, include], packages=packages)
                for build_env in (projenv, env):
                    self.assertEqual(build_env["CPPPATH"], FIRST_PARTY)
                    self.assertEqual(build_env["CCFLAGS"],
                                     ["-isystem", LIBDEPS, "-isystem", include])

    def test_first_party_dirs_are_never_demoted(self):
        _, env = self._run(FIRST_PARTY + [FRAMEWORK])
        for path in FIRST_PARTY:
            self.assertIn(path, env["CPPPATH"])
            self.assertNotIn(path, env["CCFLAGS"])

    def test_library_builders_get_warnings_disabled(self):
        # -isystem cannot silence a warning in the body of the file being
        # compiled, only in its headers.
        _, env = self._run(FIRST_PARTY + [FRAMEWORK], lib_builders=3)
        for builder in env.GetLibBuilders():
            self.assertEqual(builder.env["CCFLAGS"], ["-w"])

    def test_demoting_nothing_fails_loud(self):
        with self.assertRaises(SystemExit) as cm:
            self._run(FIRST_PARTY)
        self.assertIn("demoted 0 third-party include dirs", str(cm.exception))

    def test_one_env_carrying_the_vendored_dirs_is_enough(self):
        projenv = FakeEnv(CPPPATH=list(FIRST_PARTY))
        env = FakeEnv(
            CPPPATH=FIRST_PARTY + [FRAMEWORK],
            PROJECT_PACKAGES_DIR=_abs("home", "runner", ".platformio", "packages"),
            PROJECT_LIBDEPS_DIR=_abs("work", "Holosphere", ".pio", "libdeps"))
        load_hook("teensy_isystem.py", env=env, projenv=projenv)
        self.assertEqual(projenv["CPPPATH"], FIRST_PARTY)
        self.assertEqual(env["CCFLAGS"], ["-isystem", FRAMEWORK])


class IncludeClassificationTests(unittest.TestCase):
    def test_checkout_packages_component_stays_first_party(self):
        teensy = "/pio/packages/teensy/core"
        fastled = "/work/packages/repo/.pio/libdeps/target/FastLED"
        env = FakeEnv(PROJECT_PACKAGES_DIR="/pio/packages",
                      PROJECT_LIBDEPS_DIR="/work/packages/repo/.pio/libdeps",
                      CPPPATH=[teensy, "/work/packages/repo/core",
                               "/pio/packages-other/core", fastled])
        load_hook("teensy_isystem.py", env=env, projenv=env)
        self.assertEqual(env["CPPPATH"],
                         ["/work/packages/repo/core", "/pio/packages-other/core"])
        self.assertEqual(env["CCFLAGS"], ["-isystem", os.path.normpath(teensy),
                                          "-isystem", os.path.normpath(fastled)])


if __name__ == "__main__":
    unittest.main()
