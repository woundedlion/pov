"""PlatformIO pre-build hook: two-pass link that lays out hot flash code.

For an env linked by tools/phantasm.ld, the link becomes: a probe link with
empty tools/hot_layout.py fragments, the layout plan written from the probe, the
final link with those fragments, and the hot-layout gate on the final image. The
probe never reads a previous plan, so one source tree always yields one layout.
"""

import json
import os
import re
import sys

Import("env")

_ROOT = env.subst("$PROJECT_DIR")
sys.path.insert(0, os.path.join(_ROOT, "tools"))
import hot_layout  # noqa: E402
import layout_audit  # noqa: E402

if os.path.basename(env.subst("$LDSCRIPT_PATH")) == "phantasm.ld":
    _DIR = os.path.join(env.subst("$BUILD_DIR"), "hot_layout")
    _PROBE_DIR = os.path.join(_DIR, "probe")
    _FINAL_DIR = os.path.join(_DIR, "final")
    _PROBE_ELF = os.path.join(_PROBE_DIR, "probe.elf")
    _PROBE_MAP = os.path.join(_PROBE_DIR, "probe.map")
    env.Replace(
        HS_HOT_LAYOUT_PROBE_OUTPUT=["-o", _PROBE_ELF],
        HS_HOT_LAYOUT_PROBE_FLAGS=["-Wl,-Map," + _PROBE_MAP, "-L" + _PROBE_DIR],
        HS_HOT_LAYOUT_FINAL_FLAGS=["-L" + _FINAL_DIR])

    _expected_placement = None
    if env["PIOENV"] == "phantasm":
        recipe_path = os.environ.get("HS_HOT_LAYOUT_RECIPE") or os.path.join(
            _ROOT, "tools", "phantasm_layout.json")
        with open(recipe_path, encoding="utf-8") as handle:
            recipe = json.load(handle)
        _expected_placement = recipe.get("placement_sha256")
        # A negative group size puts the stub island after its callers.
        group_bytes = recipe.get("stub_group_bytes", 2_031_616)
        if type(group_bytes) is not int or not 1 <= group_bytes <= 2_031_616:
            raise hot_layout.LayoutError("invalid stub_group_bytes")
        env.Append(HS_HOT_LAYOUT_FINAL_FLAGS=[f"-Wl,--stub-group-size=-{group_bytes}"])

    def _toolchain(env):
        return hot_layout.Toolchain.beside(env.subst("$CC"), env["ENV"].get("PATH"))

    def _final_map(env):
        map_path = env.get("HS_FIRMWARE_MAP_PATH")
        if map_path:
            return map_path
        raise hot_layout.LayoutError("the final link writes no -Wl,-Map")

    def _sketch(source):
        for node in source:
            match = re.search(r"(?:^|[/\\])([^/\\]+)\.ino\.cpp\.o$", str(node))
            if match:
                return match.group(1)
        return ""

    def _expected(env, source):
        sketch = _sketch(source)
        if sketch == "Phantasm":
            return hot_layout.phantasm_playlist(_ROOT)
        if sketch == "Bench":
            return ["BenchPattern"]
        if sketch == "Profile":
            for define in env.get("CPPDEFINES", []):
                if isinstance(define, (list, tuple)) and define[0] == "HS_PROFILE_TARGET":
                    return [str(define[1])]
            with open(os.path.join(_ROOT, "targets/Profile/Profile.ino"),
                      encoding="utf-8") as sketch_file:
                text = sketch_file.read()
            return re.findall(r"#define HS_PROFILE_TARGET (\w+)", text)[:1]
        raise hot_layout.LayoutError(f"no expected effects for sketch '{sketch}'")

    def _write_probe_fragment(target, source, env):
        for directory in (_PROBE_DIR, _FINAL_DIR):
            os.makedirs(directory, exist_ok=True)
        for name in (hot_layout.FRAGMENT_NAME, hot_layout.WARM_FRAGMENT_NAME, hot_layout.COLD_FRAGMENT_NAME):
            with open(os.path.join(_PROBE_DIR, name), "w", encoding="utf-8") as fragment:
                fragment.write("/* Probe link: no hot code layout. */\n")
        return 0

    def _plan(target, source, env):
        try:
            recipe_override = os.environ.get("HS_HOT_LAYOUT_RECIPE") or None
            kwargs = {"recipe_path": recipe_override} if recipe_override else {}
            hot_layout.write_plan(
                _toolchain(env), _PROBE_ELF, _PROBE_MAP, hot_layout.roster(_ROOT),
                os.path.join(_FINAL_DIR, hot_layout.FRAGMENT_NAME), _ROOT, **kwargs)
        except (hot_layout.LayoutError, OSError) as exc:
            print(f"::error::hot-layout: {exc}")
            return 2
        return 0

    def _gate(target, source, env):
        try:
            options = {}
            if _sketch(source) == "Phantasm":
                options["audit"] = layout_audit.record_at(os.path.join(_DIR, "manifest.json"))
            lines, passed = hot_layout.check(
                _toolchain(env), str(target[0]), _final_map(env),
                hot_layout.roster(_ROOT), _expected(env, source), env["PIOENV"], **options)
            if passed and _expected_placement is not None:
                with open(os.path.join(_DIR, "manifest.json"), encoding="utf-8") as handle:
                    actual = layout_audit.placement_digest(json.load(handle))
                if actual != _expected_placement:
                    raise hot_layout.LayoutError("isolated flash placement drifted on relink")
            with open(os.path.join(_DIR, "report.txt"), "w", encoding="utf-8") as report:
                report.write("\n".join(lines) + "\n")
        except (hot_layout.LayoutError, OSError) as exc:
            print(f"::error::hot-layout: {exc}")
            return 2
        print("\n".join(lines))
        if not passed:
            print(f"::error::hot-layout: {env['PIOENV']} failed the hot-layout gate; "
                  f"see {_DIR}/report.txt")
            return 1
        return 0

    _LINK_ARGS = "$LINKFLAGS {extra} $__RPATH $SOURCES $_LIBDIRFLAGS $_LIBFLAGS"
    env.Replace(LINKCOM=[
        env.Action(_write_probe_fragment, None),
        "${TEMPFILE('$LINK $HS_HOT_LAYOUT_PROBE_OUTPUT "
        + _LINK_ARGS.format(extra="$HS_HOT_LAYOUT_PROBE_FLAGS")
        + "','Linking hot-layout probe')}",
        env.Action(_plan, "Planning hot code layout"),
        "${TEMPFILE('$LINK -o $TARGET "
        + _LINK_ARGS.format(extra="$HS_HOT_LAYOUT_FINAL_FLAGS")
        + "','$LINKCOMSTR')}",
        env.Action(_gate, "Checking hot code layout"),
    ])
    _deps = [os.path.join(_ROOT, "tools", name)
             for name in ("cpp_roster.py", "elf32.py", "hot_layout.py", "layout_audit.py", "teensy_gate.py",
                          "teensy_budget_schema.py", "teensy_memory.py",
                          "teensy_hot_layout.py", "phantasm_layout.json", "phantasm.ld")]
    _recipe_override = os.environ.get("HS_HOT_LAYOUT_RECIPE")
    if _recipe_override:
        _deps.append(_recipe_override)
    env.Depends("$BUILD_DIR/firmware.elf", _deps)
    if os.environ.get("HS_HOT_LAYOUT_FORCE_PROBE"):
        env.AlwaysBuild("$BUILD_DIR/firmware.elf")
    if hasattr(env, "Value"):
        env.Depends("$BUILD_DIR/firmware.elf", env.Value(_recipe_override or ""))
