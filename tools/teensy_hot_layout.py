"""PlatformIO pre-build hook: two-pass link that lays out hot flash code.

For an env linked by tools/phantasm.ld, the link becomes: a probe link with
empty tools/hot_layout.py fragments, the layout plan written from the probe, the
final link with those fragments, the call stubs moved into the recipe's order,
and the hot-layout gate on the final image. The
probe never reads a previous plan, so one source tree always yields one layout
for a given recipe.

HS_HOT_LAYOUT_RECIPE names a recipe file that replaces tools/phantasm_layout.json.
HS_HOT_LAYOUT_FORCE_PROBE, when non-empty, relinks an up-to-date image.
"""

import json
import os
from pathlib import Path
import re
import sys

Import("env")

_ROOT = env.subst("$PROJECT_DIR")
sys.path.insert(0, os.path.join(_ROOT, "tools"))
import hot_layout  # noqa: E402
import layout_audit  # noqa: E402
import stub_order  # noqa: E402

if os.path.basename(env.subst("$LDSCRIPT_PATH")) == "phantasm.ld":
    _DIR = os.path.join(env.subst("$BUILD_DIR"), "hot_layout")
    _REPORT = Path(_DIR, "report.txt")
    _MANIFEST = Path(_DIR, "manifest.json")
    _PROBE_DIR = os.path.join(_DIR, "probe")
    _FINAL_DIR = os.path.join(_DIR, "final")
    _PROBE_ELF = os.path.join(_PROBE_DIR, hot_layout.PROBE_ELF_NAME)
    _PROBE_MAP = os.path.join(_PROBE_DIR, hot_layout.PROBE_MAP_NAME)
    env.Replace(
        HS_HOT_LAYOUT_PROBE_OUTPUT=["-o", _PROBE_ELF],
        HS_HOT_LAYOUT_PROBE_FLAGS=["-Wl,-Map," + _PROBE_MAP, "-L" + _PROBE_DIR],
        HS_HOT_LAYOUT_FINAL_FLAGS=["-L" + _FINAL_DIR])

    _expected_placement = None
    _stub_order = None
    if env["PIOENV"] == "phantasm":
        recipe_path = hot_layout.recipe_override() or hot_layout.SHIPPING_RECIPE
        with open(recipe_path, "rb") as handle:
            recipe = json.load(handle)
        hot_layout.check_recipe_keys(recipe)
        _expected_placement = recipe.get("placement_sha256")
        _stub_order = recipe.get("stub_order")
        # A negative group size puts the stub island after its callers.
        group_bytes = hot_layout.stub_group_bytes(recipe)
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
        _REPORT.unlink(missing_ok=True)
        for directory in (_PROBE_DIR, _FINAL_DIR):
            os.makedirs(directory, exist_ok=True)
        for name in (hot_layout.FRAGMENT_NAME, hot_layout.WARM_FRAGMENT_NAME, hot_layout.COLD_FRAGMENT_NAME):
            with open(os.path.join(_PROBE_DIR, name), "w", encoding="utf-8") as fragment:
                fragment.write("/* Probe link: no hot code layout. */\n")
        return 0

    def _plan(target, source, env):
        try:
            recipe_override = hot_layout.recipe_override()
            kwargs = {"recipe_path": recipe_override} if recipe_override else {}
            status = hot_layout.write_plan(
                _toolchain(env), _PROBE_ELF, _PROBE_MAP, hot_layout.roster(_ROOT),
                os.path.join(_FINAL_DIR, hot_layout.FRAGMENT_NAME), _ROOT, **kwargs)
            if env["PIOENV"] != "phantasm" and status.startswith("applied"):
                note = (f"{env['PIOENV']} takes only the section order of the recipe; "
                        "stub_group_bytes, stub_order and placement_sha256 are not applied")
                with open(os.path.join(_FINAL_DIR, hot_layout.RECIPE_STATUS_NAME), "a", encoding="utf-8") as handle:
                    handle.write(note + "\n")
                print(f"[hot-layout] {note}")
        except (hot_layout.LayoutError, OSError) as exc:
            print(f"::error::hot-layout: {exc}")
            return 2
        return 0

    def _order_stubs(target, source, env):
        if _stub_order is None:
            return 0
        try:
            moved = stub_order.apply(_toolchain(env), str(target[0]), _stub_order)
        except (hot_layout.LayoutError, stub_order.StubOrderError, OSError) as exc:
            print(f"::error::hot-layout: {exc}")
            return 2
        print(f"[hot-layout] call stubs moved into recipe order: {moved}")
        return 0

    def _gate(target, source, env):
        try:
            options = {}
            if _sketch(source) == "Phantasm":
                options["audit"] = layout_audit.record_at(_MANIFEST)
            lines, passed = hot_layout.check(
                _toolchain(env), str(target[0]), _final_map(env),
                hot_layout.roster(_ROOT), _expected(env, source), env["PIOENV"], **options)
            report = "\n".join(lines)
            _REPORT.write_text(report + "\n", encoding="utf-8")
            print(report)
            if passed and _expected_placement is not None:
                with open(_MANIFEST, encoding="utf-8") as handle:
                    actual = layout_audit.placement_digest(json.load(handle))
                if actual != _expected_placement:
                    reason = "isolated flash placement drifted on relink"
                    with _REPORT.open("a", encoding="utf-8") as handle:
                        handle.write(f"FAIL placement: {reason}\n")
                    raise hot_layout.LayoutError(reason)
        except (hot_layout.LayoutError, OSError) as exc:
            print(f"::error::hot-layout: {exc}")
            return 2
        if not passed:
            print(f"::error::hot-layout: {env['PIOENV']} failed the hot-layout gate; "
                  f"see {_REPORT}")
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
        env.Action(_order_stubs, "Ordering call stubs"),
        env.Action(_gate, "Checking hot code layout"),
    ])
    _deps = [os.path.join(_ROOT, "tools", name)
             for name in ("cpp_roster.py", "elf32.py", "hot_layout.py", "layout_audit.py",
                          "layout_records.py", "teensy_gate.py",
                          "teensy_budget_schema.py", "teensy_memory.py",
                          "teensy_hot_layout.py", "stub_order.py", "phantasm_layout.json", "phantasm.ld")]
    _recipe_override = hot_layout.recipe_override()
    if _recipe_override:
        _deps.append(_recipe_override)
    env.Depends("$BUILD_DIR/firmware.elf", _deps)
    if os.environ.get(hot_layout.FORCE_PROBE_ENV):
        env.AlwaysBuild("$BUILD_DIR/firmware.elf")
