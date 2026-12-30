"""Capture a normalized final Phantasm layout, or compare two captures."""

import argparse
from collections import defaultdict
import hashlib
import json
from pathlib import Path
import subprocess
import sys

from elf32 import SHT_NOBITS, read_sections
import hot_layout as hl
import layout_cache as lc
import layout_records as lr

#: Sources under `tools/` that determine a manifest and its comparison.
MANIFEST_CODE = (
    "layout_audit.py", "hot_layout.py", "cpp_roster.py", "elf32.py",
    "teensy_gate.py", "teensy_budget_schema.py", "teensy_memory.py", "layout_records.py",
)


def placement_digest(image, moved=None):
    """Hash all linked flash addresses and extents, including linker stubs."""
    moved = moved or {}
    if not moved.keys() <= image["inputs"].keys():
        raise hl.LayoutError("isolated recipe references unknown inputs")
    spans = [(kind, key, *moved.get(key, (entry["address"], entry["size"])))
             for kind in ("inputs", "veneers")
             for key, entry in sorted(image[kind].items())]
    return hashlib.sha256(json.dumps(spans, separators=(",", ":")).encode()).hexdigest()


def _veneer_name(f, islands):
    """Distinguish equal linker symbols reached through separate flash islands."""
    if len(islands) <= 1:
        return f.name
    containing = [s.name for s in islands if s.address <= f.address
                  and f.address + f.size <= s.address + s.size]
    if len(containing) != 1:
        raise hl.LayoutError(f"ambiguous flash stub island for {f.name}")
    return containing[0] + "|" + f.name


def manifest(program, hot, symbols, elf, playlist):
    """Record final flash inputs, linker veneers and their reachable consumers."""
    blob = Path(elf).read_bytes()
    regions = {}
    sections = read_sections(blob)
    for s in sections:
        if s.name.startswith((".text.", ".data", ".bss", ".ARM.exidx")):
            if s.kind != SHT_NOBITS and s.offset + s.size > len(blob):
                raise hl.LayoutError(f"truncated {s.name}")
            data = blob[s.offset:s.offset + s.size] if s.kind != SHT_NOBITS else b""
            regions[s.name] = [s.address, s.size, hashlib.sha256(data).hexdigest()]
    owners = defaultdict(set)
    callers = defaultdict(set)
    warm = program.warm(hot, hl.column_range(symbols))
    for group in (hot, program.warm_sets(playlist, warm, hot)):
        for effect, members in group.items():
            for _, key in members.ranked:
                owners[key].add(hl.gate_effect(effect))
    driver = program.roots(hl.DRIVER_CLASSES)
    for effect in sorted(set(playlist)):
        roots = program.roots(hl.effect_identifiers(effect))
        for address in program.depths(roots + driver):
            if program.kind[address] == hl.VENEER:
                callers[address].add(effect)
            section = program.section_of[address]
            if section:
                owners[section.key].add(effect)

    inputs = {}
    veneers = {}
    flash = regions[hl.FLASH_OUTPUT]
    base = next(s.offset for s in sections if s.name == hl.FLASH_OUTPUT)

    def record(table, name, address, size, users):
        if name in table:
            raise hl.LayoutError(f"ambiguous final flash input {name}")
        if not flash[0] <= address < address + size <= flash[0] + flash[1]:
            raise hl.LayoutError(f"{name} outside {hl.FLASH_OUTPUT}")
        start = base + address - flash[0]
        table[name] = dict(address=address, size=size, owners=sorted(users),
                           sha256=hashlib.sha256(blob[start:start + size]).hexdigest())

    for s in program.sections:
        if s.output == hl.FLASH_OUTPUT and not s.origin.is_stub:
            record(inputs, hl.input_name(s.key), s.address, s.size, owners[s.key])
    islands = [s for s in program.sections
               if s.output == hl.FLASH_OUTPUT and s.origin.is_stub and s.size]
    for f in program.functions:
        if program.kind[f.address] == hl.VENEER and flash[0] <= f.address < flash[0] + flash[1]:
            name = _veneer_name(f, islands)
            record(veneers, name, f.address, f.size, callers[f.address])
    gates = {effect: sorted(map(hl.input_name, members.gated)) for effect, members in hot.items()}
    return dict(schema=lr.SCHEMA_VERSION, playlist=playlist, regions=regions, inputs=inputs,
                veneers=veneers, gates=gates)


def _item_lines(item) -> set[int]:
    return set() if item is None else set(hl.lines_of(item["address"], item["size"]))


def compare(before, after):
    """Return structural and content changes, including owners from both links."""
    lr.require_manifest_schema(before)
    lr.require_manifest_schema(after)
    affected = set()
    changed_lines = set()
    report = {}
    for group in ("inputs", "veneers", "gates", "regions"):
        left, right = before[group], after[group]
        delta = {}
        for key in sorted(left.keys() | right.keys()):
            old, new = left.get(key), right.get(key)
            if old == new:
                continue
            if group == "gates":
                affected.add(hl.gate_effect(key))
            if group in ("inputs", "veneers"):
                owners = {owner for item in (old, new) if item for owner in item.get("owners", ())}
                affected.update(owners)
                if (old is not None and not old.get("owners")) or (new is not None and not new.get("owners")):
                    report["unknown_owners"] = True
                changed_lines.update(_item_lines(old))
                changed_lines.update(_item_lines(new))
            delta[key] = [old, new]
        report[group] = delta
    changed_sets = {line % hl.CACHE_SETS for line in changed_lines}
    shared_line_neighbors = set()
    same_set_neighbors = set()
    same_set_effects = set()
    if changed_lines:
        for group in ("inputs", "veneers"):
            left, right = before[group], after[group]
            for key in sorted(left.keys() & right.keys()):
                old, new = left[key], right[key]
                if old != new:
                    continue
                lines = _item_lines(old)
                owners = old.get("owners") or ()
                if lines & changed_lines:
                    shared_line_neighbors.add(key)
                    affected.update(owners)
                    if not owners:
                        report["unknown_owners"] = True
                if {line % hl.CACHE_SETS for line in lines} & changed_sets:
                    same_set_neighbors.add(key)
                    same_set_effects.update(owners)
    report["shared_line_neighbors"] = sorted(shared_line_neighbors)
    report["same_set_neighbors"] = sorted(same_set_neighbors)
    report["same_set_effects"] = sorted(same_set_effects)
    roster_changed = before["playlist"] != after["playlist"]
    full_roster = bool(roster_changed or report.get("unknown_owners") or
                       (report["regions"] and not (report["inputs"] or report["veneers"])) or
                       any(k != hl.FLASH_OUTPUT for k in report["regions"]))
    if full_roster:
        affected.update(before["playlist"] + after["playlist"])
    changed = roster_changed or any(report[g] for g in ("inputs", "veneers", "gates", "regions"))
    return dict(changed=changed, playlist_changed=roster_changed, full_roster=full_roster,
                affected=sorted(affected), **report)


def write(path, value):
    """Write compact JSON through a temporary sibling so that `path` is never truncated."""
    encoded = json.dumps(value, sort_keys=True, separators=(",", ":")) + "\n"
    lc.write_bytes_atomic(Path(path), encoded.encode("utf-8"))


def record_at(path):
    def audit(program, hot, symbols, elf, playlist):
        write(path, manifest(program, hot, symbols, elf, playlist))
    return audit


def git(root, *args):
    """Stripped output of a Git command run in the `root` checkout."""
    return subprocess.check_output(["git", "-C", str(root), *args], text=True).strip()


def read_cache_meta(path):
    """Read the identity fields of a firmware cache `meta` file, refusing repeats and custom flags."""
    fields = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith("PLATFORMIO_") and line.partition("=")[2]:
            raise ValueError("custom PlatformIO flags in shipping cache")
        key, _, value = line.partition(" ")
        if key in {"key", "commit", "tree", "env", "hex_sha256", "elf_sha256", "map_sha256"}:
            if key in fields:
                raise ValueError(f"duplicate cache field {key}")
            fields[key] = value
    return fields


def cached_image(image, root):
    """Verify a shipping cache entry against the clean source tree and all three files."""
    fields = read_cache_meta(image / "meta")
    if (fields["env"] != "phantasm" or fields["tree"] != git(root, "rev-parse", "HEAD^{tree}") or
            git(root, "status", "--porcelain")):
        raise ValueError("Phantasm cache requires the corresponding clean checkout")
    for ext in ("elf", "map", "hex"):
        digest = lc.file_digest(image / f"firmware.{ext}")
        if fields.get(f"{ext}_sha256") != digest:
            raise ValueError(f"missing or stale {ext} cache hash")
    return fields


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest="command", required=True)
    capture = modes.add_parser("capture", help="Record the final Phantasm layout")
    capture.add_argument("image", type=Path, help="Directory containing firmware.elf and firmware.map")
    capture.add_argument("--compiler", default=hl.DEFAULT_COMPILER,
                         help="Arm compiler used to locate binutils (default %(default)s)")
    diff = modes.add_parser("compare", help="Report layout drift between two captures")
    diff.add_argument("before", type=Path, help="Baseline capture JSON")
    diff.add_argument("after", type=Path, help="Candidate capture JSON")
    diff.add_argument("--strict", action="store_true", help="Exit 1 on layout drift")
    for mode in (capture, diff):
        mode.add_argument("--output", required=True, help="Destination JSON file")
    args = parser.parse_args()
    try:
        if args.command == "capture":
            root = str(Path(__file__).resolve().parents[1])
            if (args.image / "meta").is_file():
                cached_image(args.image, root)
            lines, passed = hl.check(hl.Toolchain.beside(args.compiler),
                                     str(args.image / "firmware.elf"), str(args.image / "firmware.map"),
                                     hl.roster(root), hl.phantasm_playlist(root), "phantasm",
                                     audit=record_at(args.output))
            if not passed:
                print("\n".join(lines), file=sys.stderr)
                return 1
            return 0
        result = compare(lc.read_json_object(args.before), lc.read_json_object(args.after))
        write(args.output, result)
        print(" ".join(f"{key}={len(result[key])}" for key in ("inputs", "veneers", "gates", "regions")))
        print("Affected effects", ", ".join(result["affected"]) or "none identified")
        return int(args.strict and result["changed"])
    except (OSError, KeyError, ValueError, hl.LayoutError, subprocess.CalledProcessError) as exc:
        print(f"layout audit failed: {lc.error_message(exc)}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
