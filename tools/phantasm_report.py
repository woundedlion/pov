# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Export qualification.json and raw serial logs for Daydream's Tools > Profiler.

Open report.json in Profiler, or refresh the bundled sweep with
python tools/phantasm_report.py build/prof/full-image-NEW --previous build/prof/full-image-OLD
    --profiles build/prof/sweep-REV --output ../daydream/tools/profiler.json
"""

import argparse
import hashlib
import io
from itertools import pairwise
import json
from pathlib import Path
import re
import subprocess
import sys
import tarfile

from layout_cache import error_message
from layout_records import FIRST_LIVE_FRAME, SHIPPING_RPM, is_commit
from parse_phantasm_profile import capture, preset_changes, PROVENANCE, sweep_logs
from parse_profile import marker_group_key, parse_capture

ROOT = Path(__file__).resolve().parents[1]


def load_sweep(directory, result=None):
    """Bind traces to the certificate even when today's playlist is different."""
    if result is None:
        result = json.loads((directory / "qualification.json").read_text(encoding="utf-8"))
    entries = sorted((row["index"], row["effect"])
                     for board in result["boards"] for row in board["slots"])
    roster = [name for _, name in entries]
    if (result["schema"] != 1 or [i for i, _ in entries] != list(range(result["effects"]))
            or len(set(roster)) != len(entries) or not entries):
        raise ValueError(f"{directory}: invalid qualification roster")
    logs = {hashlib.sha256(path.read_bytes()).hexdigest(): path for path in sweep_logs(directory)}
    effects = {}
    for board in result["boards"]:
        log = logs.get(board["log_sha256"])
        if not log:
            raise ValueError(f"{directory}: missing or changed log for {board['port']}")
        identity, slots = capture(log, roster)
        if identity != (result["capture_source"], result["image"]["hex"]):
            raise ValueError(f"{log}: different firmware")
        for slot, row in zip(slots, board["slots"], strict=True):
            trace = [us for us, _ in slot.frames]
            n = len(trace)
            if (slot.effect != row["effect"] or n != row["frames"] or not n
                    or any(frame != i for i, (_, frame) in enumerate(slot.frames, FIRST_LIVE_FRAME))
                    or row["peak_us"] != slot.peak or (row["peak_us"], row["frame"]) not in slot.frames
                    or sorted(trace)[(99 * n - 1) // 100] != row["p99_us"]
                    or slot.build_us != row["setup_us"] or slot.spills != row["spills"]):
                raise ValueError(f"{log}: inconsistent slot {slot.effect}")
            effects[slot.effect] = dict(row, serial=board["serial"], trace=trace,
                                        mean_us=sum(trace) / n)
    if sum(r["frames"] for r in effects.values()) != result["frames"]:
        raise ValueError(f"{directory}: inconsistent frame count")
    return result, effects


def preset_starts(bank):
    """First fully incoming frame of each authored preset, including setup at 1."""
    choreography = bank["choreography"]
    order = choreography["generated_order"]
    if len(order) < 2:
        return []
    edges = {(e["from"], e["to"]): e["duration"] for e in bank["edges"]}
    timings = ((choreography["dwell"][a], edges[a, b]) for a, b in pairwise(order))
    starts = [[1, order[0]]]
    for i, (_, arrival) in enumerate(preset_changes(timings), 1):
        starts.append([arrival, order[i]])
    return starts


def schedules(revision):
    """Use only the captured source. An exported evidence bundle may have no Git history."""
    if not is_commit(revision):
        return {}
    try:
        archive = subprocess.check_output(
            ["git", "-C", str(ROOT), "archive", "--format=tar", revision, "patterns"],
            stderr=subprocess.PIPE)
    except (OSError, subprocess.CalledProcessError):
        return {}
    result = {}
    with tarfile.open(fileobj=io.BytesIO(archive)) as files:
        for entry in files:
            if not entry.isfile() or not entry.name.endswith(".shader.json"):
                continue
            try:
                pattern = json.load(files.extractfile(entry))
                if pattern.get("effect_id") and "preset_bank" in pattern:
                    result[pattern["effect_id"].replace("-", "").lower()] = preset_starts(
                        pattern["preset_bank"])
            except (KeyError, TypeError, ValueError):
                continue  # No unambiguous authored schedule for this pattern.
    return result


def instrumented(path):
    """Keep separate counter windows. Never attribute these costs to a shipping frame."""
    body = path.read_text(encoding="utf-8", errors="replace")
    header = re.search(rf"^profile harness: effect=(\S+) config=ship .*?\brpm={SHIPPING_RPM}\b", body, re.M)
    if any(int(segment) != 0 for segment in re.findall(r"^profile role: segment=(\d+)\b", body, re.M)):
        return None
    provenance = dict(PROVENANCE.findall(body))
    sidecar = path.with_suffix(".provenance")
    if "source_sha" not in provenance and sidecar.is_file():
        metadata = sidecar.read_text(encoding="utf-8", errors="replace")
        provenance = dict(PROVENANCE.findall(metadata))
    source = provenance.get("source_sha", "")
    if not is_commit(source):
        raise ValueError("missing or invalid source_sha")
    if provenance.get("source_dirty") == "1":
        source += "-dirty"
    if not header:
        return None
    windows, effect = parse_capture(path)
    if (effect != header[1]
            or any((w.effect, w.w, w.h) != (effect, 288, 144) for w in windows)
            or any(b.f_start <= a.f_end for a, b in zip(windows, windows[1:]))):
        return None
    samples = []
    switches = []
    last_owner = None
    for window in windows:
        if (not window.has_isr_window or not window.counters.get("frame", {}).get("cyc")
                or [f[0] for f in window.frame_rows] != list(range(window.f_start, window.f_end + 1))):
            continue
        rows = [[indent, label, node["cyc"], node["calls"], " ".join(node["tags"]), node["us"]]
                for indent, label, node in window.counter_rows]
        wall = window.render_is_wall()
        times = [f[1 if wall else 2] for f in window.frame_rows]
        for frame, _, _, owner in window.frame_rows:
            if owner and owner != last_owner:
                switches.append([frame, marker_group_key(owner)[1]])
            last_owner = owner
        samples.append(dict(start=window.f_start, times=times, wall=wall, rows=rows))
    if samples:
        return dict(effect=effect, source=source, file=path.name, windows=samples,
                    switches=switches)


def hotspots(directory, effects, revision):
    """Prefer matching source, then the most complete capture among retries."""
    profiles = {}
    if directory:
        for path in sorted(directory.glob("*_ship.log")):
            try:
                profile = instrumented(path)
            except (ValueError, OSError) as exc:
                print(f"Skipping {path}: {exc}", file=sys.stderr)
                continue
            if profile and profile["effect"] in effects:
                name = profile["effect"]
                profiles.setdefault(name, []).append(profile)

    def score(profile):
        return profile["source"] == revision, sum(len(w["times"]) for w in profile["windows"])

    return {name: max(runs, key=score) for name, runs in profiles.items()}


def standalone(daydream, payload):
    """Inline the same Daydream viewer and sweep for use without a web server."""
    tools = daydream / "tools"
    html = (tools / "profiler.html").read_text(encoding="utf-8")
    css = (tools / "profiler.css").read_text(encoding="utf-8")
    js = (tools / "profiler.js").read_text(encoding="utf-8")
    # The hosted page's CSP, module guard, icon and shared site styles need a server.
    html = re.sub(r'^\s*(?:<link .*|<meta http-equiv=.*|<script src=.*)$', '', html, flags=re.M)
    entry = '<script type="module" src="profiler.js"></script>'
    if (entry not in html or "embedded-sweep" not in js or "http-equiv" in html
            or "<link" in html or re.search(r"^\s*import\b", js, re.M)):
        raise ValueError("incompatible Daydream Profiler")
    script = f'<script type="application/json" id="embedded-sweep">{payload}</script>'
    return html.replace("</head>", f"<style>{css}</style></head>").replace(
        entry, script + f'<script type="module">{js}</script>')


def public_summary(result):
    """Leave hardware serial numbers and upload receipts in the evidence directory."""
    return dict(ports=[b["port"] for b in result["boards"]],
                build_source=result.get("build_source", result["capture_source"]), **{
        key: result[key] for key in ("rpm", "segment", "capture_source", "image", "passed",
                                     "limit_exclusive_us", "frames", "spills", "dma_overruns", "worst")})


def write_report(directory, output, previous=None, profiles=None, result=None, daydream=None):
    if output.suffix.lower() not in (".html", ".json") or output.name.lower() == "qualification.json":
        raise ValueError("choose a report .json or .html path separate from qualification.json")
    current, effects = load_sweep(directory, result)
    prior, old = load_sweep(previous) if previous else (None, {})
    if prior and (prior["rpm"], prior["segment"]) != (current["rpm"], current["segment"]):
        raise ValueError("different segment or RPM in previous sweep")
    revision = current["capture_source"]
    if profiles is None:
        candidates = [p for p in directory.parent.glob("sweep-*")
                      if p.is_dir() and any(p.glob("*_ship.log"))]
        profiles = max(candidates, key=lambda p: (p.name == f"sweep-{revision[:9]}",
                                                  p.stat().st_mtime), default=None)
    elif not profiles.is_dir():
        raise ValueError(f"missing instrumented profiles directory: {profiles}")
    counters = hotspots(profiles, effects, revision)
    presets = schedules(revision)
    for name, row in effects.items():
        row["prior"] = old.get(name)
        serial = row.pop("serial")
        if row["prior"]:
            row["board_changed"] = row["prior"].pop("serial") != serial
        row["presets"] = presets.get(name.lower(), [])
        row["profile"] = counters.get(name)
    data = dict(current=public_summary(current), previous=public_summary(prior) if prior else None,
                effects=list(effects.values()))
    payload = json.dumps(data, separators=(",", ":")).replace("<", r"\u003c")
    if output.suffix.lower() == ".html":
        payload = standalone(daydream or ROOT.parent / "daydream", payload)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(payload + "\n", encoding="utf-8", newline="\n")
    print(f"{output} ({len(effects)} effects, {len(counters)} with instrumented hotspots)")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("evidence", type=Path, help="directory with qualification.json and full-sweep logs")
    parser.add_argument("--previous", type=Path, help="previous evidence directory for comparison")
    parser.add_argument("--profiles", type=Path, help="instrumented *_ship.log directory "
                        "(default: sibling sweep-REV, otherwise newest sweep-* directory)")
    parser.add_argument("--output", type=Path, help="default: EVIDENCE/report.json, or .html for offline use")
    parser.add_argument("--daydream", type=Path, help="Daydream checkout for .html export (default: ../daydream)")
    args = parser.parse_args()
    try:
        write_report(args.evidence, args.output or args.evidence / "report.json",
                     args.previous, args.profiles, daydream=args.daydream)
    except (OSError, ValueError, KeyError) as exc:
        parser.error(error_message(exc))


if __name__ == "__main__":
    main()
