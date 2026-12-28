# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Adaptive live-frame coverage for the checkpointed layout search."""

from __future__ import annotations

import argparse
import csv
from collections.abc import Collection, Mapping, Sequence
from dataclasses import dataclass, replace
import json
from pathlib import Path
import struct
import subprocess
import sys
import tempfile
from typing import Any

import armv7m_trace as at
import hot_layout as hl
from elf32 import SHT_PROGBITS, read_sections
import layout_cache as lc
import layout_model as lm
import layout_qualify as lq
import layout_records as lr
import layout_search as ls
from parse_phantasm_profile import BUILD, FRAME, SELECTION, require_continuous_capture, sweep_logs


@dataclass(frozen=True)
class Phase:
    """Inclusive live-frame interval in the benchmark slot."""

    preset_index: int | None
    phase: str
    first: int
    last: int


def read_phases(path: Path, baseline_hex: str) -> dict[str, list[Phase]]:
    """Read authored or measured preset boundaries, ignoring any candidate timings."""
    phases: dict[str, list[Phase]] = {}
    with path.open(encoding="utf-8-sig", newline="") as stream:
        rows = csv.DictReader(stream)
        if not {"effect", "preset_index", "phase", "first", "last"} <= set(rows.fieldnames or ()):
            raise ValueError("expected effect,preset_index,phase,first,last coverage columns")
        for row in rows:
            if row.get("baseline_hex", baseline_hex) != baseline_hex:
                raise ValueError("phase schedule does not match the baseline image")
            name = row["effect"]
            preset = int(row["preset_index"]) if row["preset_index"] else None
            phase = Phase(preset, row["phase"], int(row["first"]), int(row["last"]))
            previous = phases.setdefault(name, [])
            expected = previous[-1].last + 1 if previous else lr.FIRST_LIVE_FRAME
            if (not name or not phase.phase or (preset is not None and preset < 0)
                    or phase.first != expected or phase.last < phase.first):
                raise ValueError(f"{name}: invalid or noncontiguous coverage phase at frame {phase.first}")
            previous.append(phase)
    if not phases:
        raise ValueError("empty coverage phase file")
    return phases


def read_failures(path: Path, baseline_hex: str) -> dict[str, list[int]]:
    """Read measured counterexamples for this benchmark image."""
    report = lc.read_json(path)
    if not isinstance(report, dict):
        raise ValueError("expected a hardware audit report")
    digest = report.pop("report_sha256", None)
    if digest != lr.record_digest(report) or report.get("baseline_hex") != baseline_hex:
        raise ValueError("coverage failures require an intact report matching the baseline image")
    requests = report.get("retrace_frames")
    if not isinstance(requests, dict) or any(
        not isinstance(frames, list) or any(type(f) is not int or f < lr.FIRST_LIVE_FRAME for f in frames)
        for frames in requests.values()
    ):
        raise ValueError("expected retrace_frames with live frame IDs per effect")
    return requests


def peak_trace_frames(peak: int) -> tuple[int, ...]:
    """Return the frames to trace for a peak: its live predecessor, if any, then the peak."""
    return (peak - 1, peak) if peak > lr.FIRST_LIVE_FRAME else (peak,)


def load_peak_frames_from_profile(
    profile_path: Path | str,
    *,
    roster: Sequence[str] | None = None,
) -> dict[str, tuple[int, ...]]:
    """Extract per-effect live target frame numbers from a CSV, serial log, or sweep dir.

    Supports:
    - Profile CSVs (`Effect`, `Peak frame` columns).
    - Phantasm serial logs (`build idx=<N>` mapped via `roster`) with `ft <us> <frame>` lines.
    - Sweep directories containing `full-sweep-*.log` files.

    CSV rows without an effect or a live peak frame are skipped.

    Raises ValueError for a malformed row, a row outside `roster`, a repeated CSV effect or a
    screening capture.
    """
    path = Path(profile_path)
    if not path.exists():
        raise FileNotFoundError(f"profile path not found: {path}")

    if path.is_dir():
        merged: dict[str, tuple[int, ...]] = {}
        for log_file in sweep_logs(path):
            merged.update(load_peak_frames_from_profile(log_file, roster=roster))
        return merged

    out: dict[str, tuple[int, ...]] = {}
    if path.suffix.lower() == ".csv":
        with path.open("r", encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle)
            columns = set(reader.fieldnames or ())
            if columns.isdisjoint(("Effect", "effect")) or columns.isdisjoint(("Peak frame", "peak_frame")):
                raise ValueError(f"{path}: expected Effect and Peak frame columns")
            for row in reader:
                effect = (row.get("Effect") or row.get("effect") or "").strip()
                raw_peak = (row.get("Peak frame") or row.get("peak_frame") or "").strip()
                if not effect or not raw_peak:
                    continue
                try:
                    peak = int(raw_peak)
                except ValueError:
                    raise ValueError(f"{path}: {effect}: peak frame {raw_peak!r} is not an integer") from None
                if roster is not None and effect not in roster:
                    raise ValueError(f"{path}: {effect} is not in the playlist")
                if peak < lr.FIRST_LIVE_FRAME:
                    continue
                if effect in out:
                    raise ValueError(f"{path}: {effect} has more than one peak frame, expected one row per effect")
                out[effect] = peak_trace_frames(peak)
        return out

    current_effect: str | None = None
    best_by_effect: dict[str, tuple[int, int]] = {}
    body = path.read_text(encoding="utf-8", errors="replace")
    require_continuous_capture(body, path)
    for raw_line in body.splitlines():
        line = raw_line.strip()
        if line.startswith("profile selected "):
            selected = SELECTION.fullmatch(line)
            if selected is None:
                raise ValueError(f"{path}: malformed selection {line!r}")
            if roster is not None and int(selected[4]) != len(roster):
                raise ValueError(f"{path}: the image has {selected[4]} playlist rows, expected {len(roster)}")
        elif line.startswith("build idx="):
            build = BUILD.match(line)
            if build is None or roster is None or int(build[1]) >= len(roster):
                raise ValueError(f"{path}: {line!r} names no effect of the playlist")
            current_effect = roster[int(build[1])]
        elif line.startswith("ft "):
            frame = FRAME.fullmatch(line)
            if frame is None or current_effect is None:
                raise ValueError(f"{path}: malformed or misplaced draw {line!r}")
            draw_us, frame_num = int(frame[1]), int(frame[2])
            if frame_num >= lr.FIRST_LIVE_FRAME:
                prev = best_by_effect.get(current_effect)
                if prev is None or draw_us > prev[0]:
                    best_by_effect[current_effect] = (draw_us, frame_num)
    for effect, (_us, peak) in best_by_effect.items():
        out[effect] = peak_trace_frames(peak)
    return out


def phase_peaks(
    times: Mapping[int, float], phases: Sequence[Phase], bins: int,
) -> dict[int, str]:
    """Select each preset and transition peak plus local maxima across the slot."""
    lr.require_nonnegative(bins, "coverage bins")
    frames = sorted(times)
    if phases and (not lq.are_contiguous_live(frames) or phases[-1].last != frames[-1]):
        raise ValueError("coverage phases and benchmark live timeline differ")

    def peak(group: Sequence[int]) -> int:
        return max(group, key=times.__getitem__)

    groups: dict[tuple[int | None, str], list[int]] = {}
    for part in phases:
        groups.setdefault((part.preset_index, part.phase), []).extend(range(part.first, part.last + 1))
    chosen = {
        peak(group): f"{phase}:{index}" if index is not None else phase
        for (index, phase), group in groups.items()
    }
    count = min(bins, len(frames))
    for i in range(count):
        group = frames[i * len(frames) // count:(i + 1) * len(frames) // count]
        chosen.setdefault(peak(group), "interval_peak")
    return chosen


def read_trace(workload: ls.SearchWorkload) -> lr.TraceRecord:
    """Read one workload without retaining other effects' expanded traces."""
    if workload.trace is not None:
        return workload.trace
    if workload.trace_path is None:
        raise ValueError(f"{workload.workload_id}: missing trace")
    return at.read_trace_record(workload.trace_path)


def merge_certified(
    base: lr.TraceRecord,
    addition: lr.TraceRecord,
    frames: Sequence[int],
    timings: Mapping[str, float],
) -> lr.TraceRecord:
    """Append only complete, disjoint certified windows of the same image."""
    for trace in (base, addition):
        if not (
            lm.trace_evidence(trace) == "ordered"
            and not trace.lost_events.lost_ticks and not trace.lost_events.truncated
            and trace.workload_id == base.workload_id
            and trace.diagnostic_image_sha256 == base.diagnostic_image_sha256
        ):
            raise ValueError("uncertified or mismatched trace")
    if (
        {w.frame for w in base.windows}.intersection(frames)
        or sorted(w.frame for w in addition.windows) != sorted(set(frames))
        or any(not w.runs or str(w.frame) not in timings for w in addition.windows)
    ):
        raise ValueError("incomplete or duplicate live windows")
    windows = [
        *base.windows,
        *(replace(w, anchor_us=timings[str(w.frame)]) for w in addition.windows),
    ]
    return replace(
        base, windows=tuple(sorted(windows, key=lambda w: w.frame)),
        symbols=tuple(dict.fromkeys((*base.symbols, *addition.symbols))),
        spans=tuple(dict.fromkeys((*base.spans, *addition.spans))),
        unknowns=tuple(dict.fromkeys((*base.unknowns, *addition.unknowns))),
    )


def untraced_peak(timings: Mapping[Any, float], certified: Collection[int]) -> float | None:
    """Maximum measured live time outside the certified frames; `timings` keys may be decimal strings."""
    done = set(certified)
    return max((float(us) for frame, us in timings.items() if int(frame) not in done), default=None)


def required_frames(
    timings: Mapping[str, float], phases: Sequence[Phase], bins: int, failures: Sequence[int],
) -> list[tuple[int, str]]:
    """Prioritize the target, predecessor and observed counterexamples before temporal guards."""
    times = {int(f): t for f, t in timings.items()}
    if not times:
        return []
    if not set(failures).issubset(times):
        raise ValueError("coverage failure frame is outside the live timeline")
    target = max(sorted(times), key=times.__getitem__)
    wanted = {target: "target"}
    if target - 1 in times:
        wanted[target - 1] = "target_predecessor"
    for frame in failures:
        wanted.setdefault(frame, "measured_regression")
    for frame, trigger in phase_peaks(times, phases, bins).items():
        wanted.setdefault(frame, trigger)
    return list(wanted.items())


def plan(
    contexts: Mapping[str, Any],
    workloads: Sequence[ls.SearchWorkload],
    peaks: Mapping[str, Mapping[str, float]],
    error_us: float,
    objective: str,
) -> tuple[dict[str, dict[int, str]], list[str]]:
    """Order peak, tied, neighboring and predecessor requests by control risk."""
    lr.require_nonnegative(error_us, "coverage error")
    requests: dict[str, dict[int, str]] = {}
    risk = {}
    missing = []
    for wl in workloads:
        wid = wl.workload_id
        context = contexts[wid]
        times = {int(k): v for k, v in context["timings"].items()}
        certified = set(context["certified"])
        if not times or context.get("incomplete") or not certified:
            missing.append(wid)
            continue
        values = [max(times.values()), *(p[wid] for p in peaks.values() if wid in p)]
        if len(values) != 1 + len(peaks):
            missing.append(wid)
        controls = wl.control_peaks_us or {"reference": values[0]}
        limits = [
            (anchor, lm.control_allowance_us(name, anchor, wl.allowances_us, objective))
            for name, anchor in controls.items()
        ]
        risk[wid] = (
            min(lm.QUALIFICATION_LIMIT_US, *(a + b for a, b in limits)) - max(values),
            wid,
        )
        for frame, trigger in context.get("required_frames", []):
            if frame not in certified:
                requests.setdefault(wid, {})[frame] = trigger
        anchor = untraced_peak(context["timings"], certified)
        if anchor is not None and anchor >= min(values) - max(error_us, *(b for _, b in limits)):
            ties = sorted(f for f, t in times.items() if f not in certified and t == anchor)
            reason = "binding" if anchor >= min(values) else "within_band"
            wanted = requests.setdefault(wid, {})
            for frame in ties:
                wanted.setdefault(frame, reason)
            original = sorted(f for f, t in times.items() if t == values[0]) if reason == "binding" else []
            for frame in (*original, *ties):
                for neighbor in (frame - 1, frame + 1):
                    if neighbor in times and neighbor not in certified:
                        wanted.setdefault(neighbor, "neighbor")
        pred = context.get("warm_predecessor_id")
        for frame in context.get("deferred", []):
            if frame not in certified:
                requests.setdefault(wid, {}).setdefault(frame, "deferred")
        if pred:
            if pred not in contexts or not contexts[pred]["timings"]:
                missing.append(wid)
            else:
                terminal = max(map(int, contexts[pred]["timings"]))
                if terminal not in contexts[pred]["certified"]:
                    requests.setdefault(pred, {}).setdefault(terminal, "warm_predecessor")
    return dict(sorted(requests.items(), key=lambda item: risk.get(item[0], ()))), sorted(set(missing))


def resolve_round(
    state: dict[str, Any], requests: Mapping[str, Any], missing: Sequence[str], round_limit: int,
) -> str:
    """Converge once nothing is requested or missing, or start an expansion within the limit."""
    state["unresolved"] = requests
    state["missing"] = list(missing)
    if missing:
        return "incomplete"
    if not requests:
        return "converged"
    if state["rounds"] >= round_limit:
        return "incomplete"
    state["rounds"] += 1
    return "expand"


def replay_peaks(
    workloads: Sequence[ls.SearchWorkload], contexts: Mapping[str, Any],
    placements: Mapping[str, lm.Placement], model: lr.ModelRecord,
) -> dict[str, dict[str, float]]:
    """Independently replay every packed candidate with relocated predecessor lines."""
    by_id = {w.workload_id: w for w in workloads}
    out: dict[str, dict[str, float]] = {key: {} for key in placements}
    policy = model.active_policy
    for wid, wl in by_id.items():
        pred = contexts[wid].get("warm_predecessor_id")
        prior = ()
        if pred:
            terminal = max(map(int, contexts[pred]["timings"]))
            streams = [w.runs for w in read_trace(by_id[pred]).windows if w.frame == terminal]
            if len(streams) != 1 or not streams[0]:
                raise ValueError(f"{wid}: missing predecessor stream")
            prior = streams[0]
        trace = read_trace(wl)
        deltas: dict[str, list[lm.FrameRefillDelta]] = {key: [] for key in placements}
        anchors: list[tuple[int, int]] = []
        for key in ("reference", *(k for k in placements if k != "reference")):
            placement = placements[key]
            warm = lm.resolve_run_lines(prior, placement) if prior else ()
            if pred and not warm:
                raise ValueError(f"{wid}: empty predecessor stream")
            for i, win in enumerate(trace.windows):
                replay = lm.full_replay_two_way(win.runs, placement, policy=policy, warmup_lines=warm)
                if key == "reference":
                    anchors.append(replay.refill_counts)
                deltas[key].append(lm.FrameRefillDelta(
                    win.frame, contexts[wid]["timings"][str(win.frame)], *anchors[i], *replay.refill_counts,
                ))
            out[key][wid] = lm.predict_for_workload(deltas[key], model, wl).predicted_peak_u_us
    return out


_SCHEDULE_CPP = r"""
#include "targets/Phantasm/phantasm_target.h"
#include "targets/Phantasm/phantasm_playlist.h"

template <typename E> consteval auto timings() {
  if constexpr (requires { E::authored_preset_count(); E::preset_dwell(0); E::preset_departure(0); }) {
    constexpr size_t N = E::authored_preset_count();
    std::array<uint32_t, 2 * N + 1> result{N};
    for (size_t i = 0; i < N; ++i) {
      result[2 * i + 1] = E::preset_dwell(i);
      result[2 * i + 2] = Segue::Preset::frames(E::preset_departure(i));
    }
    if constexpr (requires { E::INITIAL_DWELL_FRAMES; })
      result[1] = E::INITIAL_DWELL_FRAMES;
    return result;
  } else if constexpr (requires { E::authored_preset_count(); }) {
    return std::array<uint32_t, 1>{E::authored_preset_count() > 1 ? UINT32_MAX : 0};
  } else {
    return std::array<uint32_t, 1>{0};
  }
}

#define HS_PHANTASM_ROW(name, duration_seconds) \
  __attribute__((used, section(".timing." #name))) \
  constexpr auto times_##name = timings<name<CANVAS_W, CANVAS_H>>();
#include "targets/Phantasm/phantasm_playlist_rows.h"
"""


def _decode_timings(blob: bytes, roster: Sequence[str]) -> dict[str, list[tuple[int, int]] | None]:
    """Decode dwell/departure pairs, using None for multi-preset effects without a schedule."""
    sections = {s.name: blob[s.offset:s.offset + s.size] for s in read_sections(blob)
                if s.kind == SHT_PROGBITS and s.name.startswith(".timing.")}
    timings: dict[str, list[tuple[int, int]] | None] = {}
    for effect in roster:
        data = sections.get(".timing." + effect)
        if data is None:
            raise ValueError(f"{effect}: missing timing section")
        if data == struct.pack("<I", 0xFFFFFFFF):
            timings[effect] = None
            continue
        if len(data) < 4 or len(data) != 4 + 8 * struct.unpack_from("<I", data)[0]:
            raise ValueError(f"{effect}: invalid timing table")
        timings[effect] = list(struct.iter_unpack("<II", data[4:]))
    return timings


def authored_timings(root: Path, roster: Sequence[str]) -> dict[str, list[tuple[int, int]] | None]:
    """Read constexpr dwell and departure lengths using the Phantasm compiler flags."""
    with tempfile.TemporaryDirectory() as temp:
        metadata = Path(temp) / "metadata.json"
        obj = Path(temp) / "schedule.o"
        subprocess.run(
            ["pio", "project", "metadata", "-e", "phantasm", "--json-output-path", str(metadata)],
            cwd=root, check=True,
        )
        config = json.loads(metadata.read_text(encoding="utf-8"))["phantasm"]
        subprocess.run(
            [config["cxx_path"], *config["cxx_flags"], *("-D" + d for d in config["defines"]),
             *("-I" + d for d in config["includes"]["build"]), "-x", "c++", "-c", "-", "-o", str(obj)],
            cwd=root, input=_SCHEDULE_CPP, text=True, check=True,
        )
        return _decode_timings(obj.read_bytes(), roster)


def estimate_phases(
    effect: str, last: int, timings: Sequence[tuple[int, int]], spawns: Sequence[int] = (),
) -> list[Phase]:
    """Estimate inclusive live holds and transitions, assigning arrivals to their destination."""
    n = len(timings)
    if n < 2:
        return [Phase(0 if n else None, "dwell" if n else "slot", lr.FIRST_LIVE_FRAME, last)]
    if effect == "IslamicStars":
        if len(spawns) != n:
            raise ValueError("expected an IslamicStars spawn marker per preset")
        return [Phase(i, "shape", f, spawns[i + 1] - 1 if i + 1 < n else last)
                for i, f in enumerate(spawns)]
    phases = []
    first = 1
    entered = effect != "DreamBalls"
    index = 0
    while first <= last:
        dwell, departure = timings[index]
        if dwell < 1:
            raise ValueError(f"{effect}: empty preset dwell")
        # The setup draw and a timed transition's final draw consume a dwell step.
        change = first + dwell - int(entered)
        if change > max(lr.FIRST_LIVE_FRAME, first):
            phases.append(Phase(index, "dwell", max(lr.FIRST_LIVE_FRAME, first), min(last, change - 1)))
        index = (index + 1) % n
        end = min(last, change + departure - 1)
        if departure and max(change, lr.FIRST_LIVE_FRAME) <= end:
            phases.append(Phase(index, "transition", max(change, lr.FIRST_LIVE_FRAME), end))
        first = change + departure
        entered = bool(departure)
    return phases


def _export_phases(profile: Path, output: Path) -> None:
    import layout_audit
    import qualify_phantasm as qp

    root = Path(__file__).resolve().parents[1]
    roster = hl.phantasm_playlist(str(root))
    logs = sweep_logs(profile)
    if len(logs) != 2:
        raise ValueError("expected two full-sweep logs")
    build = qp.image_digests(qp.archive_dir(logs[0]))
    certificate = qp.certificate(profile, roster, dict(build, commit=""), "")
    source = certificate["capture_source"]
    try:
        captured_tree = layout_audit.git(root, "rev-parse", "--verify", "--quiet", f"{source}^{{tree}}")
    except subprocess.CalledProcessError:
        captured_tree = None
    if (captured_tree != layout_audit.git(root, "rev-parse", "HEAD^{tree}")
            or layout_audit.git(root, "status", "--porcelain", "--untracked-files=no")):
        raise ValueError(f"--profile {profile} was captured at commit {source}, "
                         "expected a checkout of its tree without uncommitted changes")
    timings = authored_timings(root, roster)
    rows = []
    for board, log in zip(certificate["boards"], logs, strict=True):
        blocks = log.read_text(encoding="utf-8").split("build idx=")[1:-1]
        for slot, block in zip(board["slots"], blocks, strict=True):
            effect = slot["effect"]
            spawns = [lr.FIRST_LIVE_FRAME]
            if effect == "IslamicStars":
                frame = lr.FIRST_LIVE_FRAME
                for line in block.splitlines():
                    if line.startswith("ft "):
                        frame = int(line.split()[2]) + 1
                    elif line.startswith("Spawning Shape:"):
                        spawns.append(frame)
            schedule = timings[effect]
            if schedule is None:
                print(f"{effect}: no static preset schedule, exporting slot coverage only", file=sys.stderr)
                schedule = []
            for p in estimate_phases(effect, slot["frames"] + 1, schedule, spawns):
                rows.append((effect, p.preset_index, p.phase, p.first, p.last, build["hex_sha256"]))
    with output.open("x", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(("effect", "preset_index", "phase", "first", "last", "baseline_hex"))
        writer.writerows(rows)


def main() -> None:
    """Export phase boundaries from paired baseline captures and the matching checkout."""
    parser = argparse.ArgumentParser(description=main.__doc__)
    parser.add_argument("--profile", type=Path, required=True, help="Paired full-sweep directory")
    parser.add_argument("--output", type=Path, required=True, help="New CSV for --coverage-phases")
    args = parser.parse_args()
    if args.output.exists() or not args.output.parent.is_dir():
        parser.error(f"--output {args.output} must be a new file in an existing directory")
    try:
        _export_phases(args.profile, args.output)
    except (OSError, LookupError, ValueError, TypeError, hl.LayoutError, subprocess.CalledProcessError) as exc:
        parser.exit(2, f"layout_coverage failed: {exc}\n")


if __name__ == "__main__":
    main()
