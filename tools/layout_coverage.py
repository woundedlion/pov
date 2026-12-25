# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Adaptive live-frame coverage for the checkpointed layout search."""

from __future__ import annotations

import argparse
import csv
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, replace
import json
import math
from pathlib import Path
import re
import struct
import subprocess
import sys
import tempfile
from typing import Any

import armv7m_trace as at
from elf32 import SHT_PROGBITS, read_sections
import layout_model as lm
import layout_records as lr
import layout_search as ls

_BUILD_IDX_RE = re.compile(r"build idx=(\d+)\b")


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
            expected = previous[-1].last + 1 if previous else 2
            if (not name or not phase.phase or (preset is not None and preset < 0)
                    or phase.first != expected or phase.last < phase.first):
                raise ValueError(f"{name}: invalid or noncontiguous coverage phase at frame {phase.first}")
            previous.append(phase)
    if not phases:
        raise ValueError("empty coverage phase file")
    return phases


def read_failures(path: Path, baseline_hex: str) -> dict[str, list[int]]:
    """Read measured counterexamples for this benchmark image."""
    report = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(report, dict):
        raise ValueError("expected a hardware audit report")
    digest = report.pop("report_sha256", None)
    if digest != lr.record_digest(report) or report.get("baseline_hex") != baseline_hex:
        raise ValueError("coverage failures require an intact report matching the baseline image")
    requests = report.get("retrace_frames")
    if not isinstance(requests, dict) or any(
        not isinstance(frames, list) or any(type(f) is not int or f < 2 for f in frames)
        for frames in requests.values()
    ):
        raise ValueError("expected retrace_frames with live frame IDs per effect")
    return requests


def peak_trace_frames(peak: int) -> tuple[int, ...]:
    """Return the frames to trace for a peak: its live predecessor, if any, then the peak."""
    return (peak - 1, peak) if peak > 2 else (peak,)


def load_peak_frames_from_profile(
    profile_path: Path | str,
    *,
    roster: Sequence[str] | None = None,
) -> dict[str, tuple[int, ...]]:
    """Extract per-effect live target frame numbers (>= 2) from a CSV, serial log, or sweep dir.

    Supports:
    - Profile CSVs (`Effect`, `Peak frame` columns).
    - Real Phantasm serial logs (`build idx=<N>` mapped via `roster`, or `# effect <name>`)
      with `ft <us> <frame>` lines.
    - Sweep directories containing `full-sweep-*.log` files.
    """
    path = Path(profile_path)
    if not path.exists():
        raise FileNotFoundError(f"profile path not found: {path}")

    if path.is_dir():
        merged: dict[str, tuple[int, ...]] = {}
        for log_file in sorted(path.glob("full-sweep-*.log")):
            if log_file.name.endswith(".run.log"):
                continue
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
                    continue
                if peak < 2:
                    continue
                out[effect] = peak_trace_frames(peak)
        return out

    # Raw serial log with `build idx=<N>` (real Phantasm firmware) or `# effect <name>`.
    current_effect: str | None = None
    best_by_effect: dict[str, tuple[int, int]] = {}
    for raw_line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        line = raw_line.strip()
        if line.startswith("effect ") or line.startswith("# effect "):
            current_effect = line.split()[-1].strip()
        elif line.startswith("build idx="):
            match = _BUILD_IDX_RE.match(line)
            if match is not None and roster is not None:
                idx = int(match.group(1))
                current_effect = roster[idx] if 0 <= idx < len(roster) else None
        elif line.startswith("ft ") and current_effect is not None:
            parts = line.split()
            if len(parts) >= 3:
                try:
                    draw_us = int(parts[1])
                    frame_num = int(parts[2])
                except ValueError:
                    continue
                if frame_num >= 2:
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
    if bins < 0:
        raise ValueError("coverage bins must be nonnegative")
    frames = sorted(times)
    if not frames:
        return {}
    if phases and (frames != list(range(2, len(frames) + 2)) or phases[-1].last != frames[-1]):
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
    return lr.TraceRecord.from_dict(at.read_trace_json(workload.trace_path))


def merge_certified(
    base: lr.TraceRecord,
    addition: lr.TraceRecord,
    frames: Sequence[int],
    timings: Mapping[str, float],
) -> lr.TraceRecord:
    """Append only complete, disjoint certified windows of the same image."""
    for trace in (base, addition):
        if not (
            trace.device_validated and trace.has_device_observation
            and trace.control_flow_matched and trace.render_output_matched
            and not trace.lost_events.lost_ticks and not trace.lost_events.truncated
            and not trace.simulator_self_check_only and trace.evidence_level == "ordered"
            and trace.trace_source in lr.SHIPPING_ORDERED_SOURCES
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


def untraced_peak(context: Mapping[str, Any]) -> float | None:
    """Maximum measured live time outside the certified frame set."""
    done = set(context["certified"])
    return max(
        (v for k, v in context["timings"].items() if int(k) not in done),
        default=None,
    )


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
    if not math.isfinite(error_us) or error_us < 0:
        raise ValueError("coverage error must be finite and nonnegative")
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
            -abs(context.get("observed_trial_peak_us", values[-1]) - values[-1]),
            wid,
        )
        for frame, trigger in context.get("required_frames", []):
            if frame not in certified:
                requests.setdefault(wid, {})[frame] = trigger
        anchor = untraced_peak(context)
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


def compare_round(
    state: dict[str, Any], winner: str, peaks: Mapping[str, float],
    requests: Mapping[str, Any], missing: Sequence[str], round_limit: int,
) -> str:
    """Require two stable peak comparisons and zero outstanding requests."""
    last = state.get("last", {})
    stable = (
        last.get("winner") == winner and peaks.keys() == last.get("peaks", {}).keys()
        and all(abs(last["peaks"][k] - v) <= 10 for k, v in peaks.items())
    )
    state["stable"] = state.get("stable", 0) + 1 if stable else 0
    state["last"] = {"winner": winner, "peaks": dict(peaks)}
    state["unresolved"] = requests
    state["missing"] = list(missing)
    if missing:
        return "incomplete"
    if not requests and state["stable"] >= 2:
        return "verify"
    if state["rounds"] >= round_limit:
        return "incomplete"
    state["rounds"] += 1
    return "expand" if requests else "replay"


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
        for key in ("reference", *(k for k in placements if k != "reference")):
            placement = placements[key]
            warm = lm.resolve_run_lines(prior, placement) if prior else ()
            if pred and not warm:
                raise ValueError(f"{wid}: empty predecessor stream")
            for i, win in enumerate(trace.windows):
                replay = lm.full_replay_two_way(win.runs, placement, policy=policy, warmup_lines=warm)
                seq, nonseq = replay.sequential_refills, replay.nonsequential_refills
                ref = deltas["reference"][i] if key != "reference" else None
                deltas[key].append(lm.FrameRefillDelta(
                    win.frame, contexts[wid]["timings"][str(win.frame)],
                    ref.anchor_seq_refills if ref else seq, ref.anchor_nonseq_refills if ref else nonseq,
                    seq, nonseq,
                ))
            calibrated = model.calibrated and wl.calibrated is not False
            out[key][wid] = lm.predict_workload_headroom(
                deltas[key], calibrated=calibrated,
                seq_cost_us=model.sequential_refill_cost_us,
                nonseq_cost_us=model.nonsequential_refill_cost_us,
                untraced_anchor_peak_us=wl.untraced_anchor_peak_us,
            ).predicted_peak_u_us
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
        return [Phase(0 if n else None, "dwell" if n else "slot", 2, last)]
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
        if change > max(2, first):
            phases.append(Phase(index, "dwell", max(2, first), min(last, change - 1)))
        index = (index + 1) % n
        end = min(last, change + departure - 1)
        if departure and max(change, 2) <= end:
            phases.append(Phase(index, "transition", max(change, 2), end))
        first = change + departure
        entered = bool(departure)
    return phases


def main() -> None:
    """Export phase boundaries from paired baseline captures and the matching checkout."""
    import hot_layout
    import qualify_phantasm as qp

    parser = argparse.ArgumentParser(description=main.__doc__)
    parser.add_argument("--profile", type=Path, required=True, help="Paired full-sweep directory")
    parser.add_argument("--output", type=Path, required=True, help="New CSV for --coverage-phases")
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    roster = hot_layout.phantasm_playlist(str(root))
    logs = sorted(p for p in args.profile.glob("full-sweep-*.log") if not p.name.endswith(".run.log"))
    if len(logs) != 2:
        parser.error("expected two full-sweep logs")
    image = logs[0].with_name(logs[0].stem + "_image")
    build = {ext + "_sha256": qp.digest(image / f"firmware.{ext}") for ext in qp.ARTIFACTS}
    certificate = qp.certificate(args.profile, roster, dict(build, commit=""), "")
    timings = authored_timings(root, roster)
    rows = []
    for board, log in zip(certificate["boards"], logs, strict=True):
        blocks = log.read_text(encoding="utf-8").split("build idx=")[1:-1]
        for slot, block in zip(board["slots"], blocks, strict=True):
            effect = slot["effect"]
            spawns = [2]
            if effect == "IslamicStars":
                frame = 2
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
    with args.output.open("x", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(("effect", "preset_index", "phase", "first", "last", "baseline_hex"))
        writer.writerows(rows)


if __name__ == "__main__":
    main()
