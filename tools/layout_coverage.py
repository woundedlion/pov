# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Adaptive live-frame coverage for the checkpointed layout search."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import replace
import math
from typing import Any

import armv7m_trace as at
import layout_model as lm
import layout_records as lr
import layout_search as ls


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
        limits = []
        for name, anchor in controls.items():
            allowance = wl.allowances_us
            if isinstance(allowance, Mapping):
                allowance = allowance.get(name, allowance.get("*"))
            if allowance is None:
                allowance = lm.default_allowance_us(anchor, objective=objective)
            limits.append((anchor, allowance))
        risk[wid] = (
            min(60000, *(a + b for a, b in limits)) - max(values),
            -abs(context.get("observed_trial_peak_us", values[-1]) - values[-1]),
            wid,
        )
        anchor = untraced_peak(context)
        if anchor is not None and anchor >= min(values) - max(error_us, *(b for _, b in limits)):
            ties = sorted(f for f, t in times.items() if f not in certified and t == anchor)
            reason = "binding" if anchor >= min(values) else "within_band"
            wanted = requests.setdefault(wid, {})
            wanted.update(dict.fromkeys(ties, reason))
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
    policy = model.replacement_policy if model.policy_measured else "lru"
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
            seq_cost, nonseq_cost = model.sequential_refill_cost_us, model.nonsequential_refill_cost_us
            out[key][wid] = lm.predict_workload_headroom(
                deltas[key], calibrated=calibrated, seq_cost_us=seq_cost[0] if calibrated else seq_cost,
                nonseq_cost_us=nonseq_cost[0] if calibrated else nonseq_cost,
                untraced_anchor_peak_us=wl.untraced_anchor_peak_us,
            ).predicted_peak_u_us
    return out
