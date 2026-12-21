# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Benchmark certified packed moves against the live-run manifest and compact traces.

The moves JSON is an array of independent proposals relative to the incumbent.
Each object has kind (single, swap or cascade), changes mapping moved selectors
to [address, size], nonnegative packing_ms and certified=true from the packer.
A sampled full-replay audit leaves exact parity unverified for the skipped moves.

The separate branches command compares candidate manifests using NumPy and
HS_LAYOUT_NATIVE. Results are indexed by placement (shipping first), then
predictor. The simulations assume an unchanged path in relocated code.
"""

from __future__ import annotations

import argparse
from collections import defaultdict
from dataclasses import asdict, dataclass, replace
import gzip
import hashlib
import json
import math
from pathlib import Path
import re
import sys
from statistics import median
from time import perf_counter

import armv7m_trace as at
import hot_layout as hl
import layout_native
import layout_index as li
import layout_model as lm
import layout_pipeline as lp
import layout_records as lr
import layout_replay
import layout_search as ls
from teensy_memory import region_for_address


@dataclass(frozen=True)
class _Window:
    """Certified compact window, baseline counters and mutable trajectory."""

    frame: int
    anchor_us: float
    index: li.ReplayIndex
    anchor: lm.TwoWayReplayState


def _read(path):
    """Read a persisted benchmark input."""
    return json.loads(path.read_text(encoding="utf-8"))


def _load_windows(live, specs, placement, policy, crossover):
    """Index the incumbent once per window, retaining only participating selectors."""
    windows = defaultdict(list)
    digest = hashlib.sha256()
    for wid, workload in specs.items():
        meta = ls._ensure_compact_trace(workload.trace_path, live.parent / "cache" / "compact_traces")
        if meta.workload_id != wid or not meta.windows:
            raise ValueError(f"missing or mismatched trace for {wid}")
        if not (meta.device_validated and meta.control_flow_matched and meta.render_output_matched
                and not meta.unknowns and not meta.simulator_self_check_only):
            raise ValueError(f"uncertified trace for {wid}")
        if len(set(w.frame for w in meta.windows)) != len(meta.windows):
            raise ValueError(f"duplicate window for {wid}")
        if workload.warmup_lines:
            raise ValueError("local move benchmarks require candidate-specific warmup histories")
        sub = {key: placement[key] for key in meta.selectors if not key.startswith("itcm:")}
        for frame in meta.windows:
            if frame.anchor_us is None:
                raise ValueError(f"missing measured anchor for {wid}/{frame.frame}")
            runs = ls._load_compact_window_runs(meta, frame)
            digest.update(json.dumps([wid, meta.selectors, frame.frame, frame.anchor_us]).encode())
            digest.update(runs)
            index = li.ReplayIndex(
                runs, meta.selectors, sub, policy=policy,
                warmup_lines=workload.warmup_lines, crossover=crossover,
            )
            windows[wid].append(_Window(frame.frame, frame.anchor_us, index, index.result[0]))
    return windows, digest.hexdigest()


def _validate_move(move, placement):
    """Reject malformed or uncertified proposals before timing."""
    kind = move["kind"]
    changes = {key: tuple(pair) for key, pair in move["changes"].items()}
    if move.get("certified") is not True or kind not in ("single", "swap", "cascade"):
        raise ValueError("expected a certified single, swap or cascade")
    if not math.isfinite(move["packing_ms"]) or move["packing_ms"] < 0:
        raise ValueError("invalid packing time")
    if not changes or (kind == "single") != (len(changes) == 1):
        raise ValueError("move kind does not match its changed selectors")
    if kind == "swap" and (
        len(changes) != 2 or {a for a, _ in changes.values()} != {placement[k][0] for k in changes}
    ):
        raise ValueError("a swap must exchange two addresses")
    for key, (address, size) in changes.items():
        if (type(address) is not int or type(size) is not int or address % 2
                or key not in placement or placement[key][1] != size or placement[key][0] == address
                or region_for_address(placement[key][0]) != "FLASH"
                or region_for_address(address) != "FLASH"
                or region_for_address(address + size - 1) != "FLASH"):
            raise ValueError(f"invalid packed move for {key}")
    ranges = sorted((a, a + size, k) for k, (a, size) in (placement | changes).items())
    for (_, end, left), (start, _, right) in zip(ranges, ranges[1:]):
        if end > start and (left in changes or right in changes):
            raise ValueError(f"overlapping packed selectors {left} and {right}")
    return changes


def _prediction(windows, workload, model):
    """Update the maximum across targeted frames."""
    deltas = []
    for window in windows:
        state = window.index.result[0]
        deltas.append(lm.FrameRefillDelta(
            window.frame, window.anchor_us,
            window.anchor.sequential_refills, window.anchor.nonsequential_refills,
            state.sequential_refills, state.nonsequential_refills,
        ))
    return lm.predict_workload_headroom(
        deltas, calibrated=model.calibrated,
        seq_cost_us=model.sequential_refill_cost_us,
        nonseq_cost_us=model.nonsequential_refill_cost_us,
        untraced_anchor_peak_us=workload.untraced_anchor_peak_us, targeted=True,
    )


def _audit(windows, changes, native):
    """Compare every window on the same packed placement, including all ordered events."""
    python = getattr(layout_replay, "replay_python", layout_replay.replay)
    durations = {"python_ms": 0.0}
    if native:
        durations["native_ms"] = 0.0
    for wid, frames in windows.items():
        for window in frames:
            index = window.index
            candidate = dict(window.anchor.placement)
            candidate.update((k, v) for k, v in changes.items() if k in candidate)
            state, lc, jd = index.result
            kwargs = dict(
                policy=state.policy, warmup_lines=state.warmup_lines, initial_state=state.initial_state
            )
            start = perf_counter()
            reference = python(index._runs, index._selectors, candidate, **kwargs)
            durations["python_ms"] += (perf_counter() - start) * 1000
            normalized = replace(
                state, replayed_sets=reference[0].replayed_sets, reused_set_count=0,
            )
            if (normalized, lc, jd) != reference:
                raise ValueError(f"indexed replay mismatch at {wid}/{window.frame}")
            if native:
                start = perf_counter()
                actual = li.layout_native.replay(index._runs, index._selectors, candidate, **kwargs)
                durations["native_ms"] += (perf_counter() - start) * 1000
                if actual != reference:
                    raise ValueError(f"native replay mismatch at {wid}/{window.frame}")
    return durations


def _trial(windows, specs, model, policy, baseline, changes, audit, native):
    """Measure a complete candidate update and undo, excluding the independent audit."""
    touched = []
    dirty = set()
    fallbacks = 0
    predictions = baseline.copy()
    start = perf_counter()
    try:
        for wid, frames in windows.items():
            affected = False
            for window in frames:
                sub = window.anchor.placement
                if changes.keys().isdisjoint(sub):
                    continue
                candidate = dict(sub)
                candidate.update((k, v) for k, v in changes.items() if k in sub)
                index = window.index
                index.apply(candidate)
                touched.append(index)
                dirty.update(index.dirty_sets)
                fallbacks += int(index.fallback_reason is not None)
                affected = True
            if affected:
                predictions[wid] = _prediction(frames, specs[wid], model)
        holds = lm.check_assumption_predictions(
            {(policy, "cold"): predictions}, specs, objective="headroom_value"
        )
        value = lm.compute_headroom_value([p.predicted_headroom_us for p in predictions.values()])
        update = perf_counter() - start
        timings = _audit(windows, changes, native) if audit else {}
    finally:
        start = perf_counter()
        for index in touched:
            index.undo()
        undo = perf_counter() - start
    return dict(
        dirty_sets=len(dirty), touched_windows=len(touched), fallbacks=fallbacks,
        indexed_ms=1000 * (update + undo), score=value, holds=bool(holds), **timings,
    )


def _stats(values):
    """Return observed median and nearest-rank 95th percentile in milliseconds."""
    if not values:
        return None
    return {"count": len(values), "p50": median(values), "p95": sorted(values)[math.ceil(.95 * len(values)) - 1]}


def _summary(rows, complete_corpus):
    """Keep timing and backend gates unverified when evidence is incomplete."""
    groups = defaultdict(list)
    speeds = []
    for row in rows:
        groups[row["dirty_sets"]].append(row["indexed_ms"])
        if row.get("native_ms"):
            speeds.append(row["python_ms"] / row["native_ms"])
    local = _stats([r["indexed_ms"] for r in rows if 0 < r["dirty_sets"] <= 8])
    active = [r for r in rows if r["dirty_sets"]]
    full = (
        complete_corpus and len(active) >= 10000
        and {r["kind"] for r in active} == {"single", "swap", "cascade"}
        and all("python_ms" in r for r in active)
    )
    speedup = median(speeds) if speeds else None
    touched = sum(r["touched_windows"] for r in rows)
    return {
        "updates": len(active), "full_audits": sum("python_ms" in r for r in rows),
        "by_dirty_sets_ms": {k: _stats(v) for k, v in groups.items()},
        "by_kind_ms": {
            k: _stats([r["indexed_ms"] for r in rows if r["kind"] == k])
            for k in ("single", "swap", "cascade")
        },
        "packing_ms": _stats([r["packing_ms"] for r in rows]),
        "fallback_fraction": sum(r["fallbacks"] for r in rows) / touched if touched else None,
        "small_update_ms": local,
        "small_over_target": sum(0 < r["dirty_sets"] <= 8 and r["indexed_ms"] >= 1 for r in rows),
        "latency": "unverified" if not full or not local else "pass" if local["p50"] < 1 else "fail",
        "native_speedup": speedup,
        "native": "unverified" if not full or speedup is None else "pass" if speedup >= 2 else "fail",
    }


def benchmark(live, moves, *, crossover=512, audit_stride=1):
    """Benchmark independent packed proposals relative to the saved incumbent."""
    if not 0 <= crossover <= lm.CACHE_SETS or audit_stride < 1:
        raise ValueError("invalid crossover or audit stride")
    model = lr.ModelRecord.from_dict(_read(live / "model.json"))
    policy = model.replacement_policy
    if policy not in lm.PER_SET_POLICIES:
        raise ValueError("benchmark requires a per-set policy")
    manifest = _read(live / "manifest.json")
    placement = lm.placement_from_manifest(manifest)
    specs = {s.workload_id: s for s in lp._load_workloads_from_path(live / "traces")}
    if not specs:
        raise ValueError("no workloads found")
    complete_corpus = {workload.effect for workload in specs.values()} == set(manifest.get("playlist", ()))
    native = li.layout_native is not None and li.layout_native.enabled()
    windows, digest = _load_windows(live, specs, placement, policy, crossover)
    baseline = {wid: _prediction(frames, specs[wid], model) for wid, frames in windows.items()}
    rows = []
    for i, move in enumerate(moves):
        changes = _validate_move(move, placement)
        trial = _trial(
            windows, specs, model, policy, baseline, changes, i % audit_stride == 0, native,
        )
        rows.append(dict(id=i, kind=move["kind"], packing_ms=move["packing_ms"], **trial))
    count = sum(map(len, windows.values()))
    return {
        "schema": 1, "index_version": li.INDEX_VERSION, "policy": policy, "initial_state": "cold",
        "inputs": {
            name: hashlib.sha256((live / name).read_bytes()).hexdigest()
            for name in ("manifest.json", "model.json", "traces_index.json") if (live / name).is_file()
        },
        "backend": li.layout_native.build_digest() if native else "python",
        "trace_digest": digest, "workloads": len(specs), "windows": count,
        "audit_stride": audit_stride, "crossover": crossover,
        "summary": _summary(rows, complete_corpus), "trials": rows,
    }


def _trace_image(path):
    """Read the standard trace header without decoding millions of spans."""
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rb") as file:
        header = file.read(256)
    match = re.match(rb'^\{"schema":1,"diagnostic_image_sha256":"([a-f0-9]{64})",', header)
    return match[1].decode() if match else at.read_trace_json(path)["diagnostic_image_sha256"]


def _branch_windows(workloads, cache, image, targets_only):
    """Read certified ordered windows from the corresponding trace image."""
    for work in workloads:
        if not work.trace_path or _trace_image(work.trace_path) != image:
            raise ValueError(f"{work.workload_id}: trace image mismatch")
        meta = ls._ensure_compact_trace(work.trace_path, cache)
        if (meta.workload_id != work.workload_id or meta.trace_source != "armv7em_emulator"
                or meta.evidence_level != "ordered" or not meta.device_validated
                or not meta.control_flow_matched or not meta.render_output_matched
                or meta.unknowns or meta.simulator_self_check_only):
            raise ValueError(f"{work.workload_id}: expected certified ordered emulator trace")
        if work.warmup_lines or work.warmup_runs or work.warmup_path:
            raise ValueError("branch replay supports cold windows only")
        if len({w.frame for w in meta.windows}) != len(meta.windows):
            raise ValueError("duplicate branch window")
        if not meta.windows or any(w.anchor_us is None for w in meta.windows):
            raise ValueError(f"{work.workload_id}: missing frame anchors")
        if max(w.anchor_us for w in meta.windows) != work.anchor_peak_us:
            raise ValueError(f"{work.workload_id}: missing peak")
        for window in meta.windows:
            target = window.anchor_us == work.anchor_peak_us
            if target or not targets_only:
                yield work, meta, window, target


def benchmark_branches(elf, manifest, candidates, tools, trace_index, cache, configs, *, effects=(), targets_only=False):
    """Measure address-sensitive predictor changes without modifying search scores."""
    image = hashlib.sha256(elf.read_bytes()).hexdigest()
    program = layout_replay.BranchProgram.load(elf, at.read_trace_json(manifest), tools)
    paths = [manifest, *candidates]
    placements = [program.placement]
    for path in candidates:
        candidate = at.read_trace_json(path)
        at.SelectorAddressMap.from_manifest(candidate)
        placements.append(lm.placement_from_manifest(candidate))
    workloads = lp._load_workloads_from_path(trace_index)
    if effects:
        workloads = [w for w in workloads if w.effect in effects]
        if set(effects) != {w.effect for w in workloads}:
            raise ValueError("unknown effect")
    if not workloads or not configs:
        raise ValueError("expected workloads and predictors")
    frames = []
    for work, meta, frame, target in _branch_windows(workloads, cache, image, targets_only):
        runs = ls._load_compact_window_runs(meta, frame)
        window = program.window(meta.selectors, runs)
        frames.append(dict(workload=work.workload_id, effect=work.effect, frame=frame.frame,
                           original_target=target, anchor_us=frame.anchor_us,
                           decoded=len(window.kind), excluded=window.excluded,
                           results=layout_replay.compare_branches(window, placements, configs)))
    return dict(schema=1, diagnostic_only=True, elf_sha256=image, native_sha256=layout_native.build_digest(),
                trace_index_sha256=hashlib.sha256(trace_index.read_bytes()).hexdigest(),
                placements=[dict(path=str(p), sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in paths],
                predictors=[asdict(c) for c in configs], frames=frames)


def _branch_main(argv):
    """Compare a shipping ELF and candidate placements with NumPy and HS_LAYOUT_NATIVE.

    Report experimental counts per frame, placement and predictor. Each JSON
    predictor may specify sets, ways, shift, fold, kinds and reach. Defaults
    test short conditional branches. No cycle conversion or acceptance gate.
    """
    parser = argparse.ArgumentParser(prog="layout_index_bench.py branches", description=_branch_main.__doc__)
    parser.add_argument("--elf", required=True, type=Path)
    parser.add_argument("--manifest", required=True, type=Path)
    parser.add_argument("--candidate", required=True, action="append", type=Path)
    parser.add_argument("--compiler", required=True)
    parser.add_argument("--trace-index", required=True, type=Path)
    parser.add_argument("--cache", required=True, type=Path)
    parser.add_argument("--predictors", type=Path, help="JSON array of Predictor options")
    parser.add_argument("--targets-only", action="store_true")
    parser.add_argument("--effect", action="append")
    parser.add_argument("--report", required=True, type=Path)
    args = parser.parse_args(argv)
    configs = ([layout_native.Predictor(**c) for c in json.loads(args.predictors.read_text(encoding="utf-8-sig"))]
               if args.predictors else [layout_native.Predictor()])
    report = benchmark_branches(
        args.elf, args.manifest, args.candidate, hl.Toolchain.beside(args.compiler),
        args.trace_index, args.cache, configs, effects=args.effect, targets_only=args.targets_only,
    )
    ls._atomic_write_json_search(args.report, report)


def main():
    """Write a reproducible indexed replay timing and parity report."""
    if sys.argv[1:2] == ["branches"]:
        return _branch_main(sys.argv[2:])
    parser = argparse.ArgumentParser(description=__doc__, epilog="See branches --help for branch replay.")
    parser.add_argument("--live-run", type=Path, required=True)
    parser.add_argument("--moves", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    parser.add_argument("--audit-stride", type=int, default=1)
    parser.add_argument("--crossover", type=int, default=lm.CACHE_SETS)
    args = parser.parse_args()
    moves = args.moves.read_bytes()
    report = benchmark(
        args.live_run, json.loads(moves), crossover=args.crossover, audit_stride=args.audit_stride,
    )
    report["moves_sha256"] = hashlib.sha256(moves).hexdigest()
    args.report.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps(report["summary"]))


if __name__ == "__main__":
    main()
