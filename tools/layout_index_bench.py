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
import hashlib
import json
from pathlib import Path
import sys
from statistics import median
from time import perf_counter

import armv7m_trace as at
import hot_layout as hl
import layout_cache as lc
import layout_compact as compact
import layout_native
import layout_index as li
import layout_model as lm
import layout_pipeline as lp
import layout_records as lr
import layout_replay
from teensy_memory import is_flash_code_span, region_for_address


@dataclass(frozen=True)
class _Window:
    """Certified compact window, baseline counters and mutable trajectory."""

    frame: int
    anchor_us: float
    index: li.ReplayIndex
    anchor: lm.TwoWayReplayState


def _certified_windows(work, cache):
    """Return the compact trace of `work` once every benchmark requirement on its windows holds."""
    wid = work.workload_id
    if work.warmup_lines or work.warmup_runs or work.warmup_path or work.is_transition:
        raise ValueError(f"{wid}: benchmarks require cold windows")
    meta = compact.ensure_compact_trace(work.trace_path, cache)
    if (meta.workload_id != wid or meta.trace_source != lr.EMULATOR_TRACE_SOURCE
            or meta.evidence_level != "ordered" or not lr.trace_device_validated(meta) or meta.unknowns):
        raise ValueError(f"{wid}: expected certified ordered emulator trace")
    if not meta.windows or any(w.anchor_us is None for w in meta.windows):
        raise ValueError(f"{wid}: missing frame anchors")
    if max(w.anchor_us for w in meta.windows) != work.anchor_peak_us:
        raise ValueError(f"{wid}: missing peak")
    return meta


def _load_windows(live, specs, placement, policy, crossover):
    """Index the incumbent once per window, retaining only participating selectors."""
    windows = defaultdict(list)
    digest = hashlib.sha256()
    for wid, workload in specs.items():
        meta = _certified_windows(workload, lc.StageCache(live.parent / "cache").compact_traces)
        sub = {key: placement[key] for key in meta.selectors if not lr.is_itcm(key)}
        for frame in meta.windows:
            runs = compact.load_compact_window_runs(meta, frame)
            digest.update(json.dumps([wid, meta.selectors, frame.frame, frame.anchor_us]).encode())
            digest.update(runs)
            index = li.ReplayIndex(
                runs, meta.selectors, sub, policy=policy,
                crossover=crossover,
            )
            windows[wid].append(_Window(frame.frame, frame.anchor_us, index, index.result[0]))
    return windows, digest.hexdigest()


def _validate_move(move, placement):
    """Reject malformed or uncertified proposals before timing."""
    kind = move["kind"]
    changes = {key: tuple(pair) for key, pair in move["changes"].items()}
    if move.get("certified") is not True or kind not in ("single", "swap", "cascade"):
        raise ValueError("expected a certified single, swap or cascade")
    lr.require_nonnegative(move["packing_ms"], "packing time")
    if not changes or (kind == "single") != (len(changes) == 1):
        raise ValueError("move kind does not match its changed selectors")
    for key, (address, size) in changes.items():
        if (type(address) is not int or type(size) is not int
                or key not in placement or placement[key][1] != size or placement[key][0] == address
                or region_for_address(placement[key][0]) != "FLASH"
                or not is_flash_code_span(address, size)):
            raise ValueError(f"invalid packed move for {key}")
    if kind == "swap" and (
        len(changes) != 2 or {a for a, _ in changes.values()} != {placement[k][0] for k in changes}
    ):
        raise ValueError("a swap must exchange two addresses")
    ranges = sorted((a, a + size, k) for k, (a, size) in (placement | changes).items())
    for (_, end, left), (start, _, right) in zip(ranges, ranges[1:]):
        if end > start and (left in changes or right in changes):
            raise ValueError(f"overlapping packed selectors {left} and {right}")
    return changes


def _prediction(windows, workload, model):
    """Predict the workload peak including the bound for untraced frames."""
    deltas = []
    for window in windows:
        state = window.index.result[0]
        deltas.append(lm.FrameRefillDelta(
            window.frame, window.anchor_us, *window.anchor.refill_counts, *state.refill_counts,
        ))
    return lm.predict_for_workload(deltas, model, workload)


def _audit(windows, changes, native):
    """Compare every window on the same packed placement, including all ordered events."""
    durations = {"python_ms": 0.0}
    if native:
        durations["native_ms"] = 0.0
    for wid, frames in windows.items():
        for window in frames:
            index = window.index
            candidate = dict(window.anchor.placement)
            candidate.update((k, v) for k, v in changes.items() if k in candidate)
            state, crossings, distance = index.result
            kwargs = dict(
                policy=state.policy, warmup_lines=state.warmup_lines, initial_state=state.initial_state
            )
            start = perf_counter()
            reference = layout_replay.replay_python(index.runs, index.selectors, candidate, **kwargs)
            durations["python_ms"] += (perf_counter() - start) * 1000
            normalized = replace(state, replayed_sets=reference[0].replayed_sets)
            if (normalized, crossings, distance) != reference:
                raise ValueError(f"indexed replay mismatch at {wid}/{window.frame}")
            if native:
                start = perf_counter()
                actual = layout_native.replay(index.runs, index.selectors, candidate, **kwargs)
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
        value = lm.compute_headroom_value([p.targeted_frames().predicted_headroom_us for p in predictions.values()])
        update = perf_counter() - start
        timings = _audit(windows, changes, native) if audit else {}
    finally:
        start = perf_counter()
        for index in touched:
            index.undo()
        undo = perf_counter() - start
    return dict(
        dirty_sets=len(dirty), touched_windows=len(touched), fallbacks=fallbacks,
        indexed_ms=1000 * (update + undo), score=value, holds=holds.holds, **timings,
    )


def _stats(values):
    """Return observed median and nearest-rank 95th percentile in milliseconds."""
    if not values:
        return None
    return {"count": len(values), "p50": median(values), "p95": lm.percentile(values, .95)}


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


def benchmark(live, moves, *, crossover=lm.CACHE_SETS, audit_stride=1):
    """Benchmark independent packed proposals relative to the saved incumbent."""
    if not 0 <= crossover <= lm.CACHE_SETS or audit_stride < 1:
        raise ValueError("invalid crossover or audit stride")
    model = lr.ModelRecord.from_dict(lc.read_json(live / lc.MODEL_FILE))
    policy = model.active_policy
    manifest = lc.read_json(live / lc.MANIFEST_FILE)
    placement = lm.placement_from_manifest(manifest)
    specs = {s.workload_id: s for s in lp.load_workloads_from_path(live / "traces")}
    if not specs:
        raise ValueError("no workloads found")
    complete_corpus = {workload.effect for workload in specs.values()} == set(manifest.get("playlist", ()))
    native = layout_native.enabled()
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
            name: lc.file_digest(live / name)
            for name in (lc.MANIFEST_FILE, lc.MODEL_FILE, lc.TRACES_INDEX) if (live / name).is_file()
        },
        "backend": layout_native.build_digest() if native else "python",
        "trace_digest": digest, "workloads": len(specs), "windows": count,
        "audit_stride": audit_stride, "crossover": crossover,
        "summary": _summary(rows, complete_corpus), "trials": rows,
    }


def _branch_windows(workloads, cache, image, targets_only):
    """Read certified ordered windows from the corresponding trace image."""
    for work in workloads:
        if not work.trace_path or at.trace_image(work.trace_path) != image:
            raise ValueError(f"{work.workload_id}: trace image mismatch")
        meta = _certified_windows(work, cache)
        for window in meta.windows:
            target = window.anchor_us == work.anchor_peak_us
            if target or not targets_only:
                yield work, meta, window, target


def benchmark_branches(elf, manifest, candidates, tools, trace_index, cache, configs, *, effects, targets_only):
    """Measure address-sensitive predictor changes without modifying search scores."""
    image = lc.file_digest(elf)
    program = layout_replay.BranchProgram.load(elf, at.read_trace_json(manifest), tools)
    paths = [manifest, *candidates]
    placements = [program.placement]
    for path in candidates:
        candidate = at.read_trace_json(path)
        at.SelectorAddressMap.from_manifest(candidate)
        placements.append(lm.placement_from_manifest(candidate))
    workloads = lp.load_workloads_from_path(trace_index)
    if effects:
        workloads = [w for w in workloads if w.effect in effects]
        if set(effects) != {w.effect for w in workloads}:
            raise ValueError("unknown effect")
    if not workloads or not configs:
        raise ValueError("expected workloads and predictors")
    frames = []
    for work, meta, frame, target in _branch_windows(workloads, cache, image, targets_only):
        runs = compact.load_compact_window_runs(meta, frame)
        window = program.window(meta.selectors, runs)
        frames.append(dict(workload=work.workload_id, effect=work.effect, frame=frame.frame,
                           original_target=target, anchor_us=frame.anchor_us,
                           decoded=len(window.kind), excluded=window.excluded,
                           results=layout_replay.compare_branches(window, placements, configs)))
    return dict(schema=1, diagnostic_only=True, elf_sha256=image, native_sha256=layout_native.build_digest(),
                trace_index_sha256=lc.file_digest(trace_index),
                placements=[dict(path=str(p), sha256=lc.file_digest(p)) for p in paths],
                predictors=[asdict(c) for c in configs], frames=frames)


def _branch_main(argv):
    """Compare a shipping ELF and candidate placements with NumPy and HS_LAYOUT_NATIVE.

    Report experimental counts per frame, placement and predictor. Each JSON
    predictor may specify sets, ways, shift, fold, kinds and reach. Defaults
    test short conditional branches. No cycle conversion or acceptance gate.
    """
    parser = argparse.ArgumentParser(prog="layout_index_bench.py branches", description=_branch_main.__doc__)
    parser.add_argument("--elf", required=True, type=Path, help="Shipping ELF that the traces were captured from")
    parser.add_argument("--manifest", required=True, type=Path, help="Manifest JSON of --elf")
    parser.add_argument("--candidate", required=True, action="append", type=Path,
                        help="Manifest JSON of a placement to compare (repeatable)")
    parser.add_argument("--compiler", required=True, help="ARM compiler whose sibling binutils read --elf")
    parser.add_argument("--trace-index", required=True, type=Path, help="Index JSON of certified traces of --elf")
    parser.add_argument("--cache", required=True, type=Path, help="Directory for compact traces")
    parser.add_argument("--predictors", type=Path, help="JSON array of Predictor options")
    parser.add_argument("--targets-only", action="store_true",
                        help="Compare only the frames at each workload's measured peak")
    parser.add_argument("--effect", action="append",
                        help="Effect to compare (repeatable, defaults to all effects)")
    parser.add_argument("--report", required=True, type=Path, help="JSON report to write")
    args = parser.parse_args(argv)
    try:
        configs = ([layout_native.Predictor(**c) for c in lc.read_json(args.predictors)]
                   if args.predictors else [layout_native.Predictor()])
        if not layout_native.enabled():
            parser.error(f"branches requires {layout_native.LIBRARY_ENV} to name a compatible shared library")
        report = benchmark_branches(
            args.elf, args.manifest, args.candidate, hl.Toolchain.beside(args.compiler),
            args.trace_index, args.cache, configs, effects=args.effect, targets_only=args.targets_only,
        )
        lc.write_json_atomic(args.report, report)
    except (OSError, KeyError, RuntimeError, TypeError, ValueError, hl.LayoutError) as exc:
        parser.error(str(exc))


def main():
    """Write a reproducible indexed replay timing and parity report."""
    if sys.argv[1:2] == ["branches"]:
        return _branch_main(sys.argv[2:])
    parser = argparse.ArgumentParser(description=__doc__, epilog="See branches --help for branch replay.")
    parser.add_argument("--live-run", type=Path, required=True,
                        help="Pipeline state directory with the manifest, model and certified traces")
    parser.add_argument("--moves", type=Path, required=True, help="JSON array of certified packed moves")
    parser.add_argument("--report", type=Path, required=True, help="JSON report to write")
    parser.add_argument("--audit-stride", type=int, default=1, metavar="N",
                        help="Check every Nth move against a full replay of each window (default %(default)s)")
    parser.add_argument("--crossover", type=int, default=lm.CACHE_SETS, metavar="SETS",
                        help="Dirty cache sets from which a move is replayed in full, "
                             "not incrementally (default %(default)s)")
    args = parser.parse_args()
    try:
        moves = args.moves.read_bytes()
        report = benchmark(
            args.live_run, json.loads(moves), crossover=args.crossover, audit_stride=args.audit_stride,
        )
        report["moves_sha256"] = hashlib.sha256(moves).hexdigest()
        lc.write_json_atomic(args.report, report, allow_nan=False)
        print(json.dumps(report["summary"]))
    except (OSError, KeyError, TypeError, ValueError, hl.LayoutError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
