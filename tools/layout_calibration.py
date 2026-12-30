# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Freeze a paired Phantasm experiment and validate refill costs on unseen HEX files.

Run `prepare PLAN --out MANIFEST` before capture. PLAN is JSON with source_sha,
f_cpu_hz, boards (serials), roster, objective, reference (HEX digest), training
and held_out (HEX digest lists), pairs and workloads keyed by workload ID.
Each workload declares slot, predecessor, segment, rpm, mode, last_qualified_us,
fixed_baseline_us, optional frame_range, optional allowances_us by control, and
frames keyed by live frame number. Each frame declares control_flow_sha256,
output_sha256 and refills mapping each HEX to [sequential, nonsequential].

Run `fit MANIFEST EVIDENCE --out MODEL` with the frozen manifest_sha256,
abac_refills_per_period by serial and captures in schedule order. Each capture
has log (relative to EVIDENCE, with sibling .run.log), f_cpu_hz and certificates
keyed by workload then frame. Certificates repeat both hashes. Non-boot frames
declare warmup_sha256 and warmup_runs in both PLAN and their certificates.
Pass the same --model PROVISIONAL to
both commands when overriding phantasm_icache_model.json. A failed validation
writes a provisional model and exits 1. See test_layout_calibration.py.

Run `audit --baseline DIR --candidate DIR --baseline-hex SHA --candidate-hex SHA
--predictions FRAMES.csv --out REPORT.json` to screen a specific pair of full
sweeps. Supply the SHA-256 of each HEX and CSV columns effect, frame,
incumbent_us and new_us. Optional baseline_hex and candidate_hex columns
must match the pinned digests. The exit status screens the predictions.
The candidate_passed field records hardware qualification. This diagnostic
cannot certify a fitted model.
"""

from __future__ import annotations

import argparse
from collections import defaultdict
import csv
from dataclasses import replace
import hashlib
import json
import math
from pathlib import Path
import statistics

from hot_layout import LayoutError, phantasm_playlist
import layout_cache as lc
from layout_capture import check_frame_range, parse_hardware_capture, ran_clean, slice_interval, verified_sweep
from layout_model import (
    OBJECTIVES, QUALIFICATION_LIMIT_US, control_allowance_us, identify_replacement_policy_abac, percentile,
    regression_ceiling_us, require_objective,
)
from layout_qualify import REQUIRED_CONTROLS
from layout_records import (
    ALL_LIVE_FRAMES, ModelRecord, SearchDefaults, check_keys, is_commit, is_sha256, record_digest,
)
from qualify_phantasm import ROOT, require

FIT_VERSION = 2
DEFAULT_MODEL = Path(__file__).with_name("phantasm_icache_model.json")
EMPTY_DIGEST = hashlib.sha256(b"").hexdigest()
HASHES = ("control_flow_sha256", "output_sha256")
PLAN_KEYS = {"source_sha", "f_cpu_hz", "boards", "roster", "objective", "reference", "training", "held_out",
             "pairs", "workloads"}
WORKLOAD_KEYS = {"slot", "predecessor", "segment", "rpm", "mode", "last_qualified_us", "fixed_baseline_us",
                 "frame_range", "allowances_us", "frames"}
FRAME_KEYS = {*HASHES, "refills", "warmup_sha256", "warmup_runs"}
PREDICTION_COLUMNS = {"effect", "frame", "incumbent_us", "new_us", "baseline_hex", "candidate_hex"}


def finite(value):
    """Check a JSON measurement without accepting booleans."""
    return type(value) in (int, float) and math.isfinite(value)


def validate_split(plan):
    """Check the fixed board set and layout-level holdout."""
    boards = plan["boards"]
    require(isinstance(boards, list) and len(boards) >= 2 and len(set(boards)) == len(boards)
            and all(isinstance(s, str) and s.strip() == s and s for s in boards),
            "need distinct board serials")
    require(isinstance(plan["training"], list) and isinstance(plan["held_out"], list)
            and len(plan["training"]) >= 3 and len(plan["held_out"]) >= 2, "insufficient layouts")
    images = [plan["reference"], *plan["training"], *plan["held_out"]]
    require(all(map(is_sha256, images)) and len(set(images)) == len(images),
            "invalid or overlapping layout HEX digests")
    require(type(plan["pairs"]) is int and plan["pairs"] >= 3, "need three or more pairs")
    require_objective(plan["objective"])
    require(type(plan["f_cpu_hz"]) is int and plan["f_cpu_hz"] > 0, "invalid CPU frequency")
    return images


def fit_costs(rows):
    """Solve two-variable nonnegative least squares for paired frame differences."""
    xx = sum(x*x for x, y, t in rows)
    yy = sum(y*y for x, y, t in rows)
    xy = sum(x*y for x, y, t in rows)
    xt = sum(x*t for x, y, t in rows)
    yt = sum(y*t for x, y, t in rows)
    det = xx*yy - xy*xy
    require(det > 0, "rank-deficient training refill deltas")
    seq, nonseq = (xt*yy - yt*xy) / det, (yt*xx - xt*xy) / det
    if seq >= 0 and nonseq >= 0:
        return seq, nonseq
    axes = [(max(0, xt/xx), 0.0), (0.0, max(0, yt/yy))]
    return min(axes, key=lambda c: sum((t - x*c[0] - y*c[1])**2 for x, y, t in rows))


def delta(frame, layout, reference):
    """Return the paired change in each refill class."""
    a, b = frame["refills"][reference], frame["refills"][layout]
    return b[0] - a[0], b[1] - a[1]


def prepare_manifest(plan, provisional=None):
    """Validate the experiment design and freeze an alternating capture schedule."""
    if provisional is None:
        provisional = ModelRecord.from_dict(lc.read_json(DEFAULT_MODEL))
    require(not provisional.calibrated and provisional.upper_refill_cost_us() > 0,
            "supply provisional refill costs")
    require("fit_version" not in (provisional.calibration_report or {}),
            "start from the frozen provisional model")
    check_keys(plan, PLAN_KEYS, "calibration plan keys")
    images = validate_split(plan)
    require(is_commit(plan["source_sha"]), "invalid source revision")
    require(plan["workloads"] and plan["roster"], "missing calibration workloads")
    design = []
    contexts = defaultdict(list)
    for name, w in plan["workloads"].items():
        check_keys(w, WORKLOAD_KEYS, f"calibration workload keys in {name}")
        require(name and w["frames"] and type(w["slot"]) is int
                and 0 <= w["slot"] < len(plan["roster"]), "invalid workload slot or frames")
        require(w["predecessor"] == "boot" or w["predecessor"] in plan["roster"],
                "a specific predecessor is required")
        require(type(w["segment"]) is int and w["segment"] >= 0 and type(w["rpm"]) is int
                and w["rpm"] > 0 and isinstance(w["mode"], str) and w["mode"], "invalid context")
        contexts[w["segment"], w["rpm"], w["mode"]].append(name)
        first, last = check_frame_range(w.get("frame_range", ALL_LIVE_FRAMES))
        for cost in (w["last_qualified_us"], w["fixed_baseline_us"]):
            require(finite(cost) and cost > 0, "missing control peak")
        for control, allowance in w.get("allowances_us", {}).items():
            require(control in REQUIRED_CONTROLS
                    and finite(allowance) and allowance >= 0, "invalid control allowance")
        for key, frame in w["frames"].items():
            check_keys(frame, FRAME_KEYS, f"calibration frame keys in {name}")
            require(str(int(key)) == key and first <= int(key) and (last is None or int(key) <= last)
                    and all(is_sha256(frame[k]) for k in HASHES),
                    "invalid live frame or certificate")
            if w["predecessor"] != "boot":
                require(type(frame.get("warmup_runs")) is int and frame["warmup_runs"] > 0
                        and is_sha256(frame.get("warmup_sha256"))
                        and frame["warmup_sha256"] != EMPTY_DIGEST, "empty predecessor warmup")
            require(set(frame["refills"]) == set(images), "incomplete replay design")
            for counts in frame["refills"].values():
                require(len(counts) == 2 and all(type(v) is int and v >= 0 for v in counts),
                        "invalid replay counts")
            for layout in plan["training"]:
                design.append((*delta(frame, layout, plan["reference"]), 0))
    fit_costs(design)
    require(any(x > 0 > y for x, y, _ in design) and any(y > 0 > x for x, y, _ in design),
            "need opposing changes in refill mix")
    schedule = []
    for layout in images[1:]:
        for i, board in enumerate(plan["boards"]):
            for context, names in sorted(contexts.items()):
                for r in range(plan["pairs"]):
                    order = [plan["reference"], layout]
                    if (r + i) % 2:
                        order.reverse()
                    schedule.append(dict(board=board, order=order, workloads=sorted(names),
                                         segment=context[0], rpm=context[1], mode=context[2]))
    frozen = dict(plan=plan, version=FIT_VERSION, schedule=schedule,
                  provisional_sha256=record_digest(provisional))
    return dict(frozen, manifest_sha256=record_digest(frozen))


def read_capture(plan, item, image, capture, base, digests):
    """Bind certified replay windows to a distinct upload and matched device context."""
    run = parse_hardware_capture(base / capture["log"], plan["roster"])
    require(run.board_serial == item["board"] and run.hex_sha256 == image
            and run.source_sha == plan["source_sha"] and capture["f_cpu_hz"] == plan["f_cpu_hz"],
            "wrong board, order, clock or firmware")
    for digest in (run.receipt_sha256, run.log_sha256, run.raw_payload_sha256):
        require(is_sha256(digest) and digest not in digests, "missing or reused receipt or capture")
        digests.add(digest)
    require(run.dma_overruns == 0, "DMA overrun")
    observations = {}
    for name in item["workloads"]:
        w = plan["workloads"][name]
        slots = [s for s in run.slots if s.slot_index == w["slot"]
                 and s.observed_predecessor == w["predecessor"]
                 and s.conditions == (w["segment"], w["rpm"], w["mode"])]
        require(len(slots) == 1 and ran_clean(slots[0].margin_us, slots[0].spills, slots[0].dma_overruns),
                "wrong predecessor/context, setup overflow or spill")
        observed = slice_interval(slots[0], tuple(w.get("frame_range", ALL_LIVE_FRAMES)))
        certs = capture["certificates"][name]
        for key, frame in w["frames"].items():
            require(int(key) in observed.frames_by_number
                    and all(certs[key][k] == frame[k] for k in HASHES),
                    "missing or divergent replay window")
            if w["predecessor"] != "boot":
                require(certs[key].get("warmup_sha256") == frame["warmup_sha256"]
                        and certs[key].get("warmup_runs") == frame["warmup_runs"],
                        "missing warm predecessor capture")
        observations[name] = observed
    return observations


def is_false_safe(predicted, actual):
    """Whether a time predicted under the deadline was measured at or past it."""
    return predicted < QUALIFICATION_LIMIT_US <= actual


def paired_peak(w, anchor, trial, reference, layout, costs, provisional):
    """Predict maxima across matched intervals, keeping untraced controls intact."""
    require(anchor.resolved_range == trial.resolved_range, "unmatched frame ranges")
    fitted = dict(anchor.frames_by_number)
    baseline = fitted.copy()
    rows = []
    for key, frame in w["frames"].items():
        i = int(key)
        x, y = delta(frame, layout, reference)
        rows.append((x, y, trial.frames_by_number[i] - fitted[i]))
        baseline[i] += (provisional.cost_for_delta(x, sequential=True)
                        + provisional.cost_for_delta(y, sequential=False))
        fitted[i] += x*costs[0] + y*costs[1]
    return rows, max(fitted.values()), max(baseline.values())


def control_limit(w, reference, objective):
    """Return the tightest of the three allowed control peaks."""
    controls = dict(reference=reference, last_qualified=w["last_qualified_us"],
                    fixed_baseline=w["fixed_baseline_us"])
    return min(peak + control_allowance_us(key, peak, w.get("allowances_us"), objective)
               for key, peak in controls.items())


def metrics(rows, margin, variation):
    """Summarize paired peak errors and falsified admission decisions."""
    errors = [r["actual"] - r["predicted"] for r in rows]
    absolute = list(map(abs, errors))
    baseline = [abs(r["actual"] - r["provisional"]) for r in rows]
    false_control = sum(r["predicted"] <= r["limit"] < r["actual"] for r in rows)
    false_live = sum(is_false_safe(r["predicted"], r["actual"])
                     and QUALIFICATION_LIMIT_US - r["predicted"] >= margin for r in rows)
    false_gain = sum(r["predicted"] < r["anchor"] and r["actual"] > r["anchor"] + variation
                     for r in rows)
    false_live_raw = sum(is_false_safe(r["predicted"], r["actual"]) for r in rows)
    return dict(samples=len(rows), signed_mean_us=sum(errors)/len(errors),
                absolute_p50_us=percentile(absolute, .5), absolute_p95_us=percentile(absolute, .95),
                absolute_max_us=max(absolute), provisional_p95_us=percentile(baseline, .95),
                false_safe_controls=false_control, false_safe_live=false_live,
                false_safe_before_margin=false_live_raw,
                gain_sign_errors=false_gain, repeatability_p95_us=variation)


def safe(stats):
    """Check all held-out falsification counters."""
    return all(stats[k] == 0 for k in ("false_safe_controls", "false_safe_live",
                                       "false_safe_before_margin", "gain_sign_errors"))


def fit_model(manifest, evidence, provisional, base):
    """Validate raw captures and return a calibrated model or a provisional quarantine."""
    plan = manifest["plan"]
    require(prepare_manifest(plan, provisional) == manifest
            and manifest["manifest_sha256"] == evidence["manifest_sha256"], "manifest drift")
    micro = provisional.calibration_report or {}
    require(micro.get("f_cpu_hz", plan["f_cpu_hz"]) == plan["f_cpu_hz"], "microbenchmark clock changed")
    periods = evidence["abac_refills_per_period"]
    require(set(periods) == set(plan["boards"]) and all(finite(v) for v in periods.values()),
            "missing ABAC measurement")
    policies = {s: identify_replacement_policy_abac(v) for s, v in periods.items()}
    policy_ok = provisional.policy_measured and set(policies.values()) == {provisional.replacement_policy}
    digests = set()
    training, pairs = [], []
    repeats = defaultdict(list)
    captures = evidence["captures"]
    require(len(captures) == 2 * len(manifest["schedule"]), "missing or extra captures")
    reference = plan["reference"]
    for i, item in enumerate(manifest["schedule"]):
        runs = {image: read_capture(plan, item, image, captures[2*i+j], base, digests)
                for j, image in enumerate(item["order"])}
        layout = next(image for image in runs if image != reference)
        for name, anchor in runs[reference].items():
            w = plan["workloads"][name]
            candidate = runs[layout][name]
            if layout in plan["training"]:
                rows, _, _ = paired_peak(w, anchor, candidate, reference, layout, (0, 0), provisional)
                training.extend(rows)
            pairs.append((name, item["board"], anchor, candidate, layout))
            repeats[name, item["board"], layout].append(anchor.peak_us)

    costs = fit_costs(training)
    results, development = [], []
    for name, board, anchor, candidate, layout in pairs:
        w = plan["workloads"][name]
        _, predicted, baseline = paired_peak(w, anchor, candidate, reference, layout, costs, provisional)
        partition = results if layout in plan["held_out"] else development
        partition.append(dict(name=name, board=board, layout=layout,
                              actual=candidate.peak_us, anchor=anchor.peak_us,
                              predicted=predicted, provisional=baseline,
                              limit=control_limit(w, anchor.peak_us, plan["objective"])))
    diffs = defaultdict(list)
    for (name, board, _), group in repeats.items():
        diffs[name, board].extend(abs(a-b) for a, b in zip(group, group[1:]))
    variation = percentile([d for group in diffs.values() for d in group], .95)
    risk = percentile([max(0, r["actual"] - r["predicted"]) for r in results], .95)
    margin = max(risk, variation)
    held_out_safety = {}
    for layout in plan["held_out"]:
        subset = [r for r in results if r["layout"] == layout]
        held_out_safety[layout] = dict(
            samples=len(subset),
            false_safe_before_margin=sum(is_false_safe(r["predicted"], r["actual"]) for r in subset),
        )
    boards = {}
    workloads = {}
    for board in plan["boards"]:
        subset = [r for r in results if r["board"] == board]
        board_diffs = [d for (name, s), values in diffs.items() if s == board for d in values]
        boards[board] = metrics(subset, margin, percentile(board_diffs, .95))
        workloads[board] = {
            name: metrics([r for r in subset if r["name"] == name], margin,
                          percentile(diffs[name, board], .95))
            for name in plan["workloads"]
        }
    harmful = [r for r in development if r["predicted"] < r["anchor"]
               and r["actual"] > r["anchor"] + workloads[r["board"]][r["name"]]["repeatability_p95_us"]]
    failed = {w for group in workloads.values() for w, stats in group.items() if not safe(stats)}
    failed.update(r["name"] for r in harmful)
    passed = policy_ok and not failed and all(safe(s) and s["absolute_p95_us"] < s["provisional_p95_us"]
                                             for s in boards.values())
    report = {k: plan[k] for k in ("source_sha", "reference", "boards", "f_cpu_hz", "objective",
                                   "training", "held_out", "pairs")}
    report.update(fit_version=FIT_VERSION, manifest_sha256=manifest["manifest_sha256"],
                  evidence_sha256=record_digest(evidence), provisional_sha256=record_digest(provisional),
                  evidence_digests=sorted(digests), coefficients_us=list(costs),
                  policy=provisional.replacement_policy, policies=policies,
                  abac_refills_per_period=periods, training_frames=len(training),
                  pair_count=len(manifest["schedule"]),
                  training_gain_sign_errors=len(harmful),
                  held_out_by_board=boards, held_out_by_workload=workloads, held_out_safety=held_out_safety,
                  positive_error_p95_us=risk, repeatability_p95_us=variation,
                  proposed_margin_us=margin, decision="pass" if passed else "fail",
                  quarantined_workloads=sorted(failed or (set() if passed else plan["workloads"])))
    report["report_sha256"] = record_digest(report)
    model = replace(provisional, policy_measured=policy_ok, calibration_report=report)
    if passed:
        model = replace(model, refill_cost_measured=True, sequential_refill_cost_us=(costs[0],)*2,
                        nonsequential_refill_cost_us=(costs[1],)*2)
    return model


def validation_passed(model: ModelRecord) -> bool:
    """Require a complete, consistent per-board held-out report matching the loaded model."""
    report = model.calibration_report or {}
    if (not model.refill_cost_measured or not model.policy_measured or report.get("microbenchmark_only")
            or report.get("fit_version") != FIT_VERSION or report.get("decision") != "pass"):
        return False
    try:
        validate_split(report)
        boards = set(report["boards"])
        stats = report["held_out_by_board"]
        groups = report["held_out_by_workload"]
        names = set(groups[report["boards"][0]])
        held_out_safety = report["held_out_safety"]
        n = len(report["held_out"]) * report["pairs"]
        minimum = (len(report["training"]) + len(report["held_out"])) * report["pairs"] * len(boards)
        margin = report["proposed_margin_us"]
        return (
            report["report_sha256"] == record_digest({k: v for k, v in report.items() if k != "report_sha256"})
            and all(is_sha256(report[k]) for k in ("manifest_sha256", "evidence_sha256", "provisional_sha256"))
            and report["policy"] == model.replacement_policy
            and set(report["policies"]) == set(stats) == set(groups) == boards
            and set(held_out_safety) == set(report["held_out"])
            and all(s["samples"] == len(names) * len(boards) * report["pairs"]
                    and s["false_safe_before_margin"] == 0 for s in held_out_safety.values())
            and set(report["policies"].values()) == {model.replacement_policy}
            and report["coefficients_us"] == [model.sequential_refill_cost_us[0],
                                              model.nonsequential_refill_cost_us[0]]
            and report["pair_count"] >= minimum
            and report["training_gain_sign_errors"] == 0
            and len(evidence_digests(model)) == 6 * report["pair_count"]
            and finite(margin) and margin >= max(0, report["repeatability_p95_us"],
                                                  report["positive_error_p95_us"])
            and not report["quarantined_workloads"]
            and all(s["samples"] == n * len(names) and safe(s) and s["absolute_p95_us"] < s["provisional_p95_us"]
                    for s in stats.values())
            and all(group and set(group) == names and all(safe(s) and s["samples"] == n for s in group.values())
                    for group in groups.values())
        )
    except (KeyError, TypeError, ValueError, AttributeError, OverflowError):
        return False


def evidence_digests(model: ModelRecord) -> frozenset[str]:
    """Return receipts, log hashes and raw payload identities consumed by the experiment."""
    return frozenset(d for d in (model.calibration_report or {}).get("evidence_digests", ())
                     if is_sha256(d))


def proposed_margin_us(model: ModelRecord) -> float:
    """Return the frozen margin for validated ranking, or zero with provisional costs."""
    return model.calibration_report["proposed_margin_us"] if validation_passed(model) else 0.0


def _read_predictions(path, baseline_hex, candidate_hex, control):
    """Load one forecast per traced frame, pinned to the observed baseline times."""
    predictions = defaultdict(dict)
    payload = path.read_bytes()
    rows = csv.DictReader(payload.decode("utf-8-sig").splitlines(), strict=True)
    headers = rows.fieldnames or []
    require(len(headers) == len(set(headers))
            and {"effect", "frame", "incumbent_us", "new_us"} <= set(headers),
            "expected unique prediction columns effect, frame, incumbent_us, new_us")
    check_keys(headers, PREDICTION_COLUMNS, "prediction columns")
    for row in rows:
        require(None not in row.values(), f"missing field at row {rows.line_num}")
        name, frame = row["effect"], int(row["frame"])
        require(None not in row and name in control and frame not in predictions[name],
                f"unknown or repeated prediction at row {rows.line_num}")
        require(row.get("baseline_hex", baseline_hex) == baseline_hex
                and row.get("candidate_hex", candidate_hex) == candidate_hex,
                "wrong prediction HEX")
        anchors = control[name].frames_by_number
        require(anchors.get(frame) == float(row["incumbent_us"]),
                f"{name} frame {frame} baseline mismatch")
        value = float(row["new_us"])
        require(math.isfinite(value) and value > 0, f"{name} frame {frame} invalid prediction")
        predictions[name][frame] = value
    require(set(predictions) == set(control), "missing prediction for a roster effect")
    return predictions, hashlib.sha256(payload).hexdigest()


def _effect_audit(name, before, after, predictions, objective):
    """Separate measured shifts outside the sampled frames from errors on those frames."""
    baseline, candidate = before.frames_by_number, after.frames_by_number
    target = max(sorted(predictions), key=baseline.get)
    require(baseline[target] == max(baseline.values()), f"{name} missing original target")
    peak = max(candidate, key=candidate.get)
    matched = predictions.keys() & candidate.keys()
    measured = max((candidate[f] for f in matched), default=None)
    predicted = max((predictions[f] for f in matched), default=None)
    forecast = max(predictions.values())
    actual = candidate[peak]
    limit = regression_ceiling_us(baseline[target], objective=objective)
    shared = baseline.keys() & candidate.keys()
    regression = max(sorted(shared), key=lambda f: candidate[f] - baseline[f])
    worst_error = max(sorted(matched), key=lambda f: candidate[f] - predictions[f], default=None)
    target_gain = baseline[target] - candidate[target] if target in candidate else None
    false_safe = is_false_safe(forecast, actual)
    false_control = forecast <= limit < actual
    retrace = set()
    if baseline.keys() != candidate.keys() or actual >= QUALIFICATION_LIMIT_US or actual > limit or (
            target_gain is not None and target_gain > 0 and actual > baseline[target]):
        retrace = {peak, target, regression, worst_error} & shared
    return dict(
        target_frame=target, baseline_peak_us=baseline[target], peak_frame=peak, peak_us=actual,
        predicted_target_gain_us=baseline[target] - predictions[target], target_gain_us=target_gain,
        peak_gain_us=baseline[target] - actual if baseline.keys() == candidate.keys() else None,
        matched_peak_gain_us=max(baseline[f] for f in shared) - max(candidate[f] for f in shared),
        predicted_peak_us=forecast, control_limit_us=limit,
        matched_prediction_us=predicted, measured_on_trace_us=measured,
        timing_error_us=measured - predicted if matched else None,
        coverage_gap_us=actual - measured if matched else None,
        worst_error_frame=worst_error, largest_regression_frame=regression,
        frames=len(candidate), spills=after.spills, setup_us=after.setup_us, margin_us=after.margin_us,
        missing_frames=sorted(baseline.keys() - candidate.keys()),
        extra_frames=sorted(candidate.keys() - baseline.keys()),
        missing_predictions_on_device=sorted(predictions.keys() - candidate.keys()),
        windows=[dict(frame=f, baseline_us=baseline[f], predicted_us=predictions[f],
                      measured_us=candidate.get(f)) for f in sorted(predictions)],
        traced_frames=len(predictions), matched_traces=len(matched),
        false_safe=false_safe, false_safe_control=false_control,
        unsafe_on_trace=measured is not None and measured >= QUALIFICATION_LIMIT_US,
        false_alarm=actual < QUALIFICATION_LIMIT_US <= forecast, retrace_frames=sorted(retrace),
    )


def audit_predictions(baseline, candidate, baseline_hex, candidate_hex, predictions, *,
                      roster=None, objective=SearchDefaults.objective):
    """Screen a complete predicted layout against paired captures without authorizing promotion."""
    require_objective(objective)
    require(is_sha256(baseline_hex) and is_sha256(candidate_hex) and baseline_hex != candidate_hex,
            "expected two distinct HEX digests")
    if roster is None:
        roster = phantasm_playlist(str(ROOT))
    reference, control = verified_sweep(baseline, roster, baseline_hex)
    trial, observed = verified_sweep(candidate, roster, candidate_hex)
    require(reference["passed"], "baseline failed hardware qualification")

    def schedule(sweep):
        return {b["serial"]: [s["index"] for s in b["slots"]] for b in sweep["boards"]}

    require(schedule(reference) == schedule(trial), "board or slot schedule mismatch")
    traces, prediction_digest = _read_predictions(predictions, baseline_hex, candidate_hex, control)
    effects = {e: _effect_audit(e, control[e], observed[e], traces[e], objective) for e in roster}
    false_safe = [e for e in roster if effects[e]["false_safe"]]
    false_control = [e for e in roster if effects[e]["false_safe_control"]]
    missing = sum(len(r["missing_frames"]) for r in effects.values())
    extra = sum(len(r["extra_frames"]) for r in effects.values())
    matched = [r for r in effects.values() if r["target_gain_us"] is not None]
    errors = [abs(r["target_gain_us"] - r["predicted_target_gain_us"]) for r in matched]
    passed = not (false_safe or false_control or missing or extra or trial["dma_overruns"])
    report = dict(
        schema=1, objective=objective, baseline_hex=baseline_hex, candidate_hex=candidate_hex,
        predictions_sha256=prediction_digest, baseline=reference, candidate=trial,
        passed=passed, candidate_passed=trial["passed"], effects=effects,
        missing_frames=missing, extra_frames=extra, matched_targets=len(matched),
        correct_target_direction=sum(r["target_gain_us"] * r["predicted_target_gain_us"] > 0 for r in matched),
        mean_absolute_target_error_us=statistics.mean(errors) if errors else None,
        false_safe_effects=false_safe, false_safe_controls=false_control,
        false_alarm_effects=[e for e in roster if effects[e]["false_alarm"]],
        retrace_frames={e: r["retrace_frames"] for e, r in effects.items() if r["retrace_frames"]},
    )
    return dict(report, report_sha256=record_digest(report))


def main(argv=None):
    """Plan, validate or audit paired hardware measurements."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)
    prepare = commands.add_parser("prepare", help="Freeze a paired measurement plan")
    prepare.add_argument("plan", type=Path, help="Experiment plan JSON")
    prepare.add_argument("--model", type=Path, default=DEFAULT_MODEL,
                         help="Provisional model JSON (default %(default)s)")
    prepare.add_argument("--out", type=Path, required=True, help="New manifest JSON file")
    fit = commands.add_parser("fit", help="Fit refill costs and validate them on held-out images")
    fit.add_argument("manifest", type=Path, help="Frozen manifest JSON from prepare")
    fit.add_argument("evidence", type=Path, help="Measurement evidence JSON with relative log paths")
    fit.add_argument("--model", type=Path, default=DEFAULT_MODEL,
                     help="Provisional model JSON used by prepare (default %(default)s)")
    fit.add_argument("--out", type=Path, required=True, help="New model JSON file")
    audit = commands.add_parser("audit", help="Check frame predictions against an archived sweep pair")
    audit.add_argument("--baseline", type=Path, required=True, help="Baseline sweep directory")
    audit.add_argument("--candidate", type=Path, required=True, help="Candidate sweep directory")
    audit.add_argument("--baseline-hex", required=True, help="SHA-256 of the baseline HEX file")
    audit.add_argument("--candidate-hex", required=True, help="SHA-256 of the candidate HEX file")
    audit.add_argument("--predictions", type=Path, required=True, help="Frame timing predictions CSV")
    audit.add_argument("--objective", choices=sorted(OBJECTIVES), default=SearchDefaults.objective,
                       help="Search objective to evaluate (default %(default)s)")
    audit.add_argument("--out", "--output", type=Path, required=True, help="New audit report JSON file")
    args = parser.parse_args(argv)

    try:
        status = 0
        if args.command == "prepare":
            result = prepare_manifest(lc.read_json(args.plan), ModelRecord.from_dict(lc.read_json(args.model)))
        elif args.command == "audit":
            result = audit_predictions(args.baseline, args.candidate, args.baseline_hex,
                                       args.candidate_hex, args.predictions, objective=args.objective)
            status = int(not result["passed"])
        else:
            model = fit_model(lc.read_json(args.manifest), lc.read_json(args.evidence),
                              ModelRecord.from_dict(lc.read_json(args.model)), args.evidence.parent)
            result = model.to_dict()
            status = int(not model.calibrated)
        with args.out.open("x", encoding="utf-8") as stream:
            json.dump(result, stream, indent=2, sort_keys=True, allow_nan=False)
            stream.write("\n")
        return status
    except (LayoutError, ValueError, KeyError, AttributeError, TypeError, OSError,
            IndexError, OverflowError, csv.Error) as exc:
        parser.error(lc.error_message(exc))


if __name__ == "__main__":
    raise SystemExit(main())
