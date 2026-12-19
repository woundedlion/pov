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
"""

from __future__ import annotations

import argparse
from collections import defaultdict
from dataclasses import replace
import hashlib
import json
import math
from pathlib import Path
import re

from layout_model import (
    OBJECTIVES, QUALIFICATION_LIMIT_US, default_allowance_us, identify_replacement_policy_abac,
)
from layout_qualify import parse_hardware_capture, slice_interval
from layout_records import ModelRecord, record_digest
from qualify_phantasm import require

FIT_VERSION = 1
DEFAULT_MODEL = Path(__file__).with_name("phantasm_icache_model.json")
EMPTY_DIGEST = hashlib.sha256(b"").hexdigest()
HASHES = ("control_flow_sha256", "output_sha256")


def is_sha256(value):
    """Check canonical SHA-256 spelling."""
    return isinstance(value, str) and bool(re.fullmatch("[0-9a-f]{64}", value))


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
    require(plan["objective"] in OBJECTIVES, "unknown objective")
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
        provisional = ModelRecord.from_dict(json.loads(DEFAULT_MODEL.read_text(encoding="utf-8")))
    require(not provisional.calibrated and provisional.upper_refill_cost_us() > 0,
            "supply provisional refill costs")
    require("fit_version" not in (provisional.calibration_report or {}),
            "start from the frozen provisional model")
    images = validate_split(plan)
    require(bool(re.fullmatch("[0-9a-f]{40}", plan["source_sha"])), "invalid source revision")
    require(plan["workloads"] and plan["roster"], "missing calibration workloads")
    design = []
    contexts = defaultdict(list)
    for name, w in plan["workloads"].items():
        require(name and w["frames"] and type(w["slot"]) is int
                and 0 <= w["slot"] < len(plan["roster"]), "invalid workload slot or frames")
        require(w["predecessor"] == "boot" or w["predecessor"] in plan["roster"],
                "a specific predecessor is required")
        require(type(w["segment"]) is int and w["segment"] >= 0 and type(w["rpm"]) is int
                and w["rpm"] > 0 and isinstance(w["mode"], str) and w["mode"], "invalid context")
        contexts[w["segment"], w["rpm"], w["mode"]].append(name)
        first, last = w.get("frame_range", [2, None])
        require(type(first) is int and first >= 2 and (last is None or type(last) is int and last >= first),
                "invalid live frame range")
        for cost in (w["last_qualified_us"], w["fixed_baseline_us"]):
            require(finite(cost) and cost > 0, "missing control peak")
        for control, allowance in w.get("allowances_us", {}).items():
            require(control in ("reference", "last_qualified", "fixed_baseline")
                    and finite(allowance) and allowance >= 0, "invalid control allowance")
        for key, frame in w["frames"].items():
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
    require(run.complete and run.dma_overruns == 0, "incomplete capture or DMA overrun")
    observations = {}
    for name in item["workloads"]:
        w = plan["workloads"][name]
        slots = [s for s in run.slots if s.slot_index == w["slot"]
                 and s.observed_predecessor == w["predecessor"] and s.segment == w["segment"]
                 and s.rpm == w["rpm"] and s.mode == w["mode"]]
        require(len(slots) == 1 and slots[0].margin_us > 0 and slots[0].spills == 0,
                "wrong predecessor/context, setup overflow or spill")
        observed = slice_interval(slots[0], tuple(w.get("frame_range", [2, None])))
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


def percentile(values, p):
    """Return a nearest-rank percentile."""
    return sorted(values)[math.ceil(p * len(values)) - 1]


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
    return min(peak + w.get("allowances_us", {}).get(key, default_allowance_us(peak, objective=objective))
               for key, peak in controls.items())


def metrics(rows, margin, variation):
    """Summarize paired peak errors and falsified admission decisions."""
    errors = [r["actual"] - r["predicted"] for r in rows]
    absolute = list(map(abs, errors))
    baseline = [abs(r["actual"] - r["provisional"]) for r in rows]
    false_control = sum(r["predicted"] <= r["limit"] < r["actual"] for r in rows)
    false_live = sum(r["predicted"] < QUALIFICATION_LIMIT_US <= r["actual"]
                     and QUALIFICATION_LIMIT_US - r["predicted"] >= margin for r in rows)
    false_gain = sum(r["predicted"] < r["anchor"] and r["actual"] > r["anchor"] + variation
                     for r in rows)
    return dict(samples=len(rows), signed_mean_us=sum(errors)/len(errors),
                absolute_p50_us=percentile(absolute, .5), absolute_p95_us=percentile(absolute, .95),
                absolute_max_us=max(absolute), provisional_p95_us=percentile(baseline, .95),
                false_safe_controls=false_control, false_safe_live=false_live,
                gain_sign_errors=false_gain, repeatability_p95_us=variation)


def safe(stats):
    """Check all held-out falsification counters."""
    return all(stats[k] == 0 for k in ("false_safe_controls", "false_safe_live", "gain_sign_errors"))


def fit_model(manifest, evidence, provisional, base=Path(".")):
    """Validate raw captures and return a calibrated model or a provisional quarantine."""
    plan = manifest["plan"]
    require(prepare_manifest(plan, provisional) == manifest
            and manifest["manifest_sha256"] == evidence["manifest_sha256"], "manifest drift")
    micro = provisional.calibration_report or {}
    require(micro.get("f_cpu_hz", plan["f_cpu_hz"]) == plan["f_cpu_hz"], "microbenchmark clock changed")
    periods = evidence["abac_refills_per_period"]
    require(set(periods) == set(plan["boards"]) and all(finite(v) for v in periods.values()),
            "missing ABAC measurement")
    policies = {s: identify_replacement_policy_abac(v, tolerance=.1) for s, v in periods.items()}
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
        partition.append(dict(name=name, board=board, actual=candidate.peak_us, anchor=anchor.peak_us,
                              predicted=predicted, provisional=baseline,
                              limit=control_limit(w, anchor.peak_us, plan["objective"])))
    diffs = defaultdict(list)
    for (name, board, layout), group in repeats.items():
        diffs[name, board].extend(abs(a-b) for a, b in zip(group, group[1:]))
    variation = percentile([d for group in diffs.values() for d in group], .95)
    risk = percentile([max(0, r["actual"] - r["predicted"]) for r in results], .95)
    margin = max(risk, variation)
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
                  excluded_captures=0, pair_count=len(manifest["schedule"]),
                  training_gain_sign_errors=len(harmful),
                  held_out_by_board=boards, held_out_by_workload=workloads,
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
        n = len(report["held_out"]) * report["pairs"]
        minimum = (len(report["training"]) + len(report["held_out"])) * report["pairs"] * len(boards)
        margin = report["proposed_margin_us"]
        return (
            report["report_sha256"] == record_digest({k: v for k, v in report.items() if k != "report_sha256"})
            and all(is_sha256(report[k]) for k in ("manifest_sha256", "evidence_sha256", "provisional_sha256"))
            and report["policy"] == model.replacement_policy
            and set(report["policies"]) == set(stats) == set(report["held_out_by_workload"]) == boards
            and set(report["policies"].values()) == {model.replacement_policy}
            and report["coefficients_us"] == [model.sequential_refill_cost_us[0],
                                              model.nonsequential_refill_cost_us[0]]
            and report["pair_count"] >= minimum
            and report["training_gain_sign_errors"] == 0
            and len(evidence_digests(model)) == 6 * report["pair_count"]
            and finite(margin) and margin >= max(0, report["repeatability_p95_us"],
                                                  report["positive_error_p95_us"])
            and not report["quarantined_workloads"]
            and all(s["samples"] >= n and safe(s) and s["absolute_p95_us"] < s["provisional_p95_us"]
                    for s in stats.values())
            and all(group and all(safe(s) and s["samples"] >= n for s in group.values())
                    for group in report["held_out_by_workload"].values())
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


def main(argv=None):
    """Prepare a capture schedule or validate a paired experiment."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)
    prepare = commands.add_parser("prepare")
    prepare.add_argument("plan", type=Path)
    prepare.add_argument("--model", type=Path, default=DEFAULT_MODEL)
    prepare.add_argument("--out", type=Path, required=True)
    fit = commands.add_parser("fit")
    fit.add_argument("manifest", type=Path)
    fit.add_argument("evidence", type=Path)
    fit.add_argument("--model", type=Path, default=DEFAULT_MODEL)
    fit.add_argument("--out", type=Path, required=True)
    args = parser.parse_args(argv)

    def read(path):
        return json.loads(path.read_text(encoding="utf-8"))

    try:
        status = 0
        if args.command == "prepare":
            result = prepare_manifest(read(args.plan), ModelRecord.from_dict(read(args.model)))
        else:
            model = fit_model(read(args.manifest), read(args.evidence), ModelRecord.from_dict(read(args.model)),
                              args.evidence.parent)
            result = model.to_dict()
            status = int(not model.calibrated)
        with args.out.open("x", encoding="utf-8") as stream:
            json.dump(result, stream, indent=2, sort_keys=True, allow_nan=False)
            stream.write("\n")
        return status
    except (ValueError, KeyError, AttributeError, TypeError, OSError, IndexError, OverflowError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    raise SystemExit(main())
