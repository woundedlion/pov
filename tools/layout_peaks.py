# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Estimate stationary peak variation and plan matched hardware repeats."""

from collections import defaultdict
from math import comb
from statistics import mean, median

from layout_capture import ran_clean
import layout_features as features
import layout_model as lm
from layout_records import peak_frames


SLOT_KEYS = ("slot_index", "segment", "rpm", "mode")
WORKLOAD_KEYS = ("compatibility", *SLOT_KEYS)
_CONDITIONS = (*WORKLOAD_KEYS, "serial", "predecessor", "kind")


def _context(slot):
    return tuple(slot[k] for k in _CONDITIONS) + (frozenset(slot["frames"]),)


def _mad(values):
    if len(values) < 2:
        return None
    center = median(values)
    return median(abs(y - center) for y in values)


def _peaks(slots, control, selectors):
    signature = features.projected(selectors, control["placement"])
    by_image = defaultdict(list)
    context = _context(control)
    for slot in slots:
        if slot["kind"] != "full" or _context(slot) != context:
            continue
        try:
            placement = features.projected(selectors, slot["placement"])
        except ValueError:
            continue
        if placement == signature:
            by_image[slot["hex"]].append(max(slot["frames"].values()))
    return by_image


def _forecast(peak, images):
    # Each image contributes one center regardless of repeat count.
    centers = [median(peaks) for peaks in images.values()]
    within = [_mad(peaks) for peaks in images.values() if len(peaks) > 1]
    high = max(max(peaks) for peaks in images.values())
    low = min(min(peaks) for peaks in images.values())
    allowance = lm.default_allowance_us(peak)
    reasons = []
    if high - peak > allowance:
        reasons.append("allowance")
    if high >= lm.QUALIFICATION_LIMIT_US:
        reasons.append("deadline")
    if len(images) == 1 and allowance == lm.MIN_ALLOWANCE_US:
        reasons.append("single_image")
    return dict(control_us=peak, images=len(images), captures=sum(map(len, images.values())),
                predicted_us=median(centers), observed_low_us=low, observed_high_us=high,
                allowance_us=allowance, recheck=reasons, peak_mad_us=_mad(centers),
                repeat_mad_us=median(within) if within else None,
                median_ci95_us=_median_interval(centers))


def _metrics(rows):
    return dict(images=len({r["hex"] for r in rows}), effects=len({r["effect"] for r in rows}),
                comparisons=len(rows),
                control_mae_us=mean(abs(r["actual_us"] - r["control_us"]) for r in rows) if rows else None,
                predicted_mae_us=mean(abs(r["actual_us"] - r["predicted_us"]) for r in rows) if rows else None)


def estimate(captures, controls, metas, holdout=()):
    """Separate full-sweep peak risk from gains attributable to a proposed move."""
    excluded = set(holdout)
    groups = defaultdict(list)
    for slot in captures:
        groups[slot["effect"]].append(slot)
    forecasts, folds, audits = {}, [], []
    for effect, control in controls.items():
        baseline = control["hex"]
        peak = max(control["frames"].values())
        by_image = _peaks(groups[effect], control, metas[effect].selectors)
        by_image.setdefault(baseline, [peak])
        train = {h: peaks for h, peaks in by_image.items() if h == baseline or h not in excluded}
        forecasts[effect] = _forecast(peak, train)
        for digest, peaks in by_image.items():
            if digest == baseline:
                continue
            others = {h: ys for h, ys in train.items() if h != digest}
            prediction = _forecast(peak, others)
            row = dict(effect=effect, hex=digest, actual_us=median(peaks), **prediction)
            (audits if digest in excluded else folds).append(row)
    return dict(forecasts=forecasts, leave_one_image_out=_metrics(folds),
                held_out=_metrics(audits), observed=audits)


def rechecks(forecasts, affected):
    """Identify unchanged projections with prior violations or sparse tight-margin evidence."""
    return {e: row for e, row in forecasts.items() if e not in affected and row["recheck"]}


def covered(meta, frames):
    """Whether the trace has a window for each of `frames`."""
    return frames <= {w.frame for w in meta.windows}


def compare_slot(base, slot):
    """Compare a slot's peak and target frames with its control.

    `matched` requires equal slot conditions and every target frame. The target
    delta is None without it.
    """
    before, after = max(base["frames"].values()), max(slot["frames"].values())
    goal = peak_frames(base["frames"])
    allowance = lm.default_allowance_us(before)
    matched = goal <= slot["frames"].keys() and all(base[k] == slot[k] for k in SLOT_KEYS)
    return dict(matched=matched, peak_delta_us=after - before, observed_peak_us=after,
                target_delta_us=max(slot["frames"][f] for f in goal) - before if matched else None,
                allowance_us=allowance, safe=healthy(slot) and after <= before + allowance)


def healthy(slot):
    overruns = slot["dma_overruns"] + slot["board_dma_overruns"]
    return (ran_clean(slot["margin_us"], slot["spills"], overruns)
            and max(slot["frames"].values()) < lm.QUALIFICATION_LIMIT_US)


def _median_interval(values):
    """Distribution-free 95% median interval for independent observations."""
    ordered = sorted(values)
    size = len(ordered)
    tail = 0
    interval = None
    for i in range(size // 2):
        tail += comb(size, i)
        # Allocate 1/40 of the binomial mass to each tail.
        if 40 * tail > 2 ** size:
            break
        interval = [ordered[i], ordered[-i - 1]]
    return interval


def _pair(before, after, allowance, goal):
    peak = max(before["frames"].values())
    delta = max(after["frames"].values()) - peak
    limit = min(allowance, lm.default_allowance_us(peak))
    has_goal = goal <= before["frames"].keys()
    return dict(control_log=before["log_sha256"], trial_log=after["log_sha256"],
                healthy=healthy(before) and healthy(after),
                delta_us=delta, allowance_us=limit, within_allowance=delta <= limit,
                target_delta_us=(max(after["frames"][f] for f in goal)
                                 - max(before["frames"][f] for f in goal)) if has_goal else None)


def _context_report(control, trials, matched, forecast, min_pairs):
    sample = trials[0]
    peak = max(control["frames"].values())
    allowance = lm.default_allowance_us(peak)
    goal = peak_frames(control["frames"])
    pairs = [_pair(matched[s["log_sha256"]], s, allowance, goal)
             for s in trials if s["log_sha256"] in matched]
    deltas = [p["delta_us"] for p in pairs]
    peaks = [max(s["frames"].values()) for s in trials]
    worst = max(peaks)
    repeated = _mad(peaks)
    history = None
    if _context(sample) == _context(control):
        observed = [forecast.get(k) for k in ("peak_mad_us", "repeat_mad_us")]
        history = max((v for v in observed if v is not None), default=None)
    spread = max(history or 0, repeated or 0)
    # The band schedules repeats and flags near misses for review.
    # Hard limits use unadjusted measurements.
    band = max(lm.MIN_ALLOWANCE_US / 2, 2 * spread)
    reasons = []
    if worst - peak > allowance:
        reasons.append("allowance")
    elif worst - peak >= allowance - band:
        reasons.append("near_allowance")
    near_deadline = worst >= lm.QUALIFICATION_LIMIT_US - band
    if near_deadline:
        reasons.append("deadline" if worst >= lm.QUALIFICATION_LIMIT_US else "near_deadline")
    if not goal <= sample["frames"].keys():
        reasons.append("missing_target")
    if any(not p["within_allowance"] for p in pairs):
        reasons.append("paired_allowance")
    unsafe = (not healthy(control) or any(not healthy(s) for s in trials)
              or any(not p["healthy"] for p in pairs))
    if unsafe:
        reasons.append("unsafe")
    borderline = allowance - band <= worst - peak <= allowance + 2 * band
    remaining = 0
    if not unsafe and (borderline or near_deadline):
        remaining = max(0, min_pairs - len(pairs))
    context = {k: sample[k] for k in _CONDITIONS}
    context.update(port=sample.get("port"), first_frame=min(sample["frames"]), last_frame=max(sample["frames"]))
    return dict(context=context, reasons=reasons, remaining=remaining, matched_pairs=len(pairs),
                trial_logs=[s["log_sha256"] for s in trials],
                pairs=pairs, worst_peak_us=worst, control_peak_us=peak, allowance_us=allowance,
                band_us=band, trial_mad_us=repeated, forecast_mad_us=history,
                median_delta_us=median(deltas) if deltas else None,
                delta_mad_us=_mad(deltas), median_ci95_us=_median_interval(deltas))


def _matched_controls(samples, controls, baseline, candidate_hex, pairs):
    reserved = {s["log_sha256"] for s in controls.values()}
    matched = defaultdict(dict)
    for a, b in pairs:
        if a == b or a in reserved or b in reserved:
            raise ValueError("repeat requires fresh logs for both images")
        reserved.update((a, b))
        if a not in samples or b not in samples or samples[a].keys() != samples[b].keys():
            raise ValueError("unknown or unmatched repeat logs")
        for effect, before in samples[a].items():
            after = samples[b][effect]
            if (before["hex"] != baseline or after["hex"] != candidate_hex
                    or _context(before) != _context(after)):
                raise ValueError(f"{effect}: incompatible repeat pair or incorrect image order")
            matched[effect][b] = before
    return matched


def repeat_plan(captures, controls, candidate_hex, *, min_pairs=3, forecasts=None, pairs=()):
    """Schedule alternating repeats and audit explicit (control, trial) log SHA-256 pairs.

    Focused runs screen against the reference peak. Each pair must cover identical
    frames in the same context. A repeat cannot waive an original violation.
    """
    if type(min_pairs) is not int or min_pairs < 1:
        raise ValueError("min_pairs must be a positive integer")
    images = {s["hex"] for s in controls.values()}
    if len(images) != 1:
        raise ValueError("expected one control image")
    baseline = images.pop()
    if baseline == candidate_hex:
        raise ValueError("two distinct images required")
    samples = defaultdict(dict)
    for slot in captures:
        if slot["effect"] in controls and slot["hex"] in (baseline, candidate_hex):
            samples[slot["log_sha256"]][slot["effect"]] = slot
    matched = _matched_controls(samples, controls, baseline, candidate_hex, pairs)
    groups = defaultdict(lambda: defaultdict(list))
    for slots in samples.values():
        for effect, slot in slots.items():
            if slot["hex"] != candidate_hex:
                continue
            if any(slot[k] != controls[effect][k] for k in WORKLOAD_KEYS):
                raise ValueError(f"{effect}: incompatible trial")
            groups[effect][_context(slot)].append(slot)
    if not groups:
        raise ValueError("no compatible trial slots")
    effects, jobs = {}, []
    for effect, contexts in groups.items():
        reports = []
        for trials in contexts.values():
            report = _context_report(controls[effect], trials, matched[effect],
                                     (forecasts or {}).get(effect, {}), min_pairs)
            reports.append(report)
            for i in range(report["remaining"]):
                index = i + report["matched_pairs"]
                order = [baseline, candidate_hex]
                jobs.append(dict(effect=effect, **report["context"], pair=index + 1,
                                 order=order[::-1] if index % 2 else order))
        effects[effect] = dict(contexts=reports, requires_review=any(r["reasons"] for r in reports))
    return dict(baseline_hex=baseline, candidate_hex=candidate_hex, requires_qualification=True,
                effects=effects, jobs=jobs)
