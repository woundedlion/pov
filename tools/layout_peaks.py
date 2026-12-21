# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Forecast peak variation when the traced placement stays fixed."""

from collections import defaultdict
from statistics import mean, median

import layout_features as features
import layout_model as lm


def _peaks(slots, control, selectors):
    signature = features.projected(selectors, control["placement"])
    by_image = defaultdict(list)
    matched = ("compatibility", "slot_index", "segment", "rpm", "mode", "serial", "predecessor")
    for slot in slots:
        if slot["kind"] != "full" or any(slot[k] != control[k] for k in matched):
            continue
        if slot["frames"].keys() != control["frames"].keys():
            continue
        try:
            placement = features.projected(selectors, slot["placement"])
        except ValueError:
            continue
        if placement == signature:
            by_image[slot["hex"]].append(max(slot["frames"].values()))
    return by_image


def _forecast(peak, images):
    # Repeated captures of one HEX count as one placement observation.
    centers = [median(peaks) for peaks in images.values()]
    high = max(max(peaks) for peaks in images.values())
    low = min(min(peaks) for peaks in images.values())
    allowance = lm.default_allowance_us(peak)
    reasons = []
    if high - peak > allowance:
        reasons.append("allowance")
    if high >= lm.QUALIFICATION_LIMIT_US:
        reasons.append("deadline")
    if len(images) == 1 and allowance == lm.default_allowance_us(lm.QUALIFICATION_LIMIT_US):
        reasons.append("single_image")
    return dict(control_us=peak, images=len(images), captures=sum(map(len, images.values())),
                predicted_us=median(centers), observed_low_us=low, observed_high_us=high,
                allowance_us=allowance, recheck=reasons)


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
