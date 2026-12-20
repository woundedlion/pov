# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Fixed-mapping refill opportunity and headroom versus worst-margin trade-offs."""

from __future__ import annotations

import math
from typing import Any

import layout_model as lm
import layout_records as lr


def opportunity(
    evaluation: lm.WorkloadEvaluation,
    untraced_anchor_peak_us: float | None,
    model: lr.ModelRecord,
) -> dict[str, Any]:
    """Estimate the extra peak reduction if each window reached its own physical OPT."""
    rate = model.upper_refill_cost_us()
    gaps = evaluation.window_refill_gaps
    peaks = evaluation.frame_predictions_us
    if not gaps or len(peaks) != len(gaps) or any(not math.isfinite(p) for p in peaks):
        raise ValueError("each traced window needs an exact gap and finite peak")
    anchors = [] if untraced_anchor_peak_us is None else [untraced_anchor_peak_us]
    if anchors and (not math.isfinite(anchors[0]) or anchors[0] < 0):
        raise ValueError("invalid untraced peak")
    deltas = evaluation.window_deltas
    if deltas and len(deltas) != len(peaks):
        raise ValueError("each targeted window needs a measured anchor")
    indices = lm.peak_indices([d.anchor_us for d in deltas]) if deltas else range(len(peaks))
    peak = max(peaks[i] for i in indices)
    traced = max(peaks)
    conservative = max((*peaks, *anchors))
    if peak != evaluation.predicted_peak_u_us:
        raise ValueError("peak does not match targeted windows")
    estimates = [p - rate * gap for p, gap in zip(peaks, gaps, strict=True)]
    return {
        "peak_us": peak,
        "target_frames": [deltas[i].frame for i in indices] if deltas else [],
        "target_gain_us": max(d.anchor_us for d in deltas) - peak if deltas else None,
        "traced_peak_us": traced,
        "aggregate_gap_refills": sum(gaps),
        "window_gap_refills": list(gaps),
        "screening_rate_us": rate,
        "aggregate_screening_us": rate * sum(gaps),
        "optimistic_peak_opportunity_us": max(0.0, peak - max(estimates[i] for i in indices)),
        "conservative_peak_us": conservative,
        "conservative_peak_opportunity_us": max(0.0, conservative - max((*estimates, *anchors))),
        "untraced_anchor_peak_us": untraced_anchor_peak_us,
    }


def frontier_report(
    ranking: lm.RankingReport, *, minimum_margin_us: float | None = None
) -> dict[str, Any]:
    """Sweep a single unconstrained pool and retain one witness per nondominated pair."""
    if minimum_margin_us is not None and (
        not math.isfinite(minimum_margin_us) or minimum_margin_us < 0
    ):
        raise ValueError("minimum_margin_us must be finite and non-negative")
    if any(not entry.meets_margin for entry in ranking.ranked):
        raise ValueError("frontier requires the unconstrained ranking")
    objective = "headroom_value" if ranking.mode == "headroom_value" else "max_min"
    pool = [
        entry for entry in ranking.ranked
        if entry.admissible and not entry.held_for_direct_measurement
        and entry.worst_margin_us is not None
    ]
    thresholds = [None, 25.0, 50.0, 100.0, 150.0]
    if minimum_margin_us not in thresholds:
        thresholds.append(minimum_margin_us)
    sweep = []
    for threshold in thresholds:
        feasible = [
            item.candidate_id for item in pool
            if threshold is None or item.worst_margin_us >= threshold
        ]
        sweep.append({
            "minimum_margin_us": threshold,
            "feasible": feasible,
            "empty_tested_pool": not feasible,
            "winner": feasible[0] if feasible else None,
        })

    points = []
    best_margin = -math.inf
    for item in sorted(pool, key=lambda row: (*row.objective_pair(objective), row.worst_margin_us),
                       reverse=True):
        if item.worst_margin_us <= best_margin:
            continue
        best_margin = item.worst_margin_us
        primary, secondary = item.objective_pair(objective)
        points.append({
            "candidate_id": item.candidate_id,
            "objective": primary,
            "secondary": secondary,
            "worst_margin_us": best_margin,
            "limiting_workload": item.limiting_workload,
            "limiting_assumption": item.limiting_assumption,
        })
    chosen = next(row for row in sweep if row["minimum_margin_us"] == minimum_margin_us)
    safest = points[-1] if points else None
    return {
        "schema": 1,
        "objective": objective,
        "minimum_margin_us": minimum_margin_us,
        "points": points,
        "sweep": sweep,
        "winner": chosen["winner"],
        "empty_tested_pool": chosen["empty_tested_pool"],
        "limiting_workload": safest["limiting_workload"] if safest else None,
        "held_candidates": list(ranking.held_candidates),
    }
