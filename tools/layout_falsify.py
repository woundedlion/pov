# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Held-out comparison of temporal ranking against baseline ranking strategies."""

from __future__ import annotations

from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field
import math
from typing import Any

from layout_model import QUALIFICATION_LIMIT_US

FALSIFICATION_STRATEGIES = ("temporal", "planner", "locality", "static_occupancy")


@dataclass(frozen=True)
class FalsificationLayout:
    """One candidate layout in a falsification pool with measured and predicted peaks."""

    layout_id: str
    worst_peak_us: float | None = None
    predicted_peak_us: float | None = None
    predicted_peaks_us: Mapping[str, float] = field(default_factory=dict)
    safe_gain: bool = False
    independently_qualified: bool = False
    allowance_violated: bool = False
    device_minutes: float = 0.0
    strategy_scores: Mapping[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        if not self.layout_id:
            raise ValueError("layout_id must be non-empty")
        if self.worst_peak_us is not None and (
            not math.isfinite(self.worst_peak_us) or self.worst_peak_us < 0
        ):
            raise ValueError("worst_peak_us must be finite and non-negative")
        if self.predicted_peak_us is not None and (
            not math.isfinite(self.predicted_peak_us) or self.predicted_peak_us < 0
        ):
            raise ValueError("predicted_peak_us must be finite and non-negative")
        for strat, pred in self.predicted_peaks_us.items():
            if not math.isfinite(pred) or pred < 0:
                raise ValueError(
                    f"predicted_peaks_us[{strat!r}] must be finite and non-negative"
                )
        if not math.isfinite(self.device_minutes) or self.device_minutes < 0:
            raise ValueError("device_minutes must be finite and non-negative")


@dataclass(frozen=True)
class FalsificationCase:
    """One layout-selection case tagged by layout family for held-out splits."""

    case_id: str
    family: str
    layouts: tuple[FalsificationLayout, ...]
    strategy_rankings: Mapping[str, tuple[str, ...]] = field(default_factory=dict)
    unknown_for: tuple[str, ...] = ()
    held_out: bool = True
    device_minutes_per_shortlisted: float = 0.0

    def __post_init__(self) -> None:
        if not self.case_id or not self.family:
            raise ValueError("case_id and family must be non-empty")
        if (
            not math.isfinite(self.device_minutes_per_shortlisted)
            or self.device_minutes_per_shortlisted < 0
        ):
            raise ValueError("device_minutes_per_shortlisted must be finite and non-negative")


@dataclass(frozen=True)
class StrategyFalsificationSummary:
    """Held-out shortlist performance, prediction error, and safety metrics."""

    safe_gains_shortlisted: int
    qualified_improvements: int
    harmful_recommendations: int
    worst_headroom_us: float | None
    unknown_cases: int
    missing_measurements: int
    device_minutes: float
    safe_gains_per_device_minute: float
    prediction_error_us: float | None = None


@dataclass(frozen=True)
class FalsificationReport:
    """Held-out comparison of temporal ranking against simpler baselines."""

    verdict: str
    summaries: Mapping[str, StrategyFalsificationSummary]
    best_baseline: str | None
    evaluated_cases: tuple[str, ...]
    held_out_families: tuple[str, ...]


def _ordered_case_layouts(
    case: FalsificationCase,
    strategy: str,
) -> list[FalsificationLayout] | None:
    if strategy in case.unknown_for:
        return None
    by_id = {layout.layout_id: layout for layout in case.layouts}
    if len(by_id) != len(case.layouts):
        raise ValueError(f"case {case.case_id!r} contains duplicate layout_id")
    if strategy in case.strategy_rankings:
        order = case.strategy_rankings[strategy]
        if not order:
            return None
        resolved: list[FalsificationLayout] = []
        for layout_id in order:
            if layout_id not in by_id:
                raise ValueError(
                    f"case {case.case_id!r} ranking for {strategy!r} names unknown {layout_id!r}"
                )
            resolved.append(by_id[layout_id])
        return resolved
    scored = [layout for layout in case.layouts if strategy in layout.strategy_scores]
    if not scored:
        return None
    scored.sort(key=lambda layout: (layout.strategy_scores[strategy], layout.layout_id))
    return scored


def evaluate_falsification(
    cases: Sequence[FalsificationCase],
    *,
    shortlist_size: int = 1,
    device_budget_minutes: float | None = None,
    held_out_families: Iterable[str] | None = None,
    strategies: Sequence[str] = FALSIFICATION_STRATEGIES,
) -> FalsificationReport:
    """Evaluate `"temporal"` against baselines at equal shortlist size and budget.

    The verdict is `"inconclusive"` when a baseline ranked no layouts in some
    case, or when the strategies picked different unmeasured layouts.
    """
    if shortlist_size <= 0:
        raise ValueError(f"shortlist_size must be positive, got {shortlist_size}")
    if device_budget_minutes is not None and (
        not math.isfinite(device_budget_minutes) or device_budget_minutes <= 0
    ):
        raise ValueError("device_budget_minutes must be finite and positive")
    strategy_tuple = tuple(dict.fromkeys(strategies))
    if "temporal" not in strategy_tuple or len(strategy_tuple) < 2:
        raise ValueError("strategies must include 'temporal' and at least one baseline")

    if held_out_families is not None:
        family_filter = set(held_out_families)
        active_cases = [case for case in cases if case.family in family_filter]
    else:
        active_cases = [case for case in cases if case.held_out]

    active_families = tuple(sorted({case.family for case in active_cases}))
    evaluated_ids = tuple(case.case_id for case in active_cases)

    summaries: dict[str, StrategyFalsificationSummary] = {}
    missing_signatures: dict[str, tuple[int, tuple[tuple[str, str], ...]]] = {}

    for strategy in strategy_tuple:
        safe_gains = 0
        qualified = 0
        harmful = 0
        headrooms: list[float] = []
        abs_errors: list[float] = []
        unknown_cases = 0
        missing_items: list[tuple[str, str]] = []
        spent_minutes = 0.0
        budget_exhausted = False

        for case in active_cases:
            ordered = _ordered_case_layouts(case, strategy)
            if ordered is None:
                unknown_cases += 1
                continue
            shortlist = ordered[:shortlist_size]
            for layout in shortlist:
                cost = (
                    layout.device_minutes
                    if layout.device_minutes > 0
                    else case.device_minutes_per_shortlisted
                )
                if (
                    device_budget_minutes is not None
                    and spent_minutes + cost > device_budget_minutes + 1e-12
                ):
                    budget_exhausted = True
                    break
                if layout.worst_peak_us is None:
                    missing_items.append((case.case_id, layout.layout_id))
                    continue
                spent_minutes += cost
                headroom = QUALIFICATION_LIMIT_US - layout.worst_peak_us
                headrooms.append(headroom)
                pred = layout.predicted_peaks_us.get(strategy, layout.predicted_peak_us)
                if pred is not None:
                    abs_errors.append(abs(pred - layout.worst_peak_us))
                is_harmful = (
                    layout.allowance_violated
                    or layout.worst_peak_us >= QUALIFICATION_LIMIT_US
                )
                if is_harmful:
                    harmful += 1
                else:
                    if layout.safe_gain:
                        safe_gains += 1
                    if layout.independently_qualified:
                        qualified += 1
            if budget_exhausted:
                break

        rate = safe_gains / spent_minutes if spent_minutes > 0 else 0.0
        missing_count = len(missing_items)
        missing_signatures[strategy] = (missing_count, tuple(missing_items))
        pred_error = (sum(abs_errors) / len(abs_errors)) if abs_errors else None
        summaries[strategy] = StrategyFalsificationSummary(
            safe_gains_shortlisted=safe_gains,
            qualified_improvements=qualified,
            harmful_recommendations=harmful,
            worst_headroom_us=min(headrooms) if headrooms else None,
            unknown_cases=unknown_cases,
            missing_measurements=missing_count,
            device_minutes=spent_minutes,
            safe_gains_per_device_minute=rate,
            prediction_error_us=pred_error,
        )

    baselines = [s for s in strategy_tuple if s != "temporal"]
    best_baseline = max(
        baselines,
        key=lambda name: (
            summaries[name].safe_gains_per_device_minute,
            -summaries[name].harmful_recommendations,
            summaries[name].qualified_improvements,
            summaries[name].worst_headroom_us
            if summaries[name].worst_headroom_us is not None
            else -math.inf,
        ),
    )

    unranked = any(summaries[name].unknown_cases for name in baselines)
    if unranked or len(set(missing_signatures.values())) > 1:
        verdict = "inconclusive"
    else:
        temporal = summaries["temporal"]
        max_baseline_rate = max(
            summaries[name].safe_gains_per_device_minute for name in baselines
        )
        min_baseline_harmful = min(
            summaries[name].harmful_recommendations for name in baselines
        )
        if (
            temporal.qualified_improvements >= 1
            and temporal.safe_gains_per_device_minute > max_baseline_rate
            and temporal.harmful_recommendations <= min_baseline_harmful
        ):
            verdict = "advance"
        else:
            verdict = "retain_manual"

    return FalsificationReport(
        verdict=verdict,
        summaries=summaries,
        best_baseline=best_baseline,
        evaluated_cases=evaluated_ids,
        held_out_families=active_families,
    )
