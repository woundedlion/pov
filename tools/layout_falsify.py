# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Held-out comparison of temporal ranking against baseline ranking strategies."""

from __future__ import annotations

from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field
import math
from typing import Any

from layout_model import QUALIFICATION_LIMIT_US
from layout_records import check_keys, require_nonnegative

FALSIFICATION_STRATEGIES = ("temporal", "planner", "locality", "static_occupancy")


@dataclass(frozen=True)
class FalsificationLayout:
    """One candidate layout in a falsification pool with measured and predicted peaks."""

    layout_id: str
    worst_peak_us: float | None
    predicted_peak_us: float | None
    safe_gain: bool
    independently_qualified: bool
    device_minutes: float
    #: Lowest score first unless the strategy supplies an explicit ranking.
    strategy_scores: Mapping[str, Any]
    predicted_peaks_us: Mapping[str, float] = field(default_factory=dict)
    allowance_violated: bool = False

    def __post_init__(self) -> None:
        if not self.layout_id:
            raise ValueError("layout_id must be non-empty")
        if self.worst_peak_us is not None:
            require_nonnegative(self.worst_peak_us, "worst_peak_us")
        if self.predicted_peak_us is not None:
            require_nonnegative(self.predicted_peak_us, "predicted_peak_us")
        for strat, pred in self.predicted_peaks_us.items():
            require_nonnegative(pred, f"predicted_peaks_us[{strat!r}]")
        require_nonnegative(self.device_minutes, "device_minutes")


@dataclass(frozen=True)
class FalsificationCase:
    """One layout-selection case tagged by layout family for held-out splits."""

    case_id: str
    family: str
    layouts: tuple[FalsificationLayout, ...]
    held_out: bool
    strategy_rankings: Mapping[str, tuple[str, ...]] = field(default_factory=dict)
    unknown_for: tuple[str, ...] = ()
    device_minutes_per_shortlisted: float = 0.0

    def __post_init__(self) -> None:
        if not self.case_id or not self.family:
            raise ValueError("case_id and family must be non-empty")
        require_nonnegative(self.device_minutes_per_shortlisted, "device_minutes_per_shortlisted")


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
    prediction_error_us: float | None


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
        if len(set(order)) != len(order):
            raise ValueError(f"case {case.case_id!r} ranking for {strategy!r} contains duplicate layout_id")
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

    The verdict is `"inconclusive"` when no case is held out, when a strategy
    ranked no layouts in some case, or when the strategies picked different
    unmeasured layouts. Each measured pick requires a positive device cost
    from the layout or its case.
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
    known = {*FALSIFICATION_STRATEGIES, *strategy_tuple}
    for case in cases:
        named = {*case.unknown_for, *case.strategy_rankings}
        for layout in case.layouts:
            named.update(layout.strategy_scores, layout.predicted_peaks_us)
        check_keys(named, known, f"strategies in case {case.case_id!r}")

    if held_out_families is not None:
        family_filter = set(held_out_families)
        active_cases = [case for case in cases if case.family in family_filter]
    else:
        active_cases = [case for case in cases if case.held_out]

    active_families = tuple(sorted({case.family for case in active_cases}))
    evaluated_ids = tuple(case.case_id for case in active_cases)

    summaries: dict[str, StrategyFalsificationSummary] = {}
    missing_layouts: dict[str, frozenset[tuple[str, str]]] = {}

    for strategy in strategy_tuple:
        safe_gains = 0
        qualified = 0
        harmful = 0
        headrooms: list[float] = []
        abs_errors: list[float] = []
        shortlists = [
            (case, ordered[:shortlist_size])
            for case in active_cases
            if (ordered := _ordered_case_layouts(case, strategy)) is not None
        ]
        unknown_cases = len(active_cases) - len(shortlists)
        missing_items: list[tuple[str, str]] = []
        spent_minutes = 0.0
        budget_exhausted = False

        for case, shortlist in shortlists:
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
                if cost <= 0:
                    raise ValueError(
                        f"case {case.case_id!r} layout {layout.layout_id!r} requires a positive device cost"
                    )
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
        missing_layouts[strategy] = frozenset(missing_items)
        pred_error = (sum(abs_errors) / len(abs_errors)) if abs_errors else None
        summaries[strategy] = StrategyFalsificationSummary(
            safe_gains_shortlisted=safe_gains,
            qualified_improvements=qualified,
            harmful_recommendations=harmful,
            worst_headroom_us=min(headrooms) if headrooms else None,
            unknown_cases=unknown_cases,
            missing_measurements=len(missing_items),
            device_minutes=spent_minutes,
            safe_gains_per_device_minute=rate,
            prediction_error_us=pred_error,
        )

    unranked = any(summary.unknown_cases for summary in summaries.values())
    if not active_cases or unranked or len(set(missing_layouts.values())) > 1:
        verdict = "inconclusive"
        best_baseline = None
    else:
        temporal = summaries["temporal"]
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
        max_baseline_rate = summaries[best_baseline].safe_gains_per_device_minute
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
