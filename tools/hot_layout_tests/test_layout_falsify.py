# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Contracts for the held-out comparison of ranking strategies."""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path
import sys
import unittest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))

import layout_falsify as lf  # noqa: E402


class FalsificationEvaluationTests(unittest.TestCase):
    def _build_case(
        self,
        case_id: str,
        family: str,
        *,
        held_out: bool = True,
        unmeasured_bad: bool = False,
    ) -> lf.FalsificationCase:
        win = lf.FalsificationLayout(
            layout_id="win",
            worst_peak_us=54_600.0,
            predicted_peak_us=54_850.0,
            safe_gain=True,
            independently_qualified=True,
            device_minutes=5.0,
            strategy_scores={"temporal": 0, "planner": 2, "locality": 2, "static_occupancy": 3},
        )
        masked_regression = lf.FalsificationLayout(
            layout_id="masked_regression",
            worst_peak_us=59_000.0,
            predicted_peak_us=56_000.0,
            safe_gain=True,
            independently_qualified=False,
            allowance_violated=True,
            device_minutes=5.0,
            strategy_scores={"temporal": 3, "planner": 3, "locality": 0, "static_occupancy": 1},
        )
        exact_limit = lf.FalsificationLayout(
            layout_id="exact_60ms",
            worst_peak_us=None if unmeasured_bad else 60_000.0,
            predicted_peak_us=58_000.0,
            safe_gain=False,
            independently_qualified=False,
            device_minutes=5.0,
            strategy_scores={"temporal": 2, "planner": 1, "locality": 1, "static_occupancy": 0},
        )
        neutral = lf.FalsificationLayout(
            layout_id="neutral",
            worst_peak_us=58_000.0,
            predicted_peak_us=57_900.0,
            safe_gain=False,
            independently_qualified=False,
            device_minutes=5.0,
            strategy_scores={"temporal": 1, "planner": 0, "locality": 3, "static_occupancy": 2},
        )
        return lf.FalsificationCase(
            case_id=case_id,
            family=family,
            layouts=(win, masked_regression, exact_limit, neutral),
            held_out=held_out,
        )

    def test_held_out_advancement_reports_prediction_error_and_flags_harmful_picks(self) -> None:
        dev_case = self._build_case("dev_forkfest", "forkfest_writer", held_out=False)
        held_out_case = self._build_case("heldout_ashcloud", "ashcloud_sampler", held_out=True)

        report = lf.evaluate_falsification(
            [dev_case, held_out_case],
            shortlist_size=1,
            device_budget_minutes=10.0,
        )
        self.assertEqual(report.verdict, "advance")
        self.assertEqual(report.best_baseline, "planner")
        self.assertEqual(report.evaluated_cases, ("heldout_ashcloud",))
        self.assertEqual(report.held_out_families, ("ashcloud_sampler",))

        temporal = report.summaries["temporal"]
        self.assertEqual(temporal.safe_gains_shortlisted, 1)
        self.assertEqual(temporal.qualified_improvements, 1)
        self.assertEqual(temporal.harmful_recommendations, 0)
        self.assertAlmostEqual(temporal.worst_headroom_us, 5_400.0)
        self.assertAlmostEqual(temporal.safe_gains_per_device_minute, 0.2)
        self.assertAlmostEqual(temporal.prediction_error_us, 250.0)

        self.assertEqual(report.summaries["locality"].harmful_recommendations, 1)
        self.assertEqual(report.summaries["static_occupancy"].harmful_recommendations, 1)
        self.assertAlmostEqual(report.summaries["static_occupancy"].worst_headroom_us, 0.0)

        dev_only = lf.evaluate_falsification([dev_case], shortlist_size=1)
        self.assertEqual(dev_only.verdict, "inconclusive")
        self.assertIsNone(dev_only.best_baseline)

    def test_higher_gain_rate_requires_qualification_and_no_extra_harm(self) -> None:
        case = self._build_case("heldout", "ashcloud_sampler")
        win, regression, _, neutral = case.layouts
        for qualified, picks in ((True, ("win", "masked_regression")), (False, ("win",))):
            with self.subTest(qualified=qualified, picks=picks):
                ranked = replace(case, layouts=(replace(win, independently_qualified=qualified),
                                                regression, neutral),
                                 strategy_rankings={"temporal": picks, "planner": ("neutral",)})
                report = lf.evaluate_falsification([ranked], strategies=("temporal", "planner"),
                                                   shortlist_size=2)
                self.assertGreater(report.summaries["temporal"].safe_gains_per_device_minute,
                                   report.summaries["planner"].safe_gains_per_device_minute)
                self.assertEqual(report.verdict, "retain_manual")

    def test_explicit_families_override_held_out_flags(self) -> None:
        cases = [
            self._build_case("dev_forkfest", "forkfest_writer", held_out=False),
            self._build_case("heldout_ashcloud", "ashcloud_sampler"),
        ]
        report = lf.evaluate_falsification(cases, held_out_families=["forkfest_writer"])
        self.assertEqual(report.evaluated_cases, ("dev_forkfest",))

    def test_measured_shortlists_require_layout_or_case_costs(self) -> None:
        case = self._build_case("heldout", "ashcloud_sampler")
        case = replace(case, layouts=tuple(replace(layout, device_minutes=0.0) for layout in case.layouts))
        with self.assertRaisesRegex(ValueError, "case 'heldout' layout 'win'.*positive"):
            lf.evaluate_falsification([case])

        report = lf.evaluate_falsification([replace(case, device_minutes_per_shortlisted=5.0)])
        self.assertEqual(report.verdict, "advance")
        self.assertEqual(report.summaries["temporal"].device_minutes, 5.0)

    def test_one_missing_cost_cannot_bypass_the_device_budget(self) -> None:
        case = self._build_case("heldout", "ashcloud_sampler")
        win, _, _, neutral = case.layouts
        case = replace(case, layouts=(win, replace(neutral, device_minutes=0.0)))
        with self.assertRaisesRegex(ValueError, "case 'heldout' layout 'neutral'.*positive"):
            lf.evaluate_falsification([case], shortlist_size=2, device_budget_minutes=5.0)

    def test_layout_beyond_the_device_budget_is_not_credited(self) -> None:
        case = replace(self._build_case("heldout", "ashcloud_sampler"),
                       strategy_rankings={"planner": ("neutral", "win"), "locality": ("neutral", "exact_60ms")})
        for budget, minutes, gains, harmful in ((5.0, 5.0, 0, 0), (10.0, 10.0, 1, 1)):
            with self.subTest(budget=budget):
                report = lf.evaluate_falsification([case], shortlist_size=2, device_budget_minutes=budget)
                self.assertEqual({s.device_minutes for s in report.summaries.values()}, {minutes})
                self.assertEqual(report.summaries["planner"].safe_gains_shortlisted, gains)
                self.assertEqual(report.summaries["locality"].harmful_recommendations, harmful)

    def test_unranked_case_beyond_the_budget_is_inconclusive(self) -> None:
        case = self._build_case("first", "ashcloud_sampler")
        cases = [case, replace(case, case_id="second"),
                 replace(case, case_id="third", unknown_for=("temporal",))]
        report = lf.evaluate_falsification(cases, device_budget_minutes=5.0)
        self.assertEqual(report.summaries["temporal"].unknown_cases, 1)
        self.assertEqual(report.summaries["temporal"].device_minutes, 5.0)
        self.assertEqual(report.verdict, "inconclusive")

    def test_missing_measurement_coverage_mismatch_is_inconclusive(self) -> None:
        case = self._build_case("heldout_unmeasured", "knotwork_cb", unmeasured_bad=True)
        report = lf.evaluate_falsification([case], shortlist_size=1)
        self.assertEqual(report.summaries["temporal"].missing_measurements, 0)
        self.assertEqual(report.summaries["static_occupancy"].missing_measurements, 1)
        self.assertEqual(report.verdict, "inconclusive")

    def test_missing_measurement_coverage_ignores_shortlist_order(self) -> None:
        case = self._build_case("heldout", "knotwork_cb")
        case = replace(case, layouts=tuple(replace(layout, worst_peak_us=None, device_minutes=0.0)
                                           for layout in case.layouts),
                       strategy_rankings={"temporal": ("win", "neutral"), "planner": ("neutral", "win")})
        report = lf.evaluate_falsification([case], shortlist_size=2, strategies=("temporal", "planner"))
        self.assertEqual(report.summaries["temporal"].missing_measurements, 2)
        self.assertEqual(report.summaries["planner"].missing_measurements, 2)
        self.assertEqual(report.verdict, "retain_manual")

    def test_strategy_names_outside_the_comparison_are_rejected(self) -> None:
        case = self._build_case("heldout", "ashcloud_sampler")
        layout = case.layouts[0]
        for changed in (
            replace(case, unknown_for=("planer",)),
            replace(case, strategy_rankings={"planer": ("win",)}),
            replace(case, layouts=(replace(layout, strategy_scores={"planer": 1}),)),
            replace(case, layouts=(replace(layout, predicted_peaks_us={"planer": 1.0}),)),
        ):
            with self.subTest(case=changed), self.assertRaisesRegex(ValueError, "'heldout': planer"):
                lf.evaluate_falsification([changed])
        self.assertEqual(lf.evaluate_falsification([case], strategies=("temporal", "planner")).verdict, "advance")

    def test_ranking_rejects_repeated_layout_ids(self) -> None:
        case = replace(self._build_case("heldout", "ashcloud_sampler"),
                       strategy_rankings={"temporal": ("win", "win")})
        with self.assertRaisesRegex(ValueError, "case 'heldout' ranking for 'temporal'.*duplicate"):
            lf.evaluate_falsification([case], shortlist_size=2)

    def test_strategy_without_a_ranking_is_inconclusive(self) -> None:
        strategies = ("temporal", "planner")
        win = replace(self._build_case("gain", "ashcloud_sampler"),
                      strategy_rankings=dict.fromkeys(strategies, ("win",)))
        neutral = replace(win, case_id="neutral", strategy_rankings=dict.fromkeys(strategies, ("neutral",)))
        for strategy in strategies:
            with self.subTest(strategy=strategy):
                cases = [win, replace(neutral, unknown_for=(strategy,))]
                report = lf.evaluate_falsification(cases, strategies=strategies)
                self.assertEqual(report.summaries[strategy].unknown_cases, 1)
                self.assertEqual(report.verdict, "inconclusive")
                self.assertIsNone(report.best_baseline)


if __name__ == "__main__":
    unittest.main()
