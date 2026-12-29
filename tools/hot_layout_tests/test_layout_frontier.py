# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Physical refill opportunity, objective ties and protected-margin selection."""

from __future__ import annotations

from dataclasses import replace
import itertools
import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from fixtures import make_trace, ring_conflict, search_session
import layout_frontier as lf
import layout_model as lm
import layout_records as lr
import layout_reference as lref
import layout_search as ls


def _evaluation(peak, gaps, *, adverse=None, anchor=59958.0):
    return lm.WorkloadEvaluation(
        "ordered", predicted_peak_u_us=peak, anchor_peak_us=anchor,
        window_refill_gaps=gaps,
        assumption_peaks_us={"rr/adversarial": peak if adverse is None else adverse},
    )


class RankTests(unittest.TestCase):
    def test_forward_fetch_exposes_conflict_without_changing_demand_replay(self):
        runs = tuple(lr.ByteRun(s, 0, 4, 1, 0x60010000) for s in "abc" * 50)
        workload = ls.SearchWorkload("x", "x", trace=make_trace("x", runs, anchor_us=59_958))
        model = lr.ModelRecord(replacement_policy="round_robin", policy_measured=True,
                               sequential_refill_cost_us=(1, 1), nonsequential_refill_cost_us=(1, 1))
        anchor = {"a": (0x60010000, 4), "b": (0x60014020, 4), "c": (0x60018080, 4)}
        candidate = {**anchor, "c": (0x60018020, 4)}
        predictions, _ = ls.assumption_worker((
            workload, None, anchor, candidate, model, None, {}, {},
        ))
        self.assertEqual(predictions["round_robin", "cold"].predicted_peak_u_us, 59958)
        self.assertGreater(predictions["round_robin", "fetch+32"].predicted_peak_u_us, 60000)
        checked = lm.check_assumption_predictions(
            {k: {"x": v} for k, v in predictions.items()}, {"x": workload}, objective="headroom_value",
        )
        self.assertFalse(checked.holds)
        self.assertIn("round_robin/fetch+64", ls.required_assumptions(model))

    def test_ties_use_frozen_means_across_schemas_and_objectives(self):
        reference = lm.CandidateLayout("reference", {
            "x": _evaluation(59958, (1, 1)), "y": _evaluation(50000, (0,), anchor=50000),
        })
        fewer = lm.CandidateLayout("fewer", {
            "x": _evaluation(59958, (0, 0, 0, 0)), "y": _evaluation(50000, (100,), anchor=50000),
        }, moved_bytes=200, canonical_recipe_key=(2, "a"))
        more = replace(reference, candidate_id="more", canonical_recipe_key=(1, 1))
        for order, objective in itertools.product(itertools.permutations([reference, fewer, more]), lm.OBJECTIVES):
            ranked = lm.rank_candidates(order, objective=objective).ranked
            self.assertEqual([r.candidate_id for r in ranked], ["fewer", "reference", "more"])
            self.assertEqual(ranked[0].weighted_residual, 0.01)
            self.assertEqual(ranked[1].weighted_residual, 1 / 42)
        partial = replace(reference, workload_evaluations={
            **reference.workload_evaluations, "x": _evaluation(59958, ()),
        })
        self.assertEqual(lm.rank_candidates([partial, fewer], objective="max_min").ranked[0].candidate_id, "reference")

    def test_secondary_objective_controls_and_holds_take_precedence(self):
        reference = lm.CandidateLayout("reference", {
            "x": _evaluation(59958, (0,)), "y": _evaluation(50000, (0,), anchor=50000),
            "z": lm.WorkloadEvaluation("missing"),
        })
        better = replace(reference, candidate_id="better", workload_evaluations={
            **reference.workload_evaluations, "y": _evaluation(49999.999999, (200,), anchor=50000),
        })
        held = replace(better, candidate_id="held", moved_unknown_workloads=("z",))
        failed = replace(better, candidate_id="over", workload_evaluations={
            **better.workload_evaluations, "x": _evaluation(60000, (0,)),
        })
        for objective in lm.OBJECTIVES:
            ranking = lm.rank_candidates([reference, better, held, failed], objective=objective)
            self.assertEqual(ranking.ranked[0].candidate_id, "better")
            self.assertEqual(ranking.held_candidates, ("held",))
            self.assertEqual(ranking.inadmissible_candidates, ("over",))
            self.assertEqual(lf.frontier_report(ranking)["sweep"][0]["feasible"], ["better", "reference"])

    def test_margin_frontier_and_missing_assumptions(self):
        def candidate(cid, peak, adverse):
            return lm.CandidateLayout(cid, {
                "x": _evaluation(peak, (0,)), "y": _evaluation(59940, (0,), adverse=adverse),
            })

        ref = candidate("reference", 59958, 59950)
        pilot = candidate("pilot", 59948.05, 59969.21)
        dominated = candidate("dominated", 59955, 59971)
        inferior = candidate("tied", 59948.05, 59975)
        pool = [ref, dominated, inferior, pilot]
        report = lf.frontier_report(lm.rank_candidates(pool, objective="max_min"), minimum_margin_us=50)
        self.assertEqual([p["candidate_id"] for p in report["points"]], ["pilot", "reference"])
        self.assertAlmostEqual(report["points"][0]["worst_margin_us"], 30.79)
        self.assertAlmostEqual(report["points"][0]["objective"], 51.95)
        self.assertEqual(report["sweep"][1]["winner"], "pilot")
        self.assertTrue(report["empty_tested_pool"])
        self.assertIsNone(report["winner"])
        self.assertEqual(report["points"][0]["limiting_workload"], "y")
        self.assertEqual(report["safest_limiting_workload"], "x")
        sweep = report["sweep"]
        for left, right in itertools.pairwise(sweep):
            self.assertTrue(set(right["feasible"]).issubset(left["feasible"]))
        ranking = lm.rank_candidates(pool, minimum_margin_us=50, objective="max_min")
        self.assertTrue(all(not r.admissible for r in ranking.ranked))
        with self.assertRaises(ValueError):
            lf.frontier_report(ranking)
        missing = lm.rank_candidates(pool, required_assumptions=("rr/warmup",), objective="max_min")
        self.assertTrue(all(not r.admissible and r.worst_margin_us is None for r in missing.ranked))

    def test_physical_floor_depends_on_line_sharing(self):
        runs = tuple(lr.ByteRun(sel, 0, 4, 1, 0x60010000) for sel in "ab")
        wl = ls.SearchWorkload("x", "x", trace=make_trace("x", runs, anchor_us=59_958))
        placement = {"a": (0x60010000, 4), "b": (0x60010004, 4)}
        self.assertEqual(ls.optimal_counts((wl, None, placement)), {2: 1})
        placement["b"] = (0x60010020, 4)
        self.assertEqual(ls.optimal_counts((wl, None, placement)), {2: 2})
        warm = replace(wl, warmup_lines=(0x60010000 >> 5,))
        self.assertEqual(ls.optimal_counts((warm, None, placement)), {2: 1})
        # The incoming cache can keep `a` although as many other lines as it holds follow it.
        line = 0x60010000 >> 5
        others = range(line + 1, line + 1 + lm.FULL_CACHE_LINES)
        crowded = replace(wl, warmup_lines=(line, *others, *others))
        single = replace(crowded, trace=make_trace("x", runs[:1], anchor_us=59_958))
        self.assertEqual(ls.optimal_counts((single, None, placement)), {2: 0})
        size = 32 * lm.FULL_CACHE_LINES
        wide = replace(crowded, trace=make_trace("x", (
            runs[0], lr.ByteRun("wide", 0, size, 1, 0x60100000)), anchor_us=59_958))
        self.assertEqual(ls.optimal_counts((wide, None, {**placement, "wide": (0x60100000, size)})),
                         {2: lm.FULL_CACHE_LINES})
        ref = lref.build_reference_zones(
            {"hot": ["a", "b"], "warm": [], "cold": []}, {"a": 4, "b": 4}, {"a": 4, "b": 4}
        )
        result, session = search_session(
            ref, [wl], model=lr.ModelRecord(), minimum_margin_us=50,
            budgets=ls.SearchBudgets(max_candidates=1),
            objective="max_min",
        )
        self.assertTrue(result.frontier["empty_tested_pool"])
        peaks = session.scorer.reference.layout.workload_evaluations["x"].assumption_peaks_us
        self.assertEqual(set(peaks), set(ls.required_assumptions(lr.ModelRecord())))
        self.assertFalse(result.shortlist)

    def test_search_separates_targeted_gains_from_untraced_margin(self):
        ref, runs = ring_conflict(owners=dict.fromkeys(("a", "pad", "b", "c"), ("x",)), gated=("b", "c"))
        trace = make_trace("x", runs, anchor_us=59_958)
        neighbor = lr.FrameTraceWindow(frame=3, runs=runs[:1], anchor_us=59957)
        trace = replace(trace, windows=(*trace.windows, neighbor))
        model = lr.ModelRecord("round_robin", True, (1, 1), (1, 1), True)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "x.json"
            path.write_text(json.dumps(trace.to_dict()), encoding="utf-8")
            for source in ({"trace": trace}, {"trace_path": path}):
                workload = ls.SearchWorkload("x", "x", untraced_anchor_peak_us=59960, **source)
                result = ls.run_layout_search(
                    ref, [workload], model=model, min_gain_us=1,
                    budgets=ls.SearchBudgets(max_candidates=4, max_steps_per_seed=4),
                    objective="max_min",
                )
                self.assertTrue(result.shortlist)
                top = result.ranking.ranked[0]
                self.assertGreater(top.moved_bytes, 0)
                self.assertEqual(top.min_headroom_us, 42 + 57 * 0.75)
                self.assertEqual(top.worst_margin_us, 40)
                estimates = result.frontier["opportunities"]
                self.assertEqual(estimates[top.candidate_id]["x"]["aggregate_gap_refills"], 0)
                self.assertEqual(estimates[top.candidate_id]["x"]["peak_us"], 59958 - 57 * 0.75)
                self.assertEqual(estimates[top.candidate_id]["x"]["target_frames"], [2])
                self.assertEqual(estimates[top.candidate_id]["x"]["target_gain_us"], 57 * 0.75)
                self.assertEqual(estimates[top.candidate_id]["x"]["traced_peak_us"], 59957)
                self.assertEqual(estimates[top.candidate_id]["x"]["conservative_peak_us"], 59960)
                self.assertEqual(estimates["reference"]["x"]["aggregate_gap_refills"], 57)
                self.assertEqual(estimates["reference"]["x"]["optimistic_peak_opportunity_us"], 57 * 1.25)
                self.assertEqual(estimates["reference"]["x"]["conservative_peak_opportunity_us"], 0)

    def test_forkfest_peak_opportunities(self):
        model = lr.ModelRecord(nonsequential_refill_cost_us=(0.8952, 0.8952))

        def evaluation(peaks, gaps):
            deltas = tuple(lm.FrameRefillDelta(i, 59958.0, 0, 0, 0, 0) for i in range(len(peaks)))
            return replace(_evaluation(max(peaks), gaps), frame_predictions_us=peaks, window_deltas=deltas)

        def audit(peaks, gaps):
            return lf.opportunity(evaluation(peaks, gaps), 55174, model)

        original = audit((50995.0, 59619.0), (15627 - 1470, 16442 - 1376))
        selected = audit((47771.6554, 56204.0679), (9730 - 1450, 10291 - 1354))
        pilot = audit((44279.8831, 52399.5033), (2812 - 1450, 2674 - 1354))
        self.assertEqual(original["aggregate_gap_refills"], 29223)
        self.assertAlmostEqual(selected["screening_rate_us"], 1.119)
        self.assertAlmostEqual(selected["conservative_peak_opportunity_us"], 1030.0679)
        self.assertEqual(pilot["aggregate_gap_refills"], 2682)
        self.assertEqual(pilot["conservative_peak_opportunity_us"], 0)
        self.assertAlmostEqual(pilot["optimistic_peak_opportunity_us"], 1320 * 1.119)
        full = evaluation((599, 600), (0, 0))
        self.assertEqual(lf.opportunity(full, None, model)["optimistic_peak_opportunity_us"], 0)
        with self.assertRaisesRegex(ValueError, "exact gap"):
            lf.opportunity(replace(full, window_refill_gaps=(0,), window_deltas=()), None, model)
        with self.assertRaisesRegex(ValueError, "measured anchor"):
            lf.opportunity(replace(full, window_deltas=()), None, model)


if __name__ == "__main__":
    unittest.main()
