# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Independent ring starts and exact-feedback search checkpoints."""

import io
import json
from pathlib import Path
import random
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from fixtures import make_trace, search_session
import layout_polish as lp
import layout_population as population
import layout_records as lr
import layout_reference as lref
import layout_search as ls
import layout_telemetry as telemetry


def _fixture():
    """Exercise a gated pair sharing the reference set with a long-accessed section."""
    hot = [f"s{i}" for i in range(24)]
    sizes = dict.fromkeys(hot + ["g1", "g2"], 32)
    ref = lref.build_reference_zones(
        zones={"hot": [*hot, 16384 - 32 * len(hot), "g1", 16384 - 32, "g2"],
               "warm": [], "cold": []},
        sizes=sizes, alignments=sizes, gated=["g1", "g2"],
    )
    runs = tuple(lr.ByteRun(name, 0, 32, 1, ref.reference_placement[name][0])
                 for name in ["s0", "g1", "g2"] * 30 + hot)
    trace = make_trace("loop", runs, anchor_us=58_000)
    return dict(ref_state=ref, workloads=[ls.SearchWorkload("loop", "loop", trace)],
                model=lr.ModelRecord("round_robin", True, (10, 10), (10, 10), True),
                min_gain_us=100, objective="headroom_value", solver="local-trg",
                cpsat_time_limit_s=0, search_variant="population")


class PopulationTests(unittest.TestCase):
    """Exercise admission, exploration and recovery independently of OR-Tools."""

    def test_balanced_batch(self):
        """A predicted rejection competes against many high-ranked proposals."""
        pool = [dict(start=i % 4, colors={"x": i}, estimate=dict(
            rank=(-i,), admissible=i <= 12, slack={"w": 12 - i})) for i in range(16)]
        batch = population.schedule(pool, random.Random(1))
        chosen = batch[:8]
        self.assertEqual({p["start"] for p in chosen}, set(range(4)))
        self.assertEqual(chosen[0]["colors"], {"x": 13})
        self.assertTrue({"random", "rejected", "near-limit", "diverse"}
                        <= {p["sampling"] for p in chosen})
        near = next(p for p in chosen if p["sampling"] == "near-limit")
        reserves = [p for p in batch if p["sampling"] == "reserve"]
        self.assertLessEqual(abs(near["estimate"]["slack"]["w"]),
                             min(abs(p["estimate"]["slack"]["w"]) for p in reserves))

    def test_reserve_preserves_failed_audit_sample_kind(self):
        def reserve(slack):
            return dict(start=0, sampling="reserve", estimate=dict(admissible=slack >= 0, slack={"w": slack}))

        state = dict(observations=[dict(start=0)], rng=random.Random(1).getstate())
        for kind, expected in (("rejected", -2), ("near-limit", 1)):
            with self.subTest(kind=kind):
                state["pending"] = [reserve(1), reserve(-5), reserve(-2)]
                population.reserve_alternative(state, dict(start=0, sampling=kind))
                replacement = state["pending"][0]
                self.assertEqual(replacement["sampling"], kind)
                self.assertEqual(replacement["estimate"]["slack"]["w"], expected)
                if kind == "rejected":
                    self.assertFalse(replacement["estimate"]["admissible"])

        state["pending"] = [reserve(5), reserve(1)]
        population.reserve_alternative(state, dict(start=0, sampling="rejected"))
        self.assertEqual(state["pending"], [reserve(5), reserve(1)])

    def test_population_resume(self):
        """An interrupted batch keeps all exact evidence and pending slots."""
        with tempfile.TemporaryDirectory() as temp:
            cp = Path(temp) / "checkpoint.json"
            log = Path(temp) / "search.jsonl"
            kwargs = _fixture() | dict(checkpoint_path=cp, candidate_log_path=log)
            _, first = search_session(**kwargs, budgets=ls.SearchBudgets(max_candidates=3))
            partial = json.loads(cp.read_text())["pending_colors"]
            self.assertEqual(len(partial["trajectories"]), 4)
            self.assertEqual(len(partial["observations"]), 3)
            self.assertGreaterEqual(len(partial["pending"]), 5)
            progress = io.StringIO()
            _, resumed = search_session(
                **kwargs, budgets=ls.SearchBudgets(max_candidates=16), progress_stream=progress)
            self.assertIn("resuming exact replay", progress.getvalue())
            evidence = telemetry.read_events(log)
            final = json.loads(cp.read_text())["pending_colors"]
        self.assertEqual(final["revision"], 2)
        self.assertEqual(final["remaining_candidates"], 0)
        self.assertEqual(len(resumed.evaluated), 16)
        self.assertEqual(list(first.evaluated), list(resumed.evaluated)[:3])
        scored = [row["proposal_id"] for row in evidence
                  if row["event"] == "complete" and row["proposal_id"] != "reference"]
        self.assertEqual(len(scored), len(set(scored)))
        proposals = [row for row in evidence if row["event"] == "proposal"
                     and row["proposal_id"] in scored]
        self.assertEqual({row["start_id"] for row in proposals}, set(range(4)))
        self.assertGreaterEqual(sum(row["sampling"] in ("random", "near-limit", "diverse", "rejected")
                                    for row in proposals), 4)

    def test_larger_step_budget_resumes_an_exact_search(self):
        """A search stopped by its step budget continues when the budget grows."""
        with tempfile.TemporaryDirectory() as temp:
            cp = Path(temp) / "checkpoint.json"
            run = _fixture() | dict(search_variant="population-exact", checkpoint_path=cp)
            states = []
            for steps in (1, 2):
                ls.run_layout_search(**run, budgets=ls.SearchBudgets(max_steps_per_seed=steps))
                states.append(json.loads(cp.read_text())["pending_colors"])
        self.assertEqual([state["batch"] for state in states], [1, 2])

    def test_false_rejection_is_audited(self):
        """Uniformly pessimistic estimates cannot eliminate the exact winner."""
        original = lp.estimate

        def reject(*args, **kwargs):
            """Mispredict the peak and flag every coloring as inadmissible."""
            prediction = original(*args, **kwargs)
            prediction["admissible"] = False
            prediction["windows"]["loop"]["2"] += 2000
            return prediction

        with tempfile.TemporaryDirectory() as temp, patch.object(lp, "estimate", reject):
            cp = Path(temp) / "checkpoint.json"
            log = Path(temp) / "search.jsonl"
            result = ls.run_layout_search(
                **_fixture(), checkpoint_path=cp, candidate_log_path=log,
                budgets=ls.SearchBudgets(max_candidates=16))
            events = telemetry.read_events(log)
            archive = json.loads(cp.read_text())["pending_colors"]["archive"]
        self.assertTrue(result.shortlist)
        self.assertIn(result.ranking.ranked[0].candidate_id, archive)
        feedback = [entry for entry in events if entry["event"] == "feedback"]
        self.assertEqual([entry["revision"] for entry in feedback], [1, 2])
        self.assertGreater(feedback[0]["false_rejections"], 0)
        self.assertGreater(feedback[0]["worst_error_us"], 0)
        self.assertTrue(any(entry["event"] == "proposal" and entry.get("sampling") == "rejected"
                            and entry["surrogate_revision"] == 1 for entry in events))

    def test_wider_moves_exclude_schema_two_improvements(self):
        result, session = search_session(**_fixture(), budgets=ls.SearchBudgets(max_candidates=1))
        reference = session.scorer.reference.total_refills_by_workload["loop"]
        self.assertEqual(result.shortlist[0].resolved.recipe["schema"], 2)
        self.assertLess(result.shortlist[0].total_refills_by_workload["loop"], reference)
        self.assertEqual(result.wider_moves_candidates[0].best_schema1_refills, reference)

    def test_unavailable_elite_departure_is_reported(self):
        with tempfile.TemporaryDirectory() as temp:
            log = Path(temp) / "search.jsonl"
            elite = {"schema": 1, "departure": {"effect": "missing"}}
            ls.run_layout_search(**_fixture(), elite_recipes=[elite],
                                 candidate_log_path=log, budgets=ls.SearchBudgets(max_candidates=1))
            reasons = [row["reason"] for row in telemetry.read_events(log)
                       if row["event"] == "elite_rejected"]
        self.assertEqual(reasons, ["departure effect unavailable"])

    def test_supplied_elite_replayed(self):
        """A compatible supplied elite survives deduplication and is scored again."""
        _, initial = search_session(**_fixture(), budgets=ls.SearchBudgets(max_candidates=6))
        winner = list(initial.evaluated.values())[4].resolved
        _, repeated = search_session(
            **_fixture(), elite_recipes=[winner.recipe], budgets=ls.SearchBudgets(max_candidates=1))
        self.assertEqual(next(iter(repeated.evaluated)), winner.canonical_key)

    def test_four_elites_and_incumbent_leave_room_for_solver(self):
        sources = [("elite", {"s0": i}) for i in range(1, 5)]
        sources.extend([("incumbent", {"s0": 5}), ("cpsat", {"s0": 6})])
        starts = population.starts(_fixture()["ref_state"], {"s0": 0}, sources, random_seed=1)
        self.assertIn(("cpsat", {"s0": 6}), [(t["origin"], t["colors"]) for t in starts])

    def test_a_later_elite_takes_the_place_of_a_duplicate(self):
        sources = [("elite", {"s0": i}) for i in (1, 1, 2, 3, 4)]
        starts = population.starts(_fixture()["ref_state"], {"s0": 0}, sources, random_seed=1)
        self.assertEqual([t["colors"]["s0"] for t in starts], [1, 2, 3, 0, 4])

    def test_joint_start_gets_replayed(self):
        """The global pass must reach ordered replay even with competing starting layouts."""
        import layout_cpsat

        def solve(ref, windows, colors, *args, **kw):
            changed = colors.copy()
            changed["s0"] = (changed["s0"] + 1) % 512
            return [changed, colors]

        with tempfile.TemporaryDirectory() as directory, patch.object(layout_cpsat, "solve", solve):
            journal = Path(directory) / "events.jsonl"
            run = _fixture() | dict(solver="cpsat", search_variant="population-global-exact")
            ls.run_layout_search(**run, candidate_log_path=journal,
                                 budgets=ls.SearchBudgets(max_candidates=5, max_steps_per_seed=1))
            events = [json.loads(row) for row in journal.read_text().splitlines()]
            starts = [row for row in events if row.get("operator") == "exact-start"]
            self.assertEqual(starts[0]["origin"], "cpsat")
            self.assertTrue(any(row["origin"] == "seed" for row in starts))

    def test_no_variant_moves_gated_sections_unless_allowed(self):
        for variant in population.VARIANTS:
            for allowed in (True, False):
                with self.subTest(variant=variant, allowed=allowed):
                    result, session = search_session(
                        **_fixture() | dict(solver="cpsat", search_variant=variant, allow_gated=allowed),
                        budgets=ls.SearchBudgets(max_candidates=2))
                    self.assertTrue(result.shortlist)
                    moved = {name for c in session.evaluated.values() for name in c.resolved.changed_selectors}
                    self.assertEqual(not moved.isdisjoint({"g1", "g2"}), allowed)

    def test_solver_ablation(self):
        """Each solver phase can be isolated without a global pass in population mode."""
        import layout_cpsat
        for variant in population.VARIANTS:
            with self.subTest(variant=variant), patch.object(
                    layout_cpsat, "solve", side_effect=lambda *a, **kw: [a[2]]) as solve:
                run = _fixture() | dict(solver="cpsat", search_variant=variant)
                result = ls.run_layout_search(**run, budgets=ls.SearchBudgets(max_candidates=1))
                self.assertEqual(result.trial_record.static_checks["cp_sat_enabled"], solve.called)
                self.assertEqual(solve.called, variant not in ("seed", "lahc", "population", "population-exact"))
                if solve.called:
                    self.assertEqual(solve.call_args.kwargs["diversify"],
                                     variant == "population-global-exact")
                    self.assertEqual(solve.call_args.kwargs["lns"],
                                     variant not in ("global", "global-lahc"))
