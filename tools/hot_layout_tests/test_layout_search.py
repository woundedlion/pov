# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Tests for seeded local search, relink checks and CLI."""

from __future__ import annotations

from argparse import Namespace
from contextlib import redirect_stderr
from dataclasses import replace
import gc
import hashlib
import io
import json
import math
from pathlib import Path
import random
import sys
import tempfile
import unittest
from unittest.mock import MagicMock, patch
import weakref

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
import armv7m_trace as at  # noqa: E402
import flash_layout as fl_cli  # noqa: E402
import hot_layout as hl  # noqa: E402
import layout_cache as lc  # noqa: E402
import layout_compact as compact  # noqa: E402
import layout_measured  # noqa: E402
import layout_model as lm  # noqa: E402
import layout_neighborhood  # noqa: E402
import layout_records as lr  # noqa: E402
import layout_relink  # noqa: E402
import layout_search as ls  # noqa: E402
import layout_telemetry as telemetry  # noqa: E402
from test_armv7m_trace import _pack_thumb16  # noqa: E402
from test_layout_qualify import make_trace, write_capture, write_sweep_dir  # noqa: E402


class ShortlistTests(unittest.TestCase):
    @staticmethod
    def candidate(name, *, interval=None, shifted=0):
        placement = {
            str(i): (0x60010000 + 64 * i + (32 if i < shifted else 0), 32)
            for i in range(16)
        }
        recipe = ls.ResolvedRecipe(
            recipe={"schema": 1 if interval else 2}, zones={}, placement=placement,
            padding_bytes=0, moved_bytes=0, changed_selectors=frozenset(), canonical_key=(),
        )
        return ls.EvaluatedSearchCandidate(
            candidate_id=name, resolved=recipe, layout=lm.CandidateLayout(name, {}),
            total_refills_by_workload={},
            changed_interval_signature=frozenset({("hot", (interval,))} if interval else ()),
        )

    def test_defers_covered_intervals_until_space_remains(self):
        first = self.candidate("first", interval="a")
        same = self.candidate("same", interval="a")
        other = self.candidate("other", interval="b")
        ranked = [first, same, other]
        self.assertEqual(ls._select_shortlist(ranked, 2, set()), [first, other])
        self.assertEqual(ls._select_shortlist(ranked, 3, set()), [first, other, same])

    def test_trial_reports_the_leader_against_the_reference(self):
        rows = [Namespace(candidate_id=name, workload_headrooms_us={"w": us}, workload_u_us={"w": 59_000 - us})
                for name, us in (("first", 900), ("reference", 400))]
        ranking = Namespace(ranked=rows, modeled_workloads=("w",))
        floor = Namespace(two_way_refills=9, optimal_refills=4, fa_lru_refills=6, beats_fa_lru=False,
                          refills_above_floor=5, recoverable_us=2.5)
        local = self.candidate("first", interval="a")
        local.resolved.recipe["intervals"] = [{"zone": "hot"}]
        ring = self.candidate("first")
        ring.resolved.recipe["zones"] = {"hot": ["a", 32], "cold": ["b"]}
        entries = tuple({"zone": zone, "entry": entry} for zone, entry in (("hot", "a"), ("hot", 32), ("cold", "b")))
        for shortlist, intervals, best in (([local], ({"zone": "hot"},), 900), ([ring], entries, 900), ([], (), 400)):
            with self.subTest(intervals=intervals):
                trial = ls._shortlist_trial(
                    lambda ranking, **fields: fields, ranking, shortlist, {"w": floor}, decision="kept",
                )
                self.assertEqual(trial, dict(
                    proposed_intervals=intervals, decision="kept", workload_floors={"w": vars(floor)},
                    workload_scores={"w": dict(reference_headroom_us=400, best_headroom_us=best,
                                               reference_u_us=58_600, best_u_us=59_000 - best)},
                ))

    def test_global_plans_require_sixteen_distinct_active_colors(self):
        first = self.candidate("first")
        near = self.candidate("near", shifted=15)
        far = self.candidate("far", shifted=16)
        active = set(first.resolved.placement)
        self.assertEqual(ls._select_shortlist([first, near, far], 3, active), [first, far])
        self.assertEqual(ls._select_shortlist([first, far], 2, active - {"0"}), [first])


class SearchPhaseTests(unittest.TestCase):
    """Exercise the phases of a seeded search without running one."""

    MODEL = lr.ModelRecord("round_robin", True, (10.0, 10.0), (10.0, 10.0), True)

    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        # `a`, `g1` and `g2` thrash one set; `b` is alone in the next one.
        names = ("a", "b", "g1", "g2", "idle")
        self.ref = ls.build_reference_zones(
            {"hot": ["a", "b", 16_384 - 64, "g1", 16_384 - 32, "g2"], "cold": ["idle"]},
            dict.fromkeys(names, 32), dict.fromkeys(names, 32), gated=("g1", "g2"),
            owners={"a": ("Tight",), "b": ("Loose",), "idle": ("Unseen",)},
        )
        self.workloads = [self.workload("tight", "Tight", ("a", "g1", "g2") * 20, 58_000.0),
                          self.workload("loose", "Loose", ("b", "g1") * 20, 50_000.0)]

    def workload(self, wid, effect, order, anchor_us):
        runs = tuple(lr.ByteRun(n, 0, 32, 1, self.ref.reference_placement[n][0]) for n in order)
        return ls.SearchWorkload(wid, effect, trace=make_trace(wid, runs, anchor_us=anchor_us))

    def options(self, **changes):
        settings = dict(
            model=self.MODEL, objective="headroom_value", min_gain_us=1.0, minimum_margin_us=None,
            shortlist_size=4, temperature_us=150.0, seeds=(1,), budgets=ls.SearchBudgets(),
            solver="local", variant="legacy", incumbent_recipe=None, elite_recipes=(),
            allow_gated=False, workers=1, indexed_replay=False, max_added_padding_bytes=65_536,
            flash_bytes=0, cpsat_time_limit_s=0.0, max_episodes_per_window=100,
        )
        return ls._SearchOptions(**settings | changes)

    def scorer(self, options=None, workloads=None):
        options = options or self.options()
        workloads = workloads or self.workloads
        traces = ls._compact_workload_traces(workloads, self.root / "traces")
        modeled, unknown = ls._split_by_evidence(workloads, traces, ())
        corpus = ls._SearchCorpus(modeled, unknown, traces, ls.build_dependencies(
            self.ref, workloads=workloads, compact_meta_by_id=traces))
        rules = ls._RankingRules(options.objective, (), None, ls._required_assumptions(options.model))
        scorer = ls._CandidateScorer(self.ref, corpus, options, rules, self.ref.reference_placement)
        self.addCleanup(scorer.close)
        return scorer

    def session(self, *, path=None, identity="search", journal_path=None, workloads=None, **changes):
        options = self.options(**changes)
        session = ls._SearchSession(
            options, self.scorer(options, workloads),
            telemetry.CandidateLog(journal_path, "key", 1, "", rebuild=False),
            ls._SearchCheckpoint(path, {"search_key": identity}), started_at=ls.time.monotonic(),
        )
        session.score_reference(self.plan({}))
        return session

    def plan(self, active):
        return ls.resolve_recipe_against_reference(
            self.ref, ls.build_recipe_from_intervals(self.ref, active))

    def swap(self):
        """Exchange `a` and `b`, which cures the tight workload."""
        keys = self.ref.key_by_selector
        return {("hot", 0, 2): ((keys["b"], keys["a"]), "previous_end")}

    def retire(self):
        """Exchange `a` with an unexecuted cold section."""
        keys = self.ref.key_by_selector
        return {("hot", 0, 1): ((keys["idle"],), "previous_end"),
                ("cold", 0, 1): ((keys["a"],), "previous_end")}

    def test_resume_identity_covers_the_strategy_but_not_the_budget(self):
        base = self.options()
        self.assertEqual(self.options(budgets=ls.SearchBudgets(max_candidates=9)).identity(), base.identity())
        self.assertEqual(self.options(seeds=(4, 5)).identity(), base.identity())
        self.assertNotEqual(self.options(allow_gated=True).identity(), base.identity())
        ring = self.options(solver="local-trg")
        self.assertNotEqual(replace(ring, seeds=(4, 5)).identity(), ring.identity())

    def test_options_reject_mismatched_variants(self):
        for changes, message in ((dict(variant="lahc"), "variant combination"),
                                 (dict(solver="cpsat", elite_recipes=[{}]), "population search"),
                                 (dict(workers=0), "workers")):
            with self.subTest(changes=changes), self.assertRaisesRegex(ValueError, message):
                self.options(**changes).validated()

    def test_measured_placement_replaces_the_incumbents_own(self):
        incumbent = ls.check_incumbent_recipe(self.ref, ls.build_recipe_from_intervals(self.ref, self.swap()))
        _, same, anchor = ls._measured_anchor(self.ref, incumbent, None, None)
        self.assertIs(same, incumbent)
        self.assertEqual(anchor, incumbent.resolved.placement)
        moved = {"idle": (0x60020000, 32)}
        _, pinned, anchor = ls._measured_anchor(self.ref, incumbent, moved, None)
        self.assertEqual(anchor, {**self.ref.reference_placement, **moved})
        self.assertEqual(pinned.resolved.placement, anchor)
        self.assertEqual(pinned.resolved.changed_selectors, {"idle"})
        self.assertEqual(pinned.resolved.moved_bytes, 32)
        self.assertNotEqual(pinned.resolved.canonical_key, incumbent.resolved.canonical_key)

    def test_scores_match_a_full_replay_however_traces_are_supplied(self):
        filed = []
        for wl in self.workloads:
            path = self.root / f"{wl.workload_id}.json"
            at.write_trace_json(path, wl.trace.to_dict())
            filed.append(replace(wl, trace=None, trace_path=path))
        plans = [self.plan(self.swap()), self.plan(self.retire())]
        for workloads in (self.workloads, filed):
            scorer = self.scorer(workloads=workloads)
            reference = scorer.score_reference(self.plan({}))
            scored = [scorer.score(f"p{i}", plan) for i, plan in enumerate(plans)]
            for wl in self.workloads:
                wid = wl.workload_id
                replays = [lm.full_replay_two_way(wl.trace.windows[0].runs, c.resolved.placement,
                                                  policy="round_robin").refills for c in (reference, *scored)]
                self.assertEqual([c.total_refills_by_workload[wid] for c in (reference, *scored)], replays)
                self.assertEqual(scorer.target_refills(wid, plans), replays[1:])
            self.assertFalse(scorer.touches(plans[1], "loose"))
            self.assertEqual(scored[1].layout.workload_evaluations["loose"].window_deltas,
                             reference.layout.workload_evaluations["loose"].window_deltas)
            self.assertEqual(scorer.verify(scored), 4)

    def test_moving_a_section_of_an_untraced_workload_holds_the_candidate(self):
        scorer = self.scorer(workloads=[*self.workloads, ls.SearchWorkload("unseen", "Unseen")])
        scorer.score_reference(self.plan({}))
        kept, moved = scorer.score("kept", self.plan(self.swap())), scorer.score("moved", self.plan(self.retire()))
        self.assertEqual(kept.layout.moved_unknown_workloads, ())
        self.assertEqual(moved.layout.moved_unknown_workloads, ("unseen",))
        self.assertTrue(moved.layout.workload_evaluations["unseen"].affected)

    def test_measured_incumbent_that_moves_an_untraced_section_is_not_held(self):
        result = ls.run_seeded_local_search(
            self.ref, [*self.workloads, ls.SearchWorkload("unseen", "Unseen")], model=self.MODEL,
            objective="headroom_value", min_gain_us=1e6,
            incumbent_recipe=ls.build_recipe_from_intervals(self.ref, self.retire()),
        )
        self.assertEqual([c.candidate_id for c in result.evaluated_candidates], ["incumbent"])
        self.assertEqual(result.evaluated_candidates[0].layout.moved_unknown_workloads, ())
        self.assertEqual([row.candidate_id for row in result.ranking.ranked], ["incumbent", "reference"])
        self.assertEqual((result.status, result.decision), ("no_gain", "retain_incumbent"))
        self.assertEqual(result.held_candidates, ())
        self.assertEqual(result.ranking.scheduled_measurements, ())

    def test_proposals_adopt_the_incumbents_stub_grouping(self):
        recipe = ls.build_recipe_from_intervals(self.ref, self.swap())
        self.assertNotIn("stub_group_bytes", self.scorer().resolve(dict(recipe)).recipe)
        scorer = self.scorer(self.options(incumbent_recipe={"stub_group_bytes": 4096}))
        self.assertEqual(scorer.resolve(dict(recipe)).recipe["stub_group_bytes"], 4096)

    def test_only_tied_candidates_are_ranked_by_refills_above_the_optimum(self):
        scorer = self.scorer()
        reference = scorer.score_reference(self.plan({}))
        exact = scorer.exact_layout(reference).workload_evaluations
        self.assertEqual(exact["loose"].window_refill_gaps, (0,))
        self.assertGreater(exact["tight"].window_refill_gaps[0], 0)
        plans = {"swap": self.plan(self.swap()), "retire": self.plan(self.retire())}
        ranked = scorer.rank([scorer.score(name, plan) for name, plan in plans.items()]).ranked
        self.assertCountEqual([row.candidate_id for row in ranked[:2]], plans)
        self.assertEqual([row.weighted_residual for row in ranked], [0, 0, None])

    def test_checkpoint_is_read_only_by_the_same_search(self):
        path = self.root / "search.json"
        checkpoint = ls._SearchCheckpoint(path, {"search_key": "one"})
        self.assertIsNone(checkpoint.load())
        checkpoint.save(search_order=["x"])
        self.assertEqual(checkpoint.load()["search_order"], ["x"])
        self.assertIsNone(ls._SearchCheckpoint(path, {"search_key": "two"}).load())
        ls._SearchCheckpoint(None, {}).save(search_order=[])
        self.assertIsNone(ls._SearchCheckpoint(None, {}).load())

    def test_session_restores_candidates_and_keeps_pending_work_only_when_all_resolve(self):
        path = self.root / "search.json"
        first = self.session(path=path)
        for i, active in enumerate((self.swap(), self.retire())):
            first.replay(f"cand_s1_{i + 1:03d}", "reference", "local", self.plan(active))
        first.pending = [{"start": 0}]
        first.save()
        resumed = self.session(path=path)
        resumed.restore()
        self.assertEqual(resumed.evaluated, first.evaluated)
        self.assertEqual((resumed.order, resumed.pending), (first.order, first.pending))
        self.assertEqual(resumed.candidate_id(1, ("new",), "reference", "local"), "cand_s1_003")

        saved = json.loads(path.read_text())
        saved["candidates"][0]["recipe"]["inputs"] = {"missing": ["", 1, 1, []]}
        path.write_text(json.dumps(saved))
        drifted = self.session(path=path)
        drifted.restore()
        self.assertEqual(list(drifted.evaluated.values()), list(first.evaluated.values())[1:])
        self.assertIsNone(drifted.pending)

        del saved["candidates"][1]["workload_evaluations"]["tight"]["window_deltas"]
        path.write_text(json.dumps(saved))
        damaged = self.session(path=path)
        damaged.restore()
        self.assertEqual((damaged.evaluated, damaged.order, damaged.pending), ({}, [], None))

    def test_candidate_ids_skip_journaled_proposals_and_resume_unfinished_ones(self):
        session = self.session(journal_path=self.root / "search.jsonl")
        session.journal.propose("cand_s1_001", "reference", "local", ("interrupted",))
        self.assertEqual(session.candidate_id(1, ("interrupted",), "reference", "local"), "cand_s1_001")
        self.assertEqual(session.candidate_id(1, ("other",), "reference", "local"), "cand_s1_002")
        self.assertEqual(session.candidate_id(2, ("other",), "reference", "local"), "cand_s2_001")

    def test_budget_ends_on_candidates_or_time_and_records_the_stop(self):
        session = self.session(budgets=ls.SearchBudgets(max_candidates=1))
        self.assertFalse(session.out_of_budget())
        self.assertFalse(session.budget_hit)
        session.replay("one", "reference", "local", self.plan(self.swap()))
        self.assertTrue(session.expired())
        self.assertFalse(session.budget_hit)
        self.assertTrue(session.out_of_budget())
        self.assertTrue(session.budget_hit)
        self.assertTrue(self.session(budgets=ls.SearchBudgets(time_limit_s=0)).expired())

    def test_ring_replay_reserves_time_for_the_final_shortlist(self):
        session = self.session(shortlist_size=3, budgets=ls.SearchBudgets(time_limit_s=100.0))
        ring = ls._RingReplay(session, ls._ColoringModel([], {}, {}, {}, {}, {}), {}, [])
        with patch.object(ls.time, "monotonic", return_value=session.started_at + 50.0):
            self.assertFalse(ring.expired())
            self.assertTrue(ring.expired(carried_s=50.0))
            ring.replay_s = 12.0
            self.assertFalse(ring.expired())
            ring.replay_s = 13.0
            self.assertTrue(ring.expired())
            self.assertFalse(session.expired())

    def test_exact_feedback_reanchors_only_observed_windows(self):
        windows = [Namespace(workload_id="tight", frame=frame, unmodeled_reuses=frame) for frame in (0, 2, 3)]
        model = ls._ColoringModel(windows, {"a": 0}, {("tight", 0): 1.0, ("tight", 2): 2.0, ("tight", 3): 3.0},
                                  {}, {}, {})
        traces = {"tight": Namespace(windows=[Namespace(frame=frame) for frame in (0, 2, 3)])}
        ring = ls._RingReplay(self.session(), model, traces, [])
        self.assertIs(ring.corrected([], None, {}), model)
        anchor = {"windows": {"tight": {"2": 20.0}}, "colors": {"a": 5}}
        sampled = {}
        with patch("layout_trg.repair_window", return_value="resampled") as repair:
            for _ in range(2):
                corrected = ring.corrected([["tight", 0], ["tight", 2]], anchor, sampled)
        repair.assert_called_once()
        self.assertEqual(corrected.windows, [windows[0], "resampled", windows[2]])
        self.assertEqual(corrected.colors, {"a": 5})
        self.assertEqual(corrected.anchors, {("tight", 0): 1.0, ("tight", 2): 20.0, ("tight", 3): 3.0})

    def finalist_ring(self, observed_us, *, interrupt_at=None):
        """Return a ring over the shared checkpoint that logs each replayed (color, revision)."""
        session = self.session(path=self.root / "finalists.json", variant="legacy")
        session.restore()
        coloring = MagicMock(limits={"tight": 10.0}, colors={"a": 0})
        coloring.polish.side_effect = lambda ref, starts, **options: [dict(c) for c in starts]
        coloring.estimate.return_value = {}
        ring = MagicMock(session=session, coloring=coloring, traces={"tight": None}, replayed=[])
        ring.expired.return_value = False
        ring.corrected.side_effect = lambda repairs, anchor, sampled: MagicMock(
            colors=anchor["colors"], polish=ring.repair, estimate=lambda c: {})
        ring.repair.side_effect = lambda ref, starts, **options: [{"a": 100 + starts[0]["a"]}]

        def replay(item, batch, attempt, revision):
            if len(ring.replayed) == interrupt_at:
                raise KeyboardInterrupt
            ring.replayed.append((item["colors"]["a"], revision))
            return dict(colors=item["colors"], id="cand", observed={"tight": {"0": observed_us}})

        ring.replay.side_effect = replay
        return ring

    def test_finalists_are_repaired_once_across_an_interruption(self):
        starts = [{"a": color} for color in (1, 2, 3, 4)]
        for observed_us, interrupt_at, first, second in (
            (20.0, 0, [], [(1, 0), (101, 1), (2, 1), (3, 1)]),
            (20.0, 1, [(1, 0)], [(101, 1), (2, 1), (3, 1)]),
            (5.0, 1, [(1, 0)], [(2, 1), (3, 1), (4, 1)]),
        ):
            with self.subTest(observed_us=observed_us, interrupt_at=interrupt_at):
                (self.root / "finalists.json").unlink(missing_ok=True)
                interrupted = self.finalist_ring(observed_us, interrupt_at=interrupt_at)
                with self.assertRaises(KeyboardInterrupt):
                    ls._replay_finalists(interrupted, starts)
                resumed = self.finalist_ring(observed_us)
                ls._replay_finalists(resumed, [])
                self.assertEqual((interrupted.replayed, resumed.replayed), (first, second))
                repairs = interrupted.repair.call_count + resumed.repair.call_count
                self.assertEqual(repairs, int(observed_us > 10.0))

    def test_finalists_are_repaired_after_a_first_replay_that_spent_the_budget(self):
        spent = self.finalist_ring(20.0)
        spent.expired.side_effect = spent.session.expired = lambda: bool(spent.replayed)
        ls._replay_finalists(spent, [{"a": color} for color in (1, 2, 3)])
        self.assertTrue(spent.session.budget_hit)
        resumed = self.finalist_ring(20.0)
        ls._replay_finalists(resumed, [])
        self.assertEqual((spent.replayed, resumed.replayed), ([(1, 0)], [(2, 0), (102, 1)]))

    def test_warm_starts_leave_one_seed_for_the_reference(self):
        for seeds, expected in (((1,), 1), ((1, 2), 1), ((1, 2, 3), 2), ((1, 2, 3, 4), 2)):
            session = self.session(seeds=seeds)
            self.assertEqual(ls._warm_starts(session), [])
            for name, active in (("swap", self.swap()), ("retire", self.retire())):
                session.replay(name, "reference", "local", self.plan(active))
            starts = ls._warm_starts(session)
            self.assertEqual(len(starts), expected)
            for candidate, active in starts:
                self.assertEqual(self.plan(active).placement, candidate.resolved.placement)

    def test_warm_starts_try_new_intervals_before_repeated_ones(self):
        session = self.session(seeds=range(9))
        swap = session.replay("swap", "reference", "local", self.plan(self.swap()))
        session.replay("retire", "reference", "local", self.plan(self.retire()))
        session.keep(replace(
            swap, candidate_id="again", layout=replace(swap.layout, candidate_id="again"),
            resolved=replace(swap.resolved, canonical_key=("again",)),
        ))
        names = [candidate.candidate_id for candidate, _ in ls._warm_starts(session)]
        self.assertCountEqual(names, ["swap", "retire", "again"])
        self.assertIn(names[-1], ("swap", "again"))
        self.assertIn("retire", names[:2])

    def test_second_stall_in_a_row_saturates_a_workload(self):
        walk = ls._LocalWalk(random.Random(1), None, {})
        walk.stall("w")
        walk.move("better", {"slot": 1}, "w")
        walk.stall("w")
        self.assertEqual((walk.current, walk.active, walk.saturated), ("better", {"slot": 1}, set()))
        walk.stall("w")
        self.assertEqual(walk.saturated, {"w"})

    def test_annealing_accepts_small_losses_and_never_an_inadmissible_plan(self):
        def row(headroom, **changes):
            return Namespace(**dict(admissible=True, held_for_direct_measurement=False,
                                    min_headroom_us=headroom, headroom_value=headroom / 1000) | changes)

        def rate(proposed, objective="max_min", temperature_us=150.0):
            rng = random.Random(3)
            return sum(ls._accepts_loss(rng, row(1000.0), proposed, objective, temperature_us)
                       for _ in range(2000)) / 2000

        for objective in lm.OBJECTIVES:
            self.assertEqual(rate(row(1000.0), objective), 1.0)
            self.assertAlmostEqual(rate(row(850.0), objective), 1 / math.e, delta=0.04)
            self.assertEqual(rate(row(1100.0), objective), 0.0)
        self.assertGreater(rate(row(850.0), temperature_us=600.0), rate(row(850.0)))
        rng = random.Random(3)
        state = rng.getstate()
        for proposed, temperature_us in ((row(990.0, admissible=False), 150.0), (row(990.0), 0.0),
                                         (row(990.0, held_for_direct_measurement=True), 150.0)):
            self.assertFalse(ls._accepts_loss(rng, row(1000.0), proposed, "max_min", temperature_us))
        self.assertEqual(rng.getstate(), state)

    def test_local_targets_and_focus_follow_the_tightest_workload(self):
        session = self.session()
        search = ls._LocalSearch(session, ["loose", "tight"], {})
        reference = session.scorer.reference
        walk = ls._LocalWalk(random.Random(1), reference, {})
        self.assertEqual(search.targets(walk), ["tight", "loose"])
        walk.saturated.add("tight")
        self.assertEqual(search.targets(walk), ["loose"])
        keys = self.ref.key_by_selector
        self.assertEqual(search.focus_keys(reference, "tight", reopen=False), {keys["a"]})
        gated = ls._LocalSearch(self.session(allow_gated=True), ["tight"], {})
        self.assertEqual(gated.focus_keys(reference, "tight", reopen=True), {keys["a"], keys["g1"], keys["g2"]})

    def test_local_proposals_are_distinct_and_resolvable(self):
        session = self.session()
        search = ls._LocalSearch(session, ["tight"], {})
        walk = ls._LocalWalk(random.Random(1), session.scorer.reference, {})
        missing = {("hot", 0, 1): ((self.ref.key_by_selector["a"],) * 2, "previous_end")}
        with patch.object(ls, "propose_neighbor_moves", return_value=[self.swap(), {}, missing, self.swap()]):
            moves = search.propose(walk, "tight", reopen=False)
        self.assertEqual([active for active, _ in moves], [self.swap()])

    def test_screening_keeps_moves_that_cut_the_targets_refills(self):
        session = self.session()
        search = ls._LocalSearch(session, ["tight", "loose"], {})
        walk = ls._LocalWalk(random.Random(1), session.scorer.reference, {})
        moves = [(active, self.plan(active)) for active in (self.swap(), self.retire())]
        kept = search.screen(walk, 1, 0, "tight", moves)
        self.assertCountEqual([m[1].canonical_key for m in kept], [m[1].canonical_key for m in moves])
        self.assertFalse(walk.stagnant)
        self.assertEqual(search.screen(walk, 1, 0, "loose", moves), [])
        self.assertEqual(walk.stagnant, {"loose": 1})


class AlignmentHoleFillAndSearchTests(unittest.TestCase):
    def test_matching_order_keeps_the_linkers_split_stub_islands(self):
        ref = ls.build_reference_zones({"hot": ["a"]}, {"a": 32}, {"a": 32})
        incumbent = {**ref.reference_placement, "crt||.fini": (0x60004000, 4),
                     "veneer:a": (0x60001000, 8)}
        # A trailing .fini in the probe cannot predict the two linked islands.
        fini = hl.Section(hl.FLASH_OUTPUT, ".fini", hl.Origin("crt", ""), 0x60002000, 4)
        program = hl.Program([], [fini], [])

        def extras():
            return ls._reference_extras(
                program, incumbent, ref.key_by_selector, {fini.key: 4}, 0x60000000, (),
                0x60000020, 0x60002000, reference=ref.reference_placement,
            )

        self.assertEqual(extras(), {"crt||.fini": (0x60004000, 4), "veneer:a": (0x60001000, 8)})
        incumbent["a"] = (0x60003000, 32)
        self.assertEqual(extras()["crt||.fini"], (0x60002000, 4))

    def test_empty_global_search_replays_local_moves_with_measured_stub_group(self):
        ref = ls.build_reference_zones(
            {"hot": ["a", "pad", 16320, "b", 16352, "c"]},
            dict.fromkeys(("a", "pad", "b", "c"), 32),
            dict.fromkeys(("a", "pad", "b", "c"), 32),
        )
        runs = tuple(lr.ByteRun(name, 0, 32, 1, ref.reference_placement[name][0])
                     for name in "abc" * 20)
        trace = make_trace("k", runs, anchor_us=59000)
        with patch("layout_trg.build_trg", return_value=([], {})):
            result = ls.run_seeded_local_search(
                ref, [ls.SearchWorkload("k", "Knotwork", trace=trace)],
                model=lr.ModelRecord("round_robin", True, (10, 10), (10, 10), True),
                solver="cpsat", incumbent_recipe={"schema": 1, "inputs": {}, "intervals": [],
                                                 "stub_group_bytes": 1164008,
                                                 "stub_order": [["0011223344"]]},
                budgets=ls.SearchBudgets(max_candidates=2, max_steps_per_seed=4),
            )
        self.assertTrue(result.shortlist)
        self.assertEqual(result.shortlist[0].resolved.recipe["stub_group_bytes"], 1164008)
        self.assertEqual(result.shortlist[0].resolved.recipe["stub_order"], [["0011223344"]])

    def test_wildcard_and_named_controls_share_solver_and_ranking_limits(self) -> None:
        controls = {"fixed": 56_000}
        for overrides, limit in (({"*": 200}, 56_200), ({"*": 200, "fixed": 0}, 56_000)):
            wl = ls.SearchWorkload("w", "W", allowances_us=overrides, control_peaks_us=controls)
            self.assertEqual(ls._peak_limit(wl, 56_100, "max_min"), limit)
            ev = lm.WorkloadEvaluation("ordered", predicted_peak_u_us=limit,
                                       control_peaks_us=controls, allowances_us=overrides)
            self.assertEqual(lm._check_control_allowances("w", ev, 56_100, "max_min"), [])
            over = replace(ev, predicted_peak_u_us=limit + 1)
            self.assertIn("vs fixed", lm._check_control_allowances("w", over, 56_100, "max_min")[0])
        missing = lm.WorkloadEvaluation("ordered", predicted_peak_u_us=56_000,
                                        allowances_us={"*": 200, "absent": 100})
        self.assertEqual(lm._check_control_allowances("w", missing, 56_100, "max_min"),
                         ["w: missing control peak for 'absent'"])

    def test_alignment_hole_fill_requires_first_input_anchor_and_excludes_gated(self) -> None:
        # At cursor = 0x60010004: `a` (8 B @ align 8) spans [0x60010008, 0x60010010).
        # Replacing `a` with `b` (4 B @ 4) + `c` (4 B @ 4) requires `anchor="first_input"`.
        ref = ls.build_reference_zones(
            zones={"hot": ["a", "gated_sec", "b", "c"], "warm": [], "cold": ["cold_x", "cold_y"]},
            sizes={"a": 8, "gated_sec": 32, "b": 4, "c": 4, "cold_x": 8, "cold_y": 8},
            alignments={"a": 8, "gated_sec": 4, "b": 4, "c": 4, "cold_x": 8, "cold_y": 4},
            gated=("gated_sec",),
            start=0x60010004,
        )
        k_a = ref.key_by_selector["a"]
        k_b = ref.key_by_selector["b"]
        k_c = ref.key_by_selector["c"]
        k_cx = ref.key_by_selector["cold_x"]

        self.assertEqual(ls.find_valid_anchor(ref, "hot", 0, (k_a,), (k_b, k_c)), "first_input")
        # The cold spans both end at 8 for residue 0 and diverge to 16 and 12 for residue 4.
        self.assertIsNone(ls.find_valid_anchor(ref, "cold", 0, (k_cx,), (k_b, k_c)))

        proposals = ls.propose_neighbor_moves(
            ref,
            {},
            rng=ls.random.Random(7),
            max_proposals=32,
        )
        found_first_input = False
        for active in proposals:
            recipe = ls.build_recipe_from_intervals(ref, active)
            self.assertNotIn("gated_sec", recipe["inputs"])
            resolved = ls.resolve_recipe_against_reference(ref, recipe)
            if any(g["anchor"] == "first_input" for g in recipe["intervals"]):
                found_first_input = True
                self.assertEqual(resolved.placement["gated_sec"], ref.reference_placement["gated_sec"])
        self.assertTrue(found_first_input)

    def test_incompatible_incumbent_rejected_whole_without_blocking_fresh_search(self) -> None:
        names = ("s1", "s2", "g1", "g2")
        ref = ls.build_reference_zones(
            zones={"hot": ["s1", "s2", 16_384 - 64, "g1", 16_384 - 32, "g2"], "warm": [], "cold": []},
            sizes=dict.fromkeys(names, 32),
            alignments=dict.fromkeys(names, 32),
            gated=("g1", "g2"),
        )
        swapped = (ref.key_by_selector["s2"], ref.key_by_selector["s1"])
        incumbent = ls.build_recipe_from_intervals(ref, {("hot", 0, 2): (swapped, "previous_end")})
        self.assertTrue(ls.check_incumbent_recipe(ref, incumbent).compatible)
        incumbent["inputs"]["s1"][1] = 64
        runs = tuple(lr.ByteRun(name, 0, 32, 1, ref.reference_placement[name][0])
                     for name in ("s1", "g1", "g2") * 30)
        trace = make_trace("w_fork", runs, anchor_us=58_000.0)
        with tempfile.TemporaryDirectory() as tmp:
            result = ls.run_seeded_local_search(
                ref, [ls.SearchWorkload("w_fork", "ForkFest", trace=trace)],
                model=lr.ModelRecord("round_robin", True, (10, 10), (10, 10), True),
                incumbent_recipe=incumbent, checkpoint_path=Path(tmp) / "search.json",
                budgets=ls.SearchBudgets(max_candidates=2, max_steps_per_seed=4),
            )
        self.assertEqual(result.status, "shortlisted")
        self.assertFalse(result.incumbent_check.compatible)
        self.assertIn("requalify", result.incumbent_check.status)
        self.assertNotIn("incumbent", [candidate.candidate_id for candidate in result.evaluated_candidates])

    def test_ordered_trace_without_windows_requires_measurement(self):
        ref = ls.build_reference_zones(
            {"hot": ["a"], "warm": [], "cold": []}, {"a": 32}, {"a": 32},
        )
        trace = make_trace("w", (lr.ByteRun("a", 0, 32),), anchor_us=59000)
        result = ls.run_seeded_local_search(
            ref, [ls.SearchWorkload("w", "W", trace=replace(trace, windows=()))],
            model=lr.ModelRecord("lru", True, (10, 10), (10, 10), False),
        )
        self.assertEqual(result.ranking.unknown_workloads, ("w",))
        self.assertFalse(result.reference_candidate.layout.workload_evaluations["w"].validated)

    def test_sampled_trace_path_preserves_evidence(self):
        ref = ls.build_reference_zones(
            {"hot": ["a"], "warm": [], "cold": []}, {"a": 32}, {"a": 32},
        )
        trace = make_trace("w", (lr.ByteRun("a", 0, 32),), anchor_us=59000,
                           evidence_level="sampled", trace_source="host")
        trace = replace(trace, unknowns=("lost_ticks",))
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "w.json"
            path.write_text(json.dumps(trace.to_dict()))
            result = ls.run_seeded_local_search(
                ref, [ls.SearchWorkload("w", "W", trace_path=path)],
                model=lr.ModelRecord("lru", True, (10, 10), (10, 10), False),
            )
        ev = result.reference_candidate.layout.workload_evaluations["w"]
        self.assertEqual(result.ranking.unknown_workloads, ("w",))
        self.assertEqual(ev.evidence_level, trace.evidence_level)
        self.assertEqual(ev.trace_source, trace.trace_source)
        self.assertTrue(ev.validated)
        self.assertEqual(ev.unknowns, trace.unknowns)

    def test_locality_does_not_depend_on_how_a_trace_is_supplied(self):
        ref = ls.build_reference_zones(
            {"hot": ["a", "pad", "b"]}, {"a": 64, "pad": 96, "b": 64}, {"a": 32, "pad": 32, "b": 32},
        )
        runs = (lr.ByteRun("a", 16, 40, 3), lr.ByteRun("itcm:helper", 0, 4), lr.ByteRun("b", 4, 8),
                lr.ByteRun("a", 0, 4), lr.ByteRun("b", 0, 64, 2))
        trace = make_trace("w", runs, anchor_us=59000)
        window = trace.windows[0]
        trace = replace(trace, windows=(window, replace(window, frame=3, runs=runs[:3])))
        reordered = [ref.key_by_selector[name] for name in ("pad", "a", "b")]
        incumbent = ls.build_recipe_from_intervals(
            ref, {("hot", 0, 3): (tuple(reordered), "previous_end")})
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "w.json"
            at.write_trace_json(path, trace.to_dict())
            locality = []
            for workload in (ls.SearchWorkload("w", "W", trace=trace),
                             ls.SearchWorkload("w", "W", trace_path=path)):
                result = ls.run_seeded_local_search(
                    ref, [workload], model=lr.ModelRecord("lru", True, (10, 10), (10, 10), True),
                    incumbent_recipe=incumbent, budgets=ls.SearchBudgets(max_candidates=1),
                )
                scored = (result.reference_candidate, *result.evaluated_candidates)
                evs = [item.layout.workload_evaluations["w"] for item in scored]
                locality.append([(ev.line_crossings, ev.jump_distance) for ev in evs])
        self.assertEqual(locality[0], locality[1])
        self.assertEqual(len(set(locality[0])), 2)

    def test_manifest_anchor_charges_lost_departure_in_reference_and_compact_replay(self):
        ref = ls.build_reference_zones(
            {"hot": ["a", "pad", 16320, "b", 16352, "c"], "warm": [], "cold": []},
            dict.fromkeys(("a", "pad", "b", "c"), 32),
            dict.fromkeys(("a", "pad", "b", "c"), 32),
        )
        runs = tuple(lr.ByteRun(name, 0, 32, 1, ref.reference_placement[name][0])
                     for name in "abc" * 20)
        trace = make_trace("k", runs, anchor_us=59000)
        incumbent = dict(ref.reference_placement)
        incumbent["a"], incumbent["pad"] = incumbent["pad"], incumbent["a"]
        model = lr.ModelRecord("round_robin", True, (10, 10), (10, 10), True,
                               calibration_report={"microbenchmark_only": True})
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "k.json"
            path.write_text(json.dumps(trace.to_dict()))
            for wl in (ls.SearchWorkload("k", "Knotwork", trace=trace),
                       ls.SearchWorkload("k", "Knotwork", trace_path=path)):
                result = ls.run_seeded_local_search(
                    ref, [wl], model=model, incumbent_placement=incumbent,
                    incumbent_recipe={"schema": 1, "inputs": {}, "intervals": []},
                    budgets=ls.SearchBudgets(max_candidates=1),
                )
                self.assertEqual(result.reference_candidate.total_refills_by_workload["k"], 60)
                self.assertEqual(result.evaluated_candidates[0].total_refills_by_workload["k"], 3)
                if wl.trace_path:
                    ev = result.evaluated_candidates[0].layout.workload_evaluations["k"]
                    separation = (incumbent["c"][0] - incumbent["a"][0]) // hl.CACHE_LINE_BYTES
                    self.assertEqual(ev.jump_distance, 39 * separation)
                peaks = {r.candidate_id: r.workload_u_us["k"] for r in result.ranking.ranked}
                self.assertEqual(peaks, {"reference": 59712.5, "incumbent": 59000.0})
                self.assertEqual(result.workload_floors["k"].two_way_refills, 3)
                self.assertFalse(result.shortlist)

    def test_local_search_continues_from_the_best_improving_proposal(self):
        ref = ls.build_reference_zones(
            {"hot": ["a", "d", "p", 16384 - 96, "b", "e", 16384 - 64, "c", "f"],
             "warm": [], "cold": []},
            dict.fromkeys("abcdefp", 32), dict.fromkeys("abcdefp", 32),
        )
        runs = tuple(lr.ByteRun(name, 0, 32, 1, ref.reference_placement[name][0])
                     for name in "abc" * 10 + "def" * 20)
        trace = make_trace("w", runs, anchor_us=59000)
        model = lr.ModelRecord("lru", True, (10, 10), (10, 10), False)
        # Swap the unused line into one of two thrashing sets.
        trials = [
            {("hot", 0, 3): (tuple(ref.key_by_selector[k] for k in order), "previous_end")}
            for order in ("pda", "apd")
        ]
        with patch.object(ls, "propose_neighbor_moves", side_effect=[trials, []]) as propose:
            ls.run_seeded_local_search(
                ref, [ls.SearchWorkload("w", "W", trace=trace)], model=model,
                min_gain_us=1, budgets=ls.SearchBudgets(max_steps_per_seed=2),
            )
        self.assertEqual(propose.call_args_list[1].args[1], trials[1])

    def test_historical_forkfest_ashcloud_knotwork_and_provisional_costs(self) -> None:
        # ForkFest's `write_block`, `midpoint` and `powf` share set 0 at offsets 0, 16 and 32 KiB.
        ref_fork = ls.build_reference_zones(
            zones={
                "hot": [
                    "write_block",
                    "measure_reach",
                    16_384 - 64,
                    "midpoint",
                    16_384 - 32,
                    "powf_hot",
                ],
                "warm": [],
                "cold": [],
            },
            sizes={"write_block": 32, "measure_reach": 32, "midpoint": 32, "powf_hot": 32},
            alignments={"write_block": 32, "measure_reach": 32, "midpoint": 32, "powf_hot": 32},
            owners={
                "write_block": ("ForkFest",),
                "measure_reach": ("ForkFest",),
                "midpoint": ("ForkFest",),
                "powf_hot": ("ForkFest",),
            },
            gated=("midpoint", "powf_hot"),
            start=0x60010000,
        )
        fork_runs: list[lr.ByteRun] = []
        for _ in range(200):
            fork_runs.extend([
                lr.ByteRun("write_block", 0, 32, 1, 0x60010000),
                lr.ByteRun("midpoint", 0, 32, 1, 0x60014000),
                lr.ByteRun("powf_hot", 0, 32, 1, 0x60018000),
            ])
        fork_trace = make_trace("w_fork", tuple(fork_runs), anchor_us=61_540.0)
        dev_costs = (2_681.0 / 240, 6_944.0 / 600)
        model = lr.ModelRecord(
            replacement_policy="lru",
            policy_measured=True,
            sequential_refill_cost_us=dev_costs,
            nonsequential_refill_cost_us=dev_costs,
            refill_cost_measured=False,
        )
        res_fork = ls.run_seeded_local_search(
            ref_fork,
            [ls.SearchWorkload("w_fork", "ForkFest", trace=fork_trace, allowances_us=200.0)],
            model=model,
            min_gain_us=500.0,
            seeds=(1, 2),
            budgets=ls.SearchBudgets(max_candidates=20, max_steps_per_seed=8),
        )
        self.assertEqual(res_fork.status, "shortlisted")
        best_fork = res_fork.shortlist[0]
        self.assertEqual(best_fork.total_refills_by_workload["w_fork"], 3)
        self.assertGreater(res_fork.ranking.ranked[0].min_headroom_us, 5_000.0)

        # AshCloud's warm pair `sample` and `timed` exchanges with multiple cold inputs.
        ref_ash = ls.build_reference_zones(
            zones={
                "hot": ["ash_gate_a", 16_384 - 64, "ash_gate_b", 16_384 - 64],
                "warm": ["sample", "timed"],
                "cold": ["c1", "c2", "c3", "c4"],
            },
            sizes={
                "ash_gate_a": 64,
                "ash_gate_b": 64,
                "sample": 64,
                "timed": 32,
                "c1": 32,
                "c2": 32,
                "c3": 16,
                "c4": 16,
            },
            alignments={
                "ash_gate_a": 4,
                "ash_gate_b": 4,
                "sample": 4,
                "timed": 4,
                "c1": 4,
                "c2": 4,
                "c3": 2,
                "c4": 2,
            },
            owners={
                "ash_gate_a": ("AshCloud",),
                "ash_gate_b": ("AshCloud",),
                "sample": ("AshCloud",),
                "timed": ("AshCloud",),
            },
            gated=("ash_gate_a", "ash_gate_b"),
            start=0x60010000,
            cold_offset=256,
        )
        ash_runs: list[lr.ByteRun] = []
        for _ in range(150):
            ash_runs.extend([
                lr.ByteRun("ash_gate_a", 0, 32, 1, 0x60010000),
                lr.ByteRun("ash_gate_b", 0, 32, 1, 0x60014000),
                lr.ByteRun("sample", 0, 32, 1, 0x60018000),
            ])
        ash_trace = make_trace("w_ash", tuple(ash_runs), anchor_us=61_317.0)
        res_ash = ls.run_seeded_local_search(
            ref_ash,
            [ls.SearchWorkload("w_ash", "AshCloud", trace=ash_trace, allowances_us=200.0)],
            model=model,
            min_gain_us=500.0,
            seeds=(3, 5),
            budgets=ls.SearchBudgets(max_candidates=32, max_steps_per_seed=10),
        )
        self.assertEqual(res_ash.status, "shortlisted")
        self.assertEqual(res_ash.shortlist[0].total_refills_by_workload["w_ash"], 3)

        # Knotwork callback ExtTSP ordering places hot common callbacks contiguously.
        ordered = ls.cache_directed_chain_order(
            ["cb_ornament", "cb_common_2", "cb_common_1"],
            {"cb_ornament": 64, "cb_common_1": 64, "cb_common_2": 64},
            {("cb_common_1", "cb_common_2"): 5_000.0, ("cb_common_2", "cb_ornament"): 10.0},
        )
        self.assertEqual(ordered, ["cb_common_1", "cb_common_2", "cb_ornament"])

    def test_floor_skip_diverse_shortlist_and_wider_moves_diagnostic(self) -> None:
        # `w_sat` reaches the Belady floor with two lines in set 0.
        # `w_triple` pins three gated lines in set 2 and needs wider moves.
        # `w_mov` admits fixes in two distinct intervals.
        ref = ls.build_reference_zones(
            zones={
                "hot": [
                    "m_hot",
                    "m_pad1",
                    16_384 - 64,
                    "g1",
                    32,
                    "p_a",
                    16_384 - 96,
                    "g2",
                    32,
                    "p_b",
                    16_384 - 32,
                    "p_c",
                ],
                "warm": ["w_partner_1", "w_partner_2"],
                "cold": ["c_partner_1", "c_partner_2"],
            },
            sizes={
                "m_hot": 32,
                "m_pad1": 32,
                "g1": 32,
                "p_a": 32,
                "g2": 32,
                "p_b": 32,
                "p_c": 32,
                "w_partner_1": 32,
                "w_partner_2": 32,
                "c_partner_1": 32,
                "c_partner_2": 32,
            },
            alignments={k: 32 for k in (
                "m_hot", "m_pad1", "g1", "p_a", "g2", "p_b", "p_c",
                "w_partner_1", "w_partner_2", "c_partner_1", "c_partner_2",
            )},
            gated=("g1", "g2", "p_a", "p_b", "p_c"),
            start=0x60010000,
            cold_offset=256,
        )
        sat_runs = (
            lr.ByteRun("g1", 0, 32, 10, 0x60014000),
            lr.ByteRun("g2", 0, 32, 10, 0x60018000),
        )
        triple_runs = tuple(
            run
            for _ in range(50)
            for run in (
                lr.ByteRun("p_a", 0, 32, 1, 0x60014040),
                lr.ByteRun("p_b", 0, 32, 1, 0x60018040),
                lr.ByteRun("p_c", 0, 32, 1, 0x6001C040),
            )
        )
        mov_runs = tuple(
            run
            for _ in range(50)
            for run in (
                lr.ByteRun("m_hot", 0, 32, 1, 0x60010000),
                lr.ByteRun("g1", 0, 32, 1, 0x60014000),
                lr.ByteRun("g2", 0, 32, 1, 0x60018000),
            )
        )
        model = lr.ModelRecord("lru", True, (10.0, 10.0), (10.0, 10.0), True)
        res = ls.run_seeded_local_search(
            ref,
            [
                ls.SearchWorkload("w_sat", "Sat", trace=make_trace("w_sat", sat_runs, anchor_us=45_000.0)),
                ls.SearchWorkload("w_triple", "Triple", trace=make_trace("w_triple", triple_runs, anchor_us=56_000.0)),
                ls.SearchWorkload("w_mov", "Mov", trace=make_trace("w_mov", mov_runs, anchor_us=58_000.0)),
            ],
            model=model,
            min_gain_us=100.0,
            seeds=(1, 2, 3),
            shortlist_size=3,
            budgets=ls.SearchBudgets(max_candidates=24, max_steps_per_seed=8),
        )
        self.assertIn("w_sat", res.skipped_below_floor_workloads)
        wider_ids = [w.workload_id for w in res.wider_moves_candidates]
        self.assertIn("w_triple", wider_ids)
        self.assertGreaterEqual(len(res.shortlist), 2)
        self.assertNotEqual(
            res.shortlist[0].changed_interval_signature,
            res.shortlist[1].changed_interval_signature,
        )


class FinalistRelinkTests(unittest.TestCase):
    def test_relink_benchmark_requires_the_complete_shortlist_and_evidence(self):
        roster = ["Knotwork", *(f"effect{i}" for i in range(45))]
        manifest = {"playlist": roster, "gates": {e: ["g"] for e in [*roster, "Knotwork.columns"]}}
        workloads = [ls.SearchWorkload(e, e) for e in roster]
        reports = {str(i): {
            "completed": True, "passed": True,
            "shortlist_finalist": {"candidate_id": str(i), "hex_sha256": str(i) * 64},
            "finalist_hex_sha256": str(i) * 64, "recomputed_floors": {
                w: {"two_way_refills": 3, "optimal_refills": 2, "accesses": 10} for w in roster
            },
        } for i in range(4)}
        self.assertEqual(layout_relink.relink_qualification(reports, manifest, workloads)["status"], "pass")
        pair = {key: reports[key] for key in ("0", "1")}
        qualification = layout_relink.relink_qualification(pair, manifest, workloads, expected_finalists=2)
        self.assertEqual(qualification["status"], "pass")
        self.assertEqual(qualification["verified_finalist_ids"], ["0", "1"])
        failing = {**pair, "0": {**pair["0"], "passed": False}}
        qualification = layout_relink.relink_qualification(failing, manifest, workloads, expected_finalists=2)
        self.assertEqual(qualification["status"], "fail")
        self.assertFalse(qualification["roster_reasons"])
        self.assertEqual(qualification["verified_finalist_ids"], ["1"])
        self.assertEqual(layout_relink.relink_qualification(reports, manifest, [])["status"], "unverified")
        workloads[0] = replace(workloads[0], is_transition=True)
        self.assertEqual(layout_relink.relink_qualification(reports, manifest, workloads)["status"], "unverified")
        workloads[0] = replace(workloads[0], warmup_runs=(lr.ByteRun("g", 0, 2),))
        self.assertEqual(layout_relink.relink_qualification(reports, manifest, workloads)["status"], "pass")
        del reports["0"]["recomputed_floors"]["Knotwork"]
        self.assertEqual(layout_relink.relink_qualification(reports, manifest, workloads)["status"], "unverified")
        reports["0"]["passed"] = False
        self.assertEqual(layout_relink.relink_qualification(reports, manifest, workloads)["status"], "fail")
        del reports["0"]
        self.assertEqual(layout_relink.relink_qualification(reports, manifest, workloads)["status"], "unverified")

    def test_relinked_gates_count_distinct_physical_lines(self):
        manifest = {"inputs": {s: {} for s in "abc"}, "gates": {"Knotwork.columns": list("abc")}}
        placement = {"a": (0x60000000, 8), "b": (0x60000008, 8), "c": (0x60004000, 8)}
        self.assertFalse(layout_relink._relink_manifest_issues(manifest, placement))
        placement["b"] = (0x60008000, 8)
        self.assertIn("Knotwork.columns", layout_relink._relink_manifest_issues(manifest, placement)[0])

    def test_verify_relinked_finalist_updates_veneers_and_recomputes_floor(self) -> None:
        recipe = {
            "schema": 1,
            "inputs": {"a": ["1" * 64, 32, 32, ["ForkFest"]], "b": ["2" * 64, 32, 32, ["ForkFest"]]},
            "intervals": [{"zone": "hot", "anchor": "previous_end", "before": ["a", "b"], "after": ["b", "a"]}],
        }
        ref_img = lr.ImageRecord(
            source_tree="t" * 40,
            source_commit="c" * 40,
            toolchain="gcc-11",
            flags=("-O2",),
            object_digests={"ForkFest.o": "d" * 64},
            playlist=("ForkFest",),
            recipe={"schema": 1, "inputs": {}, "intervals": []},
            recipe_status="applied",
            elf_sha256="e1" * 32,
            map_sha256="m1" * 32,
            hex_sha256="a1" * 32,
            manifest_sha256="f1" * 32,
        )
        fin_img = lr.ImageRecord(
            source_tree="t" * 40,
            source_commit="c" * 40,
            toolchain="gcc-11",
            flags=("-O2",),
            object_digests={"ForkFest.o": "d" * 64},
            playlist=("ForkFest",),
            recipe=recipe,
            recipe_status="applied",
            elf_sha256="e2" * 32,
            map_sha256="m2" * 32,
            hex_sha256="a2" * 32,
            manifest_sha256="f2" * 32,
        )
        ref_manifest = {
            "schema": 1,
            "playlist": ["ForkFest"],
            "regions": {hl.FLASH_OUTPUT: [0x60010000, 0x10000, "r" * 64]},
            "inputs": {
                "a": {"address": 0x60010000, "size": 32, "owners": ["ForkFest"], "sha256": "s1" * 32},
                "b": {"address": 0x60010020, "size": 32, "owners": ["ForkFest"], "sha256": "s2" * 32},
                "g": {"address": 0x60014000, "size": 32, "owners": ["ForkFest"], "sha256": "s3" * 32},
            },
            "veneers": {
                "v_stub": {"address": 0x60018000, "size": 8, "owners": ["ForkFest"], "sha256": "v1" * 32},
            },
            "gates": {"ForkFest": ["g"]},
        }
        # Relink places `a` in set 1 and `v_stub` in set 2.
        fin_manifest = json.loads(json.dumps(ref_manifest))
        fin_manifest["inputs"]["b"]["address"] = 0x60010000
        fin_manifest["inputs"]["a"]["address"] = 0x60010020
        fin_manifest["veneers"]["v_stub"]["address"] = 0x60018040

        runs = tuple(
            r
            for _ in range(20)
            for r in (
                lr.ByteRun("a", 0, 32, 1, 0x60010000),
                lr.ByteRun("g", 0, 32, 1, 0x60014000),
                lr.ByteRun("veneer:v_stub", 0, 8, 1, 0x60018000),
            )
        )
        trace = make_trace("w_fork", runs, anchor_us=57_000.0)
        model = lr.ModelRecord("lru", True, (5.0, 5.0), (5.0, 5.0), True)
        predicted_pl = {
            "b": (0x60010000, 32),
            "a": (0x60010020, 32),
            "g": (0x60014000, 32),
        }
        ver = layout_relink.verify_relinked_finalist(
            candidate_id="cand_01",
            reference_image=ref_img,
            reference_manifest=ref_manifest,
            finalist_image=fin_img,
            finalist_manifest=fin_manifest,
            proposed_recipe=recipe,
            predicted_placement=predicted_pl,
            workloads=[ls.SearchWorkload("w_fork", "ForkFest", trace=trace, allowances_us=200.0)],
            model=model,
        )
        self.assertTrue(ver.passed)
        self.assertIn("w_fork", ver.recomputed_floors)
        self.assertIsNotNone(ver.shortlist_finalist)
        assert ver.shortlist_finalist is not None
        self.assertEqual(ver.shortlist_finalist.affected_workloads, ("w_fork",))

        schema2 = {"schema": 2, "zones": {"hot": ["g"], "warm": [], "cold": ["a", "b"]}}
        final = replace(fin_img, recipe=schema2)
        placement = lm.placement_from_manifest(fin_manifest)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "fork.json"
            trace = replace(trace, windows=trace.windows + (replace(trace.windows[0], frame=3),))
            path.write_text(json.dumps(trace.to_dict()))
            args = dict(
                candidate_id="global", reference_image=ref_img, reference_manifest=ref_manifest,
                finalist_image=final, finalist_manifest=fin_manifest, proposed_recipe=schema2,
                predicted_placement=placement, cold_selectors=("a", "b"),
                workloads=[ls.SearchWorkload("w_fork", "ForkFest", trace_path=path)],
                schema2_extra_placement={"veneer:v_stub": placement["veneer:v_stub"]}, model=model,
            )
            checked = layout_relink.verify_relinked_finalist(**args)
            self.assertTrue(checked.passed, checked.reasons)
            floor = checked.recomputed_floors["w_fork"]
            self.assertEqual(floor.two_way_refills, 6)
            self.assertEqual(floor.vs_optimal.two_way_misses, 6)
            warm = replace(args["workloads"][0], is_transition=True, warmup_runs=(lr.ByteRun("a", 0, 32),))
            checked = layout_relink.verify_relinked_finalist(**dict(args, workloads=[warm]))
            self.assertTrue(checked.passed, checked.reasons)
            self.assertEqual(checked.recomputed_floors["w_fork"].two_way_refills, 4)
            previous = replace(warm, warmup_runs=(), warmup_path=path, warmup_frame=3)
            checked = layout_relink.verify_relinked_finalist(**dict(args, workloads=[previous]))
            self.assertTrue(checked.passed, checked.reasons)
            self.assertEqual(checked.recomputed_floors["w_fork"].two_way_refills, 0)
            bad_frame = replace(previous, warmup_frame=99)
            self.assertFalse(layout_relink.verify_relinked_finalist(**dict(args, workloads=[bad_frame])).passed)
            bad = replace(warm, warmup_runs=(lr.ByteRun("veneer:deleted", 0, 2),))
            self.assertFalse(layout_relink.verify_relinked_finalist(**dict(args, workloads=[bad])).passed)
            missing_hash = {**fin_manifest, "veneers": {"v_stub": {"address": 0x60018040, "size": 8}}}
            rejected = layout_relink.verify_relinked_finalist(**dict(args, finalist_manifest=missing_hash))
            self.assertFalse(rejected.passed)
            self.assertIn("invalid relinked veneer", rejected.reasons[0])
            drift = layout_relink.verify_relinked_finalist(
                **args, diagnostic_callees={"a": ("b",)}, target_callees={"a": ("g",)}
            )
            self.assertFalse(drift.passed)
            self.assertTrue(any("callees" in r for r in drift.reasons))
            missing = layout_relink.verify_relinked_finalist(
                **dict(args, reference_manifest={**ref_manifest, "veneers": {}})
            )
            self.assertFalse(missing.passed)
            self.assertTrue(any("missing trace selector" in r for r in missing.reasons))
            args["schema2_extra_placement"] = {"veneer:v_stub": (0x60018000, 8)}
            args["predicted_placement"] = {**placement, "a": (0x60010024, 32)}
            rejected = layout_relink.verify_relinked_finalist(**args)
            self.assertFalse(rejected.passed)
            self.assertTrue(any("phase" in r for r in rejected.reasons))
            self.assertTrue(any("'a' drifted" in r for r in rejected.reasons))


class FlashLayoutCliTests(unittest.TestCase):
    def setUp(self) -> None:
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def _write_log(self, name: str, hex_sha: str, draw0: int, draw1: int, *, segment: int = 0) -> Path:
        payload = (
            f"profile selected index=0 segment={segment} role=standalone rows=2 rpm=480\n"
            "build idx=0 build=50 window=50 budget=100 margin=50 us\n"
            f"ft {draw0} 2\n"
            "build idx=1 build=40 window=50 budget=100 margin=50 us\n"
            f"ft {draw1} 2\n"
            "build idx=0 build=50 window=50 budget=100 margin=50 us\n"
        )
        return write_capture(self.root / name, payload, hex_sha256=hex_sha, serial="SER-1")

    def replay(self, spec: dict) -> dict:
        replay_in = self.root / "replay.json"
        replay_out = self.root / "report.json"
        replay_in.write_text(json.dumps(spec), encoding="utf-8")
        self.assertEqual(fl_cli.main([
            "replay", "--input", str(replay_in), "--output", str(replay_out)
        ]), 0)
        return json.loads(replay_out.read_text(encoding="utf-8"))

    def test_replay_floors_sum_independent_windows(self) -> None:
        placement = {s: [0x60010000 + i * hl.CACHE_WAY_BYTES, 32] for i, s in enumerate("abc")}
        runs = tuple(lr.ByteRun(s, 0, 32, 1, address) for s, (address, _) in placement.items())
        trace = make_trace("ForkFest", runs, anchor_us=55_000.0)
        window = trace.windows[0]
        trace = replace(trace, windows=(window, replace(window, frame=window.frame + 1)))
        report = self.replay({
            "reference": placement,
            "workloads": [{"workload_id": trace.workload_id, "trace": trace.to_dict()}],
        })
        floor = report["floors"][trace.workload_id]
        self.assertEqual(floor["two_way_refills"], 6)
        self.assertEqual(floor["optimal_refills"], 6)
        self.assertEqual(floor["fa_lru_refills"], 6)
        self.assertEqual(floor["refills_above_floor"], 0)
        self.assertEqual(floor["recoverable_us"], 0)

    def test_validate_and_replay_round_trip_compressed_traces(self) -> None:
        trace = make_trace("ForkFest", (lr.ByteRun("a", 0, 32, 1, 0x60010000),), anchor_us=55_000.0)
        path = self.root / "trace.json.gz"
        at.write_trace_json(path, trace.to_dict())
        spec = self.root / "validate.json"
        spec.write_text(json.dumps({
            "mode": "validate",
            "trace": str(path),
            "device_observation": {"frame_draw_counts": {"2": 1}},
            "recorded_frame_draw_counts": {"2": 1},
        }), encoding="utf-8")
        for name in ("validated.json", "validated.json.gz"):
            with self.subTest(output=name):
                out = self.root / name
                self.assertEqual(fl_cli.main(["trace", "--input", str(spec), "--output", str(out)]), 0)
                self.assertTrue(at.read_trace_json(out)["device_validated"])
                report = self.replay({
                    "reference": {"a": [0x60010000, 32]},
                    "workloads": [{"workload_id": trace.workload_id, "trace": str(out)}],
                })
                self.assertEqual(report["floors"][trace.workload_id]["two_way_refills"], 1)

    def test_replay_holds_only_moves_affecting_unknown_workloads(self) -> None:
        base = 0x60010000
        trace = make_trace("ForkFest", (lr.ByteRun("a", 0, 16, 1, base),), anchor_us=50_000)
        unknown = make_trace("AshCloud:s0", (lr.ByteRun("b", 0, 16, 1, base + 64),), anchor_us=45_000)

        def manifest(a: int, b: int) -> dict:
            return {
                "schema": 1, "playlist": ["ForkFest", "AshCloud"],
                "regions": {}, "gates": {}, "veneers": {},
                "inputs": {
                    "a": {"address": a, "size": 16, "sha256": "a" * 64, "owners": ["ForkFest"]},
                    "b": {"address": b, "size": 16, "sha256": "b" * 64, "owners": ["AshCloud"]},
                },
            }

        for quarantined in (False, True):
            with self.subTest(quarantined=quarantined):
                ranking = self.replay({
                    "reference": manifest(base, base + 64),
                    "candidates": {
                        "private": manifest(base + 32, base + 64),
                        "moved": manifest(base, base + 96),
                        "shared": manifest(base + 80, base + 64),
                    },
                    "workloads": [
                        {"workload_id": trace.workload_id, "trace": trace.to_dict()},
                        {"workload_id": unknown.workload_id, "trace": unknown.to_dict() if quarantined else None},
                    ],
                    "quarantined_workloads": [unknown.workload_id] if quarantined else [],
                })["ranking"]
                self.assertCountEqual(ranking["held_candidates"], ["moved", "shared"])
                self.assertEqual(ranking["scheduled_measurements"], [unknown.workload_id])

    def test_full_audit_replay_rejects_a_workload_outside_the_playlist(self) -> None:
        def manifest(b: int) -> dict:
            return {
                "schema": 1, "playlist": ["ForkFest", "AshCloud"],
                "regions": {}, "gates": {}, "veneers": {},
                "inputs": {"b": {"address": b, "size": 16, "sha256": "b" * 64, "owners": ["AshCloud"]}},
            }

        workload = {"workload_id": "slot:0:AshCloud#0:boot"}
        spec = {
            "reference": manifest(0x60010000),
            "candidates": {"moved": manifest(0x60010020)},
            "workloads": [workload],
        }
        replay_in = self.root / "replay.json"
        replay_out = self.root / "report.json"
        replay_in.write_text(json.dumps(spec), encoding="utf-8")
        with redirect_stderr(io.StringIO()) as stderr:
            self.assertEqual(fl_cli.main([
                "replay", "--input", str(replay_in), "--output", str(replay_out)
            ]), 2)
        self.assertIn(f"{workload['workload_id']}: effect 'slot' is not in the reference playlist",
                      stderr.getvalue())
        self.assertFalse(replay_out.exists())

        workload["effect"] = "AshCloud"
        self.assertEqual(self.replay(spec)["ranking"]["held_candidates"], ["moved"])

    def test_replay_holds_unknowns_on_moves_without_a_full_audit(self) -> None:
        for reference, moved in (
            ({"a": [0x60010000, 32]}, {"a": [0x60010020, 32]}),
            ({"inputs": {"a": {"address": 0x60010000, "size": 32}}},
             {"inputs": {"a": {"address": 0x60010020, "size": 32}}}),
        ):
            with self.subTest(reference=reference):
                ranking = self.replay({
                    "reference": reference,
                    "candidates": {"moved": moved, "same": reference},
                    "workloads": [{"workload_id": "AshCloud"}],
                })["ranking"]
                self.assertEqual(ranking["held_candidates"], ["moved"])
                self.assertEqual(ranking["scheduled_measurements"], ["AshCloud"])

    def test_ranking_report_explains_its_order_and_limit(self) -> None:
        def layout(name: str, x: int, y: int) -> lm.CandidateLayout:
            return lm.CandidateLayout(name, {
                wid: lm.WorkloadEvaluation(
                    "ordered", predicted_peak_u_us=peak, anchor_peak_us=57_000,
                    assumption_peaks_us={"lru/warmup": peak + 100},
                )
                for wid, peak in (("x", x), ("y", y))
            })

        report = fl_cli._serialize_ranking(lm.rank_candidates([
            layout("reference", 57_000, 57_000),
            layout("even", 55_900, 55_000),
            layout("lopsided", 56_000, 50_000),
        ], objective="headroom_value"))
        rows = report["ranked"]
        self.assertEqual([row["candidate_id"] for row in rows], ["lopsided", "even", "reference"])
        self.assertLess(rows[0]["min_headroom_us"], rows[1]["min_headroom_us"])
        values = [row["headroom_value"] for row in rows]
        self.assertEqual(values, sorted(values, reverse=True))
        self.assertEqual((rows[0]["limiting_workload"], rows[0]["limiting_assumption"]),
                         ("x", "lru/warmup"))

    def test_replay_requires_frame_or_workload_anchor(self) -> None:
        trace = make_trace("ForkFest", (lr.ByteRun("a", 0, 32, 1, 0x60010000),), anchor_us=None)
        workload = {"workload_id": trace.workload_id, "trace": trace.to_dict()}
        spec = {"reference": {"a": [0x60010000, 32]}, "workloads": [workload]}
        replay_in = self.root / "replay.json"
        replay_out = self.root / "report.json"
        replay_in.write_text(json.dumps(spec), encoding="utf-8")
        with redirect_stderr(io.StringIO()) as stderr:
            self.assertEqual(fl_cli.main([
                "replay", "--input", str(replay_in), "--output", str(replay_out)
            ]), 2)
        self.assertIn("missing frame or slot anchor_us", stderr.getvalue())
        self.assertFalse(replay_out.exists())

        workload["anchor_peak_us"] = 51_000
        self.assertEqual(self.replay(spec)["ranking"]["ranked"][0]["max_u_us"], 51_000)

    def test_replay_uses_objective_for_control_allowance(self) -> None:
        reference = {"a": [0x60010000, 32], "b": [0x60014000, 32], "c": [0x60018020, 32]}
        conflict = {**reference, "c": [0x60018000, 32]}
        runs = tuple(lr.ByteRun(s, 0, 32, 1, reference[s][0]) for s in "abcabc")
        trace = make_trace("ForkFest", runs, anchor_us=45_000)
        spec = {
            "reference": reference,
            "candidates": {"conflict": conflict},
            "workloads": [{"workload_id": trace.workload_id, "trace": trace.to_dict()}],
            "model": {
                "replacement_policy": "lru",
                "policy_measured": True,
                "sequential_refill_cost_us": [1000, 1000],
                "nonsequential_refill_cost_us": [1000, 1000],
                "refill_cost_measured": True,
            },
        }
        for options, rejected in (({}, []), ({"objective": "headroom_value"}, []),
                                  ({"objective": "max_min"}, ["conflict"])):
            with self.subTest(options=options):
                ranking = self.replay({**spec, **options})["ranking"]
                self.assertEqual(ranking["inadmissible_candidates"], rejected)

    def test_replay_rejects_unsupported_trace_and_warmup_inputs(self) -> None:
        replay_in = self.root / "replay.json"
        replay_out = self.root / "report.json"
        for field, value in (
            ("trace_path", "capture.json.gz"),
            ("warmup_runs", [lr.ByteRun("predecessor", 0, 2).to_dict()]),
            ("warmup_path", "predecessor.json.gz"),
            ("is_transition", True),
        ):
            with self.subTest(field=field), redirect_stderr(io.StringIO()) as stderr:
                replay_in.write_text(json.dumps({
                    "reference": {},
                    "workloads": [{"workload_id": "ForkFest", field: value}],
                }), encoding="utf-8")
                self.assertEqual(fl_cli.main([
                    "replay", "--input", str(replay_in), "--output", str(replay_out)
                ]), 2)
                self.assertIn("ForkFest: replay does not support", stderr.getvalue())
                self.assertFalse(replay_out.exists())

    def test_trace_addresses_may_be_integers_or_hex_strings(self) -> None:
        base = 0x60010000
        code = _pack_thumb16(0x2005, 0x4770)  # movs r0, #5; bx lr
        digest = hashlib.sha256(code).hexdigest()
        for address in (base, hex(base)):
            with self.subTest(address=address):
                spec = self.root / "spec.json"
                out = self.root / "trace.json"
                spec.write_text(json.dumps({
                    "mode": "emulator",
                    "segments": {str(address): code.hex()},
                    "manifest": {
                        "regions": {hl.FLASH_OUTPUT: [base, 32, digest]}, "veneers": {},
                        "inputs": {"a": {"address": base, "size": len(code), "sha256": digest}},
                    },
                    "diagnostic_image_sha256": "1" * 64,
                    "workload_id": "w",
                    "entry_pc": address,
                    "render_buffer": [address, 4],
                    "device_observation": {"frames": {"2": {
                        "render_hash": at.MemoryHarness({base: code}).render_hash(base, 4),
                    }}},
                }), encoding="utf-8")
                self.assertEqual(fl_cli.main(["trace", "--input", str(spec), "--output", str(out)]), 0)
                self.assertTrue(at.read_trace_json(out)["render_output_matched"])

    def test_search_addresses_may_be_integers_or_hex_strings(self) -> None:
        start, veneer = 0x60020000, 0x60030000
        spec = self.root / "spec.json"
        built = []
        for i, read in enumerate((int, hex)):
            spec.write_text(json.dumps(self._search_spec() | {
                "start": read(start), "extra_placement": {"veneer:v": [read(veneer), 8]},
                "workloads": [],
            }), encoding="utf-8")
            with patch.object(ls, "build_reference_zones", wraps=ls.build_reference_zones) as build:
                self.assertEqual(fl_cli.main([
                    "search", "--input", str(spec), "--output-dir", str(self.root / f"out{i}"),
                ]), 0)
            options = build.call_args_list[0].kwargs
            built.append((options["start"], options["extra_placement"]))
        self.assertEqual(built, [(start, {"veneer:v": (veneer, 8)})] * 2)

    def test_search_rejects_unsupported_budgets(self) -> None:
        spec = self.root / "spec.json"
        spec.write_text(json.dumps({"budgets": {"max_relinks": 2}}), encoding="utf-8")
        with redirect_stderr(io.StringIO()) as stderr:
            self.assertEqual(fl_cli.main([
                "search", "--input", str(spec), "--output-dir", str(self.root / "out"),
            ]), 2)
        self.assertIn("unsupported search budgets: max_relinks", stderr.getvalue())

    def test_search_rejects_baseline_options_without_private_mode(self) -> None:
        sweep = ["--baseline-sweep", str(self.root)]
        digest = ["--baseline-hex", "a" * 64]
        for options in (sweep, digest, sweep + digest):
            with self.subTest(options=options), redirect_stderr(io.StringIO()) as stderr:
                self.assertEqual(fl_cli.main([
                    "search", "--input", str(self.root / "spec.json"),
                    "--output-dir", str(self.root / "out"), *options,
                ]), 2)
                self.assertIn("require --isolate-effect or --measured-private", stderr.getvalue())

    def _search_spec(self) -> dict:
        trace = make_trace(
            "w_fork",
            tuple(
                r
                for _ in range(30)
                for r in (
                    lr.ByteRun("s1", 0, 32, 1, 0x60010000),
                    lr.ByteRun("g1", 0, 32, 1, 0x60014000),
                    lr.ByteRun("g2", 0, 32, 1, 0x60018000),
                )
            ),
            anchor_us=58_000.0,
        )
        return {
            "zones": {
                "hot": ["s1", "s2", 16_384 - 64, "g1", 16_384 - 32, "g2"],
                "warm": [],
                "cold": [],
            },
            "sizes": {"s1": 32, "s2": 32, "g1": 32, "g2": 32},
            "alignments": {"s1": 32, "s2": 32, "g1": 32, "g2": 32},
            "gated": ["g1", "g2"],
            "model": {
                "replacement_policy": "lru",
                "policy_measured": True,
                "sequential_refill_cost_us": [10.0, 10.0],
                "nonsequential_refill_cost_us": [10.0, 10.0],
                "refill_cost_measured": True,
            },
            "min_gain_us": 100.0,
            "workloads": [{"workload_id": "w_fork", "effect": "ForkFest", "trace": trace.to_dict()}],
        }

    def test_search_leaves_no_recipe_from_an_earlier_run(self) -> None:
        spec_path = self.root / "spec.json"
        recipe = self.root / "next.json"
        spec = self._search_spec()

        def search(changes: dict) -> dict:
            out = self.root / f"out{len(list(self.root.iterdir()))}"
            spec_path.write_text(json.dumps(spec | changes), encoding="utf-8")
            self.assertEqual(fl_cli.main([
                "search", "--input", str(spec_path), "--output-dir", str(out),
                "--recipe-out", str(recipe), "--cpsat-time-limit-s", "0",
            ]), 0)
            return json.loads((out / "search_report.json").read_text(encoding="utf-8"))

        self.assertTrue(search({})["shortlist_ids"])
        self.assertTrue(recipe.is_file())
        self.assertEqual(search({"budgets": {"max_candidates": 0}})["shortlist_ids"], [])
        self.assertFalse(recipe.exists())

        recipe.write_text("{}", encoding="utf-8")
        args = Namespace(output_dir=self.root, recipe_out=recipe, min_gain_us=None,
                         isolate_effect="ForkFest", baseline_hex=None)
        self.assertEqual(
            fl_cli._write_isolated_trials(args, {"incumbent_recipe": {}}, None, None, []), 1)
        self.assertFalse(recipe.exists())

    def test_measured_search_leaves_no_recipe_from_an_earlier_run(self) -> None:
        spec_path = self.root / "spec.json"
        spec_path.write_text(json.dumps({
            "elf": "probe.elf", "map": "probe.map", "root": ".", "effects": ["ForkFest"],
            "manifest": {"playlist": ["ForkFest"]}, "incumbent_recipe": {"schema": 1},
            "workloads": self._search_spec()["workloads"],
        }), encoding="utf-8")
        out = self.root / "out"
        for options, recipe in (([], out / "measured.json"),
                                (["--recipe-out", str(self.root / "next.json")], self.root / "next.json")):
            for selected, status in (({"schema": 1}, 0), (None, 1)):
                with (
                    self.subTest(options=options, selected=selected),
                    patch.object(fl_cli, "incumbent_placement", return_value={"s1": (0, 32)}),
                    patch.object(hl.Toolchain, "beside", return_value=None),
                    patch.object(hl, "load_program", return_value=(None, None)),
                    patch.object(hl, "column_range", return_value=None),
                    patch.object(hl, "flash_keys", return_value=()),
                    patch.object(hl, "load_alignments", return_value={}),
                    patch.object(ls, "build_reference_state", return_value=None),
                    patch.object(layout_neighborhood, "private_evidence", return_value=({}, {})),
                    patch.object(layout_measured, "select", return_value=(selected, {})),
                ):
                    self.assertEqual(fl_cli.main([
                        "search", "--input", str(spec_path), "--output-dir", str(out),
                        "--measured-private", str(self.root / "trials"),
                        "--baseline-sweep", str(self.root / "sweep"), "--baseline-hex", "a" * 64,
                        *options,
                    ]), status)
                    self.assertEqual(recipe.is_file(), selected is not None)

    def test_write_failure_preserves_existing_ledger(self) -> None:
        ledger = self.root / "ledger.json"
        original = b'{"log_sha256s": ["a"]}'
        ledger.write_bytes(original)
        with patch.object(lc.os, "fsync", side_effect=OSError("disk full")):
            with self.assertRaises(OSError):
                fl_cli.write_json(ledger, {"log_sha256s": ["a", "b"]})
        self.assertEqual(ledger.read_bytes(), original)

    def test_cli_refuses_overwriting_shipping_phantasm_layout_json(self) -> None:
        shipping = TOOLS / "phantasm_layout.json"
        before = shipping.read_bytes()
        dummy_in = self.root / "in.json"
        dummy_in.write_text("{}", encoding="utf-8")
        for command, options in (
            ("replay", ["--output", str(shipping)]),
            ("search", ["--output-dir", str(self.root / "out"), "--recipe-out", str(shipping)]),
        ):
            with self.subTest(command=command), redirect_stderr(io.StringIO()) as stderr:
                self.assertEqual(fl_cli.main([command, "--input", str(dummy_in), *options]), 2)
                self.assertIn("refusing to overwrite shipping baseline recipe", stderr.getvalue())
                self.assertEqual(shipping.read_bytes(), before)

    def test_compare_reports_the_missing_predecessor_and_its_follow_up(self) -> None:
        def capture(name: str, digit: str) -> dict:
            payload = (
                "profile selected index=1 segment=0 role=standalone rows=2 rpm=480\n"
                "build idx=1 build=40 window=50 budget=100 margin=50 us\n"
                "ft 52000 2\n"
                "build idx=0 build=50 window=50 budget=100 margin=50 us\n"
            )
            path = write_capture(self.root / name, payload, hex_sha256=digit * 64, serial="SER-1")
            return {"path": str(path), "run_order": int(digit)}

        spec, out = self.root / "spec.json", self.root / "regression.json"
        spec.write_text(json.dumps({
            "policy": {
                "policy_id": "boot-entry",
                "workloads": [{"workload_id": "w_ash", "effect": "AshCloud", "slot_index": 1,
                               "required_predecessor": "ForkFest"}],
                "allowances_us": [["w_ash", "*", 200]],
            },
            "roster": ["ForkFest", "AshCloud"],
            "candidate_logs": [capture("candidate.log", "1")],
            "control_logs": {name: [capture(f"{name}.log", "2")]
                             for name in ("reference", "last_qualified", "fixed_baseline")},
        }), encoding="utf-8")
        self.assertEqual(fl_cli.main(["compare", "--input", str(spec), "--output", str(out)]), 0)
        report = json.loads(out.read_text(encoding="utf-8"))
        self.assertFalse(report["passed"])
        (missing,) = report["missing_contexts"]
        self.assertEqual(missing["workload_id"], "w_ash")
        self.assertEqual(missing["required_predecessor"], "ForkFest")
        self.assertEqual(missing["observed_predecessors"], ["boot"])
        self.assertTrue(report["scheduled_followups"])
        for item in report["scheduled_followups"]:
            self.assertEqual((item["workload_id"], item["entry_slot_index"]), ("w_ash", 0))

    def test_cli_all_eight_subcommands_end_to_end(self) -> None:
        # 1. `trace`
        code_bytes = _pack_thumb16(0x2005, 0x4770)  # movs r0, #5; bx lr
        manifest = {
            "schema": 1,
            "playlist": ["ForkFest", "AshCloud"],
            "regions": {hl.FLASH_OUTPUT: [0x60010000, 32, hashlib.sha256(code_bytes).hexdigest()]},
            "inputs": {
                "a": {
                    "address": 0x60010000,
                    "size": len(code_bytes),
                    "owners": ["ForkFest"],
                    "sha256": hashlib.sha256(code_bytes).hexdigest(),
                }
            },
            "veneers": {},
            "gates": {},
        }
        trace_spec = self.root / "trace_spec.json"
        trace_out = self.root / "trace_out.json.gz"
        trace_spec.write_text(
            json.dumps({
                "mode": "emulator",
                "segments": {"0x60010000": code_bytes.hex()},
                "manifest": manifest,
                "diagnostic_image_sha256": "1" * 64,
                "workload_id": "w_fork",
                "entry_pc": "0x60010000",
                "frame_numbers": [2],
                "anchor_us_by_frame": {"2": 56_000.0},
                "device_observation": {"source": "teensy40_hardware", "frame_draw_counts": {"2": 2}},
            }),
            encoding="utf-8",
        )
        self.assertEqual(fl_cli.main(["trace", "--input", str(trace_spec), "--output", str(trace_out)]), 0)
        tr_json = at.read_trace_json(trace_out)
        self.assertTrue(tr_json["device_validated"])

        # 2. `replay`
        replay_spec = self.root / "replay_spec.json"
        replay_out = self.root / "replay_out.json"
        replay_spec.write_text(
            json.dumps({
                "model": {
                    "replacement_policy": "lru",
                    "policy_measured": True,
                    "sequential_refill_cost_us": [5.0, 5.0],
                    "nonsequential_refill_cost_us": [5.0, 5.0],
                    "refill_cost_measured": True,
                },
                "reference": {"a": [0x60010000, 4]},
                "candidates": {"cand_1": {"a": [0x60010020, 4]}},
                "workloads": [{"workload_id": "w_fork", "effect": "ForkFest", "trace": str(trace_out)}],
            }),
            encoding="utf-8",
        )
        self.assertEqual(fl_cli.main(["replay", "--input", str(replay_spec), "--output", str(replay_out)]), 0)
        self.assertEqual(json.loads(replay_out.read_text(encoding="utf-8"))["ranking"]["status"], "ranked")

        # 3. `search`
        search_spec = self.root / "search_spec.json"
        search_dir = self.root / "search_out"
        search_spec.write_text(json.dumps(self._search_spec()), encoding="utf-8")
        self.assertEqual(
            fl_cli.main(["search", "--input", str(search_spec), "--output-dir", str(search_dir),
                         "--cpsat-time-limit-s", "0"]),
            0,
        )
        s_rep = json.loads((search_dir / "search_report.json").read_text(encoding="utf-8"))
        self.assertEqual(s_rep["status"], "shortlisted")
        self.assertIs(s_rep["preserve_baseline"], True)
        best = json.loads((search_dir / s_rep["shortlist_files"][0]).read_text())
        self.assertEqual(best["schema"], 2)
        trial = json.loads((search_dir / "trial_record.json").read_text())
        self.assertEqual(len(trial["proposed_intervals"]), sum(map(len, best["zones"].values())))
        self.assertTrue((search_dir / "trial_record.json").is_file())

        # 4. `schedule`
        policy_dict = {
            "policy_id": "pol-cli",
            "workloads": [
                {"workload_id": "w_fork", "effect": "ForkFest", "slot_index": 0, "required_predecessor": "boot"},
                {"workload_id": "w_ash", "effect": "AshCloud", "slot_index": 1, "required_predecessor": "ForkFest"},
            ],
            "allowances_us": [["w_fork", "*", 200], ["w_ash", "*", 200]],
            "target_min_gains_us": {"w_fork": 500},
        }
        sched_spec = self.root / "sched_spec.json"
        sched_out = self.root / "sched_out.json"
        sched_spec.write_text(
            json.dumps({
                "policy": policy_dict,
                "roster": ["ForkFest", "AshCloud"],
                "boards": ["SER-1", "SER-2"],
                "high_risk_workloads": ["w_fork"],
            }),
            encoding="utf-8",
        )
        self.assertEqual(fl_cli.main(["schedule", "--input", str(sched_spec), "--output", str(sched_out)]), 0)
        self.assertGreaterEqual(json.loads(sched_out.read_text(encoding="utf-8"))["count"], 1)

        # 5 & 6. `select` & `compare`
        ctrl_log = self._write_log("ctrl.log", "0" * 64, 56_000, 52_000)
        winner_hex = b"win-hex-bytes"
        winner_sha = hashlib.sha256(winner_hex).hexdigest()
        sel_log = self._write_log("sel_cand.log", winner_sha, 54_000, 52_000)
        ledger_json = self.root / "ledger.json"
        select_spec = self.root / "select_spec.json"
        select_out = self.root / "select_out.json"
        select_spec.write_text(
            json.dumps({
                "policy": policy_dict,
                "roster": ["ForkFest", "AshCloud"],
                "finalists": [{
                    "candidate_id": "cand_1",
                    "hex_sha256": winner_sha,
                    "affected_workloads": ["w_fork"],
                    "predicted_headroom_us": {"w_fork": 6_000.0},
                }],
                "control_logs": {
                    "reference": [str(ctrl_log)],
                    "last_qualified": [str(ctrl_log)],
                    "fixed_baseline": [str(ctrl_log)],
                },
                "candidate_logs_by_workload": {"cand_1:w_fork": [str(sel_log)]},
                "ledger_out": str(ledger_json),
            }),
            encoding="utf-8",
        )
        self.assertEqual(fl_cli.main(["select", "--input", str(select_spec), "--output", str(select_out)]), 0)
        self.assertEqual(json.loads(select_out.read_text(encoding="utf-8"))["winner_id"], "cand_1")

        untargeted = json.loads(select_spec.read_bytes())
        del untargeted["policy"]["target_min_gains_us"]
        select_spec.write_text(json.dumps(untargeted), encoding="utf-8")
        self.assertEqual(fl_cli.main(["select", "--input", str(select_spec), "--output", str(select_out)]), 0)
        refused = json.loads(select_out.read_bytes())
        self.assertIsNone(refused["winner_id"])
        self.assertEqual(refused["policy_issues"], ["missing predeclared target_min_gains_us"])
        self.assertEqual(refused["quarantined_workloads"], [])

        cmp_spec = self.root / "cmp_spec.json"
        cmp_out = self.root / "cmp_out.json"
        cmp_spec.write_text(
            json.dumps({
                "policy": policy_dict,
                "roster": ["ForkFest", "AshCloud"],
                "candidate_logs": [{"path": str(sel_log), "run_order": 1}],
                "control_logs": {
                    "reference": [{"path": str(ctrl_log), "run_order": 2}],
                    "last_qualified": [{"path": str(ctrl_log), "run_order": 2}],
                    "fixed_baseline": [{"path": str(ctrl_log), "run_order": 2}],
                },
            }),
            encoding="utf-8",
        )
        self.assertEqual(
            fl_cli.main(["compare", "--input", str(cmp_spec), "--output", str(cmp_out), "--strict"]),
            0,
        )

        # Recommendation uses sweep logs outside the selection ledger.
        ev_dir = self.root / "fresh_sweep"
        build_meta = {"commit": "a" * 40, "key": "win"}
        write_sweep_dir(
            ev_dir,
            build_meta,
            (53_500, 51_800),
            {"hex": winner_hex, "elf": b"win-elf", "map": b"win-map"},
            serial_prefix="SER-A",
            first_build_us=55,
            next_build_us=35,
        )
        fresh_cand_log = self._write_log("fresh_cand.log", build_meta["hex_sha256"], 53_500, 51_800)
        pol_obj = fl_cli.parse_policy(policy_dict)
        rec_spec = self.root / "rec_spec.json"
        rec_out = self.root / "rec_out.json"
        rec_spec.write_text(
            json.dumps({
                "roster": ["ForkFest", "AshCloud"],
                "challenge": {
                    "winner_hex_sha256": build_meta["hex_sha256"],
                    "winner_recipe": {"schema": 1, "inputs": {}, "intervals": []},
                    "source_tree": "e" * 40,
                    "source_commit": "a" * 40,
                    "baseline_hex_sha256": "0" * 64,
                    "policy_sha256": pol_obj.policy_digest(),
                },
                "build_meta": build_meta,
                "evidence_dir": str(ev_dir),
                "ledger_file": str(ledger_json),
                "current_source_tree": "e" * 40,
                "current_source_commit": "a" * 40,
                "current_baseline_hex_sha256": "0" * 64,
                "regression": {
                    "policy": policy_dict,
                    "candidate_logs": [{"path": str(fresh_cand_log), "run_order": 1}],
                    "control_logs": {
                        "reference": [{"path": str(ctrl_log), "run_order": 2}],
                        "last_qualified": [{"path": str(ctrl_log), "run_order": 2}],
                        "fixed_baseline": [{"path": str(ctrl_log), "run_order": 2}],
                    },
                },
            }),
            encoding="utf-8",
        )
        recommend = ["recommend", "--input", str(rec_spec), "--output", str(rec_out), "--strict"]
        self.assertEqual(fl_cli.main(recommend), 0)
        self.assertTrue(json.loads(rec_out.read_text(encoding="utf-8"))["recommend"])

        challenge_spec = json.loads(rec_spec.read_text(encoding="utf-8"))
        challenge_spec["challenge"]["required_segments"] = [0, 1]
        seg_log = self._write_log("segment1.log", winner_sha, 53_500, 51_800, segment=1)
        challenge_spec["segment_logs"] = {"1": [str(seg_log)]}
        rec_spec.write_text(json.dumps(challenge_spec), encoding="utf-8")
        self.assertEqual(fl_cli.main(recommend), 0)
        self.assertEqual(json.loads(rec_out.read_text(encoding="utf-8"))["verified_segments"], [0, 1])

        rec_spec.write_text(json.dumps(dict(challenge_spec, job_interrupted=True)), encoding="utf-8")
        self.assertEqual(fl_cli.main(recommend), 1)
        self.assertEqual(json.loads(rec_out.read_text(encoding="utf-8"))["status"], "pending")

        challenge_spec["regression"]["candidate_logs"] = [str(sel_log)]
        rec_spec.write_text(json.dumps(challenge_spec), encoding="utf-8")
        with redirect_stderr(io.StringIO()) as stderr:
            self.assertEqual(fl_cli.main(recommend), 2)
        self.assertIn("reused or copied tuning/prior capture", stderr.getvalue())

        # 8. `falsify`
        fals_spec = self.root / "fals_spec.json"
        fals_out = self.root / "fals_out.json"
        fals_spec.write_text(
            json.dumps({
                "shortlist_size": 1,
                "strategies": ["temporal", "planner"],
                "cases": [{
                    "case_id": "c1",
                    "family": "fam_holdout",
                    "held_out": True,
                    "layouts": [
                        {
                            "layout_id": "l_good",
                            "worst_peak_us": 54_000.0,
                            "predicted_peak_us": 54_200.0,
                            "safe_gain": True,
                            "independently_qualified": True,
                            "device_minutes": 1.0,
                        },
                        {
                            "layout_id": "l_bad",
                            "worst_peak_us": 60_500.0,
                            "predicted_peak_us": 58_000.0,
                            "allowance_violated": True,
                            "device_minutes": 1.0,
                        },
                    ],
                    "strategy_rankings": {"temporal": ["l_good", "l_bad"], "planner": ["l_bad", "l_good"]},
                }],
            }),
            encoding="utf-8",
        )
        self.assertEqual(fl_cli.main(["falsify", "--input", str(fals_spec), "--output", str(fals_out)]), 0)
        self.assertEqual(json.loads(fals_out.read_text(encoding="utf-8"))["verdict"], "advance")

    def _compact_trace_fixture(self) -> tuple[lr.TraceRecord, Path, Path]:
        runs = tuple(
            r
            for _ in range(30)
            for r in (
                lr.ByteRun("s1", 0, 32, 1, 0x60010000),
                lr.ByteRun("itcm:helper", 0, 4, 2, 0x10),
                lr.ByteRun("g1", 0, 32, 1, 0x60014000),
                lr.ByteRun("g2", 0, 32, 1, 0x60018000),
            )
        )
        trace = make_trace("w_fork", runs, anchor_us=58_000.0)
        trace_file = self.root / "w_fork.json.gz"
        at.write_trace_json(trace_file, trace.to_dict())
        return trace, trace_file, self.root / "compact_cache"

    def test_compact_trace_replay_matches_reference(self) -> None:
        trace, trace_file, cache_dir = self._compact_trace_fixture()
        cmeta = compact.ensure_compact_trace(trace_file, cache_dir)
        self.assertEqual(cmeta.workload_id, "w_fork")
        self.assertEqual(len(cmeta.windows), 1)
        runs_arr = compact.load_compact_window_runs(cmeta, cmeta.windows[0])

        pl_ref = {
            "s1": (0x60010000, 32),
            "s2": (0x60010020, 32),
            "g1": (0x60014000, 32),
            "g2": (0x60018000, 32),
        }
        pl_new = {
            "s1": (0x60010020, 32),
            "s2": (0x60010000, 32),
            "g1": (0x60014000, 32),
            "g2": (0x60018000, 32),
        }
        ref_lm = lm.full_replay_two_way(trace.windows[0].runs, pl_ref, policy="round_robin")
        ref_cmp, crossings, distance = ls._full_replay_compact_two_way(
            runs_arr, cmeta.selectors, pl_ref, policy="round_robin"
        )
        self.assertEqual(ref_cmp.refills, ref_lm.refills)
        self.assertEqual(ref_cmp.sequential_refills, ref_lm.sequential_refills)
        self.assertEqual(ref_cmp.nonsequential_refills, ref_lm.nonsequential_refills)
        self.assertEqual(ref_cmp.refills_by_set, ref_lm.refills_by_set)

        inc_lm = lm.incremental_replay_two_way(
            ref_lm, trace.windows[0].runs, pl_new, changed_selectors={"s1", "s2"}
        )
        inc_cmp, _, _ = ls._incremental_replay_compact_two_way(
            ref_cmp, runs_arr, cmeta.selectors, pl_new, changed_selectors={"s1", "s2"}
        )
        self.assertEqual(inc_cmp.refills, inc_lm.refills)
        self.assertEqual(inc_cmp.sequential_refills, inc_lm.sequential_refills)
        self.assertEqual(inc_cmp.refill_events_by_set, inc_lm.refill_events_by_set)
        with self.assertRaisesRegex(KeyError, "g1"):
            ls._bucket_compact_runs(runs_arr, cmeta.selectors, {k: v for k, v in pl_new.items() if k != "g1"})
        window = cmeta.windows[0]
        inputs = ("w_fork", str(cmeta.runs_bin_path), ((window.frame, window.byte_offset, window.n_runs),),
                  cmeta.selectors, {window.frame: ref_cmp})
        unchanged = (*inputs, pl_ref, frozenset(), True, False)
        replay = ls._score_compact_wl_worker((*unchanged, False))
        self.assertEqual(replay[3:5], (crossings, distance))
        for _ in range(2):
            self.assertEqual(ls._score_compact_wl_worker((*unchanged, True)), replay)
        args = (*inputs, pl_new, frozenset({"s1"}), True, False)
        full = ls._score_compact_wl_worker((*args, False))
        self.assertEqual(ls._score_compact_wl_worker((*args, True)), full)
        self.assertEqual(inc_cmp.nonsequential_refills, inc_lm.nonsequential_refills)
        self.assertEqual(inc_cmp.refills_by_set, inc_lm.refills_by_set)

    def test_indexed_replay_reuses_every_window_of_the_current_workload(self) -> None:
        trace, _, cache_dir = self._compact_trace_fixture()
        window = trace.windows[0]
        reference = {"s1": (0x60010000, 32), "g1": (0x60014000, 32), "g2": (0x60018000, 32)}

        def workload(name: str, first_frame: int) -> tuple:
            frames = tuple(replace(window, frame=frame, runs=window.runs[: 10 * frame])
                           for frame in range(first_frame, first_frame + 3))
            source = self.root / f"{name}.json.gz"
            at.write_trace_json(source, replace(trace, workload_id=name, windows=frames).to_dict())
            meta = compact.ensure_compact_trace(source, cache_dir)
            states = {
                win.frame: ls._full_replay_compact_two_way(
                    compact.load_compact_window_runs(meta, win), meta.selectors, reference,
                    policy="round_robin",
                )[0] for win in meta.windows
            }
            return (name, str(meta.runs_bin_path),
                    tuple((w.frame, w.byte_offset, w.n_runs) for w in meta.windows),
                    meta.selectors, states)

        def score(source: tuple, address: int, locality: bool) -> None:
            args = (*source, {**reference, "s1": (address, 32)}, frozenset({"s1"}), locality, False)
            indexed = ls._score_compact_wl_worker((*args, True))
            self.assertEqual(indexed, ls._score_compact_wl_worker((*args, False)))

        first, second = workload("first", 2), workload("second", 6)
        index_type = ls.layout_index.ReplayIndex
        built = []

        def build(*args, **options):
            index = index_type(*args, **options)
            built.append(weakref.ref(index))
            return index

        with patch.object(ls.layout_index, "ReplayIndex", side_effect=build):
            for source in (first, second, first):
                score(source, 0x60010020, True)
            self.assertEqual(built, [])
            score(first, 0x60010040, False)
            self.assertEqual(len(built), 3)
            score(first, 0x60010020, False)
            score(first, 0x60010060, True)
            self.assertEqual(len(built), 3)
            score(second, 0x60010020, True)
            score(second, 0x60010040, True)
            self.assertEqual(len(built), 6)
        gc.collect()
        self.assertEqual([index() is None for index in built], [True] * 3 + [False] * 3)

    def test_compact_search_checkpoints_resume(self) -> None:
        trace, trace_file, cache_dir = self._compact_trace_fixture()
        runs = trace.windows[0].runs
        ref_state = ls.build_reference_zones(
            zones={
                "hot": ["s1", "s2", 16_384 - 64, "g1", 16_384 - 32, "g2"],
                "warm": [],
                "cold": [],
            },
            sizes={"s1": 32, "s2": 32, "g1": 32, "g2": 32},
            alignments={"s1": 32, "s2": 32, "g1": 32, "g2": 32},
            gated=["g1", "g2"],
        )
        model = lr.ModelRecord("round_robin", True, (10.0, 10.0), (10.0, 10.0), True)
        wl_lazy = ls.SearchWorkload("w_fork", "ForkFest", trace=None, trace_path=trace_file)
        cp_path = self.root / "search_cp.json"

        res1 = ls.run_seeded_local_search(
            ref_state,
            [wl_lazy],
            model=model,
            min_gain_us=100.0,
            seeds=(1,),
            budgets=ls.SearchBudgets(max_candidates=1, max_steps_per_seed=2),
            objective="headroom_value",
            checkpoint_path=cp_path,
            trace_cache_dir=cache_dir,
        )
        self.assertTrue(cp_path.is_file())
        cp_data = json.loads(cp_path.read_text(encoding="utf-8"))
        self.assertEqual(len(cp_data["candidates"]), len(res1.evaluated_candidates))
        for candidate, entry in zip(res1.evaluated_candidates, cp_data["candidates"], strict=True):
            self.assertEqual(ls._candidate_from_checkpoint(entry, candidate.resolved), candidate)

        res2 = ls.run_seeded_local_search(
            ref_state,
            [wl_lazy],
            model=model,
            min_gain_us=100.0,
            seeds=(1,),
            budgets=ls.SearchBudgets(max_candidates=2, max_steps_per_seed=4),
            objective="headroom_value",
            checkpoint_path=cp_path,
            trace_cache_dir=cache_dir,
        )
        self.assertGreaterEqual(len(res2.evaluated_candidates), len(res1.evaluated_candidates))
        self.assertEqual(res2.status, "shortlisted")

        global_options = dict(
            model=model, solver="cpsat", cpsat_time_limit_s=0, min_gain_us=100.0,
            checkpoint_path=cp_path, trace_cache_dir=cache_dir, objective="headroom_value",
        )
        first = ls.run_seeded_local_search(ref_state, [wl_lazy], **global_options)
        self.assertTrue(first.shortlist)
        log = io.StringIO()
        resumed = ls.run_seeded_local_search(ref_state, [wl_lazy], progress_stream=log, **global_options)
        self.assertIn("resuming exact replay", log.getvalue())
        self.assertEqual(first.ranking, resumed.ranking)
        events = self.root / "candidates.jsonl"
        predecessor = replace(trace, windows=(
            replace(trace.windows[0], runs=(runs[0],)),
        ))
        predecessor_path = self.root / "predecessor.json.gz"
        at.write_trace_json(predecessor_path, predecessor.to_dict())
        warm = replace(
            wl_lazy, warmup_path=predecessor_path, warmup_frame=predecessor.windows[0].frame,
            is_transition=True,
        )
        experiment = dict(global_options, candidate_log_path=events, indexed_replay=True,
                          search_variant="population", coverage_revision="warm", minimum_margin_us=25)
        result = ls.run_seeded_local_search(ref_state, [warm], **experiment)
        self.assertFalse((predecessor_path.parent / ".compact_traces").exists())
        trial = lr.TrialRecord.from_dict(result.trial_record.to_dict())
        self.assertEqual(trial.coverage_revision, "warm")
        self.assertEqual(trial.candidate_log, str(events))
        self.assertTrue(result.shortlist)
        self.assertEqual(trial.static_checks["verified_windows"], len(result.shortlist))
        ls.run_seeded_local_search(ref_state, [warm], **experiment)
        rows = [json.loads(line) for line in events.read_text().splitlines()]
        completed = [row["proposal_id"] for row in rows if row["event"] == "complete"]
        self.assertEqual(len(completed), len(set(completed)))
        self.assertEqual(rows[-1]["proposal_ids"], [item.candidate_id for item in result.shortlist])
        exact_events = self.root / "exact.jsonl"
        exact = dict(experiment, search_variant="population-exact", candidate_log_path=exact_events,
                     checkpoint_path=self.root / "exact.json",
                     elite_recipes=[result.shortlist[0].resolved.recipe])
        refined = ls.run_seeded_local_search(ref_state, [warm], **exact)
        self.assertTrue(refined.shortlist)
        self.assertEqual(refined.ranking, ls.run_seeded_local_search(ref_state, [warm], **exact).ranking)
        records = [json.loads(line) for line in exact_events.read_text().splitlines()]
        self.assertTrue(any(r.get("operator") == "exact-start" for r in records))
        self.assertTrue(any(r["event"] == "exact_private" for r in records))
        experiment["minimum_margin_us"] = 10_000
        blocked = ls.run_seeded_local_search(ref_state, [warm], **experiment)
        self.assertFalse(blocked.shortlist)
        self.assertTrue(blocked.trial_record.static_checks["frontier"]["empty_tested_pool"])
        last = next(row for row in map(json.loads, reversed(events.read_text().splitlines()))
                    if row["event"] == "complete")
        self.assertFalse(last["exact"]["admissible"])
        events.unlink()
        ls.run_seeded_local_search(ref_state, [warm], **experiment)
        self.assertIn('"event":"complete"', events.read_text())
        ls.run_seeded_local_search(ref_state, [wl_lazy], **global_options)
        for stage in ("trg", "search"):
            log = io.StringIO()
            ls.run_seeded_local_search(
                ref_state, [wl_lazy], progress_stream=log, **global_options,
                cache=lc.StageCache(self.root / "cache", bypass=(stage,)),
            )
            self.assertNotIn("resumed", log.getvalue())
            self.assertIn("polishing", log.getvalue())

    def test_interrupted_replay_resumes_under_its_journaled_proposal(self) -> None:
        _, trace_file, cache_dir = self._compact_trace_fixture()
        ref_state = ls.build_reference_zones(
            zones={"hot": ["s1", "s2", 16_384 - 64, "g1", 16_384 - 32, "g2"], "warm": [], "cold": []},
            sizes={"s1": 32, "s2": 32, "g1": 32, "g2": 32},
            alignments={"s1": 32, "s2": 32, "g1": 32, "g2": 32},
            gated=["g1", "g2"],
        )
        model = lr.ModelRecord("round_robin", True, (10.0, 10.0), (10.0, 10.0), True)
        workload = ls.SearchWorkload("w_fork", "ForkFest", trace=None, trace_path=trace_file)
        for variant in ("legacy", "population"):
            with self.subTest(variant=variant):
                events = self.root / f"{variant}.jsonl"
                options = dict(
                    model=model, solver="cpsat", search_variant=variant, cpsat_time_limit_s=0,
                    min_gain_us=100.0, seeds=(1,), budgets=ls.SearchBudgets(max_candidates=3),
                    checkpoint_path=self.root / f"{variant}.json", candidate_log_path=events,
                    trace_cache_dir=cache_dir, objective="headroom_value",
                )
                with patch.object(ls, "_score_compact_wl_worker", side_effect=RuntimeError("killed")), \
                        self.assertRaisesRegex(RuntimeError, "killed"):
                    ls.run_seeded_local_search(ref_state, [workload], **options)
                ls.run_seeded_local_search(ref_state, [workload], **options)
                rows = telemetry.read_events(events)
                outcomes = [r["proposal_id"] for r in rows if r["event"] in ("complete", "rejected")]
                rejected = {r["proposal_id"] for r in rows if r["event"] == "rejected"}
                proposals = [r for r in rows if r["event"] == "proposal"]
                self.assertCountEqual(outcomes, [r["proposal_id"] for r in proposals])
                keys = [r["canonical_key"] for r in proposals if r["proposal_id"] not in rejected]
                self.assertEqual(len(keys), len(set(keys)))

    def test_move_quotas_allow_distant_swaps_and_conflict_coloring(self) -> None:
        # 12 sections in hot + 4 in warm: Move 1 alone could generate >16 local swaps,
        # so reserved quotas must still emit distant cross-zone swaps into free sets.
        hot_names = [f"h{i}" for i in range(12)]
        warm_names = [f"w{i}" for i in range(4)]
        all_names = hot_names + warm_names
        ref_state = ls.build_reference_zones(
            zones={"hot": hot_names, "warm": warm_names, "cold": []},
            sizes={name: 32 for name in all_names},
            alignments={name: 32 for name in all_names},
            gated=[],
        )
        h0_key = ref_state.key_by_selector["h0"]
        h0_set = (ref_state.reference_placement["h0"][0] >> 5) & 511
        w3_set = (ref_state.reference_placement["w3"][0] >> 5) & 511
        props = ls.propose_neighbor_moves(
            ref_state,
            {},
            focus_keys=frozenset({h0_key}),
            rng=random.Random(7),
            max_proposals=16,
            conflicting_sets=frozenset({h0_set}),
            free_sets=frozenset({w3_set}),
        )
        self.assertGreater(len(props), 4)
        # At least one proposal must be a 2-slot distant swap touching warm.
        has_cross_zone = any(
            len(p) == 2 and any(slot[0] == "warm" for slot in p)
            for p in props
        )
        self.assertTrue(has_cross_zone, "expected Move 2 distant cross-zone swap under quotas")

    def test_local_moves_keep_every_section_when_slot_width_and_contents_differ(self) -> None:
        for sizes, hot, cold in (
            ({"t": 64, "a": 32, "b": 32}, ("t",), ("a", "b")),
            ({"p": 32, "q": 32, "a": 32, "b": 4, "c": 28}, ("p", "q"), ("a", "b", "c")),
        ):
            with self.subTest(hot=hot, cold=cold):
                ref = ls.build_reference_zones(
                    {"hot": hot, "cold": cold}, sizes,
                    {name: 32 if size >= 32 else 4 for name, size in sizes.items()},
                )
                hot_slot, cold_slot = ("hot", 0, len(hot)), ("cold", 0, len(cold))
                keys = {zone: tuple(ref.key_by_selector[n] for n in names)
                        for zone, names in (("hot", hot), ("cold", cold))}
                active = {hot_slot: (keys["cold"], "previous_end"),
                          cold_slot: (keys["hot"], "previous_end")}
                for seed in range(8):
                    proposals = ls.propose_neighbor_moves(ref, active, rng=random.Random(seed))
                    self.assertTrue(proposals)
                    for proposal in proposals:
                        placed = []
                        for zone in ("hot", "cold"):
                            entries = list(ref.zones[zone])
                            for (z, start, end), (after, _) in sorted(proposal.items(), reverse=True):
                                if z == zone:
                                    entries[start:end] = after
                            placed += entries
                        self.assertCountEqual(placed, ref.selector_by_key)

    def test_hole_fills_of_exchanged_slots_preserve_the_reference_interval(self) -> None:
        for count in (1, 2):
            with self.subTest(exchanged=count):
                donors = tuple(f"d{i}" for i in range(3 * count))
                names = ("wide0", "narrow0", "spacer", "wide1", "narrow1", *donors)
                ref = ls.build_reference_zones(
                    {"hot": names},
                    {**dict.fromkeys(names[:5], 48), "spacer": 4, **dict.fromkeys(donors, 16)},
                    {**dict.fromkeys(names, 4), "wide0": 16, "wide1": 16},
                    start=0x60010004,
                )
                active = {}
                for i in range(count):
                    wide, narrow = (ref.key_by_selector[f"{name}{i}"] for name in ("wide", "narrow"))
                    active["hot", 3 * i, 3 * i + 1] = (narrow,), "first_input"
                    active["hot", 3 * i + 1, 3 * i + 2] = (wide,), "previous_end"
                ls.resolve_recipe_against_reference(ref, ls.build_recipe_from_intervals(ref, active))
                filled = False
                for seed in range(4):
                    for move in ls.propose_neighbor_moves(
                        ref, active, rng=random.Random(seed), max_proposals=200
                    ):
                        ls.resolve_recipe_against_reference(
                            ref, ls.build_recipe_from_intervals(ref, move)
                        )
                        moved = [slot for slot, value in move.items() if active.get(slot) != value]
                        filled |= len(moved) == count + 1 and all(
                            len(move.get(("hot", 3 * i, 3 * i + 1), ((),))[0]) > 1
                            for i in range(count)
                        )
                self.assertTrue(filled)

    def test_cold_swap_prefers_a_free_cache_set(self) -> None:
        names = ("hot_section", "cold_conflict", "cold_free")
        ref = ls.build_reference_zones(
            {"hot": names[:1], "cold": names[1:]},
            sizes=dict.fromkeys(names, 32),
            alignments=dict.fromkeys(names, 32),
        )
        focus = ref.key_by_selector["hot_section"]
        conflict = (ref.reference_placement["cold_conflict"][0] >> 5) % lm.CACHE_SETS
        free = (ref.reference_placement["cold_free"][0] >> 5) % lm.CACHE_SETS
        proposals = ls.propose_neighbor_moves(
            ref, {}, focus_keys=frozenset({focus}), rng=random.Random(1),
            conflicting_sets=frozenset({conflict}), free_sets=frozenset({free}),
        )
        self.assertEqual(proposals[0][("cold", 1, 2)][0], (focus,))
        self.assertEqual(proposals[1][("cold", 0, 1)][0], (focus,))

    def test_allow_gated_unlocks_gated_moves_while_enforcing_two_lines_per_set(self) -> None:
        # g3 can move to s_ok in set 2. At s_bad in set 0 it would join g1 and g2.
        ref_state = ls.build_reference_zones(
            zones={
                "hot": ["g1", 16_384 - 32, "g2", "g3", "s_ok", 16_384 - 96, "s_bad"],
                "warm": [],
                "cold": [],
            },
            sizes={"g1": 32, "g2": 32, "g3": 32, "s_ok": 32, "s_bad": 32},
            alignments={"g1": 32, "g2": 32, "g3": 32, "s_ok": 32, "s_bad": 32},
            owners={"g1": {"EffectA"}, "g2": {"EffectA"}, "g3": {"EffectA"}},
            gated=["g1", "g2", "g3"],
        )
        g3_key = ref_state.key_by_selector["g3"]
        s_ok_key = ref_state.key_by_selector["s_ok"]
        s_bad_key = ref_state.key_by_selector["s_bad"]
        g3_idx = ref_state.zones["hot"].index(g3_key)
        s_ok_idx = ref_state.zones["hot"].index(s_ok_key)
        s_bad_idx = ref_state.zones["hot"].index(s_bad_key)

        # Safe swap: g3 <-> s_ok (EffectA stays <= 2 lines/set).
        safe_recipe = ls.build_recipe_from_intervals(
            ref_state,
            {
                ("hot", g3_idx, g3_idx + 1): ((s_ok_key,), "previous_end"),
                ("hot", s_ok_idx, s_ok_idx + 1): ((g3_key,), "previous_end"),
            },
        )
        self.assertTrue(safe_recipe.get("allow_gated"))
        resolved = ls.resolve_recipe_against_reference(ref_state, safe_recipe)
        self.assertIn("g3", resolved.changed_selectors)

        # Without allow_gated, hot_layout.recipe_inputs still rejects moving g3.
        no_gate_recipe = {k: v for k, v in safe_recipe.items() if k != "allow_gated"}
        with self.assertRaises(hl.RecipeDrift):
            ls.resolve_recipe_against_reference(ref_state, no_gate_recipe)

        bad_recipe = ls.build_recipe_from_intervals(
            ref_state,
            {
                ("hot", g3_idx, g3_idx + 1): ((s_bad_key,), "previous_end"),
                ("hot", s_bad_idx, s_bad_idx + 1): ((g3_key,), "previous_end"),
            },
        )
        with self.assertRaises(hl.RecipeDrift):
            ls.resolve_recipe_against_reference(ref_state, bad_recipe)
        check = ls.check_incumbent_recipe(ref_state, bad_recipe)
        self.assertFalse(check.compatible)
        self.assertIn("requalify", check.status)

    def test_warm_start_from_pruned_checkpoint_reconstructs_intervals_and_avoids_id_collision(
        self,
    ) -> None:
        ref_state = ls.build_reference_zones(
            zones={
                "hot": ["s1", "s2", "s3", 16_384 - 96, "g1", 16_384 - 32, "g2"],
                "warm": [],
                "cold": [],
            },
            sizes={"s1": 32, "s2": 32, "s3": 32, "g1": 32, "g2": 32},
            alignments={"s1": 32, "s2": 32, "s3": 32, "g1": 32, "g2": 32},
            gated=["g1", "g2"],
        )
        s1_k = ref_state.key_by_selector["s1"]
        s2_k = ref_state.key_by_selector["s2"]
        act = {("hot", 0, 2): ((s2_k, s1_k), "previous_end")}
        rec = ls.build_recipe_from_intervals(ref_state, act)
        reconstructed = ls._active_intervals_from_recipe(ref_state, rec)
        self.assertEqual(reconstructed, act)

        runs = tuple(
            r
            for _ in range(30)
            for r in (
                lr.ByteRun("s1", 0, 32, 1, 0x60010000),
                lr.ByteRun("g1", 0, 32, 1, 0x60014000),
                lr.ByteRun("g2", 0, 32, 1, 0x60018000),
            )
        )
        trace = make_trace("w_fork", runs, anchor_us=58_000.0)
        model = lr.ModelRecord("round_robin", True, (10.0, 10.0), (10.0, 10.0), True)
        wl = ls.SearchWorkload("w_fork", "ForkFest", trace=trace)
        cp_path = self.root / "pruned_cp.json"
        journal_path = self.root / "pruned_cp.jsonl"

        ls.run_seeded_local_search(
            ref_state,
            [wl],
            model=model,
            min_gain_us=100.0,
            seeds=(1,),
            budgets=ls.SearchBudgets(max_candidates=2, max_steps_per_seed=2),
            objective="headroom_value",
            checkpoint_path=cp_path,
            candidate_log_path=journal_path,
        )
        cp_raw = json.loads(cp_path.read_text(encoding="utf-8"))
        cp_raw["candidates"] = cp_raw["candidates"][-1:]
        self.assertEqual(cp_raw["candidates"][0]["candidate_id"], "cand_s1_002")
        cp_path.write_text(json.dumps(cp_raw), encoding="utf-8")

        start = telemetry.read_events(journal_path)[0]
        journal = telemetry.CandidateLog(
            journal_path, start["search_key"], start["seed"], start["coverage_revision"],
            objective=start["objective"],
        )
        journal.propose("cand_s1_003", "cand_s1_002", "local", ("unfinished-recipe",))

        log_buf = io.StringIO()
        res = ls.run_seeded_local_search(
            ref_state,
            [wl],
            model=model,
            min_gain_us=100.0,
            seeds=(1, 2),
            budgets=ls.SearchBudgets(max_candidates=4, max_steps_per_seed=4),
            objective="headroom_value",
            checkpoint_path=cp_path,
            candidate_log_path=journal_path,
            progress_stream=log_buf,
        )
        self.assertIn("warm-starting from cand_s1_002", log_buf.getvalue())
        ids = [c.candidate_id for c in res.evaluated_candidates]
        self.assertEqual(len(ids), len(set(ids)))
        self.assertGreater(len(ids), len(cp_raw["candidates"]))
        self.assertNotIn("cand_s1_003", ids)


if __name__ == "__main__":
    unittest.main()
