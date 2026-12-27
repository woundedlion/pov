# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Tests for seeded local search."""

from __future__ import annotations

from argparse import Namespace
from array import array
from dataclasses import asdict, replace
import gc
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
from compact_oracle import full_replay_compact_two_way  # noqa: E402
from fixtures import (  # noqa: E402
    TempDirCase, conflict_trace, conflict_zones, make_trace, ring_conflict, search_session,
)
import hot_layout as hl  # noqa: E402
import layout_cache as lc  # noqa: E402
import layout_compact as compact  # noqa: E402
import layout_intervals as li  # noqa: E402
import layout_model as lm  # noqa: E402
import layout_records as lr  # noqa: E402
import layout_reference as lref  # noqa: E402
import layout_search as ls  # noqa: E402
import layout_telemetry as telemetry  # noqa: E402


def _two_way_conflict() -> tuple[lref.ReferenceState, lr.ModelRecord]:
    """Reference zones where `s1`, `g1` and `g2` share one cache set, and a round-robin model."""
    ref = lref.build_reference_zones(**conflict_zones())
    return ref, lr.ModelRecord("round_robin", True, (10.0, 10.0), (10.0, 10.0), True)


def _provisional_model() -> lr.ModelRecord:
    """LRU model whose refill costs are estimates."""
    dev_costs = (2_681.0 / 240, 6_944.0 / 600)
    return lr.ModelRecord(
        replacement_policy="lru",
        policy_measured=True,
        sequential_refill_cost_us=dev_costs,
        nonsequential_refill_cost_us=dev_costs,
        refill_cost_measured=False,
    )


class ShortlistTests(unittest.TestCase):
    @staticmethod
    def candidate(name, *, interval=None, shifted=0):
        placement = {
            str(i): (0x60010000 + 64 * i + (32 if i < shifted else 0), 32)
            for i in range(16)
        }
        recipe = lref.ResolvedRecipe(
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


class SearchPhaseTests(TempDirCase):
    """Exercise the phases of a seeded search without running one."""

    MODEL = lr.ModelRecord("round_robin", True, (10.0, 10.0), (10.0, 10.0), True)

    def setUp(self):
        super().setUp()
        # `a`, `g1` and `g2` thrash one set; `b` is alone in the next one.
        names = ("a", "b", "g1", "g2", "idle")
        self.ref = lref.build_reference_zones(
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
            shortlist_size=4, seeds=(1,), budgets=ls.SearchBudgets(),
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
        rules = ls._RankingRules(options.objective, (), None, ls.required_assumptions(options.model))
        scorer = ls._CandidateScorer(self.ref, corpus, options, rules, self.ref.reference_placement)
        self.addCleanup(scorer.close)
        return scorer

    def session(self, *, path=None, journal_path=None, **changes):
        options = self.options(**changes)
        session = ls._SearchSession(
            options, self.scorer(options),
            telemetry.CandidateLog(journal_path, "key", 1, "", rebuild=False),
            ls._SearchCheckpoint(path, {"search_key": "search"}), started_at=ls.time.monotonic(),
        )
        session.score_reference(self.plan({}))
        return session

    def plan(self, active):
        return lref.resolve_recipe_against_reference(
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

    def test_a_fixed_section_separates_its_neighbors_in_both_trace_forms(self):
        names = ("a", "b", "fixed", "a", "fixed", "b", "itcm:f", "a", "veneer:x", "b")
        runs = tuple(lr.ByteRun(name, 0, 4, 1, 0x60010000) for name in names)
        workload = ls.SearchWorkload("w", "Tight", trace=make_trace("w", runs, anchor_us=58_000.0))
        path = self.root / "w.json"
        at.write_trace_json(path, workload.trace.to_dict())
        filed = replace(workload, trace=None, trace_path=path)
        compacted = ls._compact_workload_traces([filed], self.root)
        a, b = (self.ref.key_by_selector[name] for name in "ab")
        for form in (workload, filed):
            self.assertEqual(ls._extract_trace_edges(self.ref, [form], compact_meta_by_id=compacted),
                             {(a, b): 2, (b, a): 1})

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
        incumbent = lref.check_incumbent_recipe(self.ref, ls.build_recipe_from_intervals(self.ref, self.swap()))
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
        manifest = {"schema": 1, "inputs": {"idle": {"address": 0x60020000, "size": 32}},
                    "regions": {lr.ITCM_REGION: [0, 64, "0" * 64]}}
        _, _, anchor = ls._measured_anchor(self.ref, None, None, manifest)
        self.assertEqual(anchor, {**self.ref.reference_placement, **moved, f"itcm:{lr.ITCM_REGION}": (0, 64)})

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

    def test_a_missing_trace_file_stops_the_search(self):
        absent = ls.SearchWorkload("absent", "Unseen", trace_path=self.root / "absent.json")
        with self.assertRaisesRegex(FileNotFoundError, "absent: missing trace"):
            ls.run_layout_search(self.ref, [*self.workloads, absent], model=self.MODEL, objective="max_min")

    def test_moving_a_section_of_an_untraced_workload_holds_the_candidate(self):
        scorer = self.scorer(workloads=[*self.workloads, ls.SearchWorkload("unseen", "Unseen")])
        scorer.score_reference(self.plan({}))
        kept, moved = scorer.score("kept", self.plan(self.swap())), scorer.score("moved", self.plan(self.retire()))
        self.assertEqual(kept.layout.moved_unknown_workloads, ())
        self.assertEqual(moved.layout.moved_unknown_workloads, ("unseen",))
        self.assertTrue(moved.layout.workload_evaluations["unseen"].affected)

    def test_moving_a_predecessors_section_holds_an_unordered_transition(self):
        path = self.root / "previous.json"
        at.write_trace_json(path, self.workload("previous", "Tight", ("idle",), 1.0).trace.to_dict())
        for warmup in (dict(warmup_runs=(lr.ByteRun("idle", 0, 32),)), dict(warmup_path=path, warmup_frame=0)):
            with self.subTest(warmup=list(warmup)):
                entry = ls.SearchWorkload("entry", "Entry", is_transition=True, **warmup)
                scorer = self.scorer(workloads=[*self.workloads, entry])
                scorer.score_reference(self.plan({}))
                self.assertEqual(scorer.score("kept", self.plan(self.swap())).layout.moved_unknown_workloads, ())
                self.assertEqual(scorer.score("moved", self.plan(self.retire())).layout.moved_unknown_workloads,
                                 ("entry",))

    def test_measured_incumbent_that_moves_an_untraced_section_is_not_held(self):
        result, session = search_session(
            self.ref, [*self.workloads, ls.SearchWorkload("unseen", "Unseen")], model=self.MODEL,
            objective="headroom_value", min_gain_us=1e6,
            incumbent_recipe=ls.build_recipe_from_intervals(self.ref, self.retire()),
        )
        candidate, = session.evaluated.values()
        self.assertEqual(candidate.candidate_id, "incumbent")
        self.assertEqual(candidate.layout.moved_unknown_workloads, ())
        self.assertEqual([row.candidate_id for row in result.ranking.ranked], ["incumbent", "reference"])
        self.assertEqual((result.status, result.decision), ("no_gain", "retain_incumbent"))
        self.assertEqual(result.held_candidates, ())
        self.assertEqual(result.ranking.scheduled_measurements, ())

    def test_proposals_adopt_the_incumbents_stub_grouping(self):
        recipe = ls.build_recipe_from_intervals(self.ref, self.swap())
        self.assertNotIn("stub_group_bytes", self.scorer().resolve(dict(recipe)).recipe)
        scorer = self.scorer(self.options(incumbent_recipe={"stub_group_bytes": 4096}))
        self.assertEqual(scorer.resolve(dict(recipe)).recipe["stub_group_bytes"], 4096)

    def test_precomputed_floors_are_rebuilt_whole_or_refused(self):
        def floors(precomputed):
            scorer = ls._CandidateScorer(
                self.ref, self.scorer().corpus, self.options(), None, self.ref.reference_placement,
                precomputed_floors=precomputed)
            self.addCleanup(scorer.close)
            return scorer.baseline.floors

        expected = floors(None)
        saved = json.loads(json.dumps({wid: asdict(floor) for wid, floor in expected.items()}))
        self.assertEqual(floors(saved), expected)
        for name in saved["tight"]:
            damaged = {**saved, "tight": {k: v for k, v in saved["tight"].items() if k != name}}
            with self.subTest(missing=name), self.assertRaisesRegex((TypeError, KeyError), name):
                floors(damaged)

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

    def test_changed_section_owners_discard_saved_candidates(self):
        # `a` thrashes with `g1` and `g2`, shares its line with `n` and can trade places with `c`.
        names = ("a", "n", "c", "g1", "g2")
        sizes = dict.fromkeys(names, 16)
        runs = tuple(lr.ByteRun(n, 0, 16) for n in ("a", "g1", "g2") * 20)
        workloads = [ls.SearchWorkload("tight", "Tight", trace=make_trace("tight", runs, anchor_us=58_000.0)),
                     ls.SearchWorkload("unseen", "Unseen")]

        def disturbed(neighbor_owner):
            ref = lref.build_reference_zones(
                {"hot": ["a", "n", 16_384 - 32, "g1", 16_384 - 16, "g2"], "cold": ["c"]},
                sizes, dict.fromkeys(names, 16), gated=("n", "g1", "g2"), cold_offset=32,
                owners={"a": ("Tight",), "c": ("Tight",), "n": (neighbor_owner,)},
            )
            _, session = search_session(
                ref, workloads, model=self.MODEL,
                min_gain_us=1.0, objective="headroom_value", checkpoint_path=self.root / "search.json",
                budgets=ls.SearchBudgets(max_candidates=1),
            )
            candidate, = session.evaluated.values()
            self.assertEqual(candidate.resolved.changed_selectors, {"a", "c"})
            return candidate.layout.moved_unknown_workloads

        self.assertEqual(disturbed("Tight"), ())
        self.assertEqual(disturbed("Unseen"), ("unseen",))

    def test_stored_floor_keeps_its_counts_and_ignores_retired_keys(self):
        workload = self.workloads[0]
        floor = lm.trace_floor(workload.trace, self.ref.reference_placement, "round_robin", 10.0)
        stored = floor | {"capacity_lines": 1024, "distinct_lines": 3, "vs_optimal": {"accesses": 1}}
        self.assertEqual(vars(ls._floor_from_precomputed_dict(stored)), floor)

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
        with patch.object(ls.time, "monotonic", return_value=0.0) as clock:
            session = self.session(shortlist_size=3, budgets=ls.SearchBudgets(time_limit_s=100.0))
            ring = ls._RingReplay(session, ls._ColoringModel([], {}, {}, {}, {}, {}), {}, [])
            clock.return_value = 50.0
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
            fields = dict(admissible=True, held_for_direct_measurement=False, min_headroom_us=headroom,
                          bottom_three_mean_headroom_us=headroom, max_u_us=0.0, workload_u_us={},
                          workload_headrooms_us={}, headroom_value=headroom / 1000)
            return lm.RankedCandidate("row", **fields | changes)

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

    def test_local_walk_reopens_each_stalled_workload_before_saturation(self):
        search = ls._LocalSearch(self.session(), ["tight", "loose"], {})
        with patch.object(search, "propose", return_value=[]) as propose:
            search.run([])
        attempts = [(call.args[1], call.kwargs["reopen"]) for call in propose.call_args_list]
        self.assertEqual(attempts, [("tight", False), ("loose", False), ("tight", True), ("loose", True)])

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
        ref = lref.build_reference_zones({"hot": ["a"]}, {"a": 32}, {"a": 32})
        incumbent = {**ref.reference_placement, "crt||.fini": (0x60004000, 4),
                     "veneer:a": (0x60001000, 8)}
        # A trailing .fini in the probe cannot predict the two linked islands.
        fini = hl.Section(hl.FLASH_OUTPUT, ".fini", hl.Origin("crt", ""), 0x60002000, 4)
        program = hl.Program([], [fini], [])

        def extras():
            return lref._reference_extras(
                program, incumbent, ref.key_by_selector, {fini.key: 4}, 0x60000000, (),
                0x60000020, 0x60002000, reference=ref.reference_placement,
            )

        self.assertEqual(extras(), {"crt||.fini": (0x60004000, 4), "veneer:a": (0x60001000, 8)})
        incumbent["a"] = (0x60003000, 32)
        self.assertEqual(extras()["crt||.fini"], (0x60002000, 4))

    def test_empty_global_search_replays_local_moves_with_measured_stub_group(self):
        ref, runs = ring_conflict()
        trace = make_trace("k", runs, anchor_us=59000)
        with patch("layout_trg.build_trg", return_value=([], {})):
            result = ls.run_layout_search(
                ref, [ls.SearchWorkload("k", "Knotwork", trace=trace)],
                model=lr.ModelRecord("round_robin", True, (10, 10), (10, 10), True),
                solver="cpsat", incumbent_recipe={"schema": 1, "inputs": {}, "intervals": [],
                                                 "stub_group_bytes": 1164008,
                                                 "stub_order": [["0011223344"]]},
                budgets=ls.SearchBudgets(max_candidates=2, max_steps_per_seed=4),
                objective="max_min",
            )
        self.assertTrue(result.shortlist)
        self.assertEqual(result.shortlist[0].resolved.recipe["stub_group_bytes"], 1164008)
        self.assertEqual(result.shortlist[0].resolved.recipe["stub_order"], [["0011223344"]])

    def test_unplaceable_aligned_gate_falls_back_to_local_moves(self) -> None:
        way = hl.CACHE_WAY_BYTES
        ref = lref.build_reference_zones(
            {"hot": list("abcd")}, {"a": 2 * way - 4, "b": 4, "c": 32, "d": 32}, dict.fromkeys("abcd", 4),
            gated_by_effect={"A": ["a", "b"]},
        )
        runs = tuple(
            lr.ByteRun(name, offset, 4, 1, ref.reference_placement[name][0] + offset)
            for name, offset in (("a", 0), ("a", way), ("c", 0)) * 20
        )
        trace = make_trace("w", runs, anchor_us=59000)
        result = ls.run_layout_search(
            ref, [ls.SearchWorkload("w", "A", trace=trace)],
            model=lr.ModelRecord("lru", True, (10, 10), (10, 10), True),
            solver="cpsat", budgets=ls.SearchBudgets(max_candidates=3, max_steps_per_seed=4), objective="max_min",
        )
        self.assertTrue(result.shortlist)
        for candidate in result.shortlist:
            self.assertEqual(candidate.resolved.recipe["schema"], 1)
            self.assertTrue(lref.gates_hold(ref, ref.gated_by_effect, candidate.resolved.placement, {}))

    def test_wildcard_and_named_controls_share_solver_and_ranking_limits(self) -> None:
        controls = {"fixed": 56_000}
        for overrides, limit in (({"*": 200}, 56_200), ({"*": 200, "fixed": 0}, 56_000)):
            wl = ls.SearchWorkload("w", "W", allowances_us=overrides, control_peaks_us=controls)
            self.assertEqual(ls.peak_limit(wl, 56_100, "max_min"), limit)
            ev = lm.WorkloadEvaluation("ordered", predicted_peak_u_us=limit,
                                       control_peaks_us=controls, allowances_us=overrides)
            self.assertEqual(lm.check_control_allowances("w", ev, 56_100, "max_min"), [])
            over = replace(ev, predicted_peak_u_us=limit + 1)
            self.assertIn("vs fixed", lm.check_control_allowances("w", over, 56_100, "max_min")[0])
        missing = lm.WorkloadEvaluation("ordered", predicted_peak_u_us=56_000,
                                        allowances_us={"*": 200, "absent": 100})
        self.assertEqual(lm.check_control_allowances("w", missing, 56_100, "max_min"),
                         ["w: missing control peak for 'absent'"])

    def test_alignment_hole_fill_requires_first_input_anchor_and_excludes_gated(self) -> None:
        # At cursor = 0x60010004: `a` (8 B @ align 8) spans [0x60010008, 0x60010010).
        # Replacing `a` with `b` (4 B @ 4) + `c` (4 B @ 4) requires `anchor="first_input"`.
        ref = lref.build_reference_zones(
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

        self.assertEqual(li.find_valid_anchor(ref, "hot", 0, (k_a,), (k_b, k_c)), "first_input")
        # The cold spans both end at 8 for residue 0 and diverge to 16 and 12 for residue 4.
        self.assertIsNone(li.find_valid_anchor(ref, "cold", 0, (k_cx,), (k_b, k_c)))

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
            resolved = lref.resolve_recipe_against_reference(ref, recipe)
            if any(g["anchor"] == "first_input" for g in recipe["intervals"]):
                found_first_input = True
                self.assertEqual(resolved.placement["gated_sec"], ref.reference_placement["gated_sec"])
        self.assertTrue(found_first_input)

    def test_incompatible_incumbent_rejected_whole_without_blocking_fresh_search(self) -> None:
        ref, model = _two_way_conflict()
        swapped = (ref.key_by_selector["s2"], ref.key_by_selector["s1"])
        incumbent = ls.build_recipe_from_intervals(ref, {("hot", 0, 2): (swapped, "previous_end")})
        self.assertIsNotNone(lref.check_incumbent_recipe(ref, incumbent).resolved)
        incumbent["inputs"]["s1"][1] = 64
        log = io.StringIO()
        with tempfile.TemporaryDirectory() as tmp:
            result, session = search_session(
                ref, [ls.SearchWorkload("w_fork", "ForkFest", trace=conflict_trace())], progress_stream=log,
                model=model, incumbent_recipe=incumbent, checkpoint_path=Path(tmp) / "search.json",
                budgets=ls.SearchBudgets(max_candidates=2, max_steps_per_seed=4),
                objective="max_min",
            )
        self.assertEqual(result.status, "shortlisted")
        self.assertIsNone(result.incumbent_check.resolved)
        self.assertIn("requalify", result.incumbent_check.status)
        self.assertIn(f"incumbent recipe not scored: {result.incumbent_check.status}", log.getvalue())
        self.assertNotIn("incumbent", [candidate.candidate_id for candidate in session.evaluated.values()])

    def test_ordered_trace_without_windows_requires_measurement(self):
        ref = lref.build_reference_zones(
            {"hot": ["a"], "warm": [], "cold": []}, {"a": 32}, {"a": 32},
        )
        trace = make_trace("w", (lr.ByteRun("a", 0, 32),), anchor_us=59000)
        result, session = search_session(
            ref, [ls.SearchWorkload("w", "W", trace=replace(trace, windows=()))],
            model=lr.ModelRecord("lru", True, (10, 10), (10, 10), False),
            objective="max_min",
        )
        self.assertEqual(result.ranking.unknown_workloads, ("w",))
        self.assertFalse(session.scorer.reference.layout.workload_evaluations["w"].validated)

    def test_sampled_trace_path_preserves_evidence(self):
        ref = lref.build_reference_zones(
            {"hot": ["a"], "warm": [], "cold": []}, {"a": 32}, {"a": 32},
        )
        trace = make_trace("w", (lr.ByteRun("a", 0, 32),), anchor_us=59000,
                           evidence_level="sampled", trace_source="host")
        trace = replace(trace, unknowns=("lost_ticks",))
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "w.json"
            path.write_text(json.dumps(trace.to_dict()))
            result, session = search_session(
                ref, [ls.SearchWorkload("w", "W", trace_path=path)],
                model=lr.ModelRecord("lru", True, (10, 10), (10, 10), False),
                objective="max_min",
            )
        ev = session.scorer.reference.layout.workload_evaluations["w"]
        self.assertEqual(result.ranking.unknown_workloads, ("w",))
        self.assertEqual(ev.evidence_level, trace.evidence_level)
        self.assertEqual(ev.trace_source, trace.trace_source)
        self.assertTrue(ev.validated)
        self.assertEqual(ev.unknowns, trace.unknowns)

    def test_locality_does_not_depend_on_how_a_trace_is_supplied(self):
        ref = lref.build_reference_zones(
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
                _, session = search_session(
                    ref, [workload], model=lr.ModelRecord("lru", True, (10, 10), (10, 10), True),
                    incumbent_recipe=incumbent, budgets=ls.SearchBudgets(max_candidates=1),
                    objective="max_min",
                )
                scored = (session.scorer.reference, *session.evaluated.values())
                evs = [item.layout.workload_evaluations["w"] for item in scored]
                locality.append([(ev.line_crossings, ev.jump_distance) for ev in evs])
        self.assertEqual(locality[0], locality[1])
        self.assertEqual(len(set(locality[0])), 2)

    def test_manifest_anchor_charges_lost_departure_in_reference_and_compact_replay(self):
        ref, runs = ring_conflict()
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
                result, session = search_session(
                    ref, [wl], model=model, incumbent_placement=incumbent,
                    incumbent_recipe={"schema": 1, "inputs": {}, "intervals": []},
                    budgets=ls.SearchBudgets(max_candidates=1),
                    objective="max_min",
                )
                candidate = next(iter(session.evaluated.values()))
                self.assertEqual(session.scorer.reference.total_refills_by_workload["k"], 60)
                self.assertEqual(candidate.total_refills_by_workload["k"], 3)
                ev = candidate.layout.workload_evaluations["k"]
                separation = (incumbent["c"][0] - incumbent["a"][0]) // hl.CACHE_LINE_BYTES
                self.assertEqual(ev.jump_distance, 39 * separation)
                peaks = {r.candidate_id: r.workload_u_us["k"] for r in result.ranking.ranked}
                self.assertEqual(peaks, {"reference": 59712.5, "incumbent": 59000.0})
                self.assertEqual(result.workload_floors["k"].two_way_refills, 3)
                self.assertFalse(result.shortlist)

    def test_local_search_continues_from_the_best_improving_proposal(self):
        ref = lref.build_reference_zones(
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
            ls.run_layout_search(
                ref, [ls.SearchWorkload("w", "W", trace=trace)], model=model,
                min_gain_us=1, budgets=ls.SearchBudgets(max_steps_per_seed=2),
                objective="max_min",
            )
        self.assertEqual(propose.call_args_list[1].args[1], trials[1])

    def test_search_moves_a_hot_section_off_two_gated_ones(self) -> None:
        # ForkFest's `write_block`, `midpoint` and `powf` share set 0 at offsets 0, 16 and 32 KiB.
        ref_fork = lref.build_reference_zones(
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
        res_fork = ls.run_layout_search(
            ref_fork,
            [ls.SearchWorkload("w_fork", "ForkFest", trace=fork_trace, allowances_us=200.0)],
            model=_provisional_model(),
            min_gain_us=500.0,
            seeds=(1, 2),
            budgets=ls.SearchBudgets(max_candidates=20, max_steps_per_seed=8),
            objective="max_min",
        )
        self.assertEqual(res_fork.status, "shortlisted")
        best_fork = res_fork.shortlist[0]
        self.assertEqual(best_fork.total_refills_by_workload["w_fork"], 3)
        self.assertGreater(res_fork.ranking.ranked[0].min_headroom_us, 5_000.0)

    def test_search_exchanges_warm_sections_with_cold_inputs(self) -> None:
        # AshCloud's warm pair `sample` and `timed` exchanges with multiple cold inputs.
        ref_ash = lref.build_reference_zones(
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
        res_ash = ls.run_layout_search(
            ref_ash,
            [ls.SearchWorkload("w_ash", "AshCloud", trace=ash_trace, allowances_us=200.0)],
            model=_provisional_model(),
            min_gain_us=500.0,
            seeds=(3, 5),
            budgets=ls.SearchBudgets(max_candidates=32, max_steps_per_seed=10),
            objective="max_min",
        )
        self.assertEqual(res_ash.status, "shortlisted")
        self.assertEqual(res_ash.shortlist[0].total_refills_by_workload["w_ash"], 3)

    def test_chain_order_keeps_the_heaviest_edge_adjacent(self) -> None:
        ordered = li.cache_directed_chain_order(
            ["cb_ornament", "cb_common_2", "cb_common_1"],
            {"cb_ornament": 64, "cb_common_1": 64, "cb_common_2": 64},
            {("cb_common_1", "cb_common_2"): 5_000.0, ("cb_common_2", "cb_ornament"): 10.0},
        )
        self.assertEqual(ordered, ["cb_common_1", "cb_common_2", "cb_ornament"])

    def test_floor_skip_diverse_shortlist_and_wider_moves_diagnostic(self) -> None:
        # `w_sat` reaches the Belady floor with two lines in set 0.
        # `w_triple` pins three gated lines in set 2 and needs wider moves.
        # `w_mov` admits fixes in two distinct intervals.
        ref = lref.build_reference_zones(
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
        res = ls.run_layout_search(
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
            objective="max_min",
        )
        self.assertIn("w_sat", res.skipped_below_floor_workloads)
        wider_ids = [w.workload_id for w in res.wider_moves_candidates]
        self.assertIn("w_triple", wider_ids)
        self.assertGreaterEqual(len(res.shortlist), 2)
        self.assertNotEqual(
            res.shortlist[0].changed_interval_signature,
            res.shortlist[1].changed_interval_signature,
        )


class CompactReplayAndMoveTests(TempDirCase):
    def _compact_trace_fixture(self) -> tuple[lr.TraceRecord, Path, Path]:
        trace = conflict_trace(lr.ByteRun("itcm:helper", 0, 4, 2, 0x10))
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
        ref_cmp, crossings, distance = full_replay_compact_two_way(
            runs_arr, cmeta.selectors, pl_ref, policy="round_robin"
        )
        self.assertEqual(ref_cmp.refills, ref_lm.refills)
        self.assertEqual(ref_cmp.sequential_refills, ref_lm.sequential_refills)
        self.assertEqual(ref_cmp.nonsequential_refills, ref_lm.nonsequential_refills)
        self.assertEqual(ref_cmp.refills_by_set, ref_lm.refills_by_set)

        inc_lm = lm.incremental_replay_two_way(
            ref_lm, trace.windows[0].runs, pl_new
        )
        inc_cmp, _, _ = ls._incremental_replay_compact_two_way(
            ref_cmp, runs_arr, cmeta.selectors, pl_new, changed_selectors={"s1", "s2"}
        )
        self.assertEqual(inc_cmp.refills, inc_lm.refills)
        self.assertEqual(inc_cmp.sequential_refills, inc_lm.sequential_refills)
        self.assertEqual(inc_cmp.refill_events_by_set, inc_lm.refill_events_by_set)
        with self.assertRaisesRegex(KeyError, "g1"):
            ls._bucket_compact_runs(
                runs_arr, cmeta.selectors, {k: v for k, v in pl_new.items() if k != "g1"},
                target_sets=frozenset(range(lm.CACHE_SETS)),
            )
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

    def test_compact_buckets_skip_repeated_resident_lines(self) -> None:
        line = lm.CACHE_LINE_BYTES
        for count in (1, lm.CACHE_SETS, lm.CACHE_SETS + 1):
            size = count * line
            runs = array("I", (0, 0, size, 5, 1, 0, line, 1))
            placement = {"loop": (0x60010000, size), "tail": (0x60020000, line)}
            with self.subTest(count=count):
                accesses, buckets, crossings, distance = ls._bucket_compact_runs(
                    runs, ("loop", "tail"), placement, target_sets=frozenset({0}), compute_locality=True,
                )
                self.assertEqual(accesses, 5 * count + 1)
                self.assertEqual(crossings, 5 * (count - 1))
                self.assertEqual(distance, 4 * (count - 1) + (0x10000 // line - count + 1))
                self.assertEqual(len(buckets[0]), 2 if count <= lm.CACHE_SETS else 11)
                self.assertEqual(buckets[0][-1], (5 << lm.STEP_KEY_SHIFT, 0x60020000 // line))

    def test_compact_writers_reject_runs_that_no_replay_can_key(self) -> None:
        trace, trace_file, cache_dir = self._compact_trace_fixture()
        document = trace.to_dict()
        lines = 1 << lm.STEP_KEY_SHIFT
        for changes, message in ((dict(repeat=0), "positive"), (dict(length=0), "positive"),
                                 (dict(length=lines * lm.CACHE_LINE_BYTES), "step key")):
            with self.subTest(changes=changes), self.assertRaisesRegex(ValueError, message):
                document["windows"][0]["runs"] = [dict(selector="s1", offset=0, length=4) | changes]
                at.write_trace_json(trace_file, document)
                compact.ensure_compact_trace(trace_file, cache_dir)
            self.assertEqual(list(cache_dir.iterdir()), [])
        long = lr.ByteRun("s1", 0, lines * lm.CACHE_LINE_BYTES)
        wide = replace(trace, windows=(replace(trace.windows[0], runs=(long,)),))
        with self.assertRaisesRegex(ValueError, "step key"):
            ls._compact_raw(ls.SearchWorkload("w_fork", "ForkFest", trace=wide), self.root)

    def test_incremental_replay_excludes_unprefixed_ram_selectors(self) -> None:
        selectors = ("s1", "ram", "g1", "g2")
        runs = array("I", (0, 0, 32, 1, 1, 0, 4, 1, 2, 0, 32, 1, 3, 0, 32, 1) * 30)
        for address in (0x0, 0x20000000):
            with self.subTest(address=hex(address)):
                reference = {"s1": (0x60010000, 32), "ram": (address, 32),
                             "g1": (0x60014000, 32), "g2": (0x60018000, 32)}
                moved = {**reference, "s1": (0x60010020, 32)}
                state, _, _ = ls.layout_replay.replay_python(runs, selectors, reference)
                partial = ls._incremental_replay_compact_two_way(
                    state, runs, selectors, moved, changed_selectors={"s1"})
                full = ls.layout_replay.replay_python(runs, selectors, moved)
                self.assertEqual(partial[1:], full[1:])
                for name in ("accesses", "first_touches_by_set", "refills", "refill_events_by_set"):
                    self.assertEqual(getattr(partial[0], name), getattr(full[0], name), name)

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
                win.frame: full_replay_compact_two_way(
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

    def _compact_search_fixture(self):
        trace, trace_file, cache_dir = self._compact_trace_fixture()
        ref_state, model = _two_way_conflict()
        workload = ls.SearchWorkload("w_fork", "ForkFest", trace_path=trace_file)
        options = dict(
            model=model, min_gain_us=100.0, objective="headroom_value",
            checkpoint_path=self.root / "search_cp.json", trace_cache_dir=cache_dir,
        )
        return trace, ref_state, workload, options

    def test_compact_search_checkpoints_resume(self) -> None:
        _, ref_state, wl_lazy, options = self._compact_search_fixture()
        cp_path = options["checkpoint_path"]
        _, first_session = search_session(
            ref_state, [wl_lazy], seeds=(1,),
            budgets=ls.SearchBudgets(max_candidates=1, max_steps_per_seed=2),
            **options,
        )
        self.assertTrue(cp_path.is_file())
        cp_data = json.loads(cp_path.read_text(encoding="utf-8"))
        for candidate, entry in zip(first_session.evaluated.values(), cp_data["candidates"], strict=True):
            self.assertEqual(ls._candidate_from_checkpoint(entry, candidate.resolved), candidate)

        log = io.StringIO()
        res2, second_session = search_session(
            ref_state, [wl_lazy], seeds=(1,),
            budgets=ls.SearchBudgets(max_candidates=2, max_steps_per_seed=4),
            progress_stream=log,
            **options,
        )
        self.assertIn("resumed 1/2 candidates", log.getvalue())
        self.assertGreaterEqual(len(second_session.evaluated), len(first_session.evaluated))
        self.assertEqual(res2.status, "shortlisted")

    def _compact_global_search_fixture(self):
        trace, ref_state, workload, options = self._compact_search_fixture()
        return trace, ref_state, workload, dict(options, solver="cpsat", cpsat_time_limit_s=0)

    def test_compact_search_resumes_exact_replay(self) -> None:
        _, ref_state, wl_lazy, global_options = self._compact_global_search_fixture()
        first = ls.run_layout_search(ref_state, [wl_lazy], **global_options)
        self.assertTrue(first.shortlist)
        log = io.StringIO()
        resumed = ls.run_layout_search(ref_state, [wl_lazy], progress_stream=log, **global_options)
        self.assertIn("resuming exact replay", log.getvalue())
        self.assertEqual(first.ranking, resumed.ranking)

    def test_compact_population_replays_warm_transitions_and_rebuilds_the_journal(self) -> None:
        trace, ref_state, wl_lazy, global_options = self._compact_global_search_fixture()
        events = self.root / "candidates.jsonl"
        predecessor = replace(trace, windows=(
            replace(trace.windows[0], runs=trace.windows[0].runs[:1]),
        ))
        predecessor_path = self.root / "predecessor.json.gz"
        at.write_trace_json(predecessor_path, predecessor.to_dict())
        warm = replace(
            wl_lazy, warmup_path=predecessor_path, warmup_frame=predecessor.windows[0].frame,
            is_transition=True,
        )
        experiment = dict(global_options, candidate_log_path=events, indexed_replay=True,
                          search_variant="population", coverage_revision="warm", minimum_margin_us=25)
        result = ls.run_layout_search(ref_state, [warm], **experiment)
        self.assertFalse((predecessor_path.parent / ".compact_traces").exists())
        trial = result.trial_record
        self.assertEqual(trial.coverage_revision, "warm")
        self.assertEqual(trial.candidate_log, str(events))
        self.assertTrue(result.shortlist)
        self.assertEqual(trial.static_checks["verified_windows"], len(result.shortlist))
        ls.run_layout_search(ref_state, [warm], **experiment)
        rows = [json.loads(line) for line in events.read_text().splitlines()]
        completed = [row["proposal_id"] for row in rows if row["event"] == "complete"]
        self.assertEqual(len(completed), len(set(completed)))
        self.assertEqual(rows[-1]["proposal_ids"], [item.candidate_id for item in result.shortlist])
        exact_events = self.root / "exact.jsonl"
        exact = dict(experiment, search_variant="population-exact", candidate_log_path=exact_events,
                     checkpoint_path=self.root / "exact.json",
                     elite_recipes=[result.shortlist[0].resolved.recipe])
        refined = ls.run_layout_search(ref_state, [warm], **exact)
        self.assertTrue(refined.shortlist)
        self.assertEqual(refined.ranking, ls.run_layout_search(ref_state, [warm], **exact).ranking)
        records = [json.loads(line) for line in exact_events.read_text().splitlines()]
        self.assertTrue(any(r.get("operator") == "exact-start" for r in records))
        self.assertTrue(any(r["event"] == "exact_private" for r in records))
        experiment["minimum_margin_us"] = 10_000
        blocked = ls.run_layout_search(ref_state, [warm], **experiment)
        self.assertFalse(blocked.shortlist)
        self.assertTrue(blocked.trial_record.static_checks["frontier"]["empty_tested_pool"])
        last = next(row for row in map(json.loads, reversed(events.read_text().splitlines()))
                    if row["event"] == "complete")
        self.assertFalse(last["exact"]["admissible"])
        events.unlink()
        ls.run_layout_search(ref_state, [warm], **experiment)
        rebuilt = {row["proposal_id"] for row in telemetry.read_events(events) if row["event"] == "complete"}
        self.assertTrue(rebuilt - {"reference"})

    def test_cache_stage_bypass_skips_compact_search_resume(self) -> None:
        _, ref_state, wl_lazy, global_options = self._compact_global_search_fixture()
        ls.run_layout_search(ref_state, [wl_lazy], **global_options)
        for stage in ("trg", "search"):
            log = io.StringIO()
            ls.run_layout_search(
                ref_state, [wl_lazy], progress_stream=log, **global_options,
                cache=lc.StageCache(self.root / "cache", bypass=(stage,)),
            )
            self.assertNotIn("resumed", log.getvalue())
            self.assertIn("polishing", log.getvalue())

    def test_failed_setup_shuts_down_the_worker_pool(self) -> None:
        _, trace_file, cache_dir = self._compact_trace_fixture()
        ref_state, model = _two_way_conflict()
        for step in ("_prepare_search_baseline", "CandidateLog", "_warm_starts"):
            pool = MagicMock()
            pool.map.side_effect = map
            with (self.subTest(step=step), patch.object(ls, "ProcessPoolExecutor", return_value=pool),
                  patch.object(ls, step, side_effect=ValueError("setup failed")),
                  self.assertRaisesRegex(ValueError, "setup failed")):
                ls.run_layout_search(
                    ref_state, [ls.SearchWorkload("w_fork", "ForkFest", trace_path=trace_file)],
                    model=model, workers=2, trace_cache_dir=cache_dir,
                    objective="max_min",
                )
            pool.shutdown.assert_called_once_with(wait=True)

    def test_interrupted_replay_resumes_under_its_journaled_proposal(self) -> None:
        _, trace_file, cache_dir = self._compact_trace_fixture()
        ref_state, model = _two_way_conflict()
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
                    ls.run_layout_search(ref_state, [workload], **options)
                ls.run_layout_search(ref_state, [workload], **options)
                rows = telemetry.read_events(events)
                outcomes = [r["proposal_id"] for r in rows if r["event"] in ("complete", "rejected")]
                rejected = {r["proposal_id"] for r in rows if r["event"] == "rejected"}
                proposals = [r for r in rows if r["event"] == "proposal"]
                self.assertCountEqual(outcomes, [r["proposal_id"] for r in proposals])
                keys = [r["canonical_key"] for r in proposals if r["proposal_id"] not in rejected]
                self.assertEqual(len(keys), len(set(keys)))

    def test_move_quotas_allow_distant_swaps_and_conflict_coloring(self) -> None:
        # The exchange quota must admit a cross-zone exchange alongside local swaps.
        hot_names = [f"h{i}" for i in range(12)]
        warm_names = [f"w{i}" for i in range(4)]
        all_names = hot_names + warm_names
        ref_state = lref.build_reference_zones(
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
        self.assertTrue(has_cross_zone, "expected a cross-zone exchange under the quotas")

    def test_exchange_pools_count_active_singletons_once(self) -> None:
        names = ("a", "b", "c")
        ref = lref.build_reference_zones(
            {"hot": names}, dict.fromkeys(names, 32), dict.fromkeys(names, 32),
        )
        a, b, _ = ref.zones["hot"]
        active = {("hot", 0, 1): ((b,), "previous_end"), ("hot", 1, 2): ((a,), "previous_end")}
        with patch.object(li, "_propose_exchanges") as exchanges:
            ls.propose_neighbor_moves(ref, active, rng=random.Random(7), focus_keys=frozenset({a, b}))
        focus, destinations = exchanges.call_args.args[1:3]
        self.assertCountEqual(focus, active)
        self.assertCountEqual(destinations, [*active, ("hot", 2, 3)])

    def test_local_moves_keep_every_section_when_slot_width_and_contents_differ(self) -> None:
        for sizes, hot, cold in (
            ({"t": 64, "a": 32, "b": 32}, ("t",), ("a", "b")),
            ({"p": 32, "q": 32, "a": 32, "b": 4, "c": 28}, ("p", "q"), ("a", "b", "c")),
        ):
            with self.subTest(hot=hot, cold=cold):
                ref = lref.build_reference_zones(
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
                ref = lref.build_reference_zones(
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
                lref.resolve_recipe_against_reference(ref, ls.build_recipe_from_intervals(ref, active))
                filled = False
                for seed in range(4):
                    for move in ls.propose_neighbor_moves(
                        ref, active, rng=random.Random(seed), max_proposals=200
                    ):
                        lref.resolve_recipe_against_reference(
                            ref, ls.build_recipe_from_intervals(ref, move)
                        )
                        moved = [slot for slot, value in move.items() if active.get(slot) != value]
                        filled |= len(moved) == count + 1 and all(
                            len(move.get(("hot", 3 * i, 3 * i + 1), ((),))[0]) > 1
                            for i in range(count)
                        )
                self.assertTrue(filled)

    def test_three_section_active_block_fills_a_hole_in_another_order(self) -> None:
        # The hole starts four bytes off the block's eight-byte phase, which admits other orders.
        ref = lref.build_reference_zones(
            {"hot": ["z", "y", "x", "spacer", "wide"]},
            {"x": 4, "y": 36, "z": 8, "spacer": 4, "wide": 48},
            {"x": 4, "y": 8, "z": 8, "spacer": 4, "wide": 4},
        )
        z, y, x, _, wide = ref.zones["hot"]
        block, hole = ("hot", 0, 3), ("hot", 4, 5)
        active = {block: ((y, x, z), "previous_end")}
        moves = [move for seed in range(4)
                 for move in ls.propose_neighbor_moves(ref, active, rng=random.Random(seed), max_proposals=200)
                 if move.get(block) != active[block] and hole in move]
        self.assertIn(((wide,), (x, z, y)), [(move[block][0], move[hole][0]) for move in moves])
        for move in moves:
            lref.resolve_recipe_against_reference(ref, ls.build_recipe_from_intervals(ref, move))

    def test_cold_swap_prefers_a_free_cache_set(self) -> None:
        names = ("hot_section", "cold_conflict", "cold_free")
        ref = lref.build_reference_zones(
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

    def test_unchanged_gated_interval_leaves_the_recipe_ungated(self) -> None:
        names = ("gate", "a", "b")
        ref = lref.build_reference_zones(
            {"hot": names}, dict.fromkeys(names, 32), dict.fromkeys(names, 32), gated=["gate"])
        gate, a, b = ref.zones["hot"]
        recipe = ls.build_recipe_from_intervals(ref, {
            ("hot", 0, 1): ((gate,), "previous_end"), ("hot", 1, 3): ((b, a), "previous_end")})
        self.assertCountEqual(recipe["inputs"], ["a", "b"])
        self.assertNotIn("allow_gated", recipe)

    def test_allow_gated_unlocks_gated_moves_while_enforcing_two_lines_per_set(self) -> None:
        # g3 can move to s_ok in set 2. At s_bad in set 0 it would join g1 and g2.
        ref_state = lref.build_reference_zones(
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
        resolved = lref.resolve_recipe_against_reference(ref_state, safe_recipe)
        self.assertIn("g3", resolved.changed_selectors)

        # Without allow_gated, hot_layout.recipe_inputs still rejects moving g3.
        no_gate_recipe = {k: v for k, v in safe_recipe.items() if k != "allow_gated"}
        with self.assertRaises(hl.RecipeDrift):
            lref.resolve_recipe_against_reference(ref_state, no_gate_recipe)

        bad_recipe = ls.build_recipe_from_intervals(
            ref_state,
            {
                ("hot", g3_idx, g3_idx + 1): ((s_bad_key,), "previous_end"),
                ("hot", s_bad_idx, s_bad_idx + 1): ((g3_key,), "previous_end"),
            },
        )
        with self.assertRaises(hl.RecipeDrift):
            lref.resolve_recipe_against_reference(ref_state, bad_recipe)
        check = lref.check_incumbent_recipe(ref_state, bad_recipe)
        self.assertIsNone(check.resolved)
        self.assertIn("requalify", check.status)

    def test_warm_start_from_pruned_checkpoint_reconstructs_intervals_and_avoids_id_collision(
        self,
    ) -> None:
        ref_state = lref.build_reference_zones(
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
        reconstructed = li.active_intervals_from_recipe(ref_state, rec)
        self.assertEqual(reconstructed, act)

        model = lr.ModelRecord("round_robin", True, (10.0, 10.0), (10.0, 10.0), True)
        wl = ls.SearchWorkload("w_fork", "ForkFest", trace=conflict_trace())
        cp_path = self.root / "pruned_cp.json"
        journal_path = self.root / "pruned_cp.jsonl"

        ls.run_layout_search(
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
        _, session = search_session(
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
        ids = [c.candidate_id for c in session.evaluated.values()]
        self.assertEqual(len(ids), len(set(ids)))
        self.assertGreater(len(ids), len(cp_raw["candidates"]))
        self.assertNotIn("cand_s1_003", ids)


if __name__ == "__main__":
    unittest.main()
