# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Ordered-neighborhood search on traces with known set conflicts."""

from array import array
from dataclasses import replace
import os
from pathlib import Path
import sys
from types import SimpleNamespace
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from fixtures import TempDirCase, write_compact_trace
import layout_compact as compact
import layout_neighborhood as ln
import layout_replay
import layout_reference as lref
import layout_search as ls


class ExactNeighborhoodTests(TempDirCase):
    def setUp(self):
        super().setUp()
        self.ref = lref.build_reference_zones({"hot": ["a"]}, {"a": 32}, {"a": 8192})
        self.colors = {"a": 0}
        self.placement = {"a": (0x60010000, 32)}
        self.traces = {}
        self.workloads = {}
        self.anchors = {}
        self.limits = {}
        self.model = SimpleNamespace(
            calibrated=True, sequential_refill_cost_us=(1, 1), nonsequential_refill_cost_us=(1, 1),
        )

    def workload(self, wid, color, count, peak):
        names = ("a", "b" + wid, "c" + wid)
        for idx in (1, 2):
            self.placement[names[idx]] = (0x60010000 + idx * 16384 + color * 32, 32)
        runs = array("I", [0, 0, 2, 1, 1, 0, 2, 1, 2, 0, 2, 1] * count)
        self.traces[wid] = write_compact_trace(self.root / wid, wid, names, {100: (peak, runs)})
        self.workloads[wid] = ls.SearchWorkload(wid, wid, untraced_anchor_peak_us=peak - 1)
        self.anchors[wid, 100] = layout_replay.replay(
            runs, names, self.placement, policy="round_robin"
        )[0]
        self.limits[wid] = 59999

    def test_private_rotations_preserve_shared_addresses_and_extent(self):
        names = list("abcde")
        ref = lref.build_reference_zones(
            {"hot": names}, dict.fromkeys(names, 32), dict.fromkeys(names, 4),
            owners={name: ["fx"] for name in names},
        )
        singles = list(ln._private_orders(
            ref, ref.zones["hot"], ref.reference_placement, "fx", set(names), {"c"}, 1,
        ))
        self.assertEqual({tuple(sorted(move)) for move, _ in singles}, {("a", "b"), ("d", "e")})
        pairs = list(ln._joint_orders(ref, ref.reference_placement, "fx", singles, 1, 2))
        self.assertEqual(len(pairs), 1)
        moved, blocks = pairs[0]
        self.assertEqual(len(blocks), 2)
        self.assertEqual(set(moved), set("abde"))
        self.assertEqual(sorted(moved.values()), sorted(ref.reference_placement[k] for k in moved))

    def test_private_permutation_cannot_create_a_three_way_collision(self):
        sizes = dict(a=32, b=32, pad1=16352, c=32, pad2=16352, d=32)
        ref = lref.build_reference_zones(
            {"hot": list(sizes)}, sizes, dict.fromkeys(sizes, 4),
            owners={name: ["fx"] for name in sizes},
            gated_by_effect={"fx": ["a", "c", "d"]},
        )
        self.assertFalse(list(ln._private_orders(
            ref, ref.zones["hot"], ref.reference_placement, "fx",
            {"a"}, {"pad1", "pad2", "c", "d"}, 1,
        )))

    def proposals(self, **options):
        return list(ln.propose(
            self.ref, self.colors, self.placement, self.traces, self.workloads,
            self.anchors, self.limits, self.model, **options,
        ))

    def test_isolated_search_resolves_relinked_veneer(self):
        self.workload("A", 0, 10, 59000)
        self.traces["A"] = replace(self.traces["A"], selectors=("a", "veneer:x|call", "cA"))
        sizes = {"a": 32, "b": 32}
        ref = lref.build_reference_zones(
            {"hot": list(sizes)}, sizes, dict.fromkeys(sizes, 4),
            owners={name: ["A"] for name in sizes},
        )
        base = ref.reference_placement["a"][0]
        placement = ref.reference_placement | {"veneer:call": (base + 16384, 32), "cA": (base + 32768, 32)}
        self.model.active_policy = "lru"
        incumbent = lref.check_incumbent_recipe(ref, {"schema": 1})
        with patch.object(lref, "check_incumbent_recipe", return_value=incumbent):
            trials = ln.isolated_search(
                ref, [ls.SearchWorkload("A", "A", anchor_peak_us=59000)],
                {"schema": 1, "departure": {"effect": "A"}}, placement, "A", self.model,
                evidence=(self.traces, {}),
            )
        self.assertEqual(len(trials), 1)
        self.assertGreater(trials[0]["target_gain_us"], 0)

    def test_private_peak_credit(self):
        self.workload("A", 0, 10, 59000)
        workload = ln._WindowReplay(
            self.traces["A"], self.workloads["A"], self.anchors,
            self.model, "round_robin", lambda: False, None, {},
        )
        self.assertEqual(workload.inspect(self.placement)[0][0], 59000)
        move = "a", 256
        self.assertEqual(workload.score(self.placement, [move])[move][0], 58973)
        expected = [dict(operator="exact-private", colors={"a": 256})]
        self.assertEqual(self.proposals(shared=False, workers=2), expected)
        with patch.dict(os.environ, HS_LAYOUT_NATIVE=""):
            self.assertEqual(self.proposals(shared=False), expected)
        self.assertEqual(self.colors, {"a": 0})
        self.assertEqual(self.placement["a"], (0x60010000, 32))

    def test_overtaking_contender_is_a_risk_but_ties_stay_targets(self):
        self.workload("A", 0, 10, 59000)
        window = self.traces["A"].windows[0]
        self.traces["A"] = replace(self.traces["A"], windows=(window, compact.CompactWindowMeta(101, 58999, 0, 1)))
        self.anchors["A", 101] = layout_replay.replay(
            array("I", [0, 0, 2, 1]), self.traces["A"].selectors, self.placement, policy="round_robin"
        )[0]
        workload = ln._WindowReplay(
            self.traces["A"], self.workloads["A"], self.anchors,
            self.model, "round_robin", lambda: False, None, {},
        )
        move = "a", 256
        self.assertEqual(workload.score(self.placement, [move])[move], (58973, 58999))
        self.assertEqual(self.proposals(shared=False)[0]["colors"], {"a": 256})
        self.traces["A"] = replace(self.traces["A"], windows=(window, compact.CompactWindowMeta(101, 59000, 0, 1)))
        self.assertEqual(self.proposals(shared=False), [])

    def test_shared_focus_repairs_overruns_before_maximizing_target_gain(self):
        feasible = ln._priority((59900, 59940), 60000)
        self.assertGreater(ln._priority((57000, 57100), 57050), feasible)
        self.assertLess(ln._priority((58000, 59999), 60000), feasible)

    def test_repair_uses_a_conflicting_contender_without_target_pressure(self):
        self.workload("A", 0, 10, 59000)
        meta = self.traces["A"]
        runs = compact.load_compact_window_runs(meta, meta.windows[0])
        meta = self.traces["A"] = replace(meta, windows=(
            compact.CompactWindowMeta(100, 59000, 0, 1), compact.CompactWindowMeta(101, 58999, 0, len(runs) // 4)))
        anchor = {**self.placement, "a": (0x60012000, 32)}
        for win in meta.windows:
            self.anchors["A", win.frame] = layout_replay.replay(
                compact.load_compact_window_runs(meta, win), meta.selectors, anchor, policy="round_robin",
            )[0]
        self.assertEqual(self.proposals(shared=False), [])
        self.limits["A"] = 59005
        self.assertEqual(self.proposals(shared=False), [dict(operator="exact-private", colors={"a": 256})])

    def test_private_trial_budget_counts_executed_placements(self):
        first = {"a": (32, 16)}
        second = {"a": (48, 16)}
        trials = [({"cold": (0, 16)}, None), ({**first, "cold": (64, 16)}, 1),
                  (first, 2), (second, 3)]
        self.assertEqual(ln._unique_singles(trials, {"a"}, 2), [(first, 2), (second, 3)])
        self.assertNotEqual(ln._active_signature(first, {"a"}), ln._active_signature(second, {"a"}))

    def test_shared_benefit(self):
        self.workload("A", 0, 10, 59000)
        self.workload("B", 0, 50, 58000)
        self.assertEqual(self.proposals(shared=True), [dict(operator="exact-shared", colors={"a": 256})])

    def test_shared_cost_outweighs_target(self):
        self.workload("A", 0, 10, 59000)
        self.workload("B", 256, 100, 58000)
        self.assertEqual(self.proposals(shared=True), [])

    def test_no_pressure_or_budget(self):
        self.workload("A", 256, 50, 58000)
        self.assertEqual(self.proposals(shared=False), [])
        self.workload("B", 256, 50, 58000)
        self.assertEqual(self.proposals(shared=True), [])
        self.workload("B", 0, 100, 59000)
        self.assertTrue(self.proposals(shared=True))
        self.assertEqual(self.proposals(shared=True, expired=lambda: True), [])

    def test_partial_shared_replay_is_ineligible(self):
        move = ("a", 42)
        before = (59000, 59100)
        results = {"A": (before, {move: (58000, 58100)}), "B": (before, {})}
        self.assertIsNone(ln._joint_move(
            [move], {"a": set(results)}, results, dict.fromkeys(results, 59999), "headroom_value",
        ))


if __name__ == "__main__":
    unittest.main()
