# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Incremental conflict costs, capacity repair, and dependency-free ring search."""

from __future__ import annotations

from pathlib import Path
import random
import sys
from types import SimpleNamespace
import unittest
from unittest.mock import Mock

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from fixtures import ring_reference
import layout_polish as lp


def _cycle(lines, frame=1, count=100):
    """A repeated loop over the supplied virtual lines."""
    full = (1 << len(lines)) - 1
    return SimpleNamespace(
        workload_id="loop", frame=frame, lines=lines,
        episodes=tuple(((full ^ (1 << i), count),) for i in range(len(lines))),
    )


class DirtySetTests(unittest.TestCase):
    """Verify set-local updates against full virtual-line replay."""

    def test_cliff_and_rollback(self):
        """With a fixed veneer, the second recolor incurs the full three-line cliff."""
        graph = _cycle([(1, 1024), ("B", 0), ("C", 0)])
        seed = {"B": 1, "C": 2}
        anchors = {("loop", 1): 50000}
        ev = lp._Evaluator([graph], seed, anchors, {}, 1, True)
        ev.update(seed, {"B": 0})
        self.assertEqual(ev.windows[0].delta, 0)
        undo = ev.update({"B": 0, "C": 2}, {"C": 0})
        self.assertEqual(ev.peaks(), {"loop": 50300})
        ev.undo(undo)
        self.assertEqual(ev.windows[0].masks[:3], [3, 0, 4])
        self.assertEqual(ev.peaks(), {"loop": 50000})

    def test_incremental_swaps_match_full(self):
        """Wrapped runs, overlapping moves and rejected swaps retain exact set totals."""
        rng = random.Random(1)
        names = list("abcdefgh")
        colors = {name: i for i, name in enumerate(names)}
        lines = [(name, offset) for name in names for offset in (0, 1, 512)]
        lines.append((2, 513))
        graph = _cycle(lines)
        ev = lp._Evaluator([graph], colors, {("loop", 1): 40000}, {}, 1, True)
        for i in range(80):
            change = {n: rng.randrange(8) for n in rng.sample(names, 3)}
            undo = ev.update(colors, change)
            if i % 3:
                colors.update(change)
            else:
                ev.undo(undo)
            expected = [0] * 512
            for owner, k in lines:
                expected[(colors.get(owner, 0) + k) % 512] += 1
            state = ev.windows[0]
            self.assertEqual(state.misses, [100 * n if n >= 3 else 0 for n in expected])
            self.assertEqual(state.delta, sum(state.misses) - state.baseline)

    def test_peak_and_provisional_cost(self):
        """A 1 ms non-peak gain cannot mask a 200 us peak loss."""
        graphs = [_cycle([("X", 0), (0, 0), (0, 512)], count=1000),
                  _cycle([("X", 0), (0, 511), (1, 1023)], frame=2, count=200)]
        anchors = {("loop", 1): 42000, ("loop", 2): 58000}
        seed = {"X": 0}
        for calibrated, expected in [(True, 200), (False, 250)]:
            ev = lp._Evaluator(graphs, seed, anchors, {}, 1/3, calibrated)
            ev.update(seed, {"X": 511})
            self.assertEqual(ev.peaks()["loop"], 58000 + expected)
            self.assertEqual(ev.rank({"loop": 58150}, "max_min")[0], 150 - expected)
        self.assertEqual(lp.worst_sets(graphs, seed, {"X": 511}, anchors, {},
                                      cost=1, calibrated=True, count=1), [511])


class PolisherTests(unittest.TestCase):
    """Exercise local search under ring constraints."""

    def test_diverse_pool(self):
        """Replace neighbors and keep the best eight separated solutions."""
        solutions = []
        for n in range(12):
            lp.retain(solutions, n, dict.fromkeys(range(16), n), keep=8)
        lp.retain(solutions, 15, {**dict.fromkeys(range(16), 11), 0: 0}, keep=8)
        self.assertEqual([v for v, _ in solutions], [15, 10, 9, 8, 7, 6, 5, 4])

    def test_attribution_and_estimate(self):
        """Every attempted move has one disposition and per-window estimates retain peak anchors."""
        seed = dict(A=0, B=1, C=2)
        ref = ring_reference(dict.fromkeys(seed, 32))
        graph = _cycle([("A", 0), (0, 0), (1, 512)])
        anchors = {("loop", 1): 59000}
        limits = {"loop": 59150}
        untraced = {"loop": 58900}
        journal = Mock()
        options = dict(cost=1, calibrated=True, objective="max_min")
        winners = lp.polish(ref, [graph], seed, anchors, limits, untraced, [seed],
                            moves=500, random_seed=8, focus={"A"}, telemetry=journal, **options)
        stats = journal.event.call_args.kwargs
        self.assertEqual(sum(stats["proposals"].values()), 500)
        accepted = sum(stats["accepted"].values())
        self.assertEqual(accepted + sum(stats["rejected"].values()), 500)
        self.assertEqual(accepted + stats["rejected"]["late_acceptance"], sum(stats["legal"].values()))
        estimated = lp.estimate([graph], seed, winners[0], anchors, limits, untraced, **options)
        self.assertEqual(estimated["windows"]["loop"]["1"], 58700)
        self.assertEqual(estimated["peaks"]["loop"], 58700)
        self.assertEqual(estimated["slack"]["loop"], 250)
        self.assertEqual(estimated["score"], 1300)
        self.assertTrue(estimated["admissible"])

    def test_original_target_and_slower_neighbor_use_different_peaks(self):
        graphs = [_cycle([("A", 0)], frame=f) for f in (1, 2)]
        anchors = {("loop", 1): 39000, ("loop", 2): 59200}
        estimate = lp.estimate(graphs, {"A": 0}, {"A": 0}, anchors, {"loop": 59150}, {},
                               cost=1, calibrated=True, objective="max_min", target_frames={("loop", 1)})
        self.assertEqual(estimate["score"], 21000)
        self.assertEqual(estimate["slack"]["loop"], -50)
        self.assertFalse(estimate["admissible"])

    def test_aligned_wrapped_gate(self):
        """A wrapped line consumes the second gate way, independently of zone depth."""
        ref = ring_reference({"A": 16386, "B": 32, "C": 32}, ["AB", "AC"], alignment=64)
        seed = {"A": 0, "B": 2, "C": 4}
        capacity = lp.Capacity(ref, seed)
        self.assertFalse(capacity.try_move(seed, {"B": 0}))
        self.assertFalse(capacity.try_move(seed, {"C": 1}))
        self.assertTrue(capacity.try_move(seed, {"C": 2}))

    def test_zone_repair(self):
        """Active bytes alone determine the page cap even with large fillers."""
        seed = dict.fromkeys("ABCD", 10)
        ref = ring_reference({**dict.fromkeys(seed, 32), "filler": 65536})
        cap = lp.Capacity(ref, seed)
        self.assertTrue(cap.repair(seed, random.Random(1)))
        self.assertEqual(max(seed.values()), 11)
        self.assertEqual(min(cap.free[0]), 0)

    def test_repair_requires_intermediate_gate_overlap(self):
        """Each section spans more than half the ring, so the first move cannot clear the gate."""
        colors = dict.fromkeys("ABC", 0)
        ref = ring_reference(dict.fromkeys(colors, 272 * 32), ["ABC"], alignment=1024)
        cap = lp.Capacity(ref, colors)
        self.assertTrue(cap.repair(colors, random.Random(1)))
        self.assertTrue(all(color % 32 == 0 for color in colors.values()))
        self.assertEqual(cap.free, lp.Capacity(ref, colors).free)
        self.assertTrue(all(min(row) >= 0 for row in cap.free))

    def test_repair_rejects_impossible_gate(self):
        """Redistributing a third complete revolution can never satisfy a two-way gate."""
        colors = dict.fromkeys("ABC", 0)
        ref = ring_reference(dict.fromkeys(colors, 512 * 32), ["ABC"])
        self.assertFalse(lp.Capacity(ref, colors).repair(colors, random.Random(1)))

    def test_zero_refill_cost_returns_legal_colorings(self):
        seed = dict(A=0, B=1, C=2)
        ref = ring_reference(dict.fromkeys(seed, 32))
        graph = _cycle([("A", 0), (0, 0), (1, 512)])
        winners = lp.polish(ref, [graph], seed, {("loop", 1): 59000}, {"loop": 59150},
                            {}, [], cost=0, calibrated=False, objective="headroom_value",
                            random_seed=4, moves=100)
        self.assertTrue(winners)
        for colors in winners:
            self.assertEqual(colors.keys(), seed.keys())
            self.assertTrue(all(min(row) >= 0 for row in lp.Capacity(ref, colors).free))

    def test_fallback_and_diversity(self):
        """Search without CP-SAT separates a fixed conflict and returns distant legal colors."""
        seed = {str(i): i for i in range(50)}
        ref = ring_reference(dict.fromkeys(seed, 32), [list(seed)])
        graph = _cycle([("0", 0), (0, 0), (1, 512)])
        winners = lp.polish(ref, [graph], seed, {("loop", 1): 59000}, {"loop": 59150},
                            {}, [], cost=1, calibrated=False, objective="headroom_value",
                            random_seed=4, moves=1000)
        self.assertNotEqual(winners[0]["0"], 0)
        self.assertGreater(len(winners), 1)
        self.assertLessEqual(len(winners), 16)
        for i, colors in enumerate(winners):
            self.assertTrue(all(min(row) >= 0 for row in lp.Capacity(ref, colors).free))
            for other in winners[:i]:
                self.assertGreaterEqual(sum(colors[n] != other[n] for n in seed), 16)


if __name__ == "__main__":
    unittest.main()
