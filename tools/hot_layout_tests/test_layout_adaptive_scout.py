# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Fixed-budget adaptive scouting of single and joint layout proposals."""

from array import array
from collections import Counter
from pathlib import Path
import sys
from types import SimpleNamespace
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import layout_portfolio as portfolio


def runs(count):
    return array("I", (x for i in range(count) for x in (0, i, 2, 1)))


class AdaptiveScoutTests(unittest.TestCase):
    def setUp(self):
        self.model = SimpleNamespace(policy_measured=True, replacement_policy="round_robin",
                                     sequential_refill_cost_us=0.5, nonsequential_refill_cost_us=0.8)
        self.base = {name: (i * 32, 32) for i, name in enumerate("ABCDE")}
        self.pool = [dict(moved={name: (address + 1024, size)}, operator="single",
                          placement=name, effect="E", effects=["E"])
                     for name, (address, size) in self.base.items()]
        self.meta = SimpleNamespace(selectors=tuple(self.base), windows=[SimpleNamespace(frame=10)])

    def test_promising_and_disputed_layouts_share_one_longer_cold_sample(self):
        calls = []
        stats = Counter()

        def replay(sample, selectors, layouts, **kwargs):
            calls.append((sample[1], len(sample) // 4, len(layouts)))
            if len(calls) < 3:
                return [(0, 10), (0, 1), (0, 5), (0, 7), (0, 8), (0, 0 if len(calls) == 1 else 20)]
            self.assertEqual(layouts, [self.base, self.base | self.pool[0]["moved"],
                                       self.base | self.pool[4]["moved"]])
            return [(0, 40), (0, 60), (0, 20)]

        with patch.object(portfolio.search, "_load_compact_window_runs", return_value=runs(40960)), \
                patch.object(portfolio.replay, "fetch_footprint_counts", side_effect=replay):
            portfolio._sample_gains(self.meta, {10}, self.base, self.pool, self.model,
                                    scout_parts=2, adaptive=stats)
        self.assertEqual(calls, [(8192, 4096, 6), (28672, 4096, 6), (12288, 16384, 3)])
        self.assertEqual(stats, {"layout_runs": 6 * 16384, "refined": 2})
        self.assertLess(self.pool[0]["sample_gain_us"], 0)
        self.assertGreater(self.pool[4]["sample_gain_us"], 0)
        self.assertGreater(self.pool[1]["sample_gain_us"], self.pool[4]["sample_gain_us"])

    def test_short_traces_and_small_pools_skip_refinement(self):
        for count, n, lengths in ((123, 5, [123]), (40959, 5, [8192, 8192]), (65536, 3, [8192, 8192])):
            stats = Counter()
            with self.subTest(count=count, n=n), \
                    patch.object(portfolio.search, "_load_compact_window_runs", return_value=runs(count)), \
                    patch.object(portfolio.replay, "fetch_footprint_counts", return_value=[(0, 1)] * (n + 1)) as replay:
                portfolio._sample_gains(self.meta, {10}, self.base, self.pool[:n], self.model,
                                        scout_parts=2, adaptive=stats)
                self.assertEqual([len(c.args[0]) // 4 for c in replay.call_args_list], lengths)
                self.assertEqual(stats, {"layout_runs": sum(lengths) * (n + 1)})

    def test_joint_scout_refines_pairs_and_rechecks_selected_moves(self):
        args = SimpleNamespace(limit=2, scout=4, max_effects=1, scout_parts=4, adaptive_scout=True)
        spent = []

        def replay(sample, selectors, layouts, **kwargs):
            spent.append(len(sample) // 4 * len(layouts))
            return [(0, 20 - sum(layout[k] != self.base[k] for k in layout)) for layout in layouts]

        with patch.object(portfolio.search, "_load_compact_window_runs", return_value=runs(60000)), \
                patch.object(portfolio.replay, "fetch_footprint_counts", side_effect=replay), \
                patch.object(portfolio.moves, "compose", return_value={"recipe": {}}) as compose:
            chosen, info = portfolio._scout(None, None, None, self.base, self.pool[:4], self.meta,
                                            {10}, self.model, args, set())
        self.assertEqual(info["pairs"], 4)
        self.assertEqual(info["adaptive"]["refined"], 4)
        self.assertEqual(info["adaptive"]["layout_runs"], sum(spent))
        self.assertLessEqual(sum(spent), 2 * 5 * 16384)
        self.assertEqual(len(chosen), 2)
        self.assertEqual(chosen[1]["operator"], "paired")
        compose.assert_called_once()
