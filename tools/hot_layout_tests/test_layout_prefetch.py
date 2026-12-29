# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Forward reuse between ordered flash misses."""

from array import array
from collections import Counter
from pathlib import Path
import sys
from types import SimpleNamespace
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import hot_layout as hl
import layout_compact as compact
import layout_moves as moves
import layout_native as native
import layout_prefetch as prefetch
import layout_reference as lref


try:
    import numpy as np
except ImportError:
    raise unittest.SkipTest("ordered misses require NumPy")


class PrefetchMoves(unittest.TestCase):
    def setUp(self):
        self.config = native.FetchConfig(prefetch_bytes=128)
        self.base = dict(a=(0x60004004, 64), b=(0x60008000, 32), c=(0x60008020, 32))

    def test_shared_line_uses_issuing_run_and_first_read_origin(self):
        runs = array("I", [0, 6, 32, 3, 1, 4, 8, 1, 2, 0, 4, 1])
        edges = prefetch.miss_edges(runs, tuple(self.base), self.base, self.config)
        self.assertEqual(edges, {("a", 6, "b", 4, 24): 1, ("b", 4, "c", 0, 2): 1})
        runs = np.asarray(runs)
        self.base["b"] = 0x60004060, 32
        edges = prefetch.miss_edges(runs, tuple(self.base), self.base, self.config)
        self.assertEqual(edges, {("a", 6, "b", 4, 24): 1, ("a", 6, "c", 0, 26): 1})

    def test_peak_reads_resolve_relinked_veneer(self):
        meta = SimpleNamespace(selectors=("a", "veneer:x|call"), windows=[SimpleNamespace(frame=1)])
        runs = array("I", [0, 0, 4, 1, 1, 0, 4, 1])
        placement = {"a": self.base["a"], "veneer:call": self.base["b"]}
        with patch.object(compact, "load_compact_window_runs", return_value=runs):
            reads = prefetch.peak_reads(meta, {1}, placement, self.config)
        self.assertGreater(reads.saved({"a": (0x60007fe0, 64)}), 0)

    def test_arrival_time_and_lost_reuse(self):
        edge = ("a", 0, "b", 0, 0)
        model = prefetch.ForwardReads(self.base, Counter({edge: 3}), self.config)
        self.assertLess(model.saved({"b": (0x60004060, 32)}), 0)
        self.assertGreater(model.saved({"b": (0x60004020, 32)}), 0)
        ready = prefetch.ForwardReads(self.base, Counter({(*edge[:4], 600): 3}), self.config)
        self.assertGreater(ready.saved({"b": (0x60004060, 32)}), 0)
        both = {"a": (0x60007fe0, 64), "b": self.base["b"]}
        self.assertEqual(model.saved(both), model.saved({"a": both["a"]}))
        loss = prefetch.ForwardReads(self.base, {("b", 0, "c", 0, 0): 1}, self.config)
        self.assertLess(loss.saved({"c": (0x60007fc0, 32)}), 0)

    def test_directed_exchange_preserves_padding_after_the_source(self):
        zones = {"hot": ["a", 64, "x", "y", "b", "c"]}
        sizes = dict(a=32, x=32, y=32, b=64, c=32)
        ref = lref.build_reference_zones(zones, sizes, dict.fromkeys(sizes, 4))
        reads = prefetch.ForwardReads(ref.reference_placement, {("a", 0, "b", 0, 0): 10}, self.config)
        edits = next(moves._adjacent(ref, ref.zones, reads))
        hot, _ = hl.phase_relocations(ref.program, ref.owners, ref.gated_by_effect, ref.zones["hot"], [],
                                      ref.alignments, ref.start, [moves._record(ref, edits)])
        key = ref.key_by_selector
        self.assertEqual(hot, [key["a"], 64, key["b"], key["x"], key["y"], key["c"]])

    def test_directed_exchange_is_replayable(self):
        zones = {"hot": ["a", "x", "y", "b", "c"], "warm": [], "cold": []}
        sizes = dict.fromkeys(zones["hot"], 32)
        ref = lref.build_reference_zones(zones, sizes, dict.fromkeys(sizes, 4))
        recipe = dict(schema=1, departure=dict(effect="E"))
        base = SimpleNamespace(recipe=recipe, zones=ref.zones, placement=ref.reference_placement)
        reads = prefetch.ForwardReads(base.placement, {("a", 0, "b", 0, 0): 10}, self.config)
        users = {"a": {"E"}, "b": {"E"}}
        trial = next(moves.propose(ref, recipe, base.placement, users, "E", 4, 7,
                                   resolved=base, reads=reads))
        self.assertEqual(trial["operator"], "prefetch")
        self.assertGreater(reads.saved(trial["moved"]), 0)
        self.assertEqual(reads.saved(trial["moved"]), trial["prefetch_priority_cycles"])
        hot, _ = hl.phase_relocations(ref.program, ref.owners, ref.gated_by_effect, ref.zones["hot"], [],
                                      ref.alignments, ref.start, trial["recipe"]["departure"]["relocations"])
        self.assertEqual(hot.index(ref.key_by_selector["b"]), hot.index(ref.key_by_selector["a"]) + 1)


if __name__ == "__main__":
    unittest.main()
