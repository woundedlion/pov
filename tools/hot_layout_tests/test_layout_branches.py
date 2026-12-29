# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Branch extraction and address-dependent prediction for ordered flash replay."""

from array import array
import gzip
import json
from pathlib import Path
import random
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import layout_native

try:
    import numpy as np
except ImportError:
    raise unittest.SkipTest("branch experiments require NumPy")

import layout_replay as br
import layout_index_bench as bench
import layout_search as ls


class BranchTrace(unittest.TestCase):
    def setUp(self):
        self.base = {"a": (0x60001000, 16), "b": (0x60002000, 16)}
        self.program = br.BranchProgram(self.base, br._branch_sites("""
    60001000: d401       bmi.n 60001006 <fn+0x6>
    60001002: f000 87fd  beq.w 60002000 <other>
    60001006: b109       cbz r1, 6000100c <fn+0xc>
    60001008: f000 fffa  bl 60002000 <other>
    6000100c: 4770       bxeq lr
    6000100e: 4770       bx lr
    60002000: d1fe       bne.n 60002000 <other>
    60002002: 2801       cmp r0, #1
    60002004: e7fa       b.n 60002000 <other>
    60002006: bd08       popne {r3, pc}
"""))

    def window(self, *words):
        return self.program.window(("a", "b"), array("I", words))

    def test_merged_and_repeated(self):
        w = self.window(0, 0, 6, 1, 1, 0, 2, 3, 1, 2, 4, 1, 1, 0, 2, 1)
        self.assertEqual(w.excluded, 1)
        self.assertEqual(w.events({"a": (0x60003000, 16), "b": (0x60008000, 16)}).tolist(), [
            [0x60003000, 0, br.CONDITIONAL],
            [0x60003002, 0x60008000, br.CONDITIONAL],
            [0x60008000, 0x60008000, br.CONDITIONAL],
            [0x60008000, 0x60008000, br.CONDITIONAL],
            [0x60008000, 0, br.CONDITIONAL],
            [0x60008004, 0x60008000, br.JUMP],
        ])

    def test_call_and_return(self):
        w = self.window(0, 6, 6, 1, 1, 0, 2, 1, 1, 6, 2, 1, 0, 12, 2, 1)
        self.assertEqual(w.events(self.base).tolist(), [
            [0x60001006, 0, br.CONDITIONAL],
            [0x60001008, 0x60002000, br.CALL],
            [0x60002006, 0x6000100c, br.INDIRECT],
        ])
        self.assertEqual(w.excluded, 2)

    def test_predicated_returns(self):
        taken = self.window(0, 12, 2, 1, 1, 6, 2, 1, 0, 14, 2, 1)
        self.assertEqual(taken.events(self.base).tolist(), [
            [0x6000100c, 0x60002006, br.INDIRECT],
            [0x60002006, 0x6000100e, br.INDIRECT],
        ])
        untaken = self.window(0, 12, 2, 1, 0, 14, 2, 1)
        self.assertEqual(untaken.excluded, 2)
        self.assertEqual(untaken.events(self.base).shape, (0, 3))

    def test_unobserved_target_and_end(self):
        w = self.window(0, 8, 4, 1, 0, 12, 2, 1)
        self.assertEqual(w.excluded, 2)
        self.assertEqual(w.events(self.base).shape, (0, 3))

    def test_invalid_spans(self):
        for words in [(0, 2, 2, 1), (0, 2, 16, 1), (1, 1, 2, 1), (2, 0, 2, 1),
                      (0, 0, 4), (0, 0, 4, 0), (0, 0, 2, 0xffffffff)]:
            with self.subTest(words=words), self.assertRaises(ValueError):
                self.window(*words)
        for word in (1 - (1 << 32), 1 + (1 << 32)):
            with self.subTest(repeat=word), self.assertRaises(ValueError):
                self.program.window(("a", "b"), np.array([1, 0, 2, word]))
        with self.assertRaises(ValueError):
            self.window(1, 0, 2, 1).events(dict(self.base, a=(0x60003000, 32)))

    def test_contiguous_not_taken_at_boundary(self):
        window = self.window(0, 0, 2, 1, 0, 2, 4, 1)
        self.assertEqual(window.events(self.base).tolist(), [[0x60001000, 0, br.CONDITIONAL]])
        self.assertEqual(window.excluded, 1)

    def test_image_mismatch(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "trace.json.gz"
            with gzip.open(path, "wt") as f:
                json.dump({"diagnostic_image_sha256": "a" * 64}, f)
            work = ls.SearchWorkload(workload_id="test", effect="test", trace_path=path)
            with self.assertRaisesRegex(ValueError, "trace image mismatch"):
                list(bench._branch_windows([work], path.parent, "b" * 64, False))


def reference(events, config):
    """Independent ordered-list reference with most recent entries last."""
    sets = [[] for _ in range(config.sets)]
    counts = [0] * 7
    for pc, target, kind in events.tolist():
        if not config.kinds & 1 << kind:
            continue
        counts[0] += 1
        counts[1] += bool(target)
        if target and config.reach and abs((target & ~7) - (pc & ~7)) >= config.reach:
            counts[6] += 1
            continue
        index = pc >> config.shift
        if config.fold:
            index ^= pc >> config.fold
        line = sets[index % config.sets]
        hit = next((e for e in line if e[0] == pc), None)
        if hit:
            line.remove(hit)
            _, previous, counter = hit
            counts[4] += (counter > 1) != bool(target)
            counts[5] += bool(counter > 1 and target and previous != target)
            counter = min(3, counter + 1) if target else max(0, counter - 1)
            line.append((pc, target or previous, counter))
        elif target:
            counts[2] += 1
            if len(line) == config.ways:
                counts[3] += 1
                line.pop(0)
            line.append((pc, target, 2))
    return layout_native.BranchStats(*counts)


@unittest.skipUnless(layout_native.enabled(), "requires HS_LAYOUT_NATIVE")
class BranchReplay(unittest.TestCase):
    def test_randomized_parity(self):
        rng = random.Random(93)
        events = np.array([(2 * rng.randrange(1, 17), rng.choice([0, 0, 12, 32]), rng.randrange(4))
                           for _ in range(1000)], dtype=np.uint32)
        for ways in (1, 2, 4):
            for kinds in (1, 7, 15):
                cfg = layout_native.Predictor(4, ways, 1, 4, kinds)
                self.assertEqual(layout_native.predict_branches(events, cfg), reference(events, cfg))

    def test_address_alias(self):
        program = br.BranchProgram({"a": (0x60000010, 2), "b": (0x60000020, 2)}, [
            (0x60000010, 2, br.JUMP, 0x60000020), (0x60000020, 2, br.JUMP, 0x60000010),
        ])
        w = program.window(("a", "b"), array("I", [0, 0, 2, 1, 1, 0, 2, 1] * 4))
        placements = [program.placement, dict(program.placement, b=(0x60000022, 2))]
        a, b = br.compare_branches(w, placements, [layout_native.Predictor(2, 1, 1, kinds=15)])
        self.assertEqual(a[0]["misses"], 7)
        self.assertEqual(b[0]["delta_errors"], -5)

    def test_reach_is_distance_not_page_boundary(self):
        pcs = [0x60000ffa, 0x60001ff2]
        rows = np.array([[pc, (pc & ~7) + step, br.CONDITIONAL] for step in (4088, 4096)
                         for pc in pcs], dtype=np.uint32)
        stats = layout_native.predict_branches(rows)
        self.assertEqual((stats.misses, stats.long_taken), (2, 2))
        self.assertEqual(stats, reference(rows, layout_native.Predictor()))

    def test_short_chain_capacity(self):
        def replay(n):
            events = [[0x60000002 + 8*i, 0x60000000 + 8*((i+1) % n), br.CONDITIONAL]
                      for i in range(n)]
            return layout_native.predict_branches(np.array(events * 4, dtype=np.uint32))
        self.assertEqual(replay(16).misses, 16)
        self.assertEqual(replay(18).misses, 72)

    def test_invalid_predictor(self):
        events = np.empty((0, 3), dtype=np.uint32)
        for cfg in [layout_native.Predictor(3), layout_native.Predictor(ways=0),
                    layout_native.Predictor(shift=32), layout_native.Predictor(fold=-1)]:
            with self.assertRaises(ValueError):
                layout_native.predict_branches(events, cfg)
        self.assertEqual(layout_native.predict_branches(events).errors, 0)


if __name__ == "__main__":
    unittest.main()
