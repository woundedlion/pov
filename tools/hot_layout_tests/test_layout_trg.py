# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Physical replay and reuse-graph invariants for global flash placement."""

from array import array
from collections import Counter
from pathlib import Path
import random
import sys
import unittest
from unittest.mock import patch

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
from compact_oracle import full_replay_compact_two_way  # noqa: E402
from fixtures import TempDirCase, write_compact_trace  # noqa: E402
import hot_layout as hl  # noqa: E402
import layout_cache as lc  # noqa: E402
import layout_compact as compact  # noqa: E402
import layout_reference as lref  # noqa: E402
import layout_trg as lt  # noqa: E402


class TrgTests(TempDirCase):
    """Compare extraction, truncation and caching against physical cold replay."""

    def setUp(self):
        """Create an isolated compact trace directory."""
        super().setUp()
        self.path = self.root / "frame.runs.bin"

    def trace(self, selectors, frames):
        """Serialize one or more compact frame run sequences."""
        return write_compact_trace(self.path, "A:s0", selectors, {
            i: (None, array("I", (v for run in runs for v in run))) for i, runs in enumerate(frames)})

    def test_shared_veneers_crossings_and_alternate_colors(self):
        """Fixed veneers share one line, ITCM contributes none and Thumb spans can cross lines."""
        selectors = ("a", "b", "v0", "v1", "itcm:fast")
        extra = {"v0": (0x60004000, 8), "v1": (0x60004008, 8), "itcm:fast": (0x100, 32)}
        ref = lref.build_reference_zones(
            {"hot": ["a", "b", "gated", "filler"]},
            {"a": 64, "b": 64, "gated": 8, "filler": 4},
            {"a": 4, "b": 64, "gated": 4, "filler": 4},
            gated_by_effect={"Knotwork.columns": ["gated"]}, extra_placement=extra,
        )
        rng = random.Random(112)
        runs = [(0, 30, 4, 8), (2, 0, 8, 1), (3, 0, 8, 1), (4, 0, 8, 1)]
        runs += [(rng.randrange(5), 0, 8, rng.randrange(1, 8)) for _ in range(300)]
        meta = self.trace(selectors, [runs, runs[::-1]])
        windows, seed = lt.build_trg(ref, {"A:s0": meta}, workers=2)
        self.assertEqual(set(seed), {"a", "b", "gated"})
        self.assertEqual(seed["b"] % 2, 0)
        for graph, win in zip(windows, meta.windows, strict=True):
            self.assertEqual(set(graph.lines), {("a", 0), ("a", 1), ("b", 0), (0, 0x60004000 >> 5)})
            for a, b in [(0, 0), (1, 0), (511, 0), (0, 8)]:
                placement = dict(extra, a=(0x60010000 + a * 32, 64), b=(0x60018000 + b * 32, 64))
                replay, _, _ = full_replay_compact_two_way(
                    compact.load_compact_window_runs(meta, win), selectors, placement,
                    policy="lru", initial_state="cold",
                )
                self.assertEqual(graph.lru_refills({"a": a, "b": b}), replay.refills)

    def test_pinned_gated_sections_are_fixed_lines(self):
        """Their conflicts use the reference address, and they take no color."""
        ref = lref.build_reference_zones(
            {"hot": ["pad", "g", "a", "b"]}, {"pad": 24, "g": 16, "a": 32, "b": 32},
            dict.fromkeys(("pad", "g", "a", "b"), 4), gated=["g"],
        )
        meta = self.trace("gab", [[(0, 0, 16, 1), (1, 0, 4, 1), (2, 0, 4, 1)] * 5])
        cache = lc.StageCache(self.path.parent / "cache")
        _, free = lt.build_trg(ref, {"A:s0": meta}, workers=1, cache=cache)
        self.assertIn("g", free)
        (graph,), seed = lt.build_trg(ref, {"A:s0": meta}, workers=1, cache=cache, pin_gated=True)
        self.assertEqual(set(seed), {"a", "b"})
        first = ref.reference_placement["g"][0] // 32
        self.assertEqual({k for f, k in graph.lines if not isinstance(f, str)}, {first, first + 1})
        self.assertEqual(lt.repair_window(ref, meta, meta.windows[0], 1000, pin_gated=True).lines, graph.lines)

    def test_per_effect_seed_uses_exact_gate_membership(self):
        """The column gate remains independent of ownership by other effects."""
        names = ["ForkFest", "Knotwork.columns", *[f"Effect{i}" for i in range(45)]]
        sizes = dict.fromkeys(names, 768)
        ref = lref.build_reference_zones(
            {"hot": names}, sizes, dict.fromkeys(names, 4),
            gated_by_effect={name: [name] for name in names},
            owners={name: ["ForkFest"] for name in names},
        )
        windows, seed = lt.build_trg(ref, {}, workers=1)
        self.assertEqual(windows, [])
        self.assertEqual(set(seed), set(names))
        for gate in ref.gated_by_effect.values():
            depth = Counter(
                (seed[ref.selector_by_key[key]] + line) % hl.CACHE_SETS
                for key in gate for line in hl.lines_of(0, ref.program.by_key[key].size)
            )
            self.assertLessEqual(max(depth.values()), hl.MAX_LINES_PER_SET)

    def test_fixed_block_identity_excludes_ram(self):
        """Equal set colors in separate fixed blocks still denote distinct lines."""
        extra = {
            "prefix": (0x6000C000, 8), "middle": (0x60014000, 8),
            "tail": (0x60018000, 8), "ram": (0x20200000, 32),
        }
        ref = lref.build_reference_zones(
            {"hot": ["a"], "cold": ["b"]}, {"a": 8, "b": 8}, {"a": 4, "b": 4},
            cold_offset=16384, extra_placement=extra,
        )
        meta = self.trace([*extra, "itcm:local"], [[(i, 0, 4, 1) for i in range(5)] * 5])
        windows, seed = lt.build_trg(ref, {"A:s0": meta}, workers=1)
        self.assertEqual(seed, {})
        self.assertEqual(windows[0].lru_refills(seed), 15)
        self.assertEqual([block for block, _ in windows[0].lines], [0, 1, 2])

    def test_cycle_frequency_and_two_way_cliff(self):
        """Each recurring three-line cycle contributes three misses only at multiplicity three."""
        meta = self.trace("abc", [[(i, 0, 4, 1) for i in range(3)] * 13])
        graph = lt.extract_window(meta, meta.windows[0], [(s, 0) for s in "abc"], 1000)
        self.assertEqual(graph.clusters, {7: 12.0})
        self.assertEqual(graph.lru_refills(dict(a=0, b=0, c=1)), 3)
        self.assertEqual(graph.lru_refills(dict(a=0, b=0, c=0)), 39)

    def test_short_repeat_collapse_and_wrapped_repeats(self):
        """Repeats over one way collapse while long runs retain wrapped-line conflicts."""
        meta = self.trace("a", [[(0, 0, 512 * 32, 10**9)], [(0, 0, 1025 * 32, 17)]])
        short, long = [lt.extract_window(meta, win, [("a", 0)], 2000) for win in meta.windows]
        self.assertEqual(short.lru_refills({"a": 0}), 512)
        self.assertEqual(long.lru_refills({"a": 0}), 1025 + 3 * 16)

    def test_extractor_edits_invalidate_cached_graphs(self):
        """Changes to any extractor input invalidate a cached graph."""
        ref = lref.build_reference_zones({"hot": ["a"]}, {"a": 4}, {"a": 4})
        traces = {"A:s0": self.trace("a", [[(0, 0, 4, 1)]])}
        cache = lc.StageCache(self.path.parent / "cache")
        files = [self.path.parent / name for name in lt.TRG_CODE]
        for path in files:
            path.write_text("original", encoding="utf-8")
        with patch.object(lc, "TOOLS_DIR", self.path.parent):
            lt.build_trg(ref, traces, workers=1, cache=cache)
            for path in files:
                path.write_text("edited", encoding="utf-8")
                lt.build_trg(ref, traces, workers=1, cache=cache)
        self.assertEqual(cache.summary(), f"cache: trg=0hit/{len(lt.TRG_CODE) + 1}miss")

    def test_late_reuses_survive_top_m_and_cache_identity(self):
        """Frequent late reuses survive truncation, and changed runs or budgets miss the cache."""
        ref = lref.build_reference_zones({"hot": list("abcdef")}, dict.fromkeys("abcdef", 4),
                                        dict.fromkeys("abcdef", 4))
        runs = [(i, 0, 4, 1) for i in range(3)] * 3 + [(i, 0, 4, 1) for i in range(3, 6)] * 10
        cache = lc.StageCache(self.path.parent / "cache")

        def build(limit):
            """Rebuild the same compact metadata with a given episode limit."""
            return lt.build_trg(ref, {"A:s0": self.trace("abcdef", [runs])}, workers=1,
                                cache=cache, max_episodes_per_window=limit)[0][0]

        graph = build(3)
        self.assertEqual(graph.unmodeled_reuses, 6)
        self.assertEqual(graph.clusters, {56: 9.0})
        self.assertEqual(graph, build(3))
        self.assertEqual(build(6).unmodeled_reuses, 0)
        meta = self.trace("abcdef", [runs])
        sampled = lt.repair_window(ref, meta, meta.windows[0], 3)
        self.assertLessEqual(sum(map(len, sampled.episodes)), 3)
        self.assertNotEqual(sampled.episodes, graph.episodes)
        self.assertEqual(sampled, lt.repair_window(ref, meta, meta.windows[0], 3))
        runs[0] = (1, 0, 4, 1)
        self.assertNotEqual(build(3), graph)
        self.assertEqual(cache.summary(), "cache: trg=1hit/3miss")


if __name__ == "__main__":
    unittest.main()
