# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Equivalence tests for compact single-pass replay."""

from array import array
from pathlib import Path
import random
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from compact_oracle import full_replay_compact_two_way
import layout_model as lm
import layout_replay


class CompactReplayTests(unittest.TestCase):
    """Check event ordering, set state and locality against the bucketed simulator."""

    def test_exact_window_replay(self) -> None:
        """Crossing instructions, shared veneer lines, wraparound, and cache initialization."""
        start = 0x60010000
        placement = {
            "a": (start, 32768),
            "b": (start + 32768, 32768),
            "veneer:a": (start + 65536, 8),
            "veneer:b": (start + 65544, 8),
            "itcm:text": (0, 65536),
        }
        selectors = tuple(placement)
        rng = random.Random(1753)
        runs = array("I", (
            0, 30, 4, 3, 4, 16, 4, 3, 2, 0, 8, 1, 3, 0, 8, 1,
            0, 0, 16384, 3, 1, 0, 16386, 3, 0, 0, 32768, 2,
        ))
        for _ in range(350):
            sid = rng.randrange(len(selectors))
            size = placement[selectors[sid]][1]
            offset = rng.randrange(min(size, 512))
            length = rng.randint(1, min(64, size - offset))
            runs.extend((sid, offset, length, rng.randint(1, 4)))
        warm = tuple((start >> 5) + n for n in (0, 512, 0, 1024, 1, 511))
        for policy in lm.PER_SET_POLICIES:
            for state in (*lm.INITIAL_CACHE_STATES, None):
                with self.subTest(policy=policy, state=state):
                    kwargs = dict(policy=policy, initial_state=state, warmup_lines=warm)
                    counts = []
                    self.assertEqual(
                        layout_replay.replay(runs, selectors, placement, adversarial_counts=counts, **kwargs),
                        full_replay_compact_two_way(runs, selectors, placement, **kwargs),
                    )

                    adversarial = full_replay_compact_two_way(
                        runs, selectors, placement, policy=policy, initial_state="adversarial"
                    )[0]
                    self.assertEqual(counts, [(adversarial.sequential_refills, adversarial.nonsequential_refills)])

    def test_repeated_single_revolution(self) -> None:
        """Consecutive passes over 512 distinct sets retain the original refill keys."""
        start = 0x60010000
        repeats = 2**31
        runs = array("I", (0, 0, 16384, repeats, 0, 16384, 4, 1))
        replay, crossings, distance = layout_replay.replay(
            runs, ("a",), {"a": (start, 16388)}, policy="round_robin"
        )
        self.assertEqual(replay.accesses, repeats * 512 + 1)
        self.assertEqual(replay.refills, 513)
        self.assertEqual(replay.sequential_refills, 512)
        self.assertEqual(replay.refill_events_by_set[0][-1], (repeats << 16, (start >> 5) + 512))
        self.assertEqual(crossings, repeats * 511)
        self.assertEqual(distance, (repeats - 1) * 511 + 1)

    def test_invalid_runs(self) -> None:
        """Empty spans and zero repetitions cannot be executed."""
        for runs in ((0, 0, 0, 1), (0, 0, 2, 0)):
            with self.assertRaises(ValueError):
                layout_replay.replay(array("I", runs), ("a",), {"a": (0x60010000, 2)})

    def test_fetch_footprint_counts(self) -> None:
        """Stress crosses the section boundary and uses the linked veneer address."""
        start = 0x60010000
        old = "veneer:.fini.__stub|call"
        selectors = ("main", old, "itcm:text", "ram")
        common = {"main": (start, 32), "ram": (0x20000000, 32)}
        placements = [
            {**common, old: (start + 32, 8)},
            {**common, "veneer:call": (start + 512 * 32, 8)},
        ]
        runs = array("I", (0, 28, 4, 2, 2, 0, 4, 1, 3, 0, 4, 1, 1, 0, 8, 1))
        original = runs[:]
        self.assertEqual(layout_replay.fetch_footprint_counts(
            runs, selectors, placements, extra_bytes=0
        ), [(1, 1), (0, 2)])
        self.assertEqual(layout_replay.fetch_footprint_counts(
            runs, selectors, placements
        ), [(2, 1), (2, 2)])
        self.assertEqual(layout_replay.fetch_footprint_counts(
            runs, selectors, placements, extra_bytes=64, policy="lru",
            warmup_lines=(start >> 5,), initial_state="warmup",
        ), [(2, 1), (3, 2)])
        self.assertEqual(runs, original)

    def test_fetch_footprint_unknown_target(self) -> None:
        """Ambiguous veneer symbols and unmatched non-veneer names cannot be substituted."""
        start = 0x60010000
        runs = array("I", (0, 0, 4, 1))
        stubs = {"veneer:x|call": (start, 8), "veneer:y|call": (start + 32, 8)}
        for name in ("veneer:call", "veneer:a|call", "veneer:missing", "main|call"):
            with self.subTest(name=name), self.assertRaises(ValueError):
                layout_replay.fetch_footprint_counts(runs, (name,), [stubs])
        self.assertEqual(layout_replay.fetch_footprint_counts(
            runs, ("veneer:x|call",), [stubs]
        ), [(1, 1)])

    def test_fetch_footprint_veneer_size_drift(self) -> None:
        """The relocated trace must fit an identical stub."""
        placements = [{"veneer:a|call": (0x60010000, 8)}, {"veneer:call": (0x60020000, 4)}]
        with self.assertRaisesRegex(ValueError, "changed size"):
            layout_replay.fetch_footprint_counts(
                array("I", (0, 0, 8, 1)), ("veneer:a|call",), placements,
            )

    def test_fetch_footprint_invalid_length(self) -> None:
        """Padding cannot hide invalid spans."""
        placement = {"a": (0x60010000, 32)}
        for length, extension in ((0, 32), (4, -1), (4, True), (4, 0.5), (0xFFFFFFFF, 32)):
            with self.subTest(length=length, extension=extension), self.assertRaises(ValueError):
                layout_replay.fetch_footprint_counts(
                    array("I", (0, 0, length, 1)), ("a",), [placement], extra_bytes=extension,
                )

    def test_non_flash_exclusion(self) -> None:
        """ITCM and non-flash addresses advance event keys without accessing the flash cache."""
        placement = {"dtcm": (0x20000000, 16), "flash": (0x60010000, 32)}
        runs = array("I", (0, 0, 4, 3, 1, 0, 8, 1, 2, 0, 4, 3))
        replay, crossings, distance = layout_replay.replay(
            runs, ("dtcm", "itcm:code", "flash"), placement, compute_locality=False
        )
        self.assertEqual((crossings, distance), (0, 0))
        self.assertEqual(replay.accesses, 3)
        self.assertEqual(replay.refill_events_by_set[0], ((4 << 16, 0x60010000 >> 5),))
