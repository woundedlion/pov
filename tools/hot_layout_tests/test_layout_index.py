# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Parity of indexed placement transactions and independent ordered replay."""

from array import array
from dataclasses import replace
from pathlib import Path
import random
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from layout_index import ReplayIndex
import layout_model as lm
import layout_replay
import layout_search as ls


FLASH = 0x60010000


class ReplayIndexTests(unittest.TestCase):
    """Validate the entire replay state, including temporal order across sets."""

    def assert_replay(self, index, runs, selectors, placement, **kwargs):
        """Exclude only incremental bookkeeping from a full-state comparison."""
        state, lc, jd = index.result
        expected = ls._full_replay_compact_two_way(runs, selectors, placement, **kwargs)
        self.assertEqual(lm.CACHE_SETS - len(state.replayed_sets), state.reused_set_count)
        normalized = replace(state, replayed_sets=expected[0].replayed_sets, reused_set_count=0)
        self.assertEqual((normalized, lc, jd), expected)

    def test_tag_move_changes_clean_successor(self):
        """An unchanged set may have a different sequential refill predecessor."""
        runs = array("I", (0, 0, 4, 1, 1, 0, 4, 1))
        place = {"a": (FLASH, 4), "b": (FLASH + 32, 4)}
        index = ReplayIndex(runs, tuple(place), place)
        old = index.result
        moved = dict(place, a=(FLASH + 16384, 4))
        state, _, _ = index.apply(moved)
        self.assertEqual(state.replayed_sets, {0})
        self.assertEqual(old[0].sequential_refills, 1)
        self.assertEqual(state.sequential_refills, 0)
        self.assertIs(old[0].refill_events_by_set[1], state.refill_events_by_set[1])
        self.assert_replay(index, runs, tuple(place), moved)
        index.undo()
        self.assertIs(old, index.result)

    def test_repeated_revolutions_and_crossing(self):
        """Wrap past the last set and repeat a run with two lines in one set."""
        runs = array("I", (0, 0, 4, 3, 1, 0, 4, 1, 0, 0, 16388, 3))
        place = {"a": (FLASH + 16382, 16400), "b": (FLASH, 4)}
        selectors = tuple(place)
        index = ReplayIndex(runs, selectors, place)
        moved = dict(place, b=(FLASH + 49152, 4))
        index.apply(moved)
        self.assert_replay(index, runs, selectors, moved)
        index.commit()
        index.apply(dict(place, a=(FLASH, 16400)))
        self.assertEqual(index.fallback_reason, "dirty-set crossover")
        self.assert_replay(index, runs, selectors, dict(place, a=(FLASH, 16400)))
        index.undo()
        self.assert_replay(index, runs, selectors, moved)

    def test_mutable_source_and_history(self):
        """Capture the source once and replay only sets with changed incoming lines."""
        runs = array("I", (0, 0, 4, 1, 1, 0, 8, 3))
        selectors = ("a", "b")
        place = {"a": (FLASH, 4), "b": (FLASH + 32, 8)}
        index = ReplayIndex(runs, selectors, place, warmup_lines=[FLASH >> 5])
        original = runs[:]
        runs[0] = 1
        warm = [(FLASH >> 5) + 1]
        state, _, _ = index.apply(place, warmup_lines=warm)
        self.assertEqual(state.replayed_sets, {0, 1})
        self.assert_replay(index, original, selectors, place, warmup_lines=warm)
        other = index.fork()
        with self.assertRaises(RuntimeError):
            index.apply(place)
        index.undo()
        self.assert_replay(index, original, selectors, place, warmup_lines=[FLASH >> 5])
        self.assert_replay(other, original, selectors, place, warmup_lines=warm)
        other.apply(place, initial_state="adversarial", warmup_lines=())
        self.assertEqual(other.fallback_reason, "initial state changed")
        self.assert_replay(other, original, selectors, place, initial_state="adversarial")
        with self.assertRaises(RuntimeError):
            index.commit()
        with self.assertRaises(RuntimeError):
            index.undo()
        with self.assertRaises(KeyError):
            index.apply({})
        self.assert_replay(index, original, selectors, place, warmup_lines=[FLASH >> 5])

    def test_changed_flash_membership(self):
        """Changing residency invalidates the inter-run edge index."""
        runs = array("I", (0, 0, 2, 2, 1, 0, 8, 1, 2, 0, 2, 2))
        selectors = ("a", "b", "itcm:code")
        place = {"a": (FLASH, 8), "b": (0x20000000, 8)}
        index = ReplayIndex(runs, selectors, place)
        moved = dict(place, b=(FLASH + 32, 8))
        index.apply(moved)
        self.assertEqual(index.fallback_reason, "flash membership changed")
        self.assertEqual(index.result, layout_replay.replay(runs, selectors, moved))

    def test_compressed_repeats(self):
        """A large repeat count preserves the step key of the following access."""
        runs = array("I", (0, 0, 32, 2**31, 1, 0, 8, 3))
        place = {"a": (FLASH, 64), "b": (FLASH + 64, 8)}
        selectors = tuple(place)
        index = ReplayIndex(runs, selectors, place, compute_locality=False)
        moved = dict(place, a=(FLASH + 2, 64))
        state, lc, jd = index.apply(moved)
        self.assertEqual((lc, jd), (0, 0))
        self.assertEqual(state.accesses, 2**32 + 3)
        self.assertEqual(state.refill_events_by_set[2], ((2**47, (FLASH >> 5) + 2),))

    def test_randomized_transactions(self):
        """Exercise independent policies, states, shared lines, swaps and cascading edits."""
        rng = random.Random(7621)
        place = {
            "a": (FLASH, 96), "b": (FLASH + 16384, 96), "c": (FLASH + 32768, 96),
            "veneer:x": (FLASH + 49152, 8), "veneer:y": (FLASH + 49160, 8),
            "itcm:text": (0, 128),
        }
        selectors = tuple(place)
        trials = 0
        for policy in lm.PER_SET_POLICIES:
            for state in lm.INITIAL_CACHE_STATES:
                for _ in range(20):
                    runs = array("I", (0, 30, 4, 2, 3, 0, 8, 1, 4, 0, 8, 1, 5, 0, 8, 3))
                    for _ in range(20):
                        sid = rng.randrange(len(selectors))
                        size = place[selectors[sid]][1]
                        start = rng.randrange(size)
                        runs.extend((sid, start, rng.randint(1, size - start), rng.randint(1, 3)))
                    index = ReplayIndex(runs, selectors, place, policy=policy, initial_state=state)
                    for _ in range(56):
                        old = index.result
                        moved = dict(old[0].placement)
                        names = rng.sample(selectors[:5], rng.randint(1, 4))
                        if len(names) == 2:
                            a, b = names
                            moved[a], moved[b] = (moved[b][0], moved[a][1]), (moved[a][0], moved[b][1])
                        else:
                            for name in names:
                                offset = 16384 * rng.randrange(5) + 2 * rng.randrange(32)
                                moved[name] = FLASH + offset, moved[name][1]
                        warm = [rng.choice(tuple(moved.values())[:5])[0] >> 5 for _ in range(6)]
                        index.apply(moved, warmup_lines=warm, initial_state=state)
                        self.assert_replay(
                            index, runs, selectors, moved,
                            policy=policy, initial_state=state, warmup_lines=warm,
                        )
                        if rng.getrandbits(1):
                            index.undo()
                            self.assertIs(index.result, old)
                        else:
                            index.commit()
                        trials += 1
        self.assertGreaterEqual(trials, 10000)
