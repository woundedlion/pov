# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Verified hardware feedback for independent private permutations."""

from dataclasses import replace
from pathlib import Path
import sys
from types import SimpleNamespace
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import layout_measured as measured
from layout_qualify import SlotCapture


class MeasuredTests(unittest.TestCase):
    def setUp(self):
        self.base = SlotCapture("A", 7, "B", 0, 480, "standalone", 100, 100,
                                {2: 59000, 3: 58900, 4: 50000}, 0)
        self.trial = replace(self.base, frames_by_number={2: 49000, 3: 58700})
        self.ref = SimpleNamespace(key_by_selector={"a": 1, "b": 2}, owners={1: {"A"}, 2: {"A"}})
        self.ctrl = {"schema": 1, "departure": {"intervals": []}}
        self.recipe = {"schema": 1, "departure": {"intervals": [{"effect": "A"}]}}
        self.expected = {"a": (100, 4), "b": (104, 4), "veneer:c": (108, 8)}
        self.actual = {**self.expected, "a": (104, 4), "b": (100, 4)}

    def test_target_is_not_clipped_by_runner_up(self):
        row = measured._measurement(self.base, self.trial, 500, 0)
        self.assertTrue(row["eligible"])
        self.assertEqual(row["target_gain_us"], 10000)
        self.assertEqual(row["peak_gain_us"], 300)
        self.assertEqual(row["missing_frames"], [4])

    def test_tied_targets_and_missing_target(self):
        tied = replace(self.base, frames_by_number={2: 59000, 3: 59000})
        self.assertEqual(measured._measurement(tied, self.trial, 0, 0)["target_gain_us"], 300)
        with self.assertRaisesRegex(ValueError, "missing target"):
            measured._measurement(tied, replace(self.trial, frames_by_number={2: 40000}), 0, 0)

    def test_slot_safety_and_gain(self):
        for changed in (dict(frames_by_number={2: 49000, 3: 59001}),
                        dict(frames_by_number={2: 49000, 3: 60000}),
                        dict(dma_overruns=1), dict(spills=1)):
            after = replace(self.trial, **changed)
            self.assertFalse(measured._measurement(self.base, after, 0, 0)["eligible"])
        self.assertFalse(measured._measurement(self.base, self.trial, 10001, 0)["eligible"])
        self.assertFalse(measured._measurement(self.base, self.trial, 0, 1301)["eligible"])
        self.assertFalse(measured._measurement(self.base, self.base, 0, 0)["eligible"])

    def test_choose_and_rank(self):
        first = dict(measured._measurement(self.base, self.trial, 0, 0), hex="a")
        second = dict(first, hex="b", target_gain_us=9900, peak_us=55000)
        other = dict(first, hex="c", effect="B")
        rejected = dict(first, hex="d", target_gain_us=12000, eligible=False)
        self.assertEqual(measured._choose([rejected, second, other, first]), [first, other])

    def test_no_cherry_picking_repeat_measurements(self):
        first = dict(measured._measurement(self.base, self.trial, 0, 0), hex="a")
        other = dict(first, hex="b", target_gain_us=9900)
        for repeat in (dict(first, eligible=False), dict(first, target_gain_us=9000)):
            self.assertEqual(measured._choose([first, other, repeat]), [other])
            self.assertEqual(measured._choose([repeat, other, first]), [other])

    def test_verified_addresses(self):
        def verify(actual, users):
            return measured._verify_move(self.ref, self.ctrl, self.recipe, "A", self.expected, actual, users)

        moved, blocks = verify(self.actual, {"a": {"A"}})
        self.assertEqual(set(moved), {"a", "b"})
        self.assertEqual(blocks, [{"effect": "A"}])
        with self.assertRaisesRegex(ValueError, "non-private"):
            verify(self.actual, {"a": {"A"}, "b": {"B"}})
        with self.assertRaisesRegex(ValueError, "non-private"):
            verify({**self.actual, "veneer:c": (208, 8)}, {"a": {"A"}})
        with self.assertRaisesRegex(ValueError, "no measured"):
            verify(self.actual, {})
        with self.assertRaisesRegex(ValueError, "wrong interval"):
            measured._verify_move(self.ref, self.ctrl, self.recipe, "B", self.expected, self.actual, {})

    def test_combination_checks_every_address(self):
        image = dict(inputs={s: dict(address=a, size=n) for s, (a, n) in self.expected.items()},
                     veneers={})
        row = dict(moved={s: self.actual[s] for s in ("a", "b")}, intervals=[{"effect": "A"}])
        with self.assertRaisesRegex(ValueError, "overlapping"):
            measured._combine(self.ref, self.ctrl, image, [row, row], 123)
        with patch.object(measured.ls, "check_incumbent_recipe") as check:
            check.return_value.resolved.placement = self.expected
            with self.assertRaisesRegex(ValueError, "does not reproduce"):
                measured._combine(self.ref, self.ctrl, image, [row], 123)
            check.return_value.resolved.placement = self.actual
            result = measured._combine(self.ref, self.ctrl, image, [row], 123)
            self.assertEqual(result["departure"]["intervals"], row["intervals"])
            self.assertEqual(result["stub_group_bytes"], 123)
            self.assertEqual(self.ctrl["departure"]["intervals"], [])
