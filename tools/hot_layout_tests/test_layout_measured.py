# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Verified hardware feedback for independent private permutations."""

from dataclasses import replace
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from fixtures import make_run
from layout_audit import placement_digest
from layout_capture import SlotCapture
import layout_compact as compact
import layout_measured as measured
import layout_neighborhood as neighborhood
import layout_reference as lref
import layout_search as ls
from layout_records import ModelRecord


class MeasuredTests(unittest.TestCase):
    def setUp(self):
        self.base = SlotCapture("A", 7, "B", 0, 480, "standalone", 100, 100,
                                {2: 59000, 3: 58900, 4: 50000}, 0)
        self.trial = replace(self.base, frames_by_number={2: 49000, 3: 58700})
        self.ref = lref.build_reference_zones(
            {"hot": ["a", "b"]}, dict.fromkeys("ab", 4), dict.fromkeys("ab", 4), owners=dict.fromkeys("ab", ["A"]))
        self.ctrl = {"schema": 1, "departure": {"intervals": []}}
        self.recipe = {"schema": 1, "departure": {"intervals": [{"effect": "A"}]}}
        self.expected = {"a": (100, 4), "b": (104, 4), "veneer:c": (108, 8)}
        self.actual = {**self.expected, "a": (104, 4), "b": (100, 4)}

    def test_verified_control_requires_passing_sweep_and_matching_image(self):
        spec = {"manifest": {"playlist": ["A"]}, "effects": ["A"]}
        with TemporaryDirectory() as d, patch.object(measured.lcap, "verified_sweep") as sweep, \
                patch.object(measured, "linked_manifest") as linked:
            path = Path(d)
            (path / "full-sweep-com3.log").touch()
            sweep.return_value = ({"passed": False}, {"A": self.base})
            with self.assertRaisesRegex(ValueError, "control sweep failed"):
                measured.verified_controls(spec, None, path, "digest")
            sweep.return_value = ({"passed": True}, {"A": self.base})
            linked.return_value = {"playlist": ["B"]}
            with self.assertRaisesRegex(ValueError, "manifest mismatch"):
                measured.verified_controls(spec, None, path, "digest")
            linked.return_value = spec["manifest"]
            controls = measured.verified_controls(spec, None, path, "digest")
            self.assertEqual(controls, {"A": self.base})
            sweep.assert_called_with(path, ["A"], "digest")

    def test_isolated_replay_keeps_original_targets_with_new_timings(self):
        wl = ls.SearchWorkload("A:s0", "A", anchor_peak_us=59000)
        windows = [SimpleNamespace(frame=i, anchor_us=v)
                   for i, v in [(2, 59000), (3, 58900), (4, 59000)]]
        meta = SimpleNamespace(windows=windows, selectors=())
        model = ModelRecord("round_robin", True, (1, 1), (1, 1), True)
        timings = {2: 49000, 3: 58700, 4: 50000}

        def counts(frame, *args, **kwargs):
            return [(100, 0), (100 if frame == 3 else 0, 0)]

        def score(frames):
            return neighborhood._private_scores(wl, meta, [{}, {}], model, 1, frames)

        with patch.object(compact, "load_compact_window_runs", side_effect=lambda m, w: w.frame), \
                patch.object(neighborhood.layout_replay, "fetch_footprint_counts", side_effect=counts):
            control, candidate = score(timings)
            self.assertEqual(control, ([0, 0, 0], 58700))
            self.assertEqual(candidate, ([75, 75, 75], 58700))
            self.assertEqual(score(None)[1], ([75, 75, 75], 58925))
            with self.assertRaisesRegex(ValueError, "missing measured frames"):
                score({2: 49000, 4: 50000})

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
        slow = replace(self.base, frames_by_number={2: 61000, 3: 58900, 4: 50000})
        for before, changed, reason in (
            (self.base, dict(frames_by_number={2: 49000, 3: 59001}), "slot peak regressed"),
            (slow, dict(frames_by_number={2: 49000, 3: 60000}), "hardware limit"),
            (self.base, dict(margin_us=0), "hardware limit"),
            (self.base, dict(dma_overruns=1), "hardware limit"),
            (self.base, dict(spills=1), "hardware limit"),
        ):
            with self.subTest(changed=changed):
                row = measured._measurement(before, replace(self.trial, **changed), 0, 0)
                self.assertFalse(row["eligible"])
                self.assertEqual(row["reasons"], [reason])
        self.assertFalse(measured._measurement(self.base, self.trial, 10001, 0)["eligible"])
        self.assertFalse(measured._measurement(self.base, self.trial, 0, 1301)["eligible"])
        self.assertFalse(measured._measurement(self.base, self.base, 0, 0)["eligible"])

    def test_choose_and_rank(self):
        first = dict(measured._measurement(self.base, self.trial, 0, 0), hex="a")
        second = dict(first, hex="b", target_gain_us=9900, peak_us=55000)
        other = dict(first, hex="c", effect="B")
        rejected = dict(first, hex="d", target_gain_us=12000, eligible=False)
        self.assertEqual(measured._choose([rejected, second, other, first]), [first, other])

    def test_equal_target_gains_favor_the_lowest_worst_peak(self):
        first = dict(measured._measurement(self.base, self.trial, 0, 0), hex="a")
        second = dict(first, hex="b", peak_us=first["peak_us"] - 1)
        self.assertEqual(measured._choose([first, second]), [second])
        repeat = dict(second, peak_us=first["peak_us"] + 1)
        self.assertEqual(measured._choose([first, second, repeat]), [first])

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

    def test_trial_recipe_may_add_only_its_stamps(self):
        def verify(**changes):
            return measured._verify_move(self.ref, self.ctrl, {**self.recipe, **changes}, "A",
                                         self.expected, self.actual, {"a": {"A"}})

        self.assertEqual(verify(stub_group_bytes=123, placement_sha256="trial"), verify())
        with self.assertRaisesRegex(ValueError, "unrelated recipe changes"):
            verify(stub_order="trial")

    def test_combination_checks_every_address(self):
        image = dict(schema=1, inputs={s: dict(address=a, size=n) for s, (a, n) in self.expected.items()},
                     veneers={})
        row = dict(moved={s: self.actual[s] for s in ("a", "b")}, intervals=[{"effect": "A"}])
        with self.assertRaisesRegex(ValueError, "overlapping"):
            measured._combine(self.ref, self.ctrl, image, [row, row], 123)
        with patch.object(lref, "check_incumbent_recipe") as check:
            check.return_value.resolved.placement = self.expected
            with self.assertRaisesRegex(ValueError, "does not reproduce"):
                measured._combine(self.ref, self.ctrl, image, [row], 123)
            check.return_value.resolved.placement = self.actual
            result = measured._combine(self.ref, self.ctrl, image, [row], 123)
            self.assertEqual(result["departure"]["intervals"], row["intervals"])
            self.assertEqual(result["stub_group_bytes"], 123)
            self.assertEqual(self.ctrl["departure"]["intervals"], [])

    def test_focused_trials_need_a_clean_board_and_the_measured_image(self):
        def image(placement):
            return dict(schema=1, playlist=["A"], veneers={},
                        inputs={s: dict(address=a, size=n) for s, (a, n) in placement.items()})

        spec = dict(manifest=image(self.expected), incumbent_recipe=self.ctrl, effects=["A"], stub_group_bytes=123)
        recipe = dict(self.recipe, stub_group_bytes=123)
        run = make_run([self.trial])

        def verify(run=run, **changes):
            with patch.object(measured.lcap, "read_focused", return_value=(run, {"serial": "BOARD-1"})), \
                    patch.object(measured, "linked_manifest", return_value=image(self.actual)), \
                    patch.object(measured.lc, "read_json", return_value=recipe | changes), \
                    patch.object(lref, "check_incumbent_recipe") as check:
                check.return_value.resolved.placement = self.actual
                rows, group = measured.verified_trials(
                    self.ref, spec, None, {"a": {"A"}}, [Path("trial")], {"A": self.base}, margin=0)
            self.assertEqual(group, 123)
            return rows[0]

        row = verify()
        self.assertTrue(row["eligible"])
        self.assertEqual(row["hex"], run.hex_sha256)
        self.assertEqual(set(row["moved"]), {"a", "b"})
        self.assertEqual(verify(placement_sha256=placement_digest(image(self.actual))), row)
        overrun = verify(replace(run, dma_overruns=1))
        self.assertFalse(overrun["eligible"])
        self.assertEqual(overrun["reasons"], ["DMA overrun"])
        with self.assertRaisesRegex(ValueError, "stub setting"):
            verify(stub_group_bytes=124)
        with self.assertRaisesRegex(ValueError, "placement digest mismatch"):
            verify(placement_sha256="0" * 64)


if __name__ == "__main__":
    unittest.main()
