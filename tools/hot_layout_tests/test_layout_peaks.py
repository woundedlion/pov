# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Matched peak uncertainty and repeat scheduling."""

from pathlib import Path
import sys
from types import SimpleNamespace
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import layout_peaks as peaks
from test_layout_campaign import slot as campaign_slot


def slot(log, us, digest="B", **changes):
    row = dict(hex=digest, log_sha256=log, effect="E", frames={1: us, 2: 57000}, placement={"x": (0, 32)},
               compatibility="objects", serial="a", port="COM3", predecessor="boot", kind="focused",
               slot_index=2, rpm=480, mode="standalone", segment=0, spills=0,
               dma_overruns=0, board_dma_overruns=0, margin_us=10)
    return row | changes


class RepeatTests(unittest.TestCase):
    def setUp(self):
        self.control = slot("sweep", 58000, "A", frames={1: 58000, 2: 57000, 3: 57500},
                            kind="full", predecessor="P")
        self.controls = {"E": self.control}

    def plan(self, *trials, **kwargs):
        return peaks.repeat_plan([self.control, *trials], self.controls, "B", **kwargs)

    def test_stationary_uncertainty_separates_images_and_repeats(self):
        rows = [self.control]
        for i, us in enumerate([58100, 58200, 59999]):
            rows.append(dict(self.control, hex="X", log_sha256=str(i), frames={1: us, 2: 57000, 3: 57500}))
        rows.append(dict(rows[-1], hex="audit", log_sha256="hide"))
        info = peaks.estimate(rows, self.controls, {"E": SimpleNamespace(selectors=["x"])}, ["audit"])
        self.assertEqual(info["forecasts"]["E"]["peak_mad_us"], 100)
        self.assertEqual(info["forecasts"]["E"]["repeat_mad_us"], 100)
        self.assertEqual(info["observed"][0]["images"], 2)

    def test_archive_spread_only_affects_matching_sweep_context(self):
        full = dict(self.control, hex="B", log_sha256="trial")
        plan = self.plan(full, slot("focused", 58000), forecasts={"E": {"peak_mad_us": 100}})
        self.assertEqual([j["kind"] for j in plan["jobs"]], ["full"] * 3)
        self.assertTrue(plan["requires_qualification"])

    def test_screen_requests_alternating_pairs_without_waiving_violation(self):
        plan = self.plan(slot("trial", 58268))
        self.assertEqual([j["order"] for j in plan["jobs"]], [["A", "B"], ["B", "A"], ["A", "B"]])
        self.assertEqual(plan["jobs"][0]["serial"], "a")
        trial = slot("recheck", 58100)
        control = slot("base", 58080, "A")
        follow = self.plan(slot("trial", 58268), control, trial, min_pairs=1, pairs=[("base", "recheck")])
        self.assertEqual(follow["jobs"], [])
        self.assertTrue(follow["effects"]["E"]["requires_review"])
        context, = follow["effects"]["E"]["contexts"]
        self.assertEqual(context["reasons"], ["allowance"])
        self.assertEqual(context["median_delta_us"], 20)
        self.assertIsNone(context["median_ci95_us"])
        self.assertEqual(context["worst_peak_us"], 58268)

    def test_explicit_pairs_do_not_pool_boards_or_count_unpaired_logs(self):
        rows = [slot("trial", 58100), slot("second", 58100, serial="b", port="COM4"),
                slot("base", 58100, "A"), slot("repeat", 58100)]
        plan = self.plan(*rows, min_pairs=2, pairs=[("base", "repeat")])
        self.assertEqual([(j["serial"], j["pair"]) for j in plan["jobs"]], [("a", 2), ("b", 1), ("b", 2)])
        self.assertEqual(plan["jobs"][0]["order"], ["B", "A"])

    def test_mismatched_reused_or_missing_pairs_fail(self):
        control = slot("base", 58000, "A")
        trial = slot("trial", 58100)
        for key, value in dict(serial="b", predecessor="P", segment=1, compatibility="other",
                               mode="sync", rpm=600, slot_index=3, kind="full", frames={1: 58000, 3: 57000}).items():
            with self.subTest(key=key), self.assertRaises(ValueError):
                self.plan(dict(control, **{key: value}), trial, pairs=[("base", "trial")])
        for pairs in ([("base", "trial")] * 2, [("sweep", "trial")], [("absent", "trial")], [("trial", "base")]):
            with self.subTest(pairs=pairs), self.assertRaises(ValueError):
                self.plan(control, trial, pairs=pairs)

    def test_never_schedule_through_safety_failures(self):
        for key in ("dma_overruns", "board_dma_overruns", "spills", "margin_us", "frames"):
            value = {"margin_us": 0, "frames": {1: 60000, 2: 57000}}.get(key, 1)
            with self.subTest(key=key):
                result = self.plan(slot("trial", 58150, **{key: value}))
                self.assertEqual(result["jobs"], [])
                self.assertIn("unsafe", result["effects"]["E"]["contexts"][0]["reasons"])

    def test_leave_clear_wins_and_obvious_failures_out_of_queue(self):
        self.assertEqual(self.plan(slot("trial", 57000))["jobs"], [])
        loss = self.plan(slot("trial", 59000))
        self.assertTrue(loss["effects"]["E"]["requires_review"])
        self.assertEqual(loss["jobs"], [])
        self.assertTrue(self.plan(slot("trial", 59999))["jobs"])

    def test_distinguish_target_and_replacement_peak_with_uncertainty(self):
        logs, pairs = [], []
        for i, delta in enumerate([-20, 0, 10, 20, 40, 200]):
            a, b = f"a{i}", f"b{i}"
            pairs.append((a, b))
            logs.extend((slot(a, 58000, "A"), slot(b, 57000, frames={1: 57000, 2: 58000 + delta})))
        result = self.plan(*logs, pairs=pairs)
        context, = result["effects"]["E"]["contexts"]
        self.assertEqual(context["median_delta_us"], 15)
        self.assertEqual(context["delta_mad_us"], 20)
        self.assertEqual(context["median_ci95_us"], [-20, 200])
        self.assertEqual(context["pairs"][-1]["target_delta_us"], -1000)
        self.assertIn("paired_allowance", context["reasons"])

    def test_focused_frame_omission_cannot_claim_target_improvement(self):
        rows = [slot("base", 0, "A", frames={2: 57500}), slot("trial", 0, frames={2: 57000})]
        result = self.plan(*rows, pairs=[("base", "trial")])
        context, = result["effects"]["E"]["contexts"]
        self.assertIn("missing_target", context["reasons"])
        self.assertIsNone(context["pairs"][0]["target_delta_us"])

    def test_unhealthy_reference_repeat_preserves_failure(self):
        rows = [slot("base", 58100, "A", board_dma_overruns=1), slot("trial", 58100)]
        plan = self.plan(*rows, pairs=[("base", "trial")])
        context, = plan["effects"]["E"]["contexts"]
        self.assertEqual(plan["jobs"], [])
        self.assertIn("unsafe", context["reasons"])
        self.assertFalse(context["pairs"][0]["healthy"])

    def test_invalid_campaign_requests_fail_closed(self):
        for count in (True, 1.1, -1, 0):
            with self.assertRaises(ValueError):
                self.plan(slot("trial", 58100), min_pairs=count)
        with self.assertRaises(ValueError):
            self.plan(slot("trial", 58100, compatibility="unknown"))
        with self.assertRaises(ValueError):
            self.plan()
        with self.assertRaises(ValueError):
            peaks.repeat_plan([self.control], self.controls, "A")


class ForecastTests(unittest.TestCase):
    def setUp(self):
        self.before = campaign_slot("base", {100: 58000, 101: 57500})
        self.after = campaign_slot("alt", {100: 48000, 101: 57500}, moved=True)
        self.meta = SimpleNamespace(selectors=["A", "B"], windows=[SimpleNamespace(frame=100)])

    def test_peak_forecast_matches_context_and_uses_each_runs_maximum(self):
        other = campaign_slot("same", {100: 57700, 101: 58200})
        samples = [self.before, self.after, other, campaign_slot("short", {100: 59999}),
                   campaign_slot("shift", {100: 59800, 102: 59900}), dict(other, hex="missing", placement={})]
        for key, value in dict(predecessor="previous", serial="b", segment=1, compatibility="foreign",
                               mode="sync", rpm=600, slot_index=1, kind="focused").items():
            samples.append(dict(other, hex=key, frames={100: 59999, 101: 59998}, **{key: value}))
        result = peaks.estimate(samples, {"E": self.before}, {"E": self.meta})
        forecast = result["forecasts"]["E"]
        self.assertEqual((forecast["images"], forecast["predicted_us"]), (2, 58100))
        self.assertEqual(forecast["recheck"], ["allowance"])
        self.assertEqual(peaks.rechecks(result["forecasts"], ["E"]), {})
        self.assertEqual(peaks.rechecks(result["forecasts"], []), {"E": forecast})

    def test_peak_forecast_weights_images_equally_and_keeps_unsafe_extremes(self):
        rows = [self.before, campaign_slot("second", {100: 58050, 101: 57000})]
        rows.extend(campaign_slot("repeat", {100: t, 101: 57000}) for t in (58100, 58100, 58100, 60000))
        forecast = peaks.estimate(rows, {"E": self.before}, {"E": self.meta})["forecasts"]["E"]
        self.assertEqual((forecast["images"], forecast["captures"]), (3, 6))
        self.assertEqual(forecast["predicted_us"], 58050)
        self.assertEqual(forecast["observed_high_us"], 60000)
        self.assertEqual(forecast["recheck"], ["allowance", "deadline"])

    def test_peak_forecast_excludes_audited_images_and_all_their_repeats(self):
        rows = [self.before, campaign_slot("train", {100: 58150, 101: 57100}),
                campaign_slot("audit", {100: 59000, 101: 57600}), campaign_slot("audit", {100: 58800, 101: 57600}),
                campaign_slot("other", {100: 59200, 101: 57600})]
        result = peaks.estimate(rows, {"E": self.before}, {"E": self.meta}, ["audit", "other"])
        self.assertEqual(result["forecasts"]["E"]["recheck"], [])
        self.assertEqual(result["held_out"]["comparisons"], 2)
        self.assertEqual(result["held_out"]["predicted_mae_us"], 975)
        self.assertEqual(result["leave_one_image_out"]["predicted_mae_us"], 150)
        self.assertEqual(result["leave_one_image_out"]["comparisons"], 1)

    def test_peak_forecast_reports_sparse_history_near_the_limit(self):
        result = peaks.estimate([self.before], {"E": self.before}, {"E": self.meta})
        self.assertIsNone(result["leave_one_image_out"]["predicted_mae_us"])
        self.assertEqual(result["forecasts"]["E"]["recheck"], ["single_image"])
        relaxed = campaign_slot("base", {100: 41000, 101: 41001})
        result = peaks.estimate([relaxed], {"E": relaxed}, {"E": self.meta})
        self.assertEqual(result["forecasts"]["E"]["recheck"], [])
