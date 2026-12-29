# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Blind layout validation, residual transfer and equal hardware budgets."""

import json
import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import layout_learning as learning


def row(image, signal, *, effect="A", replay=0, frame=1, **options):
    sample = dict(hex=image, effect=effect, frame=frame, features={"conflicts": signal},
                  actual_gain_us=replay - 10 * signal, replay_gain_us=replay,
                  eligible=True, target=True, placement=image, campaign="", private=False)
    return {**sample, **options}


def examples():
    return [row(f"img{i}", i, effect=f"E{i % 4}") for i in range(-20, 21) if i]


class LearningTests(unittest.TestCase):
    def test_expected_improvement(self):
        self.assertEqual(learning.acquisition(10, 0), 10)
        self.assertEqual(learning.acquisition(-15, 0), 0)
        self.assertAlmostEqual(learning.acquisition(0, 12), 12 / math.sqrt(2 * math.pi))
        self.assertGreater(learning.acquisition(-1, 10), learning.acquisition(-1, 1))
        for sigma in (-1, math.inf, math.nan):
            with self.assertRaises(ValueError):
                learning.acquisition(0, sigma)

    def test_residual_and_bounded_extrapolation(self):
        self.assertEqual(learning.fit([]).predict({}), (0, 0))
        rows = [dict(sample, eligible=False) for sample in examples()]
        fit = learning.fit(rows)
        correction, sigma = fit.predict({"conflicts": 10})
        self.assertTrue(-100 < correction < -70)
        self.assertGreater(sigma, 0)
        extreme, uncertain = fit.predict({"conflicts": 1e12})
        self.assertEqual(extreme, fit.predict({"conflicts": 20})[0])
        self.assertGreater(uncertain, sigma)
        with self.assertRaises(ValueError):
            fit.predict({"conflicts": math.nan})
        with self.assertRaises(ValueError):
            learning.fit([row("invalid", math.inf)])

    def test_fetch_prior_and_out_of_range_shrinkage(self):
        probe = dict(replay_gain_us=20, fetch16_gain_us=60, stress64_gain_us=-20)
        # The blended gain is 30. Predict only the correction over demand.
        rows = [row(str(i), i, replay=20, effect=str(i % 2), features=dict(probe, conflicts=i),
                    actual_gain_us=30) for i in range(16)]
        model = learning.fit(rows)
        self.assertAlmostEqual(model.predict(dict(probe, conflicts=1))[0], 10)
        report = learning.evaluate(rows)
        for key in ("image", "effect"):
            self.assertAlmostEqual(report[key]["corrected_mae_us"], 0)
            self.assertAlmostEqual(report[key]["replay_mae_us"], 10)
            self.assertAlmostEqual(report[key]["fetch_mae_us"], 0)
        shifted = learning.fit([dict(r, actual_gain_us=50) for r in rows])
        self.assertGreater(shifted.predict(dict(probe, conflicts=8))[0], 20)
        self.assertAlmostEqual(shifted.predict(dict(probe, conflicts=1e12))[0], 10)

    def test_holdout_only_column_cannot_affect_extrapolation(self):
        rows = examples()
        for sample in rows:
            sample["features"].update(replay_gain_us=0, fetch16_gain_us=0, stress64_gain_us=0)
        before = learning.evaluate(rows)["image"]["folds"]
        rows[0]["features"]["unseen"] = 1e12
        after = learning.evaluate(rows)["image"]["folds"]
        for folds in (before, after):
            held = next(f for f in folds if f["group"] == rows[0]["hex"])
            self.assertAlmostEqual(held["corrected_mae_us"], abs(
                rows[0]["actual_gain_us"] - learning.fit(rows[1:]).predict(rows[0]["features"])[0]))

    def test_repeat_frames_do_not_buy_precision(self):
        records = examples()
        feature = {"conflicts": 5}
        before = learning.fit(records).predict(feature)
        repeated = [dict(records[0], frame=i) for i in range(1, 101)]
        after = learning.fit(records + repeated).predict(feature)
        for left, right in zip(before, after, strict=True):
            self.assertAlmostEqual(left, right)

    def test_transfer_and_grouped_metrics(self):
        result = learning.evaluate(examples())
        self.assertEqual(result["image"]["groups"], 40)
        self.assertEqual(result["effect"]["groups"], 4)
        for key in ("image", "effect"):
            report = result[key]
            self.assertTrue(report["passes_30pct"])
            self.assertEqual(report["tested_rows"], 40)
            self.assertEqual(report["target"]["replay_mae_us"], 105)
            self.assertGreater(report["improvement_pct"], 60)
            self.assertTrue(0 <= report["coverage_1sigma"] <= report["coverage_2sigma"] <= 1)
        json.dumps(result, allow_nan=False)

    def test_exclude_repeated_placements_and_entire_images(self):
        rows = [row("a", 2, placement="p", private=True),
                row("a", 2, placement="p", frame=2, target=False, private=True),
                row("a", 2, effect="B"),
                row("b", 2, placement="p", private=True),
                row("c", 1, effect="B")]
        result = learning.evaluate(rows)
        self.assertEqual([fold["train_rows"] for fold in result["image"]["folds"]], [1, 2, 4])
        self.assertEqual([fold["train_rows"] for fold in result["effect"]["folds"]], [2, 3])
        self.assertEqual(result["image"]["target"]["tested_rows"], 4)
        self.assertEqual(result["private"]["image"]["tested_rows"], 0)
        self.assertIsNone(result["private"]["effect"]["replay_mae_us"])
        self.assertFalse(result["private"]["image"]["passes_30pct"])

    def test_whole_round_excludes_sibling_labels_and_old_aliases(self):
        rows = examples() + [row("old", 99, placement="same", frame=2),
                             row("one", 4, placement="same", eligible=False), row("two", 3)]
        report = learning.evaluate_batch(rows, ["one", "two"])
        self.assertEqual(report["train_rows"], len(examples()))
        self.assertEqual(report["aliases_removed"], 1)
        self.assertEqual(report["target"]["tested_rows"], 2)
        self.assertFalse(report["details"][0]["eligible"])
        self.assertAlmostEqual(report["details"][0]["corrected_gain_us"],
                               learning.fit(examples()).predict({"conflicts": 4})[0])
        rows[-1]["actual_gain_us"] = 100000
        updated = learning.evaluate_batch(rows, ["two", "one"])
        self.assertEqual(report["details"][0], updated["details"][0])
        empty = learning.evaluate_batch(rows[-2:], ["one", "two"])
        self.assertEqual(empty["tested_rows"], 0)
        self.assertIsNone(empty["corrected_mae_us"])
        json.dumps(learning.evaluate_batch([], ["unknown"]), allow_nan=False)

    def test_blind_alternatives_and_unsafe_outcomes(self):
        train = [dict(sample, target=False) for sample in examples()]
        candidates = [row("a", 3, replay=10), row("b", -5, replay=2, placement="p"),
                      row("c", -5, replay=2, placement="p", actual_gain_us=49),
                      row("d", -2, replay=4, eligible=False),
                      row("b", 50, effect="B", frame=2, target=False),
                      row("e", -5, placement="p", frame=3, target=False)]
        result = learning.evaluate(train + candidates)["selection"]
        self.assertEqual(result["pools"], 1)
        detail = result["details"][0]
        self.assertEqual(detail["candidates"], 3)
        self.assertEqual(detail["train_rows"], len(train))
        self.assertEqual(result["replay_pick_us"], 0)
        self.assertEqual(result["learned_pick_us"], 49)
        self.assertEqual(result["best_available_us"], 49)
        self.assertAlmostEqual(result["random_pick_us"], 49 / 3)
        self.assertTrue(result["beats_both"])
        candidates[-1]["eligible"] = False
        failed = learning.evaluate(train + candidates)["selection"]
        self.assertEqual(failed["details"][0]["learned_placements"], ["p"])
        self.assertEqual(failed["learned_pick_us"], 0)
        self.assertFalse(failed["beats_both"])

    def test_budget_and_comparable_targets(self):
        train = [dict(sample, target=False) for sample in examples()]
        rows = [row("a", -1), row("b", -2), row("c", -3), row("d", -4, campaign="other")]
        selection = learning.evaluate(train + rows, budget=2)["selection"]
        self.assertEqual(selection["pools"], 1)
        self.assertEqual(selection["learned_pick_us"], 30)
        self.assertAlmostEqual(selection["random_pick_us"], (20 + 30 + 30) / 3)
        self.assertEqual(len(selection["details"][0]["replay_placements"]), 2)
        rows[0]["frame"] = 9
        self.assertEqual(learning.evaluate(train + rows, budget=2)["selection"]["pools"], 0)
        with self.assertRaises(ValueError):
            learning.evaluate(rows, budget=0)

    def test_no_evidence(self):
        result = learning.evaluate([row("only", 5), row("only", 9, frame=2)])
        self.assertEqual(result["image"]["tested_rows"], 0)
        self.assertIsNone(result["selection"]["learned_pick_us"])
        self.assertFalse(result["selection"]["beats_both"])
        json.dumps(learning.evaluate([]), allow_nan=False)

    def test_reject_ambiguous_placements_and_measurement_leakage(self):
        with self.assertRaises(ValueError):
            learning.fit([row("a", 1, features={"actual_gain_us": 42})])
        with self.assertRaises(ValueError):
            learning.evaluate([row("a", 1, placement="p"), row("a", 1, frame=2, placement="q")])
        with self.assertRaises(ValueError):
            learning.evaluate([row("a", 1, eligible="false")])
        with self.assertRaises(ValueError):
            learning.evaluate([row("a", 1, actual_gain_us=math.nan)])


if __name__ == "__main__":
    unittest.main()
