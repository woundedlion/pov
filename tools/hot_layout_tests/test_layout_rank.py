# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Matched placement comparisons and out-of-sample selection."""

from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import layout_rank as rank


def row(placement, gain, replay=0, pressure=0, **kwargs):
    result = dict(hex=placement, effect="E", campaign="full/A/boot", serial="A", frame=10,
                  placement=placement, actual_gain_us=gain, replay_gain_us=replay, target=True,
                  eligible=True, allowance_failure=False,
                  features=dict(replay_gain_us=replay, conflict_pressure=pressure))
    return result | kwargs


class RankTests(unittest.TestCase):
    def test_empty_prior_matches_mixed_order(self):
        features = dict(replay_gain_us=-5, fetch16_gain_us=24, stress64_gain_us=5)
        self.assertEqual(rank.mixed_gain(features), 12)
        model = rank.fit([])
        self.assertGreater(model.score(features), model.score(dict(replay_gain_us=11)))
        self.assertEqual(model.pairs, 0)
        self.assertFalse(rank.evaluate([])["passes_gate"])

    def test_only_matched_distinct_observations(self):
        a, b = row("a", 200), row("b", 100)
        for key, value in dict(effect="F", frame=11, campaign="focused/A/boot", serial="B",
                               placement="a", actual_gain_us=200).items():
            with self.subTest(key=key):
                self.assertEqual(rank.fit([a, b | {key: value}]).pairs, 0)
        self.assertEqual(rank.fit([a, b]).pairs, 1)

    def test_repeats_count_once_and_unsafe_measures_still_train(self):
        a, b = row("a", 90, pressure=500), row("b", 0, pressure=-500, eligible=False)
        model = rank.fit([a, b, a | dict(hex="alias", actual_gain_us=-500), a])
        self.assertGreater(model.score(a["features"]), model.score(b["features"]))
        self.assertEqual(model.pairs, 1)
        self.assertEqual(model.score(a["features"]), rank.fit([a, b]).score(a["features"]))

    def test_effects_have_equal_mass_despite_frame_imbalance(self):
        a, b = row("a", 90, pressure=500), row("b", 0, pressure=-500)
        rows = [r | dict(frame=i) for i in range(100) for r in (a, b)]
        model = rank.fit(rows + [a | dict(effect="F", actual_gain_us=-10), b | dict(effect="F")])
        self.assertEqual(model.effects, 2)
        self.assertAlmostEqual(model.score(a["features"]), model.score(b["features"]))

    def test_withholds_entire_images_and_projected_aliases(self):
        test = [row("a", 100), row("b", 300), row("c", -100, hex="a", effect="Y", target=False)]
        train = [row("c", 90, hex="alias", effect="Y"), row("a", 30, hex="old", campaign="other"),
                 row("d", 30), row("e", 50)]
        for holdout in (["a", "b"], []):
            with self.subTest(holdout=holdout):
                results = rank.evaluate(test + train, holdout=holdout)
                detail, = results["details"]
                self.assertEqual(detail["train_rows"], 2 if holdout else 0)
                self.assertEqual(detail["train_pairs"], 1 if holdout else 0)

    def test_held_out_target_reward_uses_all_tied_peaks_and_independent_guard(self):
        a, b = row("a", 500, replay=400), row("b", 200, replay=300)
        rows = [a, b, row("b", 100, replay=300, frame=11), row("a", 450, replay=410, frame=11),
                row("a", -300, frame=23, target=False, eligible=False, allowance_failure=True)]
        result = rank.evaluate(rows)
        self.assertEqual(result["winning_groups"], 1)
        self.assertEqual(result["demand"]["regret_us"], 100)
        self.assertEqual(result["pairwise"]["gain_us"], 0)
        self.assertEqual(result["pairwise"]["failure_rate"], 1)
        self.assertFalse(result["passes_gate"])
        self.assertEqual(rank.evaluate(rows, budget=2)["groups"], 0)

    def test_blind_round_cannot_leak_measurements(self):
        a, b = row("a", 0), row("b", 50)
        before = rank.evaluate([a, b])
        after = rank.evaluate([b, a | dict(actual_gain_us=200)])
        self.assertEqual(before["pairwise"]["accuracy"], 0.5)
        self.assertEqual(before["details"][0]["pairwise"]["placements"],
                         after["details"][0]["pairwise"]["placements"])

    def test_gate_requires_effects_winners_and_measured_safety(self):
        train, holdout = [], []
        for i in range(10):
            for dest, prefix in [(train, "train"), (holdout, "one"), (holdout, "two")]:
                opts = dict(effect=f"e{i}", campaign=prefix)
                dest.extend([row(prefix + "a", 50, 1, -500, **opts), row(prefix + "b", 100, 0, 500, **opts)])
        images = {r["hex"] for r in holdout}
        results = rank.evaluate(train + holdout, holdout=images)
        self.assertEqual(results["winning_groups"], 20)
        self.assertEqual(results["winning_effects"], 10)
        self.assertEqual(results["lower_gain_us"], 50)
        self.assertTrue(results["passes_gate"])
        self.assertFalse(rank.evaluate(train + holdout[:-2], holdout=images)["passes_gate"])
        self.assertFalse(rank.evaluate(train + holdout)["passes_gate"])
        holdout[1].update(allowance_failure=True, eligible=False)
        self.assertFalse(rank.evaluate(train + holdout, holdout=images)["passes_gate"])
        holdout[1].pop("allowance_failure")
        self.assertFalse(rank.evaluate(train + holdout, holdout=images)["passes_gate"])

    def test_two_pick_budget_buys_two_distinct_placements(self):
        rows = [row("a", 100, 500), row("b", 200, 400), row("c", 300, 300)]
        results = rank.evaluate(rows + [rows[0] | dict(hex="alias")], budget=2)
        self.assertEqual(results["pairwise"]["regret_us"], 100)
        self.assertEqual(results["details"][0]["mixed"]["placements"], ["a", "b"])

    def test_invalid_rows(self):
        a = row("a", 50)
        for bad in (dict(features=dict(replay_gain_us=2)), dict(features=dict(replay_gain_us=0, eligible=1)),
                    dict(actual_gain_us=float("nan")), dict(campaign=None), dict(serial="")):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                rank.fit([a | bad])
        with self.assertRaises(ValueError):
            rank.evaluate([a], budget=0)
