# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Measured private search, held-out prediction and bounded hill climbing."""

from pathlib import Path
import sys
from types import SimpleNamespace
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import flash_layout
import layout_feedback as feedback
import layout_measured as measured
import layout_neighborhood as neighborhood


def signature(moved):
    return frozenset(moved.items())


def observation(name, moved, gain, safe=True):
    return dict(hex=name, moved=moved, replay_target_gain_us=gain, eligible=safe,
                replay_frames=[2], log_sha256=name, intervals=[name])


class FeedbackTests(unittest.TestCase):
    def test_retained_addresses_and_unseen_colors(self):
        known = signature({"a": (32, 4)})
        model = feedback.ResidualModel([(known, 101)])
        correction, uncertainty = model.predict(known)
        self.assertAlmostEqual(correction, 100)
        self.assertLess(uncertainty, 101)
        self.assertEqual(model.predict(signature({"a": (64, 4)})), (0, 101))
        extended = signature({"a": (32, 4), "b": (64, 8)})
        self.assertAlmostEqual(model.predict(extended)[0], correction)
        self.assertEqual(feedback.ResidualModel([]).predict(known), (0, 0))

    def test_opposing_measurements_and_correlated_inputs(self):
        a = frozenset("ab")
        b = frozenset("bc")
        model = feedback.ResidualModel([(a, 100), (b, -100)])
        self.assertAlmostEqual(model.predict(frozenset("b"))[0], 0)
        self.assertGreater(model.predict(a)[0], 0)
        self.assertLess(model.predict(b)[0], 0)
        with self.assertRaises(ValueError):
            feedback.ResidualModel([(a, float("nan"))])

    def test_group_before_holdout_and_no_cherry_picking(self):
        rows = [observation("one", {"x": 1}, 900), observation("two", {"x": 1}, 100, False),
                observation("three", {"x": 2}, -500, False)]
        groups = feedback.observations(rows, signature)
        self.assertEqual(groups, feedback.observations(rows[::-1], signature))
        self.assertEqual(len(groups), 2)
        self.assertFalse(groups[0][2])
        model, records = feedback.fit(groups, [([10], 0), ([20], 0)])
        stats = model.validation(records)
        self.assertEqual(records[0]["measured_gain_us"], 100)
        self.assertEqual(stats["random_pick_us"], 0)
        self.assertAlmostEqual(records[0]["held_out_gain_us"], 10)
        self.assertAlmostEqual(records[1]["held_out_gain_us"], 20)
        self.assertLess(model.predict(signature({"x": 2}))[0], 0)
        with self.assertRaisesRegex(ValueError, "no executed movement"):
            feedback.observations(rows, lambda moved: frozenset())

    def test_blind_pair_comparison_matches_independent_refits(self):
        keys = [frozenset(k) for k in ("a", "ab", "b", "bc")]
        actual = [100, 75, -30, 200]
        raw = [5, 10, 20, 2]
        samples = [(key, gain - pred) for key, gain, pred in zip(keys, actual, raw, strict=True)]
        rows = [dict(measured_gain_us=gain, replay_gain_us=pred, residual_us=gain - pred,
                     seed_eligible=gain > 0) for gain, pred in zip(actual, raw, strict=True)]
        stats = feedback.ResidualModel(samples).validation(rows)
        total = 0
        for i, row in enumerate(rows):
            single = feedback.ResidualModel(samples[:i] + samples[i + 1:])
            self.assertAlmostEqual(row["held_out_gain_us"], raw[i] + single.predict(keys[i])[0])
            for j in range(i):
                pair = feedback.ResidualModel([s for k, s in enumerate(samples) if k not in (i, j)])
                pick = max((i, j), key=lambda k: raw[k] + pair.predict(keys[k])[0])
                total += max(0, actual[pick])
        self.assertEqual(stats["pairs"], 6)
        self.assertAlmostEqual(stats["learned_pick_us"], total / 6)
        self.assertAlmostEqual(stats["random_pick_us"], 375 / 4)
        self.assertAlmostEqual(stats["replay_pick_us"], 250 / 6)

    def test_targets_remain_matched_when_control_peak_changes(self):
        a = SimpleNamespace(effect="A", frames_by_number={2: 40000, 3: 50000, 4: 59000})
        b = SimpleNamespace(frames_by_number={2: 45000, 3: 42000, 4: 58999})
        self.assertEqual(measured._matched_gain(a, b, {2, 3}), 5000)
        with self.assertRaisesRegex(ValueError, "missing replay target"):
            measured._matched_gain(a, b, {2, 5})

    def test_reverted_moves_and_duplicate_centers_are_removed(self):
        base = {"a": (0, 4), "b": (4, 4), "c": (8, 4)}
        center = observation("one", {"a": (4, 4), "b": (0, 4)}, 100)
        revert = {"a": (0, 4), "b": (4, 4)}
        second = {"a": (0, 4), "b": (8, 4), "c": (4, 4)}
        seen = {signature(center["moved"])}
        proposals = [(revert, "reverse"), (second, "extend"), (second, "duplicate")]
        ref = SimpleNamespace(gates_of=lambda effect: {})
        orders = neighborhood._neighbors(ref, proposals, base, base | center["moved"], "A", set(base),
                                         center, 1, 3, signature, seen)
        self.assertEqual(orders, [({"b": (8, 4), "c": (4, 4)}, ["one", "extend"])])
        self.assertEqual(len(seen), 2)

    def test_budget_acceptance_and_exploration_are_separate(self):
        parents = []
        best = observation("seed", {"x": 1}, 100)
        model = feedback.ResidualModel([(signature({"x": 1}), 101)])

        def propose(center, count, step):
            parents.append(center and center["intervals"])
            return [({"x": 1 if i == 0 else 2, "y": (step, i)}, [step, i]) for i in range(count)]

        def replay(moves):
            return [([gain, stress, gain], peak) for gain, stress, peak in
                    [(10, 10, 58000), (90, 90, 58000), (999, -1, 58000), (1000, 10, 59001)][:len(moves)]]

        trials, steps = neighborhood._climb(propose, replay, signature, model, best, 10, 2, 59000, 2)
        self.assertEqual(parents, [None, [0, 0], [0, 0]])
        self.assertEqual([s["candidates"] for s in steps], [4, 3, 3])
        self.assertAlmostEqual(steps[-1]["best_gain_us"], 110)
        self.assertEqual(trials[0]["corrected_gain_us"], 90)
        self.assertEqual(sum(t["eligible"] for t in trials), 6)
        self.assertEqual(len(trials), 10)

    def test_search_from_measurement_when_initial_pool_exhausted(self):
        best = observation("seed", {"x": 1}, 100)
        parents = []

        def propose(center, count, step):
            parents.append(center)
            return []

        trials, _ = neighborhood._climb(propose, None, signature, None, best, 8, 2, 59000, 0)
        self.assertEqual(parents, [None, best])
        self.assertEqual(trials, [])

    def test_cli_requires_verified_control_before_reading_feedback(self):
        base = ["search", "--input", "dummy", "--output-dir", "out"]
        parser = flash_layout.build_parser()
        with patch.object(flash_layout, "load_json") as read:
            for flags in (["--hill-steps", "2"], ["--isolate-effect", "A", "--feedback-private", "d"]):
                with self.assertRaises(ValueError):
                    flash_layout._cmd_search(parser.parse_args(base + flags))
            read.assert_not_called()


if __name__ == "__main__":
    unittest.main()
