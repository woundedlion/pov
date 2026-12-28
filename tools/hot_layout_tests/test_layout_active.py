# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Hardware acquisition and campaign option contracts."""

from contextlib import redirect_stderr
from io import StringIO
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import layout_active as active
import layout_campaign as campaign
import layout_learning as learning
import layout_rank as rank


def trial(i, effect="E"):
    forecasts = dict(demand=-i, mixed=i, residual=-abs(3 - i),
                     pairwise=-abs(5 - i), disagreement=-abs(2 - i))
    return dict(effect=effect, placement=str(i), eligible=True, missing=[], predictions=forecasts)


class ActiveSelection(unittest.TestCase):
    def test_distinct_placements_and_different_acquisition_methods(self):
        candidates = [trial(i) for i in range(12)] + [trial(0), trial(1, "F")]
        result = active.select(candidates, 6, 377)
        self.assertEqual([p["placement"] for p in result[:4]], ["0", "11", "3", "2"])
        self.assertEqual([p["policy"] for p in result[4:]], ["explore", "pairwise", "demand"])
        self.assertEqual(len({(p["effect"], p["placement"]) for p in result}), 7)
        self.assertEqual(result, active.select(reversed(candidates), 6, 377))
        self.assertFalse(any("policy" in p for p in candidates))

    def test_no_exploration_override_for_failed_checks(self):
        candidates = [dict(trial(0), eligible=False), dict(trial(1), eligible=False, missing=["C"]), trial(2)]
        self.assertEqual(len(active.select(candidates, 5, 2, screened=False)), 3)
        self.assertEqual([p["placement"] for p in active.select(candidates, 5, 2)], ["2"])

    def test_tied_targets_use_worst_prediction_for_each_model(self):
        xs = [dict(replay_gain_us=100, fetch16_gain_us=100, stress64_gain_us=100),
              dict(replay_gain_us=200, fetch16_gain_us=-200, stress64_gain_us=-200)]
        predicted = active.predictions(xs, learning.fit([]), rank.fit([]))
        self.assertEqual(predicted["demand"], 100)
        self.assertEqual(predicted["mixed"], -100)
        self.assertEqual(predicted["disagreement"], 200)
        self.assertLess(predicted["pairwise"], 0)

    def test_hardware_plan_freezes_board_and_target_and_rejects_aliases(self):
        control = dict(hex="base", mode="standalone", segment=0, serial="abc", port="COM3",
                       rpm=480, slot_index=2)
        item = dict(trial(1), moved={"A": [1, 2]}, effects=["E", "F"], policy="mixed",
                    path="experiment-0.json", target={"frames": [1, 2]})
        portfolio = dict(baseline_hex="base", experiments=[item])
        schedule = active.plan(portfolio, {"E": control}, 1)
        job, = schedule["jobs"]["abc"]
        self.assertEqual(job["targets"], [1, 2])
        self.assertEqual(job["other_effects"], ["F"])
        self.assertEqual(job["predecessor"], "boot")
        self.assertTrue(schedule["requires_qualification"])
        with self.assertRaisesRegex(ValueError, "control of the baseline image"):
            active.plan(portfolio, {"E": dict(control, hex="different")}, 1)
        with self.assertRaises(ValueError):
            active.plan(dict(portfolio, experiments=[item, item]), {"E": control}, 1)

    def test_coverage_excludes_global_moves_non_targets_and_duplicates(self):
        incumbent = {i: (32 * i, 32) for i in range(20)}
        captures = [dict(hex="local", placement=incumbent | {0: (1024, 32)}),
                    dict(hex="global", placement=incumbent | {0: (1024, 32), 1: (1056, 32)})]
        label = dict(hex="local", placement="a", effect="E", target=True)
        rows = [label, label, dict(label, hex="global", placement="b"),
                dict(label, target=False, placement="c"), dict(label, effect="F")]
        summary = active.coverage(rows, captures, incumbent)
        self.assertEqual(summary["by_effect"], {"E": 1, "F": 1})
        self.assertEqual(summary["remaining_placements"], 198)

    def test_invalid_budgets_rejected_before_import(self):
        base = ["campaign", "--input", "input", "--db", "db", "--output-dir", "out"]
        for args in ("--active 3", "--population 2", "--adaptive-scout", "--parent trial",
                     "--audit-hex a --min-pairs 0", "--repeat-pairs file", "--limit 2 --active -1",
                     "--limit 2 --budget 0"):
            with (
                self.subTest(args=args), patch.object(sys, "argv", base + args.split()),
                patch.object(campaign, "run") as run, redirect_stderr(StringIO()),
            ):
                with self.assertRaises(SystemExit) as stop:
                    campaign.main()
                self.assertEqual(stop.exception.code, 2)
                run.assert_not_called()

    def test_options_the_run_would_ignore_are_rejected(self):
        base = ["campaign", "--input", "input", "--db", "db", "--output-dir", "out"]
        for args in ("--effect A", "--budget 8", "--max-effects 4", "--finalists 4", "--allocation fixed",
                     "--history prior.json", "--repeats 32", "--limit 2 --allocation fixed --repeats 32",
                     "--limit 2 --allocation fixed --history prior.json",
                     "--min-pairs 3", "--limit 2 --scout-parts 4",
                     "--limit 2 --scout 4 --adaptive-scout --scout-parts 16"):
            with (
                self.subTest(args=args), patch.object(sys, "argv", base + args.split()),
                patch.object(campaign, "run") as run, redirect_stderr(StringIO()) as stderr,
            ):
                with self.assertRaises(SystemExit) as stop:
                    campaign.main()
                self.assertEqual(stop.exception.code, 2)
                self.assertIn("requires", stderr.getvalue())
                run.assert_not_called()

    def test_omitted_options_reach_the_run_with_their_defaults(self):
        base = ["campaign", "--input", "input", "--db", "db", "--output-dir", "out"]
        with patch.object(sys, "argv", base + "--limit 4 --scout 8".split()), \
                patch.object(campaign, "run") as run:
            campaign.main()
        args = run.call_args.args[0]
        for name in ("budget", "max_effects", "finalists", "repeats", "min_pairs", "scout_parts"):
            self.assertGreater(getattr(args, name), 0)
        self.assertEqual((args.allocation, list(args.history)), ("benchmark", []))


if __name__ == "__main__":
    unittest.main()
