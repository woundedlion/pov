# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Experimental flash scoring for campaign proposals and held-out measurements."""

from array import array
from collections import Counter
from contextlib import redirect_stderr
from io import StringIO
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from fixtures import ranking_row
import layout_active as active
import layout_campaign as campaign
import layout_compact as compact
import layout_features as features
import layout_learning as learning
import layout_portfolio as portfolio
import layout_rank as rank
import layout_replay as replay


def measured(name, actual, demand, stall, frame=10):
    features = dict(replay_gain_us=demand, flash_stall_us_saved=stall, flash_busy_us_saved=-stall)
    return ranking_row(name, actual, features, frame=frame)


class FetchCampaignTests(unittest.TestCase):
    def test_opt_in_requires_branch_inputs(self):
        argv = ["layout_campaign", "--input", "in", "--db", "trials", "--output-dir", "out"]
        with patch.object(campaign, "run") as run, patch.object(campaign.native, "enabled", return_value=True):
            with patch.object(sys, "argv", argv):
                campaign.main()
                self.assertFalse(run.call_args.args[0].fetch_stalls)
            with patch.object(sys, "argv", argv + ["--fetch-stalls"]), redirect_stderr(StringIO()), \
                    self.assertRaises(SystemExit):
                campaign.main()
            with patch.object(sys, "argv", argv + ["--fetch-stalls", "--trace-elf", "elf",
                                                   "--trace-manifest", "manifest"]):
                campaign.main()
                self.assertTrue(run.call_args.args[0].fetch_stalls)
                self.assertEqual(run.call_args.args[0].prefetch_bytes, 1024)
            with patch.object(sys, "argv", argv + ["--prefetch-bytes", "128"]), redirect_stderr(StringIO()), \
                    self.assertRaises(SystemExit):
                campaign.main()

    def test_guidance_requires_a_forward_buffer(self):
        args = ["layout_campaign", "--input", "in", "--db", "trials", "--output-dir", "out",
                "--trace-elf", "elf", "--trace-manifest", "manifest", "--limit", "8",
                "--fetch-stalls", "--prefetch-moves", "--prefetch-bytes"]
        with patch.object(campaign, "run") as run, patch.object(campaign.native, "enabled", return_value=True):
            with patch.object(sys, "argv", args + ["0"]), redirect_stderr(StringIO()), self.assertRaises(SystemExit):
                campaign.main()
            with patch.object(sys, "argv", args + ["128"]):
                campaign.main()
                self.assertTrue(run.call_args.args[0].prefetch_moves)
                self.assertEqual(run.call_args.args[0].prefetch_bytes, 128)

    def test_cache_separates_policies_and_preserves_projection_order(self):
        base = {"A": (0x60001000, 32)}
        moved = {"A": (0x60002000, 32)}
        program = replay.BranchProgram(base, [(base["A"][0], 2, replay.CONDITIONAL, base["A"][0])])
        meta = SimpleNamespace(selectors=["A"], windows=[SimpleNamespace(frame=10)])
        runs = array("I", [0, 0, 2, 1])
        stream = Mock()
        stream.features.return_value = dict(flash_stall_us_saved=42)
        module = SimpleNamespace(__file__=__file__, FetchWindow=Mock(return_value=stream))
        with TemporaryDirectory() as folder, patch.dict(sys.modules, layout_fetch=module), \
                patch.object(compact, "load_compact_window_runs", return_value=runs), \
                patch.object(features, "extract", side_effect=lambda *a: [{}, dict(replay_gain_us=-1)]):
            path = Path(folder) / "features.sqlite"
            with self.assertRaisesRegex(ValueError, "branch"):
                features.FeatureCache(path, None, fetch_stalls=True)
            simple = features.FeatureCache(path, None, program)
            experimental = features.FeatureCache(path, None, program, fetch_stalls=True)
            short = features.FeatureCache(path, None, program, fetch_stalls=True, prefetch_bytes=128)
            self.assertNotEqual(experimental.version, short.version)
            self.assertNotEqual(simple.version, experimental.version)
            self.assertEqual(simple.compare(meta, [base, moved])[10], [dict(replay_gain_us=-1)])
            enriched = experimental.compare(meta, [base, moved, moved])[10]
            self.assertEqual(enriched, [dict(replay_gain_us=-1, flash_stall_us_saved=42)] * 2)
            self.assertEqual(experimental.compare(meta, [base, moved])[10], enriched[:1])
            module.FetchWindow.assert_called_once_with(program, meta.selectors, runs)
            stream.features.assert_called_once_with(base, moved, experimental.fetch_config)

    def test_holdout_and_active_policy_choose_worst_tied_stall_gain(self):
        rows = [measured("a", -300, 40, 500), measured("b", 200, -10, 100),
                measured("a", -200, 50, -10, 11), measured("b", 100, 0, 80, 11)]
        report = rank.evaluate(rows, holdout=["a", "b"])
        self.assertEqual(report["flash"]["accuracy"], 1)
        self.assertEqual(report["flash"]["regret_us"], 0)
        self.assertEqual(report["demand"]["regret_us"], 100)
        trials = []
        for name in ("a", "b"):
            xs = [r["features"] for r in rows if r["placement"] == name]
            pred = active.predictions(xs, learning.fit([]), rank.fit([]))
            trials.append(dict(effect="E", placement=name, predictions=pred, eligible=True, missing=[]))
        choice, = active.select(trials, 1, 5)
        self.assertEqual((choice["policy"], choice["placement"]), ("flash", "b"))
        trials[1]["eligible"] = False
        self.assertEqual(active.select(trials, 1, 5)[0]["placement"], "a")

    def test_adaptive_samples_use_stalls_and_keep_the_run_budget(self):
        base = {"A": (0, 32)}
        meta = SimpleNamespace(selectors=["A"], windows=[SimpleNamespace(frame=10)])
        pool = [dict(moved={"A": (offset, 32)}) for offset in (2, 4, 6, 8)]
        runs = array("I", [0, 0, 2, 1] * 50000)
        samples = []

        def window(program, selectors, sample):
            samples.append(len(sample) // 4)
            return SimpleNamespace(features=lambda a, b, config: dict(flash_stall_us_saved=b["A"][0] * len(sample) / 4))

        stats = Counter()
        with patch.dict(sys.modules, layout_fetch=SimpleNamespace(FetchWindow=window)), \
                patch.object(compact, "load_compact_window_runs", return_value=runs):
            portfolio._sample_gains(meta, {10}, base, pool, SimpleNamespace(active_policy="lru"),
                                    adaptive=stats, fetch_program=object())
        self.assertEqual(samples, [4096, 4096, 13653])
        self.assertLessEqual(stats["layout_runs"], 16384 * 5)
        self.assertEqual([trial["sample_gain_us"] for trial in pool], [100000, 200000, 300000, 400000])

    def test_single_scout_slot_goes_to_the_best_sampled_stall_gain(self):
        meta = SimpleNamespace(selectors=["A"], windows=[SimpleNamespace(frame=10)])
        pool = [dict(moved={"A": (offset, 32)}, placement=str(offset), operator="single") for offset in (4, 8)]
        args = SimpleNamespace(scout=2, limit=1, scout_parts=4, adaptive_scout=False)
        with patch.object(compact, "load_compact_window_runs", return_value=array("I", [0, 0, 2, 1])), \
                patch.object(portfolio, "_flash_sample", return_value=[-40, 100]):
            selected, report = portfolio._scout(None, None, None, {"A": (0, 32)}, pool, meta, {10},
                                                SimpleNamespace(active_policy="lru"), args, set(),
                                                fetch_program=object())
        self.assertEqual(selected, [pool[1]])
        self.assertEqual(report["policy"], "flash")


if __name__ == "__main__":
    unittest.main()
