# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Frame joins, cache invalidation, learning gates and portfolio accounting."""

from array import array
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import layout_campaign as campaign
import layout_features as features
import layout_learning as learning
import layout_portfolio as portfolio


def placement(at):
    return {"A": (at, 32), "B": (0x60008000, 32)}


def sample(gain, stress=None):
    return dict(replay_gain_us=gain, stress32_gain_us=gain if stress is None else stress,
                stress64_gain_us=gain)


def slot(digest, frames, moved=False):
    return dict(hex=digest, log_sha256=digest, placement=placement(0x60000020 if moved else 0x60000000),
                effect="E", compatibility="source", frames=frames, serial="a", predecessor="boot",
                kind="full", segment=0, slot_index=0, mode="standalone", rpm=480, spills=0,
                board_dma_overruns=0, dma_overruns=0, margin_us=100)


class CampaignTests(unittest.TestCase):
    def setUp(self):
        self.before = slot("base", {100: 58000, 101: 57500})
        self.after = slot("alt", {100: 48000, 101: 57500}, moved=True)
        self.meta = SimpleNamespace(selectors=["A", "B"], windows=[SimpleNamespace(frame=100)])
        self.model = learning.fit([])

    def test_full_target_credit_independent_guard(self):
        result = portfolio.score_window(self.before["frames"], {100: sample(10000), 101: sample(0)},
                                        self.model, False)
        self.assertEqual(result["gain_us"], 10000)
        self.assertEqual(result["worst_us"], 57500)
        self.assertTrue(result["eligible"])
        rows = {100: sample(10000), 101: sample(0, -700)}
        self.assertFalse(portfolio.score_window(self.before["frames"], rows, self.model, False)["eligible"])
        with self.assertRaisesRegex(ValueError, "missing"):
            portfolio.score_window({100: 58000, 101: 58000}, {100: sample(1)}, self.model, False)

    def test_union_includes_tied_peaks_and_losses(self):
        bad = dict(self.after, spills=1, frames={100: 59000, 101: 59000, 102: 58995})
        self.assertEqual(campaign.trace_queue([self.before, bad], {"E": self.meta}), {"E": [101]})
        self.assertEqual(campaign.trace_queue([bad], {"E": self.meta}, 5), {"E": [101, 102]})

    def test_keep_unsafe_labels_and_account_for_stationary_effects(self):
        altered = dict(self.after, spills=1)
        slots = [self.before, altered, dict(self.before, log_sha256="repeat"), dict(altered, rpm=600)]
        controls = campaign.reference_slots(slots, "base", self.before["placement"], ["E"])
        cache = SimpleNamespace(compare=lambda m, layouts: {100: [sample(4000)]})
        rows, d = campaign.measurements(slots, controls, {"E": self.meta}, {"A": {"E", "F"}}, cache)
        self.assertEqual(len(rows), 1)
        self.assertFalse(rows[0]["eligible"] or rows[0]["private"])
        self.assertEqual(rows[0]["actual_gain_us"], 10000)
        self.assertEqual(d["stationary_frames"], 2)
        self.assertEqual(d["condition_mismatch"], 1)
        with self.assertRaises(ValueError):
            campaign.reference_slots([dict(self.before, margin_us=0)], "base", self.before["placement"], ["E"])

    def test_cache_keys_bind_runs_and_layout(self):
        model = SimpleNamespace(policy_measured=True, replacement_policy="round_robin",
                                sequential_refill_cost_us=0.5, nonsequential_refill_cost_us=0.8)
        layouts = [self.before["placement"], self.after["placement"]]
        runs = array("I", [0, 0, 16, 3, 1, 0, 8, 1])
        with TemporaryDirectory() as folder, patch.object(features.search, "_load_compact_window_runs",
                                                         return_value=runs):
            cache = features.FeatureCache(Path(folder) / "db", model)
            with patch.object(features, "extract", wraps=features.extract) as calc:
                first = cache.compare(self.meta, layouts)[100][0]
                self.assertGreater(first["changed_sets"], 0)
                self.assertEqual(cache.compare(self.meta, layouts)[100][0], first)
                self.assertEqual(calc.call_count, 1)
                runs[-1] = 2
                cache.compare(self.meta, layouts)
                cache.compare(self.meta, list(reversed(layouts)))
                self.assertEqual(calc.call_count, 3)

    def test_cached_window_checks_file_version_even_with_restored_mtime(self):
        model = SimpleNamespace(policy_measured=True, replacement_policy="round_robin",
                                sequential_refill_cost_us=0.5, nonsequential_refill_cost_us=0.8)
        layouts = [self.before["placement"], self.after["placement"], self.after["placement"]]
        runs = array("I", [0, 0, 16, 3, 1, 0, 8, 1])
        with TemporaryDirectory() as folder:
            cache = features.FeatureCache(Path(folder) / "db", model)
            path = self.meta.runs_bin_path = Path(folder) / "runs.bin"
            self.meta.windows = [SimpleNamespace(frame=100, n_runs=2, byte_offset=0)]
            path.write_bytes(runs.tobytes())
            original = path.stat()
            first = cache.compare(self.meta, layouts)[100]
            self.assertIn("fetch16_gain_us", first[0])
            self.assertEqual(first[0], first[1])
            with patch.object(features.search, "_load_compact_window_runs", side_effect=AssertionError):
                self.assertEqual(cache.compare(self.meta, layouts)[100], first)
            runs[3] = 7
            path.write_bytes(runs.tobytes())
            os.utime(path, ns=(original.st_atime_ns, original.st_mtime_ns))
            self.assertEqual(cache.compare(self.meta, layouts)[100][0]["changed_sets"], 7)

    def test_budget_is_enforced_before_evaluation(self):
        trials = [dict(operator=arm, effects=["E"]) for arm in ("left", "right") for _ in range(12)]
        calls = []

        def evaluate(batch):
            calls.extend(batch)
            for p in batch:
                p["target"] = dict(gain_us=500 if p["operator"] == "left" else -500, eligible=True)

        selected = portfolio.allocate(trials, 10, 7, evaluate=evaluate)
        self.assertEqual(len(calls), 10)
        self.assertEqual(len({id(p) for p in selected}), 10)
        self.assertGreater(sum(p["operator"] == "left" for p in selected), 5)
        evaluate(trials)
        comparison = portfolio.compare_allocations(trials, 10, 7, [])
        self.assertEqual(comparison["adaptive"]["pulls"], comparison["fixed"]["pulls"])
        self.assertEqual(comparison["fixed"]["arms"], {"left": 5, "right": 5})

    def test_audit_separates_matched_gain_from_unobserved_collateral(self):
        controls = dict(E=self.before, F=self.before)
        cache = SimpleNamespace(compare=lambda m, layouts, frames: {100: [sample(300)]})
        result = portfolio.audit_capture("alt", [self.after], controls, {"A": {"E", "F"}},
                                         dict(E=self.meta, F=self.meta), cache)
        self.assertEqual(result["unmeasured"], ["F"])
        self.assertEqual(result["observed"][0]["target_delta_us"], -10000)
        self.assertEqual(result["observed"][0]["peak_delta_us"], -500)
        self.assertTrue(result["requires_qualification"])
        with self.assertRaises(ValueError):
            portfolio.audit_capture("unverified", [], controls, {}, {}, cache)

    def test_composition_requires_verified_improved_targets_and_exact_placement(self):
        controls = dict(E=self.before)
        image = dict(inputs=self.after["placement"])
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "firmware.hex").write_bytes(b"candidate")
            digest = portfolio.hashlib.sha256(b"candidate").hexdigest()
            measured = dict(self.after, hex=digest)
            with patch.object(portfolio.flash, "_load_json",
                              side_effect=lambda p: image if p.name == "manifest.json"
                              else dict(placement_sha256="good")), \
                 patch.object(portfolio.audit, "placement_digest", return_value="good"), \
                 patch.object(portfolio.flash, "incumbent_placement", return_value=self.after["placement"]):
                def component(slot):
                    return portfolio._component(root, [slot], self.before["placement"], controls, {"A": {"E"}})

                component_row, evidence = component(measured)
                self.assertEqual(component_row["effects"], ["E"])
                self.assertEqual(evidence["measurements"][0]["target_delta_us"], -10000)
                for invalid in (dict(measured, hex="wrong"), dict(measured, placement=self.before["placement"]),
                                dict(measured, frames={100: 58001}), dict(measured, spills=1)):
                    with self.assertRaises(ValueError):
                        component(invalid)

    def test_history_only_credits_matching_measured_placements_once(self):
        rows = [dict(effect="E", target=True, placement="measured", actual_gain_us=g, eligible=g > 0)
                for g in (5, -30)]
        receipt = dict(effect="E", placement="measured", operator="padding", effects=["E", "F"])
        result = portfolio._measured_priors(rows, [receipt, receipt, dict(receipt, placement="unknown")])
        self.assertEqual(result["E"], [dict(operator="padding", gain_us=-30, cost=2)])

    def test_missing_collateral_blocks_shared_trial(self):
        metas = dict(E=self.meta, F=SimpleNamespace(windows=[]))
        controls = dict(E=self.before, F=self.before)
        trial = dict(effects=["E", "F"], moved=self.after["placement"])
        cache = SimpleNamespace(compare=lambda m, layouts, frames: {100: [sample(30)]})
        portfolio.screen([trial], self.before["placement"], controls, metas, cache, self.model, False, full=True)
        self.assertFalse(trial["eligible"])
        self.assertEqual(trial["missing"], ["F"])


if __name__ == "__main__":
    unittest.main()
