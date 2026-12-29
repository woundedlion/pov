# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Frame joins, cache invalidation, learning gates and portfolio accounting."""

from array import array
from collections import Counter
from contextlib import redirect_stderr
import hashlib
import io
import os
from itertools import pairwise
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from fixtures import campaign_pair, cost_model, scout_runs
import hot_layout as hl
import layout_campaign as campaign
import layout_compact as compact
import layout_features as features
import layout_learning as learning
import layout_portfolio as portfolio


def sample(gain):
    return dict(replay_gain_us=gain, stress32_gain_us=gain, stress64_gain_us=gain)


class CampaignTests(unittest.TestCase):
    def setUp(self):
        self.before, self.after, self.meta = campaign_pair()
        self.model = learning.fit([])

    def test_full_target_credit_independent_guard(self):
        result = portfolio.score_window(self.before["frames"], {100: sample(10000), 101: sample(0)},
                                        self.model, False, 0)
        self.assertEqual(result["gain_us"], 10000)
        self.assertEqual(result["worst_us"], 57500)
        self.assertTrue(result["eligible"])
        with self.assertRaisesRegex(ValueError, "missing"):
            portfolio.score_window({100: 58000, 101: 58000}, {100: sample(1)}, self.model, False, 0)

    def test_stress_replays_and_trusted_prediction_can_each_reject_a_window(self):
        model = SimpleNamespace(predict=lambda x: (-700, 1))
        for stress, trust, eligible in (
            ({"stress32_gain_us": -700}, False, False),
            ({"stress64_gain_us": -700}, False, False),
            ({}, True, False),
            ({}, False, True),
        ):
            with self.subTest(stress=stress, trust=trust):
                rows = {100: sample(10000), 101: sample(0) | stress}
                result = portfolio.score_window(self.before["frames"], rows, model, trust, 0)
                self.assertEqual(result["eligible"], eligible)

    def test_every_frame_must_keep_the_required_margin(self):
        limit = portfolio.lm.QUALIFICATION_LIMIT_US
        rows = {100: sample(10000), 101: sample(0)}
        slack = limit - self.before["frames"][101]
        for margin, eligible in ((slack, True), (slack + 1, False)):
            result = portfolio.score_window(self.before["frames"], rows, self.model, False, margin)
            self.assertEqual((result["eligible"], result["limit_us"]), (eligible, limit - margin))

    def test_union_includes_tied_peaks_and_losses(self):
        bad = dict(self.after, spills=1, frames={100: 59000, 101: 59000, 102: 58995})
        self.assertEqual(campaign.trace_queue([self.before, bad], {"E": self.meta}), {"E": [101]})
        self.assertEqual(campaign.trace_queue([bad], {"E": self.meta}, 5), {"E": [101, 102]})

    def test_command_reports_input_errors(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            argv = ["campaign", "--input", str(root / "missing.json"), "--db", str(root / "archive.sqlite"),
                    "--output-dir", directory]
            for options, message in (
                ([], r"^layout_campaign failed: .*missing\.json"),
                (["--trace-elf", "elf", "--trace-manifest", "manifest"], "HS_LAYOUT_NATIVE"),
            ):
                with self.subTest(options=options), patch.dict(os.environ, {"HS_LAYOUT_NATIVE": ""}), \
                        patch.object(sys, "argv", argv + options), redirect_stderr(io.StringIO()) as errors, \
                        self.assertRaises(SystemExit) as exit_code:
                    campaign.main()
                self.assertEqual(exit_code.exception.code, 2)
                self.assertRegex(errors.getvalue(), message)

    def test_inputs_the_campaign_cannot_honor_are_rejected(self):
        model = dict(calibration_report=dict(quarantined_workloads=["E"]))
        for spec, message in ((dict(model={}, quarantined_workloads=["E"]), "quarantined"),
                              (dict(model=model), "quarantined"),
                              (dict(model={}, stub_group_bytes=4096), "stub_group_bytes override"),
                              (dict(model={}, shortlist=4), "shortlist"),
                              (dict(model={}, objective="headroom_value"), "objective"),
                              (dict(model={}, seeds=[1]), "seeds"),
                              (dict(model={}, budgets={"max_candidates": 8}), "budgets"),
                              (dict(model={}, min_gain_us=5), "min_gain_us"),
                              (dict(model={}, shortlist_size=2), "shortlist_size"),
                              (dict(model={}, policy_version="1"), "policy_version"),
                              (dict(model={}, coverage_revision="a"), "coverage_revision")):
            with self.subTest(spec=spec), TemporaryDirectory() as folder:
                path = Path(folder) / "problem.json"
                campaign.flash.write_json(path, spec)
                with self.assertRaisesRegex(ValueError, message):
                    campaign.run(SimpleNamespace(input=path, output_dir=Path(folder) / "out"))

    def test_manifest_path_with_default_compiler(self):
        manifest = dict(playlist=["E"], inputs={})
        with TemporaryDirectory() as folder, patch.object(campaign.hl.Toolchain, "beside") as beside, \
                patch.object(campaign.experiments, "scan") as scan, \
                patch.object(campaign.experiments, "compatibility_for"), \
                patch.object(campaign.experiments, "captures", return_value=[]), \
                patch.object(campaign.lm, "incumbent_placement", side_effect=ValueError) as read:
            root = Path(folder)
            campaign.flash.write_json(root / "manifest.json", manifest)
            campaign.flash.write_json(root / "problem.json", dict(
                hex_sha256="base", manifest=str(root / "manifest.json")))
            with self.assertRaises(ValueError):
                campaign.run(SimpleNamespace(input=root / "problem.json", output_dir=root / "out", db=None, limit=0,
                                             combine=None, scan=[root], records=None, refine=None))
        beside.assert_called_once_with(campaign.hl.DEFAULT_COMPILER)
        scan.assert_called_once_with(None, [root], campaign.hl.DEFAULT_COMPILER, records=None)
        read.assert_called_once_with(manifest)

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

    def test_slower_or_incomplete_trials_are_ineligible_even_within_allowance(self):
        ceiling = campaign.lm.regression_ceiling_us(58000)
        cache = SimpleNamespace(compare=lambda m, layouts: {101: [sample(0)]})
        for frames, eligible, failure in (
            ({100: 58000, 101: 57500}, True, False),
            ({100: 58001, 101: 57500}, False, False),
            ({100: ceiling, 101: 57500}, False, False),
            ({100: ceiling + 1, 101: 57500}, False, True),
            ({101: 57500}, False, False),
        ):
            with self.subTest(frames=frames):
                trial = dict(self.after, frames=frames)
                rows, _ = campaign.measurements([trial], {"E": self.before}, {"E": self.meta},
                                                {"A": {"E"}}, cache)
                row, = rows
                self.assertEqual(row["eligible"], eligible)
                self.assertEqual(row["allowance_failure"], failure)

    def test_shared_stub_moves_are_attributed_across_island_labels(self):
        """The trace, control and trial links may each label one stub's island differently."""
        labelled, plain = "veneer:.fini.__stub|call", "veneer:call"
        home, away = (0x60009000, 8), (0x6000a000, 8)
        metas = dict(E=self.meta, F=self.meta)
        cache = SimpleNamespace(compare=lambda m, layouts, frames=None: {100: [sample(4000)]})
        traced = {"A": {"E"}, labelled: {"E"}, plain: {"F"}, "itcm:text": {"E", "F"}}

        def link(slot, stubs):
            return dict(slot, placement=slot["placement"] | stubs)

        for control_stubs, trial_stubs, private in (
            ({plain: home}, {plain: home}, True),
            ({plain: home}, {plain: away}, False),
            ({labelled: home}, {plain: home}, True),
            ({labelled: home}, {plain: away}, False),
            ({plain: home}, {labelled: home, "veneer:.text.__stub|call": away}, False),
        ):
            with self.subTest(control=control_stubs, trial=trial_stubs):
                control, trial = link(self.before, control_stubs), link(self.after, trial_stubs)
                users = campaign.control_users(traced, control["placement"])
                name, = control_stubs
                self.assertEqual(users, {"A": {"E"}, name: {"E", "F"}})
                rows, _ = campaign.measurements([trial], {"E": control}, metas, users, cache)
                self.assertEqual([row["private"] for row in rows], [private])

        control, trial = link(self.before, {plain: home}), link(self.after, {plain: away})
        result = portfolio.audit_capture("alt", [trial], dict(E=control, F=control),
                                         campaign.control_users(traced, control["placement"]), metas, cache, 0)
        self.assertEqual((result["effects"], result["unmeasured"]), (["E", "F"], ["F"]))

    def test_users_the_control_cannot_resolve_count_as_moved(self):
        users = campaign.control_users({"A": {"E"}, "veneer:gone": {"F"}}, self.before["placement"])
        self.assertEqual(users["veneer:gone"], {"F"})
        cache = SimpleNamespace(compare=lambda m, layouts: {100: [sample(4000)]})
        rows, _ = campaign.measurements([self.after], {"E": self.before}, {"E": self.meta}, users, cache)
        self.assertFalse(rows[0]["private"])

    def test_refine_selects_each_images_control_sweep(self):
        def manifest(row):
            inputs = {key: dict(address=at, size=size) for key, (at, size) in row["placement"].items()}
            return dict(schema=1, inputs=inputs, veneers={}, playlist=["E"], gates={})

        spec = dict(manifest=manifest(self.before), hex_sha256="base")
        image = manifest(self.after)
        recipe = dict(placement_sha256=campaign.layout_audit.placement_digest(image))
        rows = [dict(self.before, log_path="base/a.log"), dict(self.after, log_path="alt/a.log"),
                dict(self.before, log_path="extra/a.log", frames={100: 56000}),
                dict(self.after, log_path="other/a.log", frames={100: 59000})]
        with TemporaryDirectory() as folder:
            directory = Path(folder)
            campaign.flash.write_json(directory / "manifest.json", image)
            campaign.flash.write_json(directory / "recipe.json", recipe)
            with self.assertRaisesRegex(ValueError, "ambiguous control"):
                campaign.refine(spec, rows, directory)
            with self.assertRaisesRegex(ValueError, "ambiguous control"):
                campaign.refine(spec, rows, directory, [Path("base")])
            chosen, gain = campaign.refine(spec, rows, directory, [Path("base"), Path("alt")])
            self.assertEqual(chosen["hex_sha256"], "alt")
            self.assertGreater(gain, 0)
            self.assertEqual(campaign.refine(spec, rows[:3], directory, [Path("base")]), (chosen, gain))

    def test_control_directory_without_a_sweep_of_a_used_image_is_rejected(self):
        rows = [dict(self.before, log_path="base/a.log"), dict(self.after, log_path="alt/a.log"),
                dict(self.before, kind="focused", log_path="focused/a.log")]
        for refined, unmatched in ((False, "alt, focused, typo"), (True, "focused, typo")):
            with self.subTest(refined=refined), TemporaryDirectory() as folder, \
                    patch.object(campaign.hl.Toolchain, "beside"), \
                    patch.object(campaign.experiments, "compatibility_for", return_value="source"), \
                    patch.object(campaign.experiments, "captures", return_value=rows), \
                    patch.object(campaign, "refine", side_effect=lambda spec, *_: (dict(spec, hex_sha256="alt"), 1.0)), \
                    self.assertRaisesRegex(ValueError, f"--control-dir {unmatched}$"):
                root = Path(folder)
                campaign.flash.write_json(root / "problem.json", dict(
                    compiler="gcc", hex_sha256="base", manifest=dict(schema=1, playlist=["E"], inputs={}, veneers={})))
                campaign.run(SimpleNamespace(
                    input=root / "problem.json", output_dir=root / "out", db=None, limit=0, combine=None, scan=None,
                    records=None, refine=root if refined else None,
                    control_dir=[Path(name) for name in ("base", "alt", "focused", "typo")]))

    def test_physical_deltas_match_expanded_executions(self):
        way = hl.CACHE_WAY_BYTES
        line = hl.CACHE_LINE_BYTES
        control = dict(a=(0, 16), b=(way - 4, 36), c=(2 * way, 32), d=(3 * way + 64, 16))
        moved = dict(control, b=(16, 36), d=(3 * way + 32, 16))
        selectors = tuple(control)
        runs = [(0, 0, 16, 1), (1, 4, 32, 3), (2, 0, 32, 1), (3, 0, 16, 2)]

        def expand(layout):
            executions = []
            for index, offset, size, repeats in runs:
                start = layout[selectors[index]][0] + offset
                executions.extend([range(start, start + size)] * repeats)
            return executions

        def geometry(executions):
            lines = {run.start // line for run in executions}
            occupancy = Counter(entry % hl.CACHE_SETS for entry in lines)
            excess = {index: count - hl.CACHE_WAYS for index, count in occupancy.items() if count > hl.CACHE_WAYS}
            result = dict(entry_lines=len(lines), overloaded_sets=len(excess), excess_lines=sum(excess.values()),
                          max_occupancy=max(occupancy.values()),
                          conflict_pressure=sum(excess.get(run.start // line % hl.CACHE_SETS, 0) for run in executions))
            for width in (8, 32, 64, 128, 1024, way):
                result[f"cross_{width}"] = sum(address % width == 0 for run in executions for address in run[1:])
                result[f"aligned_{width}"] = sum(run.start % width == 0 for run in executions)
                result[f"transfer_{width}"] = sum(a[-1] // width != b.start // width for a, b in pairwise(executions))
            return result

        before, after = expand(control), expand(moved)
        original = geometry(before)
        delta = {key: value - original[key] for key, value in geometry(after).items()}
        shifts = [abs(a.start - b.start) for a, b in zip(before, after, strict=True)]
        delta.update(moved_entries=sum(shift != 0 for shift in shifts), byte_distance=sum(shifts),
                     realigned=sum(shift % line != 0 for shift in shifts),
                     changed_sets=sum(a.start // line % hl.CACHE_SETS != b.start // line % hl.CACHE_SETS
                                      for a, b in zip(before, after, strict=True)))
        spans = 8
        packed = array("I", (value for run in runs for value in run)) * spans
        baseline, candidate = features.physical(packed, selectors, [control, moved])
        for key, value in delta.items():
            with self.subTest(feature=key):
                self.assertEqual(baseline[key], 0)
                self.assertEqual(candidate[key], value * spans)

    def test_cache_keys_bind_runs_and_layout(self):
        model = cost_model()
        layouts = [self.before["placement"], self.after["placement"]]
        runs = array("I", [0, 0, 16, 3, 1, 0, 8, 1])
        with TemporaryDirectory() as folder, patch.object(compact, "load_compact_window_runs",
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

    def test_feature_cache_versions_refill_bounds_and_handles_missing_native_backend(self):
        with TemporaryDirectory() as folder:
            root = Path(folder)
            records = root / "layout_records.py"
            records.write_bytes(Path(features.records.__file__).read_bytes())
            path = root / "db"
            with patch.object(features.records, "__file__", str(records)):
                with patch.dict(os.environ, {"HS_LAYOUT_NATIVE": ""}):
                    initial = features.FeatureCache(path, None).version
                with (
                    patch.dict(os.environ, {"HS_LAYOUT_NATIVE": str(root / "missing.dll")}),
                    self.assertLogs("layout_native", level="WARNING"),
                ):
                    self.assertEqual(features.FeatureCache(path, None).version, initial)
                records.write_bytes(records.read_bytes() + b"\n")
                with patch.dict(os.environ, {"HS_LAYOUT_NATIVE": ""}):
                    self.assertNotEqual(features.FeatureCache(path, None).version, initial)

    def test_feature_cache_versions_memory_map_and_cache_geometry(self):
        with TemporaryDirectory() as folder, patch.dict(os.environ, {"HS_LAYOUT_NATIVE": ""}):
            root = Path(folder)
            memory = root / "teensy_memory.py"
            memory.write_bytes(Path(features.teensy_memory.__file__).read_bytes())
            path = root / "db"
            with patch.object(features.teensy_memory, "__file__", str(memory)):
                initial = features.FeatureCache(path, None).version
                for name in ("CACHE_LINE_BYTES", "CACHE_SETS", "CACHE_WAYS"):
                    with self.subTest(name=name), patch.object(features.lm, name, 2 * getattr(features.lm, name)):
                        self.assertNotEqual(features.FeatureCache(path, None).version, initial)
                memory.write_bytes(memory.read_bytes() + b"\n")
                self.assertNotEqual(features.FeatureCache(path, None).version, initial)

    def test_cached_window_checks_file_version_even_with_restored_mtime(self):
        model = cost_model()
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
            with patch.object(compact, "load_compact_window_runs", side_effect=AssertionError):
                self.assertEqual(cache.compare(self.meta, layouts)[100], first)
            runs[3] = 7
            path.write_bytes(runs.tobytes())
            os.utime(path, ns=(original.st_atime_ns, original.st_mtime_ns))
            self.assertEqual(cache.compare(self.meta, layouts)[100][0]["changed_sets"], 7)

    def test_sampling_never_splices_spans_and_uses_worst_tied_target(self):
        self.meta.windows = [SimpleNamespace(frame=i) for i in (100, 101, 102)]
        runs = scout_runs(20000)
        model = cost_model()
        starts = []

        def counts(values, names, layouts, **options):
            self.assertEqual(options, dict(policy="round_robin", extra_bytes=0))
            self.assertEqual(len(values), 4 * 4096)
            self.assertEqual(values[-3] - values[1], 4095)
            starts.append(values[1])
            return [(0, 10), (0, 1 if len(starts) <= 4 else 12)]

        pool = [dict(moved=self.after["placement"])]
        with patch.object(compact, "load_compact_window_runs", return_value=runs), \
                patch.object(portfolio.replay, "fetch_footprint_counts", side_effect=counts):
            portfolio._sample_gains(self.meta, {100, 101}, self.before["placement"], pool, model)
        self.assertEqual(starts, [452, 5452, 10452, 15452] * 2)
        self.assertLess(pool[0]["sample_gain_us"], 0)

    def test_scout_parts_keep_a_fixed_budget_and_replay_short_targets_once(self):
        model = cost_model(replacement_policy="lru")
        pool = [dict(moved=self.after["placement"])]
        for count, parts, starts in ((20000, 2, [904, 10904]), (20000, 1, [1808]),
                                      (16384, 8, [0]), (123, 16, [0])):
            runs = scout_runs(count)
            with self.subTest(count=count, parts=parts), \
                    patch.object(compact, "load_compact_window_runs", return_value=runs), \
                    patch.object(portfolio.replay, "fetch_footprint_counts", return_value=[(0, 0), (0, 0)]) as replay:
                portfolio._sample_gains(self.meta, {100}, self.before["placement"], pool, model, scout_parts=parts)
                samples = [call.args[0] for call in replay.call_args_list]
                self.assertEqual([s[1] for s in samples], starts)
                self.assertEqual(sum(len(s) // 4 for s in samples), min(count, 16384))

    def test_scout_can_cross_neutral_pair_and_rechecks_composition(self):
        pool = [dict(moved={key: (100, 10)}, placement=key, effect="E", effects=["E"], operator="private")
                for key in ("A", "B")]
        args = SimpleNamespace(limit=2, scout=4, max_effects=1, scout_parts=2, adaptive_scout=False)

        def sample_gain(meta, goal, base, trials, model, *, scout_parts):
            self.assertEqual(scout_parts, 2)
            for p in trials:
                p["sample_gain_us"] = 20 if len(p["moved"]) > 1 else 0

        def scout():
            return portfolio._scout(None, None, None, self.before["placement"], pool,
                                    self.meta, {100}, None, args, set())

        with patch.object(portfolio, "_sample_gains", side_effect=sample_gain), \
                patch.object(portfolio.moves, "compose", return_value={"recipe": {}}) as compose:
            chosen, counts = scout()
            self.assertEqual(counts["paired"], 1)
            self.assertEqual(chosen[1]["operator"], "paired")
            compose.side_effect = ValueError("overlap")
            self.assertEqual(scout()[0], pool)
        pool[1]["effects"].append("F")
        with patch.object(portfolio, "_sample_gains", side_effect=sample_gain):
            self.assertEqual(scout()[1]["pairs"], 0)

    def test_shortlist_retains_independent_destinations_before_variants(self):
        def trial(effect, score, **moved):
            return dict(effect=effect, score=score, moved={k: (v, 10) for k, v in moved.items()})

        trials = [trial("E", 8, a=1, b=2), trial("E", 7, a=1, c=3), trial("E", 6, c=3),
                  trial("F", 5, a=1), trial("E", 4, a=4)]
        selected = portfolio.diverse(trials, 4, lambda p: p["score"])
        self.assertEqual([p["score"] for p in selected], [8, 5, 6, 7])

    def test_bundles_avoid_double_credit_and_overlapping_sections(self):
        def move(score, effects, keys):
            return dict(utility=score, effects=list(effects), moved=dict.fromkeys(keys))

        moves = [move(8, "AB", "XY"), move(6, "A", "X"), move(5, "B", "Y"),
                 move(4, "C", "Z"), move(3, "D", "Z")]
        best = next(portfolio._bundles(moves, 3))
        self.assertEqual(list(best), moves[1:4])
        self.assertFalse(list(portfolio._bundles(moves[:3], 3)))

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
                                         dict(E=self.meta, F=self.meta), cache, 0)
        self.assertEqual(result["unmeasured"], ["F"])
        self.assertEqual(result["observed"][0]["target_delta_us"], -10000)
        self.assertEqual(result["observed"][0]["peak_delta_us"], -500)
        self.assertTrue(result["requires_qualification"])
        self.assertTrue(result["observed"][0]["safe"])
        for change in (dict(spills=1), dict(board_dma_overruns=1), dict(frames={100: 48000, 101: 58201})):
            with self.subTest(change=change):
                result = portfolio.audit_capture("alt", [dict(self.after, **change)], controls, {"A": {"E", "F"}},
                                                 dict(E=self.meta, F=self.meta), cache, 0)
                self.assertFalse(result["observed"][0]["safe"])
        with self.assertRaises(ValueError):
            portfolio.audit_capture("unverified", [], controls, {}, {}, cache, 0)

    def test_composition_requires_verified_improved_targets_and_exact_placement(self):
        controls = dict(E=self.before)
        image = dict(inputs=self.after["placement"])
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "firmware.hex").write_bytes(b"candidate")
            digest = hashlib.sha256(b"candidate").hexdigest()
            measured = dict(self.after, hex=digest)
            with patch.object(portfolio.flash, "load_json",
                              side_effect=lambda p: image if p.name == "manifest.json"
                              else dict(placement_sha256="good")), \
                 patch.object(portfolio.audit, "placement_digest", return_value="good"), \
                 patch.object(portfolio.lm, "incumbent_placement", return_value=self.after["placement"]):
                def component(slot):
                    return portfolio._component(root, [slot], self.before["placement"], controls, {"A": {"E"}})

                component_row, evidence = component(measured)
                self.assertEqual(component_row["effects"], ["E"])
                self.assertEqual(evidence["measurements"][0]["target_delta_us"], -10000)
                for invalid in (dict(measured, hex="wrong"), dict(measured, placement=self.before["placement"]),
                                dict(measured, frames={100: 58001}), dict(measured, spills=1)):
                    with self.assertRaises(ValueError):
                        component(invalid)

    def test_measured_choices_keep_all_moves_for_one_effect_and_exclude_losses(self):
        ref = SimpleNamespace(key_by_selector=dict(a=1, b=2, c=3), label_by_key={1: "A", 2: "B", 3: "C"})
        edits = [dict(inputs={name: []}) for name in "ABC"]
        base = dict(departure=dict(relocations=[{}]))
        proposal = dict(recipe=dict(departure=dict(relocations=[{}, *edits])), effects=["E", "F"],
                        moved=dict(a=(10, 1), b=(20, 1), c=(30, 1)))
        win = dict(effect="E", safe=True, target_delta_us=-70, peak_delta_us=-10)
        evidence = dict(hex="h", measurements=[win, dict(win, effect="F", peak_delta_us=1)])
        users = dict(a={"E"}, b={"E"}, c={"F"})

        def select():
            return portfolio._measured_choices([(proposal, evidence)], ref, base, {"E": self.before}, users)

        result, = select()
        self.assertEqual(result["recipe"]["departure"]["relocations"], [{}, *edits[:2]])
        self.assertEqual(set(result["moved"]), {"a", "b"})
        self.assertEqual((result["target_gain_us"], result["peak_gain_us"]), (70, 10))
        users["b"].add("F")
        self.assertFalse(select())
        users["b"].remove("F")
        evidence["measurements"].append(dict(win, safe=False))
        self.assertFalse(select())

    def _two_effect_portfolio(self, *, population):
        incumbent = self.before["placement"]
        moves = {key: {key: (0x60010000 + i * 4096, 32)} for i, key in enumerate("AB")}
        parent = dict(moved=moves["A"] | moves["B"], effects=["E", "F"])
        choices = [dict(recipe={}, moved=moved, effect=effect, effects=[effect], utility=1.0, source="parent")
                   for effect, moved in zip("EF", moves.values(), strict=True)]

        def compose(ref, recipe, group, resolved=None):
            return dict(recipe={}, operator="joint", moved={k: v for p in group for k, v in p["moved"].items()},
                        effects=sorted({e for p in group for e in p["effects"]}))

        def screen(batch, *params, full):
            for p in batch:
                p.update(eligible=True, missing=[], score=1.0, utility=1.0)

        candidates = [] if population else [
            dict(p, operator="private", target=dict(gain_us=1, score=1)) for p in choices
        ]
        zero = {k: dict(passes_30pct=False) for k in ("image", "effect")}
        with (
            TemporaryDirectory() as folder,
            patch.object(portfolio.lm, "incumbent_placement", return_value=incumbent),
            patch.object(portfolio.lref, "check_incumbent_recipe", return_value=SimpleNamespace(resolved=True)),
            patch.object(portfolio, "_round", return_value=({}, {}, candidates)),
            patch.object(portfolio, "_component", return_value=(parent, {})),
            patch.object(portfolio, "_measured_choices", return_value=choices),
            patch.object(portfolio.moves, "compose", side_effect=compose),
            patch.object(portfolio, "screen", side_effect=screen),
            patch.object(portfolio, "_checked_recipe", return_value={}),
        ):
            args = SimpleNamespace(finalists=4, seed=7, bundle=0, active=0, population=population,
                                   parent=[Path("parent")], output_dir=Path(folder), allocation="benchmark")
            result = portfolio.run(args, None, dict(incumbent_recipe={}, manifest={}, hex_sha256="base"),
                                   dict(E=self.before, F=self.before), dict(E=self.meta, F=self.meta), {}, None, 0, [],
                                   dict(zero, selection=dict(beats_both=False)))
        return result, parent

    def test_shortlisted_pair_has_a_distinct_operator(self):
        result, parent = self._two_effect_portfolio(population=0)
        pair, = [p for p in result["shortlist"] if p["moved"] == parent["moved"]]
        self.assertEqual(pair["operator"], "finalist-pair")

    def test_shortlist_omits_a_measured_parent_rebuilt_by_evolution(self):
        result, parent = self._two_effect_portfolio(population=1)
        self.assertEqual([p["moved"] for p in result["joint"]], [parent["moved"]])
        self.assertEqual(result["shortlist"], [])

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
        portfolio.screen([trial], self.before["placement"], controls, metas, cache, self.model, False, 0, full=True)
        self.assertFalse(trial["eligible"])
        self.assertEqual(trial["missing"], ["F"])


if __name__ == "__main__":
    unittest.main()
