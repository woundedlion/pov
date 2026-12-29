# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Evidence checks for the offline index benchmark."""

from array import array
from contextlib import redirect_stderr
from dataclasses import replace
import io
import json
import os
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import layout_compact as compact
import layout_index_bench as bench
import layout_model as lm
import layout_records as lr
from layout_reference import DEFAULT_HOT_START as FLASH
import layout_search as ls


class IndexBenchmarkTests(unittest.TestCase):
    """Exercise complete transactions on a small multi-window corpus."""

    @patch.dict(os.environ, {"HS_LAYOUT_NATIVE": ""})
    def test_commands_report_input_errors(self):
        with tempfile.TemporaryDirectory() as directory:
            moves = Path(directory) / "missing.json"
            predictors = Path(directory) / "predictors.json"
            predictors.write_text('[{"unknown_option": 1}]', encoding="utf-8")
            branches = ["branches", "--elf", "elf", "--manifest", "manifest", "--candidate", "candidate",
                        "--compiler", "compiler", "--trace-index", "index", "--cache", directory]
            for args, message in (
                (["--live-run", directory, "--moves", str(moves)], "missing.json"),
                (branches + ["--predictors", str(predictors)], "unknown_option"),
                (branches, "HS_LAYOUT_NATIVE"),
            ):
                argv = ["bench", *args, "--report", str(Path(directory) / "report.json")]
                with self.subTest(message=message), patch.object(sys, "argv", argv), \
                        redirect_stderr(io.StringIO()) as errors, self.assertRaises(SystemExit) as exit_code:
                    bench.main()
                self.assertEqual(exit_code.exception.code, 2)
                self.assertIn(message, errors.getvalue())

    def test_branches_reports_missing_index_before_loading_program(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            elf = root / "firmware.elf"
            elf.touch()
            manifest = root / "manifest.json"
            manifest.write_text("{}", encoding="utf-8")
            index = root / "missing-index.json"
            with self.assertRaises(FileNotFoundError) as error:
                bench.benchmark_branches(elf, manifest, [], None, index, root, [],
                                         effects=["ForkFest"], targets_only=False)
            self.assertEqual(Path(error.exception.filename), index)

    def test_rejects_non_cold_workloads(self):
        for options in (
            dict(warmup_lines=(FLASH,)), dict(warmup_runs=(lr.ByteRun("a", 0, 8),)),
            dict(warmup_path=Path("warmup")), dict(is_transition=True),
        ):
            with self.subTest(options=options), self.assertRaisesRegex(ValueError, "cold windows"):
                bench._certified_windows(ls.SearchWorkload("sample", "sample", **options), Path("cache"))

    def test_both_benchmarks_reject_uncertified_traces(self):
        workload = ls.SearchWorkload("sample", "sample", trace_path=Path("sample.json"), anchor_peak_us=58000)
        certified = SimpleNamespace(
            workload_id="sample", selectors=(), evidence_level="ordered", trace_source="armv7em_emulator",
            device_validated=True, has_device_observation=True, control_flow_matched=True,
            render_output_matched=True, simulator_self_check_only=False, unknowns=(),
            windows=(compact.CompactWindowMeta(0, 58000, 0, 0),),
        )
        for change in (
            {}, dict(device_validated=False), dict(has_device_observation=False),
            dict(control_flow_matched=False), dict(render_output_matched=False),
            dict(simulator_self_check_only=True), dict(unknowns=("lost_ticks",)),
            dict(evidence_level="sampled"), dict(trace_source="test"),
            dict(windows=(compact.CompactWindowMeta(0, 57000, 0, 0),)),
        ):
            meta = SimpleNamespace(**vars(certified) | change)
            with (
                self.subTest(change=change),
                patch.object(compact, "ensure_compact_trace", return_value=meta),
                patch.object(compact, "load_compact_window_runs", return_value=array("I")),
                patch.object(bench.at, "trace_image", return_value="image"),
            ):
                loads = (
                    lambda: bench._load_windows(Path("live"), {"sample": workload}, {}, "lru", 512),
                    lambda: list(bench._branch_windows([workload], Path("cache"), "image", False)),
                )
                for load in loads:
                    if change:
                        with self.assertRaisesRegex(ValueError, "expected certified|missing peak"):
                            load()
                    else:
                        self.assertTrue(load())

    def test_workload_can_disable_calibrated_prediction(self):
        model = SimpleNamespace(calibrated=True, sequential_refill_cost_us=(1, 1),
                                nonsequential_refill_cost_us=(2, 2))
        state = SimpleNamespace(refill_counts=(1, 0))
        window = bench._Window(0, 58000, SimpleNamespace(result=(state,)), state)
        for flag in (None, True, False):
            workload = ls.SearchWorkload("sample", "sample", calibrated=flag)
            self.assertEqual(bench._prediction([window], workload, model).provisional, flag is False)

    def test_improved_target_score_cannot_hide_a_neighbor_above_the_live_limit(self):
        model = SimpleNamespace(calibrated=True, sequential_refill_cost_us=(1, 1),
                                nonsequential_refill_cost_us=(1, 1))
        workload = ls.SearchWorkload("sample", "sample", anchor_peak_us=59000)
        frames = []
        for frame, anchor_us, before, after in ((0, 59000, 20000, 0), (1, 58900, 0, 2100)):
            anchor = SimpleNamespace(placement={"a": (FLASH, 8)}, refill_counts=(0, before))
            index = Mock(result=(SimpleNamespace(refill_counts=(0, after)),), dirty_sets=(), fallback_reason=None)
            frames.append(bench._Window(frame, anchor_us, index, anchor))
        trial = bench._trial({"sample": frames}, {"sample": workload}, model, "lru", {},
                             {"a": (FLASH + 32, 8)}, audit=False, native=False)
        self.assertFalse(trial["holds"])
        self.assertEqual(trial["score"], lm.compute_headroom_value([lm.QUALIFICATION_LIMIT_US - 39000]))

    def test_certified_fixture(self):
        """Audit indexed counts and guard against claiming success on partial data."""
        with tempfile.TemporaryDirectory() as tmp:
            live = Path(tmp)
            placement = {name: {"address": FLASH + 32 * i, "size": 8} for i, name in enumerate("abc")}
            manifest = live / "manifest.json"
            manifest.write_text(json.dumps({"schema": 1, "inputs": placement}), encoding="utf-8")
            model = lr.ModelRecord(
                replacement_policy="round_robin", policy_measured=True,
                sequential_refill_cost_us=(0.2, 0.2), nonsequential_refill_cost_us=(1, 1),
            )
            (live / "model.json").write_text(json.dumps(model.to_dict()), encoding="utf-8")
            workload = ls.SearchWorkload("sample", "sample", anchor_peak_us=59000, untraced_anchor_peak_us=58999)
            runs = array("I", (0, 0, 8, 1, 1, 0, 8, 1, 2, 0, 8, 1))
            path = live / "sample.runs.bin"
            path.write_bytes(runs.tobytes() * 2)
            meta = SimpleNamespace(
                workload_id="sample", selectors=("a", "b", "c"), runs_bin_path=path,
                device_validated=True, has_device_observation=True,
                control_flow_matched=True, render_output_matched=True,
                unknowns=(), simulator_self_check_only=False,
                evidence_level="ordered", trace_source=lr.EMULATOR_TRACE_SOURCE,
                windows=(
                    compact.CompactWindowMeta(0, 58000, 0, 3),
                    compact.CompactWindowMeta(1, 59000, len(runs.tobytes()), 3),
                ),
            )
            moves = [
                {"kind": "single", "changes": {"a": [FLASH + 16384, 8]}},
                {"kind": "swap", "changes": {"a": [FLASH + 32, 8], "b": [FLASH, 8]}},
                {"kind": "cascade", "changes": {
                    "a": [FLASH + 32, 8], "b": [FLASH + 64, 8], "c": [FLASH + 96, 8],
                }},
            ]
            for move in moves:
                move.update(certified=True, packing_ms=3)
            with (
                patch.object(bench.lp, "load_workloads_from_path", return_value=[workload]),
                patch.object(compact, "ensure_compact_trace", return_value=meta),
            ):
                report = bench.benchmark(live, moves)
                self.assertEqual(report["policy"], "round_robin")
                self.assertEqual(report["summary"]["full_audits"], 3)
                self.assertEqual(report["summary"]["latency"], "unverified")
                self.assertEqual(report["summary"]["native"], "unverified")
                self.assertEqual([r["dirty_sets"] for r in report["trials"]], [1, 2, 4])
                self.assertLess(report["trials"][0]["score"], report["trials"][2]["score"])
                self.assertEqual([r["holds"] for r in report["trials"]], [False, False, True])
                bounded = replace(workload, control_peaks_us={"best": 58000}, allowances_us={"best": 0})
                with patch.object(bench.lp, "load_workloads_from_path", return_value=[bounded]):
                    self.assertFalse(bench.benchmark(live, moves)["trials"][2]["holds"])
                provisional = dict(model.to_dict(), policy_measured=False)
                (live / "model.json").write_text(json.dumps(provisional), encoding="utf-8")
                partial = bench.benchmark(live, moves, audit_stride=2, crossover=2)
                self.assertEqual(partial["policy"], "lru")
                self.assertEqual(partial["summary"]["full_audits"], 2)
                self.assertEqual([r["dirty_sets"] for r in partial["trials"]], [1, 2, 4])
                self.assertEqual(partial["summary"]["fallback_fraction"], 2 / 3)
                self.assertEqual(partial["summary"]["latency"], "unverified")
                trial = dict(dirty_sets=1, indexed_ms=0.5, python_ms=8, native_ms=2,
                             touched_windows=2, fallbacks=0)
                with patch.object(bench, "_trial", return_value=trial):
                    updates = moves * 3334
                    self.assertEqual(bench.benchmark(live, updates)["summary"]["latency"], "unverified")
                    manifest.write_text(json.dumps({"schema": 1, "inputs": placement, "playlist": ["sample"]}),
                                        encoding="utf-8")
                    summary = bench.benchmark(live, updates)["summary"]
                    self.assertEqual(summary["latency"], "pass")
                    self.assertEqual(summary["native"], "pass")
                moves[0]["certified"] = False
                with self.assertRaisesRegex(ValueError, "certified"):
                    bench.benchmark(live, moves)

    def test_invalid_moves(self):
        """Reject mislabeled swaps, unchanged layouts and unmeasured packing costs."""
        placement = {"a": (FLASH, 8), "b": (FLASH + 32, 8)}
        swap = {"a": placement["b"], "unknown": placement["a"]}
        with self.assertRaisesRegex(ValueError, "invalid packed move for unknown"):
            bench._validate_move(dict(changes=swap, kind="swap", packing_ms=0, certified=True), placement)
        for changes, kind, cost in (
            (placement, "swap", 0),
            ({"a": (FLASH + 2, 8), "b": (FLASH + 64, 8)}, "swap", 0),
            ({"a": (FLASH + 64, 8)}, "single", -1),
            ({"a": (FLASH + 64, 8)}, "single", float("nan")),
            ({"a": (FLASH + 64, 6)}, "single", 1),
            ({"a": (FLASH + 32, 8)}, "single", 1),
        ):
            with self.assertRaises(ValueError):
                bench._validate_move(
                    dict(changes=changes, kind=kind, packing_ms=cost, certified=True), placement
                )


if __name__ == "__main__":
    unittest.main()
