# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Tests for layout trace coverage."""

from __future__ import annotations

from contextlib import redirect_stderr
from dataclasses import replace
import io
import json
from pathlib import Path
import struct
import subprocess
import sys
import unittest
from unittest.mock import patch

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
from fixtures import TempDirCase, build_minimal_elf32, cost_model, make_trace  # noqa: E402
import hot_layout as hl  # noqa: E402
import layout_audit  # noqa: E402
import layout_coverage as cov  # noqa: E402
import layout_records as lr  # noqa: E402
import layout_search as ls  # noqa: E402


class AuthoredTimingTests(TempDirCase):
    def test_timing_tables_must_exist_and_match_the_preset_count(self) -> None:
        blob = build_minimal_elf32([
            (".timing.Fixed", 0, struct.pack("<I", 0)),
            (".timing.Dynamic", 0, struct.pack("<I", 0xFFFFFFFF)),
            (".timing.Show", 0, struct.pack("<5I", 2, 60, 5, 120, 0)),
            (".timing.Short", 0, struct.pack("<I", 1)),
        ])
        self.assertEqual(cov._decode_timings(blob, ["Show", "Fixed", "Dynamic"]),
                         {"Show": [(60, 5), (120, 0)], "Fixed": [], "Dynamic": None})
        with self.assertRaisesRegex(ValueError, "Missing: missing timing section"):
            cov._decode_timings(blob, ["Missing"])
        with self.assertRaisesRegex(ValueError, "Short: invalid timing table"):
            cov._decode_timings(blob, ["Short"])

    def test_export_needs_the_captured_checkout_and_warns_of_a_missing_schedule(self):
        import qualify_phantasm as qp

        output = self.root / "phases.csv"
        names = ["Fixed", "Dynamic"]
        boards = []
        for i, name in enumerate(names):
            (self.root / f"full-sweep-{i}.log").write_text("build idx=0\nbuild idx=1\n")
            boards.append({"slots": [{"effect": name, "frames": 8}]})
        errors = io.StringIO()
        head = {"rev-parse": "tree", "status": ""}

        def git(_root, command, *args):
            if args[-1] == "gone^{tree}":
                raise subprocess.CalledProcessError(1, "git")
            return "other" if args[-1] == "edited^{tree}" else head[command]

        certificate = {"boards": boards, "capture_source": "captured"}
        with patch.object(sys, "argv", ["export", "--profile", str(self.root), "--output", str(output)]), \
                patch.object(hl, "phantasm_playlist", return_value=names), \
                patch.object(qp, "digest", return_value="image"), \
                patch.object(qp, "certificate", return_value=certificate), \
                patch.object(layout_audit, "git", side_effect=git), \
                patch.object(cov, "authored_timings", return_value={"Fixed": [], "Dynamic": None}), \
                redirect_stderr(errors):
            for source, status in (("edited", ""), ("gone", ""), ("captured", " M effects/Show.h")):
                with self.subTest(source=source, status=status), patch.dict(head, status=status), \
                        patch.dict(certificate, capture_source=source), self.assertRaises(SystemExit):
                    cov.main()
                self.assertIn(f"captured at commit {source}", errors.getvalue())
                self.assertFalse(output.exists())
            cov.main()
        self.assertIn("Dynamic: no static preset schedule", errors.getvalue())
        self.assertNotIn("Fixed", errors.getvalue())
        self.assertEqual(cov.read_phases(output, "image")["Dynamic"], [cov.Phase(None, "slot", 2, 9)])

    def test_export_reports_a_missing_firmware_image(self):
        for i in range(2):
            (self.root / f"full-sweep-{i}.log").touch()
        argv = ["export", "--profile", str(self.root), "--output", str(self.root / "phases.csv")]
        with patch.object(sys, "argv", argv), redirect_stderr(io.StringIO()) as errors, \
                self.assertRaises(SystemExit) as exit_code:
            cov.main()
        self.assertEqual(exit_code.exception.code, 2)
        self.assertRegex(errors.getvalue(), r"^layout_coverage failed: .*full-sweep-0_image")

    def test_export_rejects_an_unusable_output_before_reading_the_profile(self):
        existing = self.root / "phases.csv"
        existing.write_text("kept", encoding="utf-8")
        for output in (existing, self.root / "missing" / "phases.csv"):
            with self.subTest(output=output.name), \
                    patch.object(sys, "argv", ["export", "--profile", str(self.root), "--output", str(output)]), \
                    patch.object(cov, "sweep_logs", side_effect=AssertionError("read the profile")), \
                    redirect_stderr(io.StringIO()) as errors, self.assertRaises(SystemExit):
                cov.main()
            self.assertIn("must be a new file in an existing directory", errors.getvalue())
        self.assertEqual(existing.read_text(encoding="utf-8"), "kept")


class ProfilePeakTests(TempDirCase):
    def setUp(self) -> None:
        super().setUp()
        self.path = self.root / "peaks.csv"

    def test_csv_peaks_survive_a_byte_order_mark(self) -> None:
        for encoding in ("utf-8", "utf-8-sig"):
            for header in ("Effect,Peak frame", "effect,peak_frame"):
                with self.subTest(encoding=encoding, header=header):
                    self.path.write_text(f"{header}\nAshCloud,409\n", encoding=encoding)
                    self.assertEqual(cov.load_peak_frames_from_profile(self.path), {"AshCloud": (408, 409)})

    def test_csv_without_the_peak_columns_is_rejected(self) -> None:
        for text in ("", "Effect,Peak ms\nAshCloud,55\n", "Name,Peak frame\nAshCloud,409\n"):
            with self.subTest(text=text):
                self.path.write_text(text, encoding="utf-8")
                with self.assertRaisesRegex(ValueError, "peaks.csv: expected Effect and Peak frame"):
                    cov.load_peak_frames_from_profile(self.path)

    def test_malformed_unknown_and_repeated_csv_rows_are_rejected(self) -> None:
        roster = ("AshCloud", "ForkFest")
        for row, message in (("AshCloud,409.0", "AshCloud: peak frame '409.0' is not an integer"),
                             ("AshClowd,409", "AshClowd is not in the playlist"),
                             ("ForkFest,90", "ForkFest has more than one peak frame")):
            with self.subTest(row=row):
                self.path.write_text(f"Effect,Peak frame\nForkFest,498\n{row}\n", encoding="utf-8")
                with self.assertRaisesRegex(ValueError, f"peaks.csv: {message}"):
                    cov.load_peak_frames_from_profile(self.path, roster=roster)

    def test_csv_rows_without_a_live_peak_are_skipped(self) -> None:
        for row in ("AshCloud,", ",409", "AshCloud,1", "ForkFest,1"):
            with self.subTest(row=row):
                self.path.write_text(f"Effect,Peak frame\nForkFest,498\n{row}\n", encoding="utf-8")
                self.assertEqual(cov.load_peak_frames_from_profile(self.path), {"ForkFest": (497, 498)})

    def test_load_peak_frames_from_profile_csv_and_log(self) -> None:
        tmp = self.path.parent
        csv_path = tmp / "p.csv"
        csv_path.write_text("Effect,Peak frame\nAshCloud,409\nInvolution,2\n", encoding="utf-8")
        from_csv = cov.load_peak_frames_from_profile(csv_path)
        self.assertEqual(from_csv["AshCloud"], (408, 409))
        self.assertEqual(from_csv["Involution"], (2,))

        sweep_dir = tmp / "sweep"
        sweep_dir.mkdir()
        log_path = sweep_dir / "full-sweep-com3.log"
        log_path.write_text(
            "build idx=0 build=7500 window=7500 budget=62500 margin=55000 us\n"
            "ft 41000 10\n"
            "ft 55000 498\n"
            "ft 43000 499\n",
            encoding="utf-8",
        )
        for path in (log_path, sweep_dir):
            peaks = cov.load_peak_frames_from_profile(path, roster=("ForkFest", "AshCloud"))
            self.assertEqual(peaks, {"ForkFest": (497, 498)})

    def test_serial_logs_that_do_not_fit_the_playlist_are_rejected(self) -> None:
        log = self.root / "p.log"
        roster = ("ForkFest", "AshCloud")
        selected = "profile selected index=0 segment=0 role=standalone rows=2 rpm=480\n"
        build = "build idx=1 build=7500 window=7500 budget=62500 margin=55000 us\n"
        log.write_text(selected + build + "ft 55000 498\n", encoding="utf-8")
        self.assertEqual(cov.load_peak_frames_from_profile(log, roster=roster), {"AshCloud": (497, 498)})
        for text, message in (
            (selected.replace("rows=2", "rows=3") + build + "ft 55000 498\n", "3 playlist rows, expected 2"),
            (selected.replace("rows=2", "rows=") + build + "ft 55000 498\n", "malformed selection"),
            (build.replace("idx=1", "idx=2") + "ft 55000 498\n", "names no effect"),
            (build + "ft 55000 49\ufffd8\n", "malformed or misplaced draw"),
            ("ft 55000 498\n" + build, "malformed or misplaced draw"),
            ("profile screening through=9\n" + selected + build + "ft 55000 9\n", "screening data"),
        ):
            with self.subTest(message=message):
                log.write_text(text, encoding="utf-8")
                with self.assertRaisesRegex(ValueError, f"p.log: .*{message}"):
                    cov.load_peak_frames_from_profile(log, roster=roster)


class PlanTests(unittest.TestCase):
    workload = ls.SearchWorkload("w_fork", "ForkFest")

    def test_adaptive_binding_peak_requests_original_neighbors_before_contender_neighbors(self):
        times = {"99": 51000, "100": 56000, "101": 52500, "109": 54000,
                 "110": 55500, "111": 53000, "120": 56000, "121": 55000}
        context = {"timings": times, "certified": [100, 120, 121]}
        requested, missing = cov.plan(
            {"w_fork": context}, [self.workload], {"trial": {"w_fork": 55000}}, 0, "headroom_value",
        )
        self.assertFalse(missing)
        self.assertEqual(list(requested["w_fork"]), [110, 99, 101, 109, 111])
        self.assertEqual(requested["w_fork"][110], "binding")
        self.assertEqual(requested["w_fork"][101], "neighbor")

    def test_adaptive_successive_maxima_neighbors_and_anchor_retention(self) -> None:
        wl = self.workload
        times = {"2": 56000, "3": 55174, "4": 55000, "5": 55174, "6": 55200}
        context = {"timings": times, "certified": [2]}
        for expected in (55200, 55174, 55000):
            self.assertEqual(cov.untraced_peak(times, context["certified"]), expected)
            requested, missing = cov.plan(
                {"w_fork": context}, [wl], {"pilot": {"w_fork": expected}}, 0, "headroom_value",
            )
            self.assertFalse(missing)
            ties = [frame for frame, reason in requested["w_fork"].items() if reason == "binding"]
            if expected == 55174:
                self.assertEqual(ties, [3, 5])
                self.assertEqual(requested["w_fork"][4], "neighbor")
            context["certified"].extend(ties)
        self.assertIsNone(cov.untraced_peak(times, context["certified"]))

    def test_untraced_peak_within_the_control_allowance_is_requested(self):
        for untraced, expected in ((58900, {"w_fork": {3: "within_band"}}), (58800, {})):
            with self.subTest(untraced=untraced):
                context = {"timings": {"2": 59000, "3": untraced}, "certified": [2]}
                self.assertEqual(cov.plan({"w_fork": context}, [self.workload], {}, 0, "headroom_value"),
                                 (expected, []))

    def test_terminal_frame_of_a_warm_predecessor_is_requested(self):
        contexts = {
            "w_fork": {"timings": {"2": 50000, "3": 40000, "9": 30000}, "certified": [2, 3]},
            "w_ash": {"timings": {"2": 50000}, "certified": [2], "warm_predecessor_id": "w_fork"},
        }
        workloads = [self.workload, ls.SearchWorkload("w_ash", "AshCloud")]
        self.assertEqual(cov.plan(contexts, workloads, {}, 0, "headroom_value"),
                         ({"w_fork": {9: "warm_predecessor"}}, []))


class ReplayPeakTests(unittest.TestCase):
    def test_each_placement_starts_from_its_own_predecessor_lines(self):
        line, base = hl.CACHE_LINE_BYTES, 0x60010000
        reference = {name: (base + i * line, line) for i, name in enumerate("abc")}
        a, b, c = (lr.ByteRun(name, 0, line, 1, reference[name][0]) for name in "abc")
        first = make_trace("w_fork", (b, c), anchor_us=50_000)
        terminal = replace(first.windows[0], frame=3, runs=(a, b, c))
        workloads = [
            ls.SearchWorkload("w_fork", "ForkFest", trace=replace(first, windows=(*first.windows, terminal))),
            ls.SearchWorkload("w_ash", "AshCloud", trace=make_trace("w_ash", (a,), anchor_us=52_000)),
        ]
        contexts = {
            "w_fork": {"timings": {"2": 50_000, "3": 50_000}},
            "w_ash": {"timings": {"2": 52_000}, "warm_predecessor_id": "w_fork"},
        }
        way = hl.CACHE_WAY_BYTES
        placements = {
            "reference": reference,
            "moved": reference | {"a": (base + 8 * line, line)},
            "evicted": reference | {"b": (base + way, line), "c": (base + 2 * way, line)},
        }
        model = cost_model(sequential_refill_cost_us=(1, 1), nonsequential_refill_cost_us=(1, 1))
        peaks = cov.replay_peaks(workloads, contexts, placements, model)
        self.assertEqual({name: peak["w_ash"] for name, peak in peaks.items()}, {
            "reference": 52_000, "moved": 52_000, "evicted": 52_000 + model.upper_refill_cost_us(),
        })


class PhaseScheduleTests(TempDirCase):
    def test_preset_schedule_handles_timed_departures_snaps_and_shape_markers(self):
        self.assertEqual(cov.estimate_phases("Knotwork", 11, [(4, 2), (5, 0)]), [
            cov.Phase(0, "dwell", 2, 3), cov.Phase(1, "transition", 4, 5),
            cov.Phase(1, "dwell", 6, 9), cov.Phase(0, "dwell", 10, 11),
        ])
        self.assertEqual(cov.estimate_phases("DreamBalls", 6, [(3, 0), (3, 0)]), [
            cov.Phase(0, "dwell", 2, 3), cov.Phase(1, "dwell", 4, 6),
        ])
        self.assertEqual(cov.estimate_phases("IslamicStars", 7, [(4, 0), (4, 0)], [2, 6]), [
            cov.Phase(0, "shape", 2, 5), cov.Phase(1, "shape", 6, 7),
        ])
        with self.assertRaisesRegex(ValueError, "spawn marker"):
            cov.estimate_phases("IslamicStars", 7, [(4, 0), (4, 0)], [2])

    def test_preset_and_time_guards_preserve_target_predecessor_and_counterexamples(self):
        times = {str(i): t for i, t in enumerate([40, 42, 13, 34, 33, 22, 10, 16, 50, 25], 2)}
        phases = [
            cov.Phase(0, "dwell", 2, 4), cov.Phase(1, "transition", 5, 6),
            cov.Phase(1, "dwell", 7, 8), cov.Phase(0, "dwell", 9, 11),
        ]
        self.assertEqual(cov.required_frames(times, phases, 2, [4, 7, 10]), [
            (10, "target"), (9, "target_predecessor"), (4, "measured_regression"),
            (7, "measured_regression"), (5, "transition:1"), (3, "interval_peak"),
        ])
        selected = cov.phase_peaks({int(k): v for k, v in times.items()}, phases, 0)
        self.assertEqual(selected, {10: "dwell:0", 5: "transition:1", 7: "dwell:1"})
        self.assertEqual(cov.phase_peaks({2: 6, 3: 5, 4: 5, 5: 4}, [], 2), {
            2: "interval_peak", 4: "interval_peak",
        })
        with self.assertRaisesRegex(ValueError, "live timeline"):
            cov.required_frames(times, phases[:-1], 2, [])
        with self.assertRaisesRegex(ValueError, "failure frame"):
            cov.required_frames(times, phases, 2, [1])

    def test_preset_schedule_and_failure_report_reject_mismatch_or_corruption(self):
        path = self.root / "phases.csv"
        path.write_text(
            "effect,preset_index,phase,first,last,baseline_hex\n"
            "ShapeShifter,0,dwell,2,5,abc\nShapeShifter,1,transition,7,9,abc\n",
            encoding="utf-8",
        )
        with self.assertRaisesRegex(ValueError, "noncontiguous"):
            cov.read_phases(path, "abc")
        with self.assertRaisesRegex(ValueError, "baseline image"):
            cov.read_phases(path, "def")
        path = self.root / "report.json"
        report = {"baseline_hex": "abc", "retrace_frames": {"ForkFest": [2]}}
        report["report_sha256"] = lr.record_digest(report)
        path.write_text(json.dumps(report))
        with self.assertRaisesRegex(ValueError, "baseline image"):
            cov.read_failures(path, "def")
        report["retrace_frames"]["ForkFest"].append(7)
        path.write_text(json.dumps(report))
        with self.assertRaisesRegex(ValueError, "intact report"):
            cov.read_failures(path, "abc")


if __name__ == "__main__":
    unittest.main()
