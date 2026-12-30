# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Receipt, fidelity and qualification boundaries for early-exit captures."""

import io
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from hot_layout import LayoutError
import layout_capture
import layout_screen
import qualify_phantasm as qualify
from git_test_env import isolated_env


class LayoutScreenTests(unittest.TestCase):
    roster = ["A", "B"]

    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.full = self.capture("full", full=True)
        self.screen = self.capture("screen")

    def capture(self, name, *, full=False, image="control", serial=1, times=(11000, 12000),
                through=3, extra="", elapsed=True):
        path = self.root / (name + ".log")
        archive = self.root / (name + "_image")
        archive.mkdir(exist_ok=True)
        for ext in qualify.ARTIFACTS:
            (archive / f"firmware.{ext}").write_bytes((image + ext).encode())
        firmware = qualify.digest(archive / "firmware.hex")
        source = "a" * 40
        body = "" if full else f"profile screening through={through}\n"
        body += ("profile selected index=0 segment=0 role=standalone rows=2 rpm=480\n"
                 "build idx=0 build=10 window=20 budget=100 margin=80 us\n")
        body += "".join(f"ft {t} {i}\n" for i, t in enumerate(times, 2)) + extra
        if full:
            body += f"ft 20000 {len(times) + 2}\nbuild idx=1 build=20 window=20 budget=100 margin=80 us\n"
        path.write_text(body + f"profile provenance: source_sha={source}\n"
                        f"profile provenance: phantasm_hex_sha256={firmware}\n"
                        "profile provenance: port=COM4\n", encoding="utf-8")
        elapsed_line = f"profile_one: elapsed_us={12000000 if full else 2000000}\n" if elapsed else ""
        path.with_suffix(".run.log").write_text(
            f"Phantasm firmware {firmware} from {source}\ndevice: COM4 serial={serial} location=usb\n"
            f"firmware: firmware.hex sha256={firmware}\n{body}"
            f"profile_capture: wrote {path.name} ({len(body.splitlines())} lines)\n{elapsed_line}",
            encoding="utf-8")
        return path

    def compare(self, **kwargs):
        return layout_screen.compare(self.full, self.screen, self.roster, **kwargs)

    def test_empty_playlist_is_a_tooling_error(self):
        command = ["layout_screen", "--continuous", str(self.full), "--screen", str(self.screen)]
        with (patch.object(sys, "argv", command),
              patch.object(layout_screen, "phantasm_playlist", side_effect=LayoutError("no show rows")),
              patch.object(sys, "stderr", new_callable=io.StringIO) as errors,
              self.assertRaises(SystemExit) as raised):
            layout_screen.main()
        self.assertEqual(raised.exception.code, 2)
        self.assertIn("no show rows", errors.getvalue())

    def test_gain_uses_the_targeted_frame_and_keeps_the_unobserved_tail_explicit(self):
        trial = self.capture("trial", image="new", times=(11600, 11400))
        report = self.compare(candidate=trial)
        self.assertTrue(report["screening_only"])
        self.assertTrue(report["calibrated"])
        self.assertTrue(report["met_speed_target"])
        self.assertEqual(report["wall_speedup"], 6)
        self.assertEqual(report["unobserved_frames"], 1)
        self.assertEqual(report["targets"], [dict(frame=3, old_us=12000, new_us=11400, delta_us=-600)])

    def test_failed_fidelity_suppresses_all_predictions(self):
        self.capture("screen", times=(11101, 12000))
        report = self.compare(candidate=self.root / "missing.log")
        self.assertFalse(report["calibrated"])
        self.assertEqual(report["p95_abs_error_us"], 101)
        self.assertNotIn("targets", report)

    def test_worst_target_matters_even_if_p95_is_perfect(self):
        self.full = self.capture("full", full=True, times=[10000] * 20)
        self.capture("screen", times=[10000] * 19 + [10101], through=21)
        report = self.compare()
        self.assertEqual(report["p95_abs_error_us"], 0)
        self.assertFalse(report["calibrated"])

    def test_no_speed_claim_without_wall_receipt(self):
        self.capture("screen", elapsed=False)
        self.assertIsNone(self.compare()["wall_speedup"])
        self.assertFalse(self.compare()["met_speed_target"])

    def test_plan_preserves_late_targets_and_counts_fixed_overhead(self):
        plan = layout_screen.plan(self.full, self.roster)
        self.assertIsNone(plan["through"])
        self.assertEqual(plan["estimated_speedup"], 1)
        self.assertIsNone(plan["last_frame_at_goal"])
        self.assertEqual(plan["outside_budget"], [4])
        long_run = self.capture("long", full=True, times=[12000] * 179)
        plan = layout_screen.plan(long_run, self.roster, targets=[10, 100])
        self.assertEqual(plan["last_frame_at_goal"], 27)
        self.assertEqual(plan["within_budget"], [10])
        self.assertEqual(plan["outside_budget"], [100])
        self.assertEqual(plan["through"], 100)
        self.assertLess(plan["estimated_speedup"], 5)

    def test_plan_includes_every_frame_tied_for_peak(self):
        times = [12000] * 179
        times[8] = times[98] = 21000
        plan = layout_screen.plan(self.capture("tied", full=True, times=times), self.roster)
        self.assertEqual(plan["within_budget"], [10])
        self.assertEqual(plan["outside_budget"], [100])
        self.assertEqual(plan["through"], 100)

    def test_wrapper_rejects_incompatible_modes_before_upload(self):
        for args in (["--screen-through", "1"], ["--screen-through", "10", "--slots", "2"],
                     ["--screen-through", "10", "--synchronized"], ["--screen-through", "10"]):
            with self.subTest(args=args):
                run = subprocess.run(["bash", "tools/profile_one.sh", "--dry-run", *args, "Knotwork"],
                                     cwd=layout_screen.ROOT, capture_output=True, text=True,
                                     env=isolated_env(), timeout=20)
                if args == ["--screen-through", "10"]:
                    self.assertEqual(run.returncode, 0, run.stderr)
                    self.assertIn("screen-through=10", run.stdout)
                else:
                    self.assertEqual(run.returncode, 2)

    def test_wrapper_reports_missing_option_values(self):
        for args in (["--slots"], ["--segment"], ["--screen-through"], ["--segment", "", "Knotwork"]):
            with self.subTest(args=args):
                run = subprocess.run(["bash", "tools/profile_one.sh", "--dry-run", *args],
                                     cwd=layout_screen.ROOT, capture_output=True, text=True,
                                     env=isolated_env(), timeout=20)
                self.assertEqual(run.returncode, 2, run.stderr)
                self.assertIn("usage:", run.stderr)

    def test_rejects_wrong_board_image_frame_and_dma_errors(self):
        for kw in (dict(serial=2), dict(image="wrong"), dict(through=4),
                   dict(extra="ft 21000 3\n"), dict(extra="overrun 1\n"), dict(times=(70000, 1000))):
            with self.subTest(kw=kw), self.assertRaises(ValueError):
                self.capture("screen", **kw)
                self.compare()

    def test_rejects_unmeasured_frame_wrong_candidate_and_forged_upload(self):
        with self.assertRaisesRegex(ValueError, "outside measured"):
            self.compare(targets=[4])
        with self.assertRaisesRegex(ValueError, "repeats control"):
            self.compare(candidate=self.screen)
        with self.assertRaisesRegex(ValueError, "calibrated board"):
            self.compare(candidate=self.capture("trial", serial=2, image="new"))
        (self.root / "screen_image/firmware.hex").write_bytes(b"changed")
        with self.assertRaisesRegex(ValueError, "firmware differs"):
            self.compare()

    def test_hand_added_handoff_cannot_turn_screen_into_qualification(self):
        self.capture("screen", extra="build idx=1 build=20 window=20 budget=100 margin=80 us\n")
        with self.assertRaisesRegex(ValueError, "screening data"):
            qualify.inspect_log(self.screen, self.roster, "a" * 64)
        with self.assertRaisesRegex(ValueError, "screening data"):
            layout_capture.parse_hardware_capture(self.screen, self.roster)


if __name__ == "__main__":
    unittest.main()
