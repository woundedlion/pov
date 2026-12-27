# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Three-control interval qualification, baseline ledger, and fresh acceptance tests."""

from __future__ import annotations

from dataclasses import replace
import hashlib
import json
from pathlib import Path
import re
import shutil
import sys
import unittest
from unittest.mock import patch

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
from device_lock_guard import guard  # noqa: E402
from fixtures import TempDirCase, make_frames, make_run, make_slot, write_capture, write_sweep_dir  # noqa: E402
import hot_layout as hl  # noqa: E402
from layout_audit import compare as compare_manifests  # noqa: E402
import layout_calibration as lc  # noqa: E402
import layout_qualify as lq  # noqa: E402
import qualify_phantasm as qp  # noqa: E402


class CaptureParsingAndIntervalTests(TempDirCase):
    def test_capture_ledger_holds_the_guard_from_load_through_replace(self) -> None:
        path = self.root / "state" / "ledger.json"

        def guarded(operation):
            def check(target, *args):
                with self.assertRaises(BlockingIOError), guard(target, wait=False):
                    pass
                return operation(target, *args)
            return check

        ledger = lq.CaptureLedger()
        ledger.capture_names.add("tuning")
        with (
            patch.object(lq.CaptureLedger, "load", guarded(lq.CaptureLedger.load)),
            patch.object(lq.lc, "write_json_atomic", guarded(lq.lc.write_json_atomic)),
        ):
            ledger.save(path)
        self.assertEqual(lq.CaptureLedger.load(path).capture_names, {"tuning"})

    def test_raw_payload_digest_ignores_crlf_and_provenance_edits(self) -> None:
        payload = (
            "profile selected index=0 segment=0 role=standalone rows=2 rpm=480\n"
            "build idx=0 build=50 window=50 budget=100 margin=50 us\n"
            "ft 45000 2\n"
            "build idx=1 build=30 window=40 budget=100 margin=60 us\n"
        )
        first = write_capture(self.root / "first.log", payload, port="COM3", with_receipt=False)
        second = write_capture(
            self.root / "copied.log",
            payload,
            port="COM4",
            with_receipt=False,
            crlf=True,
            extra_provenance="profile provenance: note=renamed\n",
        )
        self.assertNotEqual(qp.digest(first), qp.digest(second))
        self.assertEqual(
            lq.raw_payload_digest(first.read_text(encoding="utf-8")),
            lq.raw_payload_digest(second.read_text(encoding="utf-8")),
        )

    def test_parse_hardware_capture_tracks_boot_and_contiguous_predecessors(self) -> None:
        roster = ["Knotwork", "ForkFest", "AshCloud"]
        payload = (
            "profile selected index=1 segment=0 role=standalone rows=3 rpm=480\n"
            "build idx=1 build=400 window=450 budget=1000 margin=550 us\n"
            "ft 51000 2\n"
            "ft 52000 3\n"
            "build idx=2 build=300 window=350 budget=1000 margin=650 us\n"
            "ft 49000 2\n"
            "ft 63000 3\n"
            "build idx=0 build=200 window=250 budget=1000 margin=750 us\n"
            "ft 41000 2\n"
            "build idx=1 build=100 window=150 budget=1000 margin=850 us\n"
        )
        path = write_capture(self.root / "sweep.log", payload, serial="TEENSY-A")
        run = lq.parse_hardware_capture(path, roster, seed=7, run_order=3)
        self.assertEqual(run.board_serial, "TEENSY-A")
        self.assertEqual(run.port, "COM3")
        self.assertEqual(run.seed, 7)
        self.assertEqual(run.run_order, 3)
        self.assertIsNotNone(run.receipt_sha256)
        self.assertEqual(
            [(slot.slot_index, slot.effect, slot.observed_predecessor, slot.spills) for slot in run.slots],
            [
                (1, "ForkFest", "boot", 0),
                (2, "AshCloud", "ForkFest", 1),
                (0, "Knotwork", "AshCloud", 0),
            ],
        )

    def test_parse_hardware_capture_rejects_missing_closing_row_or_frame_gap(self) -> None:
        unclosed = (
            "profile selected index=0 segment=0 role=standalone rows=2 rpm=480\n"
            "build idx=0 build=50 window=50 budget=100 margin=50 us\n"
            "ft 45000 2\n"
        )
        partial = unclosed + (
            "build idx=1 build=30 window=40 budget=100 margin=60 us\n"
            "ft 63000 2\n"
        )
        gapped = (
            "profile selected index=0 segment=0 role=standalone rows=2 rpm=480\n"
            "build idx=0 build=50 window=50 budget=100 margin=50 us\n"
            "ft 45000 2\n"
            "ft 45500 4\n"
            "build idx=1 build=30 window=40 budget=100 margin=60 us\n"
        )
        bad_unclosed = write_capture(self.root / "unclosed.log", unclosed, with_receipt=False)
        bad_partial = write_capture(self.root / "partial.log", partial, with_receipt=False)
        bad_gapped = write_capture(self.root / "gapped.log", gapped, with_receipt=False)
        with self.assertRaisesRegex(ValueError, "no completed show slots"):
            lq.parse_hardware_capture(bad_unclosed, ["A", "B"])
        with self.assertRaisesRegex(ValueError, "incomplete closing row"):
            lq.parse_hardware_capture(bad_partial, ["A", "B"])
        with self.assertRaisesRegex(ValueError, "missing live frame"):
            lq.parse_hardware_capture(bad_gapped, ["A", "B"])

    def test_stored_runs_must_state_overruns(self) -> None:
        run = make_run([make_slot()])
        self.assertEqual(lq.HardwareRun.from_dict(run.to_dict()), run)
        for record in (run, run.slots[0]):
            stored = record.to_dict()
            del stored["dma_overruns"]
            with self.subTest(record=type(record).__name__), self.assertRaises(KeyError):
                type(record).from_dict(stored)

    def test_slice_interval_finds_peak_and_rejects_truncated_slot(self) -> None:
        slot = make_slot("ForkFest", 0, "boot", end_frame=101, default_us=40_000, overrides={90: 58_500})
        obs = lq.slice_interval(slot, (2, 101))
        self.assertEqual(obs.frame_count, 100)
        self.assertEqual(obs.peak_us, 58_500)
        with self.assertRaisesRegex(ValueError, "slot ended at frame 101"):
            lq.slice_interval(slot, (50, 120))


class ThreeControlAndBaselineLedgerTests(unittest.TestCase):
    def make_policy(
        self,
        workloads: list[lq.ProtectedWorkload],
        allowances_us: dict[tuple[str, str], int],
        target_min_gains_us: dict[str, int],
        *,
        repeat_count: int = 1,
    ) -> lq.EvaluationPolicy:
        return lq.EvaluationPolicy(
            policy_id="phantasm-v1",
            workloads=tuple(workloads),
            allowances_us=allowances_us,
            target_min_gains_us=target_min_gains_us,
            repeat_count=repeat_count,
        )

    def test_masked_second_interval_regression_is_caught_despite_lower_slot_peak(self) -> None:
        full_slot = lq.ProtectedWorkload("forkfest_slot", "ForkFest", 0, "boot", frame_range=(2, None))
        phase_two = lq.ProtectedWorkload("forkfest_late", "ForkFest", 0, "boot", frame_range=(501, 900))
        target = lq.ProtectedWorkload("knotwork_slot", "Knotwork", 1, "ForkFest", frame_range=(2, None))
        policy = self.make_policy(
            [full_slot, phase_two, target],
            allowances_us={
                ("forkfest_slot", "*"): 250,
                ("forkfest_late", "*"): 500,
                ("knotwork_slot", "*"): 200,
            },
            target_min_gains_us={"knotwork_slot": 1_000},
        )

        ctrl_forkfest = make_slot(
            "ForkFest",
            0,
            "boot",
            end_frame=900,
            default_us=45_000,
            overrides={120: 59_000, 610: 50_000},
        )
        ctrl_knotwork = make_slot("Knotwork", 1, "ForkFest", end_frame=50, default_us=54_000)
        ctrl_run = make_run([ctrl_forkfest, ctrl_knotwork], hex_char="1")

        cand_forkfest = make_slot(
            "ForkFest",
            0,
            "boot",
            end_frame=900,
            default_us=45_000,
            overrides={120: 59_000, 775: 57_000},
        )
        cand_knotwork = make_slot("Knotwork", 1, "ForkFest", end_frame=50, default_us=52_000)
        cand_run = make_run([cand_forkfest, cand_knotwork], hex_char="2")

        controls = {name: [ctrl_run] for name in lq.REQUIRED_CONTROLS}
        report = lq.evaluate_candidate_against_controls(policy, [cand_run], controls)

        self.assertTrue(report.absolute_limits_passed)
        self.assertEqual(report.controls["reference"]["forkfest_slot"].max_delta_us, 0)
        self.assertEqual(report.controls["reference"]["forkfest_late"].max_delta_us, 7_000)
        self.assertFalse(report.passed)
        self.assertFalse(report.recommend)
        self.assertEqual(
            {(v.workload_id, v.control_name, v.max_delta_us) for v in report.allowance_violations},
            {
                ("forkfest_late", "reference", 7_000),
                ("forkfest_late", "last_qualified", 7_000),
                ("forkfest_late", "fixed_baseline", 7_000),
            },
        )

    def test_unmatched_subgroup_stays_pending_when_parent_slot_passes(self) -> None:
        parent = lq.ProtectedWorkload("ash_slot", "AshCloud", 0, "boot", frame_range=(2, None))
        seeded_sub = lq.ProtectedWorkload("ash_seed99", "AshCloud", 0, "boot", seed=99, frame_range=(10, 20))
        policy = self.make_policy(
            [parent, seeded_sub],
            allowances_us={("ash_slot", "*"): 200, ("ash_seed99", "*"): 200},
            target_min_gains_us={"ash_slot": 500},
        )
        ctrl_run = make_run([make_slot("AshCloud", 0, "boot", end_frame=30, default_us=52_000)], hex_char="1", seed=1)
        cand_run = make_run([make_slot("AshCloud", 0, "boot", end_frame=30, default_us=51_000)], hex_char="2", seed=1)
        report = lq.evaluate_candidate_against_controls(
            policy,
            [cand_run],
            {name: [ctrl_run] for name in lq.REQUIRED_CONTROLS},
        )
        self.assertTrue(report.controls["reference"]["ash_slot"].within_allowance)
        self.assertEqual(report.pending_subgroups, ("ash_seed99",))
        self.assertIn("ash_seed99", report.unverified_workloads)
        self.assertFalse(report.passed)
        self.assertFalse(report.recommend)

    def test_successive_150us_losses_blocked_on_second_step_by_fixed_baseline(self) -> None:
        guarded = lq.ProtectedWorkload("ash_slot", "AshCloud", 0, "boot")
        target = lq.ProtectedWorkload("fork_slot", "ForkFest", 1, "AshCloud")
        policy = self.make_policy(
            [guarded, target],
            allowances_us={("ash_slot", "*"): 200, ("fork_slot", "*"): 200},
            target_min_gains_us={"fork_slot": 500},
        )

        initial_run = make_run(
            [
                make_slot("AshCloud", 0, "boot", default_us=50_000),
                make_slot("ForkFest", 1, "AshCloud", default_us=56_000),
            ],
            hex_char="0",
        )
        ledger = lq.BaselineLedger()
        for workload in policy.workloads:
            ledger.record_initial_acceptance(lq.BaselineEntry.from_runs(workload, [initial_run]))
        last_qualified = initial_run

        outcomes: list[bool] = []
        current_fork_us = 56_000
        for step in range(1, 11):
            ash_us = 50_000 + 150 * step
            next_fork_us = current_fork_us - 600
            ref_run = make_run(
                [
                    make_slot("AshCloud", 0, "boot", default_us=ash_us - 150),
                    make_slot("ForkFest", 1, "AshCloud", default_us=current_fork_us),
                ],
                hex_char="a",
            )
            cand_run = make_run(
                [
                    make_slot("AshCloud", 0, "boot", default_us=ash_us),
                    make_slot("ForkFest", 1, "AshCloud", default_us=next_fork_us),
                ],
                hex_char=f"{step:x}",
            )
            report = lq.evaluate_candidate_against_controls(
                policy,
                [cand_run],
                {
                    "reference": [ref_run],
                    "last_qualified": [last_qualified],
                    "fixed_baseline": ledger.fixed_baseline_runs(),
                },
            )
            outcomes.append(report.recommend)
            if report.recommend:
                last_qualified = cand_run
                current_fork_us = next_fork_us
            else:
                self.assertEqual(report.controls["last_qualified"]["ash_slot"].max_delta_us, 150 * (step - 1))
                self.assertTrue(
                    step > 2 or report.controls["last_qualified"]["ash_slot"].within_allowance
                )
                self.assertEqual(report.controls["fixed_baseline"]["ash_slot"].max_delta_us, 150 * step)
                self.assertFalse(report.controls["fixed_baseline"]["ash_slot"].within_allowance)

        self.assertEqual(outcomes, [True] + [False] * 9)

    def test_initial_acceptance_cannot_overwrite_a_fixed_baseline(self) -> None:
        workload = lq.ProtectedWorkload("fork", "ForkFest", 0, "boot")
        ledger = lq.BaselineLedger()
        first = lq.BaselineEntry.from_runs(workload, [make_run([make_slot()], hex_char="1")])
        second = lq.BaselineEntry.from_runs(workload, [make_run([make_slot()], hex_char="2")])
        ledger.record_initial_acceptance(first)
        with self.assertRaisesRegex(ValueError, "fixed baseline already exists"):
            ledger.record_initial_acceptance(second)
        self.assertIs(ledger.fixed_baseline["fork"], first)

    def test_new_effect_cannot_inherit_another_slots_baseline(self) -> None:
        existing_run = make_run([make_slot("ForkFest", 0, "boot", default_us=49_000)], hex_char="1")
        with self.assertRaisesRegex(ValueError, "cannot inherit baseline"):
            lq.BaselineEntry(
                workload_id="w_new",
                effect="StarBurst",
                slot_index=1,
                hex_sha256="1" * 64,
                source_commit="a" * 40,
                runs=(existing_run,),
            )

    def test_workloads_and_baselines_reject_a_blank_identity(self) -> None:
        workload = {"workload_id": "w", "effect": "ForkFest", "slot_index": 0}
        baseline = {"hex_sha256": "1" * 64, "source_commit": "a" * 40,
                    "runs": (make_run([make_slot("ForkFest")], hex_char="1"),)}
        lq.BaselineEntry(**workload, **baseline)
        for change in ({"workload_id": " "}, {"effect": " "}):
            for build, rest in ((lq.ProtectedWorkload, {"required_predecessor": "boot"}),
                                (lq.BaselineEntry, baseline)):
                with self.subTest(change=change, build=build.__name__), self.assertRaisesRegex(ValueError, "empty "):
                    build(**{**workload, **change, **rest})

    def test_boot_sweep_half_leaves_warm_predecessor_unverified_and_schedules_followup(self) -> None:
        roster = ["Knotwork", "ForkFest", "IslamicStars", "AshCloud"]
        w_boot = lq.ProtectedWorkload("knotwork_boot", "Knotwork", 0, "boot")
        w_warm = lq.ProtectedWorkload("islamic_from_forkfest", "IslamicStars", 2, "ForkFest")
        policy = self.make_policy(
            [w_boot, w_warm],
            allowances_us={("knotwork_boot", "*"): 200, ("islamic_from_forkfest", "*"): 200},
            target_min_gains_us={"knotwork_boot": 500},
        )

        ctrl_half1 = make_run(
            [
                make_slot("Knotwork", 0, "boot", default_us=53_000),
                make_slot("ForkFest", 1, "Knotwork", default_us=52_000),
            ],
            board_serial="B1",
            hex_char="1",
        )
        ctrl_half2_from_boot = make_run(
            [
                make_slot("IslamicStars", 2, "boot", default_us=50_000),
                make_slot("AshCloud", 3, "IslamicStars", default_us=49_000),
            ],
            board_serial="B2",
            hex_char="1",
        )
        cand_half1 = make_run(
            [
                make_slot("Knotwork", 0, "boot", default_us=52_000),
                make_slot("ForkFest", 1, "Knotwork", default_us=52_000),
            ],
            board_serial="B1",
            hex_char="2",
        )
        cand_half2_from_boot = make_run(
            [
                make_slot("IslamicStars", 2, "boot", default_us=50_000),
                make_slot("AshCloud", 3, "IslamicStars", default_us=49_000),
            ],
            board_serial="B2",
            hex_char="2",
        )

        candidates = [cand_half1, cand_half2_from_boot]
        controls = {name: [ctrl_half1, ctrl_half2_from_boot] for name in lq.REQUIRED_CONTROLS}
        report = lq.evaluate_candidate_against_controls(policy, candidates, controls, roster=roster)
        unscheduled = lq.evaluate_candidate_against_controls(policy, candidates, controls)
        self.assertEqual(unscheduled.missing_contexts, report.missing_contexts)
        self.assertEqual(unscheduled.scheduled_followups, ())
        self.assertFalse(report.passed)
        self.assertFalse(report.recommend)
        self.assertEqual(report.unverified_workloads, ("islamic_from_forkfest",))
        self.assertEqual(len(report.missing_contexts), 1)
        self.assertEqual(report.missing_contexts[0].observed_predecessors, ("boot",))
        self.assertEqual(report.missing_contexts[0].required_predecessor, "ForkFest")
        followup_ids = [task for task in report.scheduled_followups if task.workload_id == "islamic_from_forkfest"]
        self.assertEqual(len(followup_ids), 1)
        self.assertEqual(followup_ids[0].entry_slot_index, 1)
        self.assertEqual(followup_ids[0].required_predecessor, "ForkFest")

        ctrl_bridge = make_run(
            [
                make_slot("ForkFest", 1, "boot", default_us=52_000),
                make_slot("IslamicStars", 2, "ForkFest", default_us=50_000),
            ],
            board_serial="B2",
            hex_char="1",
        )
        cand_bridge = make_run(
            [
                make_slot("ForkFest", 1, "boot", default_us=52_000),
                make_slot("IslamicStars", 2, "ForkFest", default_us=50_100),
            ],
            board_serial="B2",
            hex_char="2",
        )
        resolved = lq.evaluate_candidate_against_controls(
            policy,
            [cand_half1, cand_half2_from_boot, cand_bridge],
            {name: [ctrl_half1, ctrl_half2_from_boot, ctrl_bridge] for name in lq.REQUIRED_CONTROLS},
            roster=roster,
        )
        self.assertTrue(resolved.passed)
        self.assertTrue(resolved.recommend)
        self.assertEqual(resolved.missing_contexts, ())

    def test_strict_60ms_peak_positive_dma_incomplete_slot_and_later_passing_repeat(self) -> None:
        workload = lq.ProtectedWorkload("w_fork", "ForkFest", 0, "boot", frame_range=(2, 20))
        policy = self.make_policy(
            [workload],
            allowances_us={("w_fork", "*"): 10_000},
            target_min_gains_us={"w_fork": 500},
        )
        ctrl = make_run([make_slot("ForkFest", 0, "boot", end_frame=20, default_us=59_500)], hex_char="1")
        controls = {name: [ctrl] for name in lq.REQUIRED_CONTROLS}

        at_60ms = make_run(
            [make_slot("ForkFest", 0, "boot", end_frame=20, default_us=55_000, overrides={10: 60_000})],
            hex_char="2",
        )
        self.assertEqual(at_60ms.slots[0].spills, 0)
        rep_60ms = lq.evaluate_candidate_against_controls(policy, [at_60ms], controls)
        self.assertFalse(rep_60ms.absolute_limits_passed)
        self.assertFalse(rep_60ms.recommend)

        dma_bad = make_run(
            [make_slot("ForkFest", 0, "boot", end_frame=20, default_us=55_000)],
            hex_char="2",
            dma_overruns=1,
        )
        rep_dma = lq.evaluate_candidate_against_controls(policy, [dma_bad], controls)
        self.assertFalse(rep_dma.absolute_limits_passed)
        self.assertFalse(rep_dma.recommend)

        def slot(**changes) -> lq.SlotCapture:
            return make_slot("ForkFest", 0, "boot", end_frame=20, default_us=55_000, **changes)

        clean = lq.evaluate_candidate_against_controls(policy, [make_run([slot()], hex_char="2")], controls)
        self.assertTrue(clean.passed)
        for name, run in (
            ("margin", make_run([slot(margin_us=0)], hex_char="2")),
            ("setup", make_run([slot(setup_us=0)], hex_char="2")),
            ("slot overruns", make_run([slot(dma_overruns=1)], hex_char="2")),
            ("no slots", make_run([], hex_char="2")),
            ("missing frame", make_run([replace(slot(), frames_by_number={2: 55_000, 4: 55_000})], hex_char="2")),
        ):
            with self.subTest(limit=name):
                report = lq.evaluate_candidate_against_controls(policy, [run], controls)
                self.assertFalse(report.absolute_limits_passed)
                if name == "setup":
                    self.assertIn("setup 0 us", report.limit_violations[0].reason)
        for changes in ({"rpm": 240}, {"mode": "synchronized"}):
            run = make_run([slot(**changes)], hex_char="2")
            same_context = make_run(
                [make_slot("ForkFest", 0, "boot", end_frame=20, default_us=59_500, **changes)], hex_char="1")
            for name, control in (("required", ctrl), ("candidate", same_context)):
                with self.subTest(context=changes, control=name):
                    report = lq.evaluate_candidate_against_controls(
                        policy, [run], {key: [control] for key in lq.REQUIRED_CONTROLS})
                    self.assertTrue(report.absolute_limits_passed)
                    self.assertFalse(report.passed)

        truncated = make_run([make_slot("ForkFest", 0, "boot", end_frame=12, default_us=55_000)], hex_char="2")
        rep_trunc = lq.evaluate_candidate_against_controls(policy, [truncated], controls)
        self.assertFalse(rep_trunc.absolute_limits_passed)
        self.assertFalse(rep_trunc.recommend)

        clean_repeat = make_run(
            [make_slot("ForkFest", 0, "boot", end_frame=20, default_us=55_000)],
            hex_char="2",
            run_order=2,
        )
        rep_retry = lq.evaluate_candidate_against_controls(
            policy,
            [replace(at_60ms, run_order=1), clean_repeat],
            {name: [ctrl, ctrl] for name in lq.REQUIRED_CONTROLS},
        )
        self.assertFalse(rep_retry.absolute_limits_passed)
        self.assertFalse(rep_retry.recommend)

    def test_alternating_repeat_order_target_min_gain_and_allowances(self) -> None:
        w_target = lq.ProtectedWorkload("w_target", "ForkFest", 0, "boot")
        w_other = lq.ProtectedWorkload("w_other", "AshCloud", 1, "ForkFest")
        policy = self.make_policy(
            [w_target, w_other],
            allowances_us={("w_target", "*"): 200, ("w_other", "*"): 100},
            target_min_gains_us={"w_target": 1_000},
            repeat_count=2,
        )

        def pair_run(fork_us: int, ash_us: int, hex_char: str, order: int) -> lq.HardwareRun:
            return make_run(
                [
                    make_slot("ForkFest", 0, "boot", default_us=fork_us),
                    make_slot("AshCloud", 1, "ForkFest", default_us=ash_us),
                ],
                hex_char=hex_char,
                run_order=order,
            )

        ledger = lq.BaselineLedger()
        initial = [pair_run(55_000, 50_000, "0", 0), pair_run(55_000, 50_000, "0", 0)]
        for workload in policy.workloads:
            ledger.record_initial_acceptance(lq.BaselineEntry.from_runs(workload, initial))
        fixed = ledger.fixed_baseline_runs()

        def controls(*orders: int):
            return {
                "reference": [pair_run(55_000, 50_000, "1", order) for order in orders],
                "last_qualified": fixed,
                "fixed_baseline": fixed,
            }

        non_alternating_report = lq.evaluate_candidate_against_controls(
            policy,
            [pair_run(53_500, 50_050, "2", 1), pair_run(53_600, 50_050, "2", 2)],
            controls(3, 4),
        )
        self.assertFalse(non_alternating_report.controls["reference"]["w_target"].order_alternated)
        self.assertIn(("w_target", "reference"), non_alternating_report.order_violations)
        self.assertFalse(non_alternating_report.recommend)

        for orders in ((1, 2), (0, 0)):
            with self.subTest(orders=orders):
                ambiguous = lq.evaluate_candidate_against_controls(
                    policy,
                    [pair_run(53_500, 50_050, "2", 1), pair_run(53_600, 50_050, "2", 2)],
                    controls(*orders),
                )
                self.assertIn(("w_target", "reference"), ambiguous.order_violations)
                self.assertFalse(ambiguous.recommend)

        alternating_report = lq.evaluate_candidate_against_controls(
            policy,
            [pair_run(53_500, 50_050, "2", 1), pair_run(53_600, 50_050, "2", 4)],
            controls(2, 3),
        )
        self.assertTrue(alternating_report.controls["reference"]["w_target"].order_alternated)
        self.assertTrue(alternating_report.recommend)
        self.assertEqual(set(alternating_report.controls.keys()), set(lq.REQUIRED_CONTROLS))

        single_pair = lq.evaluate_candidate_against_controls(
            replace(policy, repeat_count=1), [pair_run(53_500, 50_050, "2", 1)], controls(2),
        )
        self.assertIsNone(single_pair.controls["reference"]["w_target"].order_alternated)

        over_allowance = lq.evaluate_candidate_against_controls(
            policy,
            [pair_run(50_000, 50_150, "2", 1), pair_run(50_000, 50_150, "2", 4)],
            controls(2, 3),
        )
        self.assertFalse(over_allowance.recommend)
        self.assertTrue(any(v.workload_id == "w_other" for v in over_allowance.allowance_violations))

        weak_second_repeat = lq.evaluate_candidate_against_controls(
            policy,
            [pair_run(53_500, 50_000, "2", 1), pair_run(54_200, 50_000, "2", 4)],
            controls(2, 3),
        )
        self.assertFalse(weak_second_repeat.target_gains_met)
        self.assertFalse(weak_second_repeat.recommend)

    def test_one_capture_cannot_stand_for_two_repeats(self) -> None:
        workload = lq.ProtectedWorkload("w", "ForkFest", 0, "boot")
        policy = self.make_policy([workload], {("w", "*"): 200}, {"w": 1_000}, repeat_count=2)

        def capture(name: str, us: int, hex_char: str, order: int) -> lq.HardwareRun:
            run = make_run([make_slot(default_us=us)], hex_char=hex_char, run_order=order)
            return replace(run, log_sha256=f"log-{name}", raw_payload_sha256=f"payload-{name}")

        candidates = [capture("c1", 53_000, "2", 1), capture("c2", 53_000, "2", 4)]
        controls = [capture("r1", 55_000, "1", 2), capture("r2", 55_000, "1", 3)]
        table = {name: controls for name in lq.REQUIRED_CONTROLS}
        self.assertTrue(lq.evaluate_candidate_against_controls(policy, candidates, table).recommend)

        finalist = lq.ShortlistFinalist("c", "2" * 64, ("w",))
        for field in ("log_sha256", "raw_payload_sha256"):
            def copied(runs: list[lq.HardwareRun]) -> list[lq.HardwareRun]:
                return [runs[0], replace(runs[1], **{field: getattr(runs[0], field)})]

            for runs, control_runs in (
                (copied(candidates), table), (candidates, dict(table, fixed_baseline=copied(controls))),
            ):
                with self.subTest(field=field, candidate=runs is not candidates):
                    report = lq.evaluate_candidate_against_controls(policy, runs, control_runs)
                    self.assertFalse(report.recommend)
                    selection = lq.evaluate_device_shortlist(
                        policy, [finalist], control_runs=control_runs, capture_ledger=lq.CaptureLedger(),
                        candidate_runs_by_workload={("c", "w"): runs},
                        objective="max_min",
                    )
                    self.assertIsNone(selection.winner_id)
                    self.assertIn("repeated capture", selection.trials[0].drop_reason)

    def test_candidate_captures_cannot_serve_as_a_control(self) -> None:
        workload = lq.ProtectedWorkload("w", "ForkFest", 0, "boot")
        policy = self.make_policy([workload], {("w", "*"): 200}, {"w": 1_000})
        policy = replace(policy, require_placement_reference=False)
        for field in ("log_sha256", "raw_payload_sha256"):
            candidate = replace(make_run([make_slot(default_us=53_000)], hex_char="2"), **{field: "a"})
            control = replace(make_run([make_slot(default_us=55_000)], hex_char="1"), **{field: "b"})
            table = {name: [control] for name in lq.REQUIRED_CONTROLS}
            self.assertTrue(lq.evaluate_candidate_against_controls(policy, [candidate], table).recommend)
            for name in ("reference", "fixed_baseline"):
                with self.subTest(field=field, control=name):
                    report = lq.evaluate_candidate_against_controls(
                        policy, [candidate], table | {name: [candidate]})
                    self.assertFalse(report.recommend)
                    self.assertEqual(report.policy_issues, (f"repeated capture in candidate and {name} runs",))

    def test_one_capture_may_supply_fixed_baselines_for_several_workloads(self) -> None:
        workloads = [
            lq.ProtectedWorkload("w_fork", "ForkFest", 0, "boot"),
            lq.ProtectedWorkload("w_ash", "AshCloud", 1, "ForkFest"),
        ]
        policy = self.make_policy(workloads, {(w.workload_id, "*"): 200 for w in workloads}, {"w_fork": 500})
        slots = [make_slot(default_us=55_000), make_slot("AshCloud", 1, "ForkFest")]
        control = replace(make_run(slots, hex_char="1"), log_sha256="log", raw_payload_sha256="payload")
        ledger = lq.BaselineLedger()
        for workload in workloads:
            ledger.record_initial_acceptance(lq.BaselineEntry.from_runs(workload, [control]))
        table = {"reference": [control], "last_qualified": [control], "fixed_baseline": ledger.fixed_baseline_runs()}
        candidate = make_run([make_slot(default_us=53_000), slots[1]], hex_char="2")
        self.assertTrue(lq.evaluate_candidate_against_controls(policy, [candidate], table).recommend)

    def test_runs_of_one_role_from_two_images_block_recommendation(self) -> None:
        workloads = [
            lq.ProtectedWorkload("w_fork", "ForkFest", 0, "boot"),
            lq.ProtectedWorkload("w_ash", "AshCloud", 1, "ForkFest"),
        ]
        policy = self.make_policy(
            workloads, {(w.workload_id, "*"): 200 for w in workloads}, {"w_fork": 500}, repeat_count=2,
        )

        def pair(hex_chars: str, fork_us: int, orders: tuple[int, int]) -> list[lq.HardwareRun]:
            slots = [make_slot(default_us=fork_us), make_slot("AshCloud", 1, "ForkFest")]
            return [make_run(slots, hex_char=char, run_order=order)
                    for char, order in zip(hex_chars, orders, strict=True)]

        candidates, controls = pair("22", 53_000, (1, 4)), pair("11", 55_000, (2, 3))
        ledger = lq.BaselineLedger()
        for workload, runs in zip(workloads, (controls, pair("33", 55_000, (2, 3))), strict=True):
            ledger.record_initial_acceptance(lq.BaselineEntry.from_runs(workload, runs))
        table = {"reference": controls, "last_qualified": controls, "fixed_baseline": ledger.fixed_baseline_runs()}
        report = lq.evaluate_candidate_against_controls(policy, candidates, table)
        self.assertTrue(report.recommend, report)

        mixed = pair("13", 55_000, (2, 3))
        for runs, changes, issues in (
            (pair("24", 53_000, (1, 4)), {}, ("mixed candidate hex_sha256 digests across candidate_runs",)),
            (candidates, {"reference": mixed},
             tuple(f"mixed reference hex_sha256 digests for {w.workload_id}" for w in workloads)),
        ):
            with self.subTest(issues=issues):
                report = lq.evaluate_candidate_against_controls(policy, runs, table | changes)
                self.assertTrue(report.passed)
                self.assertFalse(report.recommend)
                self.assertEqual(report.policy_issues, issues)

    def test_missing_policy_allowance_or_non_positive_min_gain_blocks_recommendation(self) -> None:
        w1 = lq.ProtectedWorkload("w1", "ForkFest", 0, "boot")
        missing_allowance = lq.EvaluationPolicy(
            policy_id="incomplete",
            workloads=(w1,),
            allowances_us={("w1", "reference"): 100, ("w1", "last_qualified"): 100},
            target_min_gains_us={"w1": 500},
        )
        zero_gain = lq.EvaluationPolicy(
            policy_id="zero-gain",
            workloads=(w1,),
            allowances_us={("w1", "*"): 100},
            target_min_gains_us={"w1": 0},
        )
        ctrl = make_run([make_slot("ForkFest", 0, "boot", default_us=55_000)], hex_char="1")
        cand = make_run([make_slot("ForkFest", 0, "boot", default_us=53_000)], hex_char="2")
        controls = {name: [ctrl] for name in lq.REQUIRED_CONTROLS}

        rep_missing = lq.evaluate_candidate_against_controls(missing_allowance, [cand], controls)
        self.assertFalse(rep_missing.recommend)
        self.assertTrue(any("missing allowance" in msg for msg in rep_missing.policy_issues))

        rep_zero = lq.evaluate_candidate_against_controls(zero_gain, [cand], controls)
        self.assertFalse(rep_zero.recommend)
        self.assertFalse(rep_zero.target_gains_met)

    def test_allowance_for_an_undeclared_workload_blocks_recommendation(self) -> None:
        policy = self.make_policy(
            [lq.ProtectedWorkload("w_fork", "ForkFest", 0, "boot")],
            {("w_fork", "*"): 500, ("w_frok", "reference"): 100}, {"w_fork": 500},
        )
        control = make_run([make_slot(default_us=55_000)], hex_char="1")
        candidate = make_run([make_slot(default_us=53_000)], hex_char="2")
        controls = {name: [control] for name in lq.REQUIRED_CONTROLS}
        report = lq.evaluate_candidate_against_controls(policy, [candidate], controls)
        self.assertFalse(report.recommend)
        self.assertEqual(report.policy_issues, ("allowance workload w_frok is not declared",))

    def test_entry_slot_requires_the_predecessor_to_precede_the_workload(self) -> None:
        roster = ["Knotwork", "ForkFest", "AshCloud"]
        for slot, predecessor, entry in ((1, "Knotwork", 0), (0, "AshCloud", 2), (1, "boot", 1), (1, "any", 1)):
            workload = lq.ProtectedWorkload("w", roster[slot], slot, predecessor)
            with self.subTest(slot=slot, predecessor=predecessor):
                self.assertEqual(lq.entry_slot_for_workload(workload, roster), entry)
        for predecessor in ("Knotwork", "Retired"):
            workload = lq.ProtectedWorkload("w", "AshCloud", 2, predecessor)
            with self.subTest(predecessor=predecessor), self.assertRaisesRegex(ValueError, "does not immediately precede"):
                lq.entry_slot_for_workload(workload, roster)

    def test_plan_measurements_rejects_synthetic_id_collision(self) -> None:
        workload = lq.ProtectedWorkload("slot-1-B", "A", 0, "boot")
        policy = self.make_policy([workload], {}, {})
        with self.assertRaisesRegex(ValueError, "slot-1-B: synthetic workload ID conflicts"):
            lq.plan_measurements(policy, roster=["A", "B"], boards=["BOARD-A"], audit_diff={"full_roster": True})

    def test_plan_measurements_widens_when_owner_becomes_empty_and_alternates_repeats(self) -> None:
        roster = ["Knotwork", "ForkFest", "AshCloud"]
        workloads = (
            lq.ProtectedWorkload("w_knot", "Knotwork", 0, "boot"),
            lq.ProtectedWorkload("w_fork", "ForkFest", 1, "Knotwork"),
            lq.ProtectedWorkload("w_ash_seg1", "AshCloud", 2, "ForkFest", segment=1),
        )
        policy = lq.EvaluationPolicy(
            policy_id="sched",
            workloads=workloads,
            allowances_us={(w.workload_id, "*"): 200 for w in workloads},
            target_min_gains_us={"w_fork": 500},
            repeat_count=2,
        )

        before = dict(
            schema=1,
            playlist=roster,
            inputs={"sec_a": dict(address=32, size=8, owners=["ForkFest"], sha256="111")},
            veneers={},
            gates={},
            regions={".text.code": [32, 64, "aaa"]},
        )
        known_both_sides = dict(
            schema=1,
            playlist=roster,
            inputs={"sec_a": dict(address=64, size=8, owners=["ForkFest"], sha256="111")},
            veneers={},
            gates={},
            regions={".text.code": [32, 64, "bbb"]},
        )
        narrow_diff = compare_manifests(before, known_both_sides)
        narrow_schedule = lq.plan_measurements(
            policy,
            roster=roster,
            boards=["BOARD-A", "BOARD-B"],
            audit_diff=narrow_diff,
        )
        self.assertEqual({task.workload_id for task in narrow_schedule}, {"w_fork", "w_ash_seg1"})

        after = dict(
            schema=1,
            playlist=roster,
            inputs={"sec_a": dict(address=64, size=8, owners=[], sha256="111")},
            veneers={},
            gates={},
            regions={".text.code": [32, 64, "bbb"]},
        )
        diff = compare_manifests(before, after)
        self.assertEqual(diff["affected"], ["AshCloud", "ForkFest", "Knotwork"])
        self.assertTrue(diff.get("unknown_owners", False))
        with self.assertRaisesRegex(ValueError, "full_roster of the layout audit"):
            lq.audit_requires_full_roster({"affected": ["ForkFest"]})

        schedule = lq.plan_measurements(
            policy,
            roster=roster,
            boards=["BOARD-A", "BOARD-B"],
            high_risk_workloads=["w_fork"],
            audit_diff=diff,
        )
        scheduled_ids = {task.workload_id for task in schedule}
        self.assertEqual(scheduled_ids, {"w_knot", "w_fork", "w_ash_seg1"})
        fork_tasks = [task for task in schedule if task.workload_id == "w_fork"]
        self.assertEqual([task.image_order for task in fork_tasks], [("candidate", "reference"), ("reference", "candidate")])
        self.assertEqual(fork_tasks[0].board_serial, fork_tasks[1].board_serial)
        self.assertEqual(fork_tasks[0].entry_slot_index, 0)

        unknown_diff = compare_manifests(
            dict(before, inputs={"sec_u": dict(address=32, size=8, owners=[], sha256="111")}),
            dict(after, inputs={"sec_u": dict(address=64, size=8, owners=[], sha256="111")}),
        )
        self.assertTrue(unknown_diff["unknown_owners"])
        unknown_schedule = lq.plan_measurements(
            policy,
            roster=roster,
            boards=["BOARD-A"],
            audit_diff=unknown_diff,
        )
        self.assertEqual({task.workload_id for task in unknown_schedule}, {"w_knot", "w_fork", "w_ash_seg1"})


class FreshAcceptanceAndLifecycleTests(TempDirCase):
    def setUp(self) -> None:
        super().setUp()
        self.roster = ["ForkFest", "AshCloud"]
        self.tree_sha = "1" * 40
        self.commit_sha = "2" * 40
        self.baseline_hex = "3" * 64
        self.build_meta = dict(commit=self.commit_sha, key="winner")

        self.policy = lq.EvaluationPolicy(
            policy_id="accept-v1",
            workloads=(
                lq.ProtectedWorkload("w_fork", "ForkFest", 0, "boot"),
                lq.ProtectedWorkload("w_ash", "AshCloud", 1, "ForkFest"),
            ),
            allowances_us={("w_fork", "*"): 200, ("w_ash", "*"): 200},
            target_min_gains_us={"w_fork": 500},
        )

    def write_sweep_dir(
        self,
        subdir: str,
        *,
        draw_a: int = 53_000,
        draw_b: int = 52_000,
        later_draws_a: tuple[int, ...] = (),
        hex_content: bytes = b"winner-hex",
        source_sha: str | None = None,
    ) -> Path:
        directory = self.root / subdir
        write_sweep_dir(
            directory,
            self.build_meta,
            (draw_a, draw_b),
            {"hex": hex_content, "elf": b"winner-elf", "map": b"winner-map"},
            later_draws_a=later_draws_a,
            source_sha=source_sha,
        )
        return directory

    def test_prediction_audit_separates_trace_error_from_coverage(self):
        before = self.write_sweep_dir("saved", hex_content=b"control", later_draws_a=(51_000,))
        baseline_hex = self.build_meta["hex_sha256"]
        after = self.write_sweep_dir("trial", draw_a=51_000, later_draws_a=(60_000,), draw_b=63_000)
        predictions = self.root / "frames.csv"
        predictions.write_text(
            "effect,frame,incumbent_us,new_us\nForkFest,2,53000,50000\nAshCloud,2,52000,51900\n",
            encoding="utf-8",
        )
        output = self.root / "audit.json"
        with patch.object(lc, "phantasm_playlist", return_value=self.roster):
            status = lc.main(["audit", "--baseline", str(before), "--baseline-hex", baseline_hex,
                              "--candidate", str(after), "--candidate-hex", self.build_meta["hex_sha256"],
                              "--predictions", str(predictions), "--out", str(output)])
        self.assertEqual(status, 1)
        report = json.loads(output.read_text(encoding="utf-8"))
        self.assertEqual(report.pop("report_sha256"), lc.record_digest(report))
        self.assertEqual(report["predictions_sha256"], qp.digest(predictions))
        self.assertFalse(report["passed"])
        self.assertFalse(report["candidate_passed"])
        self.assertEqual(report["false_safe_effects"], self.roster)
        self.assertEqual(report["retrace_frames"]["ForkFest"], [2, 3])
        self.assertEqual(report["correct_target_direction"], 1)
        self.assertEqual(report["candidate"]["spills"], 1)
        effect = report["effects"]["ForkFest"]
        self.assertEqual(effect["target_gain_us"], 2_000)
        self.assertEqual(effect["peak_gain_us"], -7_000)
        self.assertEqual(effect["timing_error_us"], 1_000)
        self.assertEqual(effect["coverage_gap_us"], 9_000)
        self.assertFalse(effect["unsafe_on_trace"])
        self.assertTrue(report["effects"]["AshCloud"]["unsafe_on_trace"])

    def test_prediction_audit_rejects_shorter_slot_without_credit(self):
        before = self.write_sweep_dir("saved", hex_content=b"control", later_draws_a=(57_000,))
        baseline_hex = self.build_meta["hex_sha256"]
        after = self.write_sweep_dir("trial")
        forecasts = self.root / "frames.csv"
        forecasts.write_text("effect,frame,incumbent_us,new_us\nForkFest,3,57000,55500\n"
                             "AshCloud,2,52000,52000\n", encoding="utf-8")
        report = lc.audit_predictions(before, after, baseline_hex, self.build_meta["hex_sha256"],
                                      forecasts, roster=self.roster)
        self.assertFalse(report["passed"])
        self.assertEqual(report["missing_frames"], 1)
        self.assertEqual(report["matched_targets"], 1)
        effect = report["effects"]["ForkFest"]
        self.assertEqual(effect["missing_predictions_on_device"], [3])
        self.assertIsNone(effect["target_gain_us"])
        self.assertIsNone(effect["peak_gain_us"])
        self.assertEqual(effect["matched_peak_gain_us"], 0)
        self.assertIsNone(effect["timing_error_us"])

    def test_prediction_audit_validates_identity_and_anchors(self):
        before = self.write_sweep_dir("saved", hex_content=b"control")
        baseline_hex = self.build_meta["hex_sha256"]
        after = self.write_sweep_dir("trial", draw_a=51_000, draw_b=51_100)
        trial_hex = self.build_meta["hex_sha256"]
        forecasts = self.root / "frames.csv"
        header = "effect,frame,incumbent_us,new_us\n"
        fork = "ForkFest,2,53000,51500\n"
        ash = "AshCloud,2,52000,51200\n"

        def run():
            return lc.audit_predictions(before, after, baseline_hex, trial_hex, forecasts, roster=self.roster)

        for rows in (fork, fork + fork + ash, fork.replace("53000", "52999") + ash,
                     fork.replace("51500", "nan") + ash, fork.replace(",2,", ",3,") + ash):
            forecasts.write_text(header + rows, encoding="utf-8")
            with self.assertRaises(ValueError):
                run()
        for column, message in (("baseline_hex", "wrong prediction HEX"), ("baseline-hex", "baseline-hex")):
            forecasts.write_text("".join(f"{line},{field}\n" for line, field in zip(
                (header + fork + ash).splitlines(), (column, trial_hex, trial_hex))), encoding="utf-8")
            with self.subTest(column), self.assertRaisesRegex(ValueError, message):
                run()
        forecasts.write_text(header + fork + ash, encoding="utf-8")
        self.assertTrue(run()["passed"])
        with self.assertRaisesRegex(ValueError, "different HEX"):
            lc.audit_predictions(before, after, baseline_hex, "1"*64, forecasts, roster=self.roster)
        receipt = after / "full-sweep-COM3.run.log"
        text = receipt.read_text(encoding="utf-8")
        receipt.write_text(text.replace("SER-1", "SER-3"), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "schedule mismatch"):
            run()
        receipt.write_text(text.replace("ft 51000", "ft 51001"), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "serial transcript"):
            run()

    def passing_regression_report(self, winner_hex: str) -> lq.RegressionReport:
        ctrl = make_run(
            [
                make_slot("ForkFest", 0, "boot", default_us=55_000),
                make_slot("AshCloud", 1, "ForkFest", default_us=52_000),
            ],
            hex_char="9",
        )
        cand = replace(
            make_run(
                [
                    make_slot("ForkFest", 0, "boot", default_us=53_000),
                    make_slot("AshCloud", 1, "ForkFest", default_us=52_000),
                ],
                hex_char="8",
            ),
            hex_sha256=winner_hex,
        )
        return lq.evaluate_candidate_against_controls(
            self.policy,
            [cand],
            {name: [ctrl] for name in lq.REQUIRED_CONTROLS},
        )

    def make_challenge(self, required_segments: tuple[int, ...] = (0,)) -> lq.FrozenChallenge:
        return lq.FrozenChallenge(
            winner_hex_sha256=self.build_meta["hex_sha256"],
            winner_recipe={"schema": 1, "intervals": []},
            source_tree=self.tree_sha,
            source_commit=self.commit_sha,
            baseline_hex_sha256=self.baseline_hex,
            policy_sha256=self.policy.policy_digest(),
            required_segments=required_segments,
        )

    def verify(self, challenge, evidence_dir, ledger, report, **changes) -> lq.AcceptanceDecision:
        """Verify `challenge` against the class identities, with `changes` replacing arguments."""
        args = dict(
            build_meta=self.build_meta, evidence_dir=evidence_dir, roster=self.roster, capture_ledger=ledger,
            regression_report=report, current_source_tree=self.tree_sha, current_source_commit=self.commit_sha,
            current_baseline_hex_sha256=self.baseline_hex,
        )
        return lq.verify_acceptance_challenge(challenge, **(args | changes))

    def test_regression_is_bound_to_fresh_paired_captures_and_calibrated_boards(self):
        def write_controls(name: str, serials: tuple[str, str] = ("SER-1", "SER-2")) -> Path:
            directory = self.write_sweep_dir(name, draw_a=55_000, draw_b=52_100, hex_content=b"baseline")
            for port, serial in zip(("COM3", "COM4"), serials, strict=True):
                receipt = directory / f"full-sweep-{port}.run.log"
                text = re.sub(r"serial=\S+", f"serial={serial}", receipt.read_text(encoding="utf-8"), count=1)
                receipt.write_text(text, encoding="utf-8")
            return directory

        ctrl = write_controls("reference")
        other_boards = write_controls("other_boards", ("SER-3", "SER-4"))
        other_schedule = write_controls("other_schedule", ("SER-2", "SER-1"))
        self.baseline_hex = self.build_meta["hex_sha256"]
        winner = self.write_sweep_dir("winner")
        self.policy = replace(self.policy, workloads=(
            self.policy.workloads[0], replace(self.policy.workloads[1], required_predecessor="boot"),
        ))
        challenge = self.make_challenge()

        def read(directory, order):
            return [lq.parse_hardware_capture(path, self.roster, run_order=order)
                    for path in sorted(directory.glob("full-sweep-COM?.log"))]

        candidates, controls = read(winner, 1), read(ctrl, 2)
        table = {name: controls for name in lq.REQUIRED_CONTROLS}
        report = lq.evaluate_candidate_against_controls(self.policy, candidates, table, roster=self.roster)
        self.assertTrue(report.recommend, report)
        ledger = lq.CaptureLedger()
        gates = dict(candidate_runs=candidates, fresh_controls=table,
                     eligible_boards=frozenset({"SER-1", "SER-2"}), minimum_margin_us=7_000)

        def verify(**changes) -> lq.AcceptanceDecision:
            return self.verify(challenge, winner, ledger, report, **(gates | changes))

        decision = verify()
        self.assertTrue(decision.recommend, decision.reason)
        other_candidates = read(self.write_sweep_dir("other", draw_a=52_900), 1)
        other = lq.evaluate_candidate_against_controls(self.policy, other_candidates, table, roster=self.roster)
        self.assertTrue(other.recommend, other)

        def reference(*runs: lq.HardwareRun) -> dict[str, dict]:
            return {"fresh_controls": {**table, "reference": runs}}

        for changes, reason in (
            ({"regression_report": other}, "regression report differs from fresh evidence"),
            ({"eligible_boards": frozenset({"SER-1", "SER-3"})}, "acceptance board outside calibration set"),
            ({"minimum_margin_us": 7_001}, "fresh sweep below frozen minimum margin"),
            ({"build_meta": dict(self.build_meta, map_sha256="0" * 64)}, "fresh sweep differs from pinned build"),
            ({"candidate_runs": candidates[:1]}, "missing candidate board sweep"),
            ({"fresh_controls": {}}, "missing reference board sweep"),
            (reference(controls[0]), "missing reference board sweep"),
            *((reference(controls[0], replace(controls[1], **{field: None})), "missing reference receipt or serial")
              for field in ("log_path", "receipt_sha256", "board_serial")),
            ({"candidate_runs": [replace(run, slots=()) for run in candidates]},
             "winner regression evidence differs from captured sweep"),
            (reference(*candidates), "reference regression evidence differs from captured sweep"),
            ({"candidate_runs": other_candidates}, "winner regression evidence differs from certified sweep"),
            (reference(*read(other_boards, 2)), "control board or schedule mismatch"),
            (reference(*read(other_schedule, 2)), "control board or schedule mismatch"),
            (reference(controls[0], controls[0]), "expected distinct reference boards"),
        ):
            with self.subTest(reason=reason, changes=list(changes)):
                refused = verify(**changes)
                self.assertFalse(refused.recommend)
                self.assertIn(reason, refused.reason)
        for run in (candidates[0], controls[1]):
            for digest in (run.log_sha256, run.raw_payload_sha256, run.receipt_sha256):
                rejected = verify(calibration_digests=frozenset({digest}))
                self.assertFalse(rejected.recommend)
                self.assertTrue(rejected.rejected_reuse)
        ledger.register_run(controls[0])
        self.assertTrue(verify().rejected_reuse)

    def test_copied_tuning_log_rejected_for_acceptance_despite_passing_limits(self) -> None:
        tuning_dir = self.write_sweep_dir("tuning", draw_a=53_000, draw_b=52_000)
        ledger = lq.CaptureLedger()
        for port in ("COM3", "COM4"):
            ledger.register_capture(tuning_dir / f"full-sweep-{port}.log")

        copied_dir = self.root / "copied_acceptance"
        shutil.copytree(tuning_dir, copied_dir)
        for copied_name in ("full-sweep-COM3.log", "full-sweep-COM4.log"):
            copied_log = copied_dir / copied_name
            copied_log.write_text(
                copied_log.read_text(encoding="utf-8") + "profile provenance: copied_note=renamed\n",
                encoding="utf-8",
            )
            copied_receipt = copied_log.with_suffix(".run.log")
            copied_receipt.write_text(
                copied_receipt.read_text(encoding="utf-8").replace("location=usb", "location=usb-hub-2"),
                encoding="utf-8",
            )

        with self.assertRaisesRegex(ValueError, "reused or copied tuning/prior capture"):
            ledger.check_fresh_acceptance_logs([copied_dir / "full-sweep-COM3.log"])

        challenge = self.make_challenge()
        reg_report = self.passing_regression_report(challenge.winner_hex_sha256)
        cert_direct = qp.certificate(copied_dir, self.roster, self.build_meta, self.commit_sha, fresh=False)
        self.assertTrue(cert_direct["passed"])

        decision = self.verify(challenge, copied_dir, ledger, reg_report)
        self.assertEqual(decision.status, "retain_incumbent")
        self.assertFalse(decision.recommend)
        self.assertTrue(decision.preserve_baseline)
        self.assertTrue(decision.rejected_reuse)

    def test_fresh_acceptance_recommends_without_mutating_checked_in_recipe(self) -> None:
        recipe_path = hl.SHIPPING_RECIPE
        recipe_hash_before = hashlib.sha256(recipe_path.read_bytes()).hexdigest()

        tuning_dir = self.write_sweep_dir("tuning", draw_a=53_100, draw_b=52_100)
        ledger = lq.CaptureLedger()
        for port in ("COM3", "COM4"):
            ledger.register_capture(tuning_dir / f"full-sweep-{port}.log")

        fresh_dir = self.write_sweep_dir("fresh_accept", draw_a=52_900, draw_b=51_800, source_sha="4" * 40)
        challenge = self.make_challenge()
        reg_report = self.passing_regression_report(challenge.winner_hex_sha256)

        decision = self.verify(challenge, fresh_dir, ledger, reg_report)
        self.assertEqual(decision.status, "recommend")
        self.assertTrue(decision.recommend)
        self.assertFalse(decision.preserve_baseline)
        self.assertEqual(decision.qualification_source, self.commit_sha)
        self.assertEqual(decision.build_source, self.build_meta["commit"])
        self.assertEqual(decision.capture_source, "4" * 40)
        self.assertEqual(hashlib.sha256(recipe_path.read_bytes()).hexdigest(), recipe_hash_before)

        for port in ("COM3", "COM4"):
            ledger.register_capture(fresh_dir / f"full-sweep-{port}.log")
        reused_next = self.verify(challenge, fresh_dir, ledger, reg_report)
        self.assertFalse(reused_next.recommend)
        self.assertTrue(reused_next.rejected_reuse)

    def test_failing_sweep_missing_report_or_report_under_another_policy_is_refused(self) -> None:
        over_limit = self.write_sweep_dir("over_limit", draw_a=60_000)
        fresh_dir = self.write_sweep_dir("fresh")
        challenge = self.make_challenge()
        report = self.passing_regression_report(challenge.winner_hex_sha256)
        self.policy = replace(self.policy, allowances_us={("w_fork", "*"): 900, ("w_ash", "*"): 900})
        looser = self.passing_regression_report(challenge.winner_hex_sha256)
        self.assertTrue(looser.recommend)
        ledger = lq.CaptureLedger()
        self.assertTrue(self.verify(challenge, fresh_dir, ledger, report).recommend)
        for evidence_dir, candidate_report, reason in (
            (over_limit, report, "acceptance sweep failed whole-image absolute limits"),
            (fresh_dir, None, "missing three-control regression report"),
            (fresh_dir, looser, "regression report policy digest differs from frozen challenge"),
        ):
            with self.subTest(reason=reason):
                decision = self.verify(challenge, evidence_dir, ledger, candidate_report)
                self.assertFalse(decision.recommend)
                self.assertTrue(decision.preserve_baseline)
                self.assertEqual(decision.reason, reason)

    def test_extra_required_segment_rejects_segment_zero_and_requires_passing_segment_capture(self) -> None:
        fresh_dir = self.write_sweep_dir("seg0_accept", draw_a=52_900, draw_b=51_800)
        challenge = self.make_challenge(required_segments=(0, 1))
        reg_report = self.passing_regression_report(challenge.winner_hex_sha256)
        ledger = lq.CaptureLedger()

        missing_seg1 = self.verify(challenge, fresh_dir, ledger, reg_report)
        self.assertFalse(missing_seg1.recommend)
        self.assertIn("segment 1", missing_seg1.reason)

        def segment_run(slot_changes: dict, **run_changes) -> lq.HardwareRun:
            slot = make_slot("ForkFest", 0, "boot", segment=1, default_us=51_000)
            changes = {"hex_sha256": challenge.winner_hex_sha256, "board_serial": "SER-1", **run_changes}
            return replace(make_run([replace(slot, **slot_changes)]), **changes)

        ash_run = segment_run({"effect": "AshCloud", "slot_index": 1, "observed_predecessor": "ForkFest"})
        boards, margin = {"eligible_boards": frozenset({"SER-1", "SER-2"})}, {"minimum_margin_us": 7_000}
        for name, run, gates in (
            ("segment", segment_run({"segment": 0}), {}),
            ("image", segment_run({}, hex_sha256="e" * 64), {}),
            ("run overruns", segment_run({}, dma_overruns=1), {}),
            ("setup margin", segment_run({"margin_us": 0}), {}),
            ("spill", segment_run({"spills": 1}), {}),
            ("slot overruns", segment_run({"dma_overruns": 1}), {}),
            ("peak", segment_run({"frames_by_number": make_frames(10, 51_000, {5: 60_000})}), {}),
            ("board", segment_run({}, board_serial="SER-3"), boards),
            ("minimum margin", segment_run({"frames_by_number": make_frames(10, 53_001)}), margin),
        ):
            with self.subTest(limit=name):
                decision = self.verify(
                    challenge, fresh_dir, ledger, reg_report, segment_captures={1: [run, ash_run]}, **gates,
                )
                self.assertFalse(decision.recommend)
                self.assertEqual(decision.reason, "segment 1 acceptance evidence failed limits or identity")

        partial = self.verify(
            challenge, fresh_dir, ledger, reg_report, segment_captures={1: [segment_run({})]},
        )
        self.assertFalse(partial.recommend)
        self.assertEqual(partial.verified_segments, (0,))
        self.assertIn("segment 1 acceptance evidence does not cover the roster", partial.reason)

        passed_seg1 = self.verify(
            challenge, fresh_dir, ledger, reg_report, segment_captures={1: [segment_run({}), ash_run]},
            **boards, **margin,
        )
        self.assertTrue(passed_seg1.recommend)
        self.assertEqual(passed_seg1.verified_segments, (0, 1))

    def test_interrupted_superseded_missing_challenge_or_evidence_and_hex_drift_preserve_baseline(self) -> None:
        fresh_dir = self.write_sweep_dir("valid", draw_a=52_000, draw_b=51_000)
        challenge = self.make_challenge()
        reg_report = self.passing_regression_report(challenge.winner_hex_sha256)
        ledger = lq.CaptureLedger()

        pending = self.verify(challenge, fresh_dir, ledger, reg_report, job_interrupted=True)
        self.assertEqual(pending.status, "pending")
        self.assertFalse(pending.recommend)
        self.assertTrue(pending.preserve_baseline)

        for tree, commit, baseline in (
            ("f" * 40, self.commit_sha, self.baseline_hex),
            (self.tree_sha, "f" * 40, self.baseline_hex),
            (self.tree_sha, self.commit_sha, "f" * 64),
        ):
            superseded = self.verify(
                challenge, fresh_dir, ledger, reg_report, current_source_tree=tree,
                current_source_commit=commit, current_baseline_hex_sha256=baseline,
            )
            self.assertEqual(superseded.status, "superseded")
            self.assertFalse(superseded.recommend)
            self.assertTrue(superseded.preserve_baseline)

        unchallenged = self.verify(None, fresh_dir, ledger, None)
        self.assertEqual(unchallenged.status, "retain_incumbent")
        self.assertFalse(unchallenged.recommend)
        self.assertTrue(unchallenged.preserve_baseline)
        self.assertIn("no challenge", unchallenged.reason)

        missing_evidence = self.verify(challenge, self.root / "nonexistent", ledger, reg_report)
        self.assertEqual(missing_evidence.status, "retain_incumbent")
        self.assertFalse(missing_evidence.recommend)
        self.assertTrue(missing_evidence.preserve_baseline)

        drifted_meta = dict(self.build_meta, hex_sha256="e" * 64)
        hex_drift = self.verify(challenge, fresh_dir, ledger, reg_report, build_meta=drifted_meta)
        self.assertEqual(hex_drift.status, "retain_incumbent")
        self.assertFalse(hex_drift.recommend)
        self.assertTrue(hex_drift.preserve_baseline)


def trial_of(report: lq.DeviceSelectionReport, candidate_id: str) -> lq.FinalistDeviceTrial:
    """Return the only trial of `candidate_id`."""
    trial, = (trial for trial in report.trials if trial.candidate_id == candidate_id)
    return trial


class DeviceShortlistSelectionTests(TempDirCase):
    def setUp(self) -> None:
        super().setUp()
        self.w_tight = lq.ProtectedWorkload("w_tight", "ForkFest", 0, "boot")
        self.w_mid = lq.ProtectedWorkload("w_mid", "AshCloud", 1, "ForkFest")
        self.w_loose = lq.ProtectedWorkload("w_loose", "Knotwork", 2, "AshCloud")
        self.w_unknown = lq.ProtectedWorkload("w_unknown", "IslamicStars", 3, "Knotwork")
        self.policy = lq.EvaluationPolicy(
            policy_id="shortlist-v1",
            workloads=(self.w_tight, self.w_mid, self.w_loose, self.w_unknown),
            allowances_us={
                ("w_tight", "*"): 200,
                ("w_mid", "*"): 200,
                ("w_loose", "*"): 200,
                ("w_unknown", "*"): 200,
            },
            target_min_gains_us={"w_tight": 500},
        )
        ctrl_run = make_run(
            [
                make_slot("ForkFest", 0, "boot", end_frame=967, default_us=58_000),
                make_slot("AshCloud", 1, "ForkFest", end_frame=967, default_us=55_000),
                make_slot("Knotwork", 2, "AshCloud", end_frame=967, default_us=48_000),
                make_slot("IslamicStars", 3, "Knotwork", end_frame=967, default_us=51_000),
            ],
            hex_char="0",
        )
        self.controls = {name: [ctrl_run] for name in lq.REQUIRED_CONTROLS}

    def test_estimate_board_minutes_matches_single_slot_and_full_sweep_durations(self) -> None:
        self.assertAlmostEqual(lq.estimate_board_minutes(966), 966 / 960.0, places=6)
        self.assertAlmostEqual(lq.estimate_board_minutes(75_812), 75_812 / 960.0, places=6)
        self.assertEqual(lq.estimate_board_minutes(0), 0.0)
        with self.assertRaisesRegex(ValueError, "draw_count must be >= 0"):
            lq.estimate_board_minutes(-1)
        with self.assertRaisesRegex(ValueError, "rpm must be >= 1"):
            lq.estimate_board_minutes(100, rpm=0)

    def test_shortlist_orders_least_headroom_first_drops_early_and_maximizes_min_headroom(self) -> None:
        regressing = lq.ShortlistFinalist(
            candidate_id="cand-regress",
            hex_sha256="a" * 64,
            affected_workloads=("w_loose", "w_tight", "w_mid"),
            predicted_headroom_us={"w_loose": 12_000.0, "w_tight": 2_200.0, "w_mid": 5_000.0},
        )
        smaller_headroom = lq.ShortlistFinalist(
            candidate_id="cand-small-headroom",
            hex_sha256="b" * 64,
            affected_workloads=("w_loose", "w_tight"),
            predicted_headroom_us={"w_loose": 14_000.0, "w_tight": 2_500.0},
        )
        best_headroom = lq.ShortlistFinalist(
            candidate_id="cand-best-headroom",
            hex_sha256="c" * 64,
            affected_workloads=("w_mid", "w_tight"),
            predicted_headroom_us={"w_mid": 5_100.0, "w_tight": 3_000.0},
        )

        invoked: list[tuple[str, str]] = []
        workload_meta = {
            "w_tight": ("ForkFest", 0, "boot"),
            "w_mid": ("AshCloud", 1, "ForkFest"),
            "w_loose": ("Knotwork", 2, "AshCloud"),
        }
        measured_peaks = {
            ("cand-regress", "w_tight"): 58_350,
            ("cand-regress", "w_mid"): 54_900,
            ("cand-regress", "w_loose"): 47_500,
            ("cand-small-headroom", "w_tight"): 57_400,
            ("cand-small-headroom", "w_loose"): 45_000,
            ("cand-best-headroom", "w_tight"): 56_800,
            ("cand-best-headroom", "w_mid"): 55_100,
        }
        hex_chars = {
            "cand-regress": "a",
            "cand-small-headroom": "b",
            "cand-best-headroom": "c",
        }

        def provider(finalist: lq.ShortlistFinalist, workload: lq.ProtectedWorkload) -> list[lq.HardwareRun]:
            invoked.append((finalist.candidate_id, workload.workload_id))
            effect, idx, pred = workload_meta[workload.workload_id]
            peak_us = measured_peaks[(finalist.candidate_id, workload.workload_id)]
            return [
                make_run(
                    [make_slot(effect, idx, pred, end_frame=967, default_us=peak_us)],
                    hex_char=hex_chars[finalist.candidate_id],
                )
            ]

        ledger = lq.CaptureLedger()
        result = lq.evaluate_device_shortlist(
            self.policy,
            [regressing, smaller_headroom, best_headroom],
            control_runs=self.controls,
            capture_ledger=ledger,
            measurement_provider=provider,
            objective="max_min",
        )

        dropped_trial = trial_of(result, "cand-regress")
        self.assertEqual(dropped_trial.status, "dropped")
        self.assertEqual(dropped_trial.evaluation_order, ("w_tight", "w_mid", "w_loose"))
        self.assertEqual(dropped_trial.dropped_at_workload, "w_tight")
        self.assertEqual(dropped_trial.measured_workloads, ("w_tight",))
        self.assertEqual(dropped_trial.skipped_workloads, ("w_mid", "w_loose"))
        self.assertNotIn(("cand-regress", "w_mid"), invoked)
        self.assertNotIn(("cand-regress", "w_loose"), invoked)
        self.assertAlmostEqual(dropped_trial.board_minutes_spent, 966 / 960.0, places=5)

        self.assertEqual(result.winner_id, "cand-best-headroom")
        self.assertEqual(result.winner_hex_sha256, "c" * 64)
        self.assertEqual(result.winner_min_headroom_us, 3_200)
        self.assertFalse(result.retain_incumbent)

    def test_supplied_capture_of_an_unlisted_workload_is_judged_and_every_supplied_run_is_registered(self) -> None:
        finalist = lq.ShortlistFinalist("a", "a" * 64, ("w_tight",), {"w_tight": 1_000})

        def capture(workload: lq.ProtectedWorkload, peak_us: int) -> lq.HardwareRun:
            slot = make_slot(workload.effect, workload.slot_index, workload.required_predecessor,
                             end_frame=967, default_us=peak_us)
            return replace(make_run([slot], hex_char="a"), log_sha256=lq.json_digest(workload.workload_id))

        tight, loose = capture(self.w_tight, 57_000), capture(self.w_loose, 48_000)
        for mid_peak, winner in ((55_000, "a"), (55_201, None)):
            with self.subTest(mid_peak=mid_peak):
                supplied = [tight, capture(self.w_mid, mid_peak), loose]
                ledger = lq.CaptureLedger()
                result = lq.evaluate_device_shortlist(
                    self.policy, [finalist], control_runs=self.controls, capture_ledger=ledger,
                    candidate_runs_by_workload={
                        ("a", wid): [run] for wid, run in zip(("w_tight", "w_mid", "w_loose"), supplied)
                    } | {("a", "w_unknown"): []},
                    objective="max_min",
                )
                self.assertEqual(result.winner_id, winner)
                trial = trial_of(result, "a")
                self.assertEqual(set(trial.evaluation_order), {"w_tight", "w_mid", "w_loose"})
                self.assertEqual(trial.dropped_at_workload, None if winner else "w_mid")
                self.assertLessEqual({run.log_sha256 for run in supplied}, ledger.log_sha256s)

    def test_shortlist_holds_a_finalist_with_an_unpaired_board(self) -> None:
        finalist = lq.ShortlistFinalist("a", "a" * 64, ("w_tight",))
        slot = make_slot("ForkFest", 0, "boot", end_frame=967, default_us=57_000)
        runs = [make_run([slot], hex_char="a", board_serial=board) for board in ("BOARD-1", "BOARD-2")]
        result = lq.evaluate_device_shortlist(
            self.policy, [finalist], control_runs=self.controls, capture_ledger=lq.CaptureLedger(),
            candidate_runs_by_workload={("a", "w_tight"): runs}, objective="max_min",
        )
        self.assertEqual(trial_of(result, "a").status, "held_pending_measurement")

    def test_shortlist_requires_paired_evidence_to_fail_a_target_gain(self) -> None:
        finalist = lq.ShortlistFinalist("a", "a" * 64, ("w_tight",))
        candidate = make_run(
            [make_slot("ForkFest", 0, "boot", end_frame=967, default_us=57_900)],
            hex_char="a", board_serial="BOARD-2",
        )

        def screen():
            result = lq.evaluate_device_shortlist(
                self.policy, [finalist], control_runs=self.controls, capture_ledger=lq.CaptureLedger(),
                candidate_runs_by_workload={("a", "w_tight"): [candidate]},
                objective="max_min",
            )
            return trial_of(result, "a")

        held = screen()
        self.assertEqual(held.status, "held_pending_measurement")
        self.assertEqual(held.missing_workloads, ("w_tight",))
        self.assertIsNone(held.drop_reason)

        self.controls["reference"] = [replace(self.controls["reference"][0], board_serial="BOARD-2")]
        dropped = screen()
        self.assertEqual(dropped.status, "dropped")
        self.assertIn("failed minimum gain", dropped.drop_reason)

    def test_selection_disjointness_margin_and_prediction_falsification(self):
        finalist = lq.ShortlistFinalist("a", "a" * 64, ("w_tight", "w_mid"), {"w_mid": 6_000})
        captures = {
            ("a", key): [replace(make_run([make_slot(effect, slot, pred, end_frame=967, default_us=peak)],
                                           hex_char="a"), receipt_sha256=key * 8)]
            for key, effect, slot, pred, peak in (
                ("w_tight", "ForkFest", 0, "boot", 57_000),
                ("w_mid", "AshCloud", 1, "ForkFest", 55_101),
            )
        }

        def select(**kwargs):
            return lq.evaluate_device_shortlist(
                self.policy, [finalist], control_runs=self.controls, capture_ledger=lq.CaptureLedger(),
                candidate_runs_by_workload=captures, objective="max_min", **kwargs,
            )

        self.assertTrue(select(eligible_boards=frozenset({"OTHER"})).retain_incumbent)
        self.assertTrue(select(calibration_digests=frozenset({"w_tight" * 8})).retain_incumbent)
        self.assertTrue(select(minimum_margin_us=3_001).retain_incumbent)
        result = select(minimum_margin_us=3_000, repeatability_us=100)
        self.assertEqual(result.winner_id, "a")
        self.assertEqual(result.quarantined_workloads, ("w_mid",))
        self.assertEqual(select(repeatability_us=101).quarantined_workloads, ())
        earlier = lq.ShortlistFinalist("earlier", "b" * 64, ("w_tight",))
        captures["earlier", "w_tight"] = [replace(captures["a", "w_tight"][0], hex_sha256="b" * 64)]
        checked = lq.evaluate_device_shortlist(
            self.policy, [earlier, finalist], control_runs=self.controls, capture_ledger=lq.CaptureLedger(),
            candidate_runs_by_workload=captures, repeatability_us=100,
            objective="max_min",
        )
        held = trial_of(checked, "earlier")
        self.assertEqual(held.status, "held_pending_measurement")
        self.assertEqual(held.missing_workloads, ("w_mid",))
        self.assertEqual(checked.winner_id, "a")

    def test_device_shortlist_honors_headroom_objective(self) -> None:
        """Measured headroom gains across workloads can outweigh a lower minimum."""
        finalists = [
            lq.ShortlistFinalist(name, name * 64, ("w_tight", "w_mid"))
            for name in ("a", "b")
        ]
        captures = {}
        for name, tight, mid in (("a", 57_000, 55_000), ("b", 57_100, 53_000)):
            for workload, peak in ((self.w_tight, tight), (self.w_mid, mid)):
                slot = make_slot(
                    workload.effect, workload.slot_index, workload.required_predecessor,
                    end_frame=967, default_us=peak,
                )
                captures[name, workload.workload_id] = [make_run([slot], hex_char=name)]
        for objective, winner in (("max_min", "a"), ("headroom_value", "b")):
            result = lq.evaluate_device_shortlist(
                self.policy, finalists, control_runs=self.controls,
                capture_ledger=lq.CaptureLedger(), candidate_runs_by_workload=captures,
                objective=objective,
            )
            self.assertEqual(result.winner_id, winner)
            scores = {}
            for trial in json.loads(json.dumps(result.to_dict()))["trials"]:
                headrooms = trial["effective_headroom_us"]
                self.assertEqual(set(headrooms), {w.workload_id for w in self.policy.workloads})
                scores[trial["candidate_id"]] = lq.objective_statistics(sorted(headrooms.values()), objective)
            self.assertEqual(max(scores, key=scores.get), winner)

    def test_shortlist_charges_a_shared_capture_once_across_workloads(self) -> None:
        finalist = lq.ShortlistFinalist("a", "a" * 64, ("w_tight", "w_mid"))
        slots = [
            make_slot("ForkFest", 0, "boot", end_frame=967, default_us=57_000),
            make_slot("AshCloud", 1, "ForkFest", end_frame=967, default_us=55_000),
        ]
        capture = replace(make_run(slots, hex_char="a"), log_sha256="f" * 64)
        minutes = lq.estimate_board_minutes(2 * 966)
        result = lq.evaluate_device_shortlist(
            self.policy, [finalist], control_runs=self.controls, capture_ledger=lq.CaptureLedger(),
            candidate_runs_by_workload={("a", "w_tight"): [capture], ("a", "w_mid"): [replace(capture)]},
            device_budget_minutes=minutes,
            objective="max_min",
        )
        self.assertFalse(result.budget_exhausted)
        self.assertEqual(result.winner_id, "a")
        self.assertAlmostEqual(result.board_minutes_spent, minutes)
        self.assertAlmostEqual(trial_of(result, "a").board_minutes_spent, minutes)

    def test_shortlist_budget_uses_a_control_slot_in_the_workload_segment(self) -> None:
        finalist = lq.ShortlistFinalist("a", "a" * 64, ("w_tight",))
        wrong_segment = make_slot(end_frame=1933, segment=1)
        reference = self.controls["reference"][0]
        controls = dict(self.controls, reference=[replace(reference, slots=(wrong_segment, *reference.slots))])
        candidate = make_run([make_slot(end_frame=967, default_us=57_000)], hex_char="a")

        result = lq.evaluate_device_shortlist(
            self.policy, [finalist], control_runs=controls, capture_ledger=lq.CaptureLedger(),
            measurement_provider=lambda finalist, workload: [candidate], device_budget_minutes=1.5,
            objective="max_min",
        )

        self.assertFalse(result.budget_exhausted)
        self.assertEqual(result.winner_id, "a")

    def test_shortlist_budget_covers_whole_slots_before_measurement(self) -> None:
        for workload, minutes in (
            (self.w_mid, 1.5),
            (replace(self.w_mid, frame_range=(2, 10)), 1.5),
            (replace(self.w_tight, frame_range=(2, 10)), 0.5),
        ):
            with self.subTest(workload=workload):
                policy = replace(self.policy, target_min_gains_us={workload.workload_id: 500}, workloads=(workload,))
                finalist = lq.ShortlistFinalist("a", "a" * 64, (workload.workload_id,))
                result = lq.evaluate_device_shortlist(
                    policy, [finalist], control_runs=self.controls, capture_ledger=lq.CaptureLedger(),
                    measurement_provider=lambda *_: self.fail("over-budget capture requested"),
                    device_budget_minutes=minutes,
                    objective="max_min",
                )
                self.assertTrue(result.budget_exhausted)
                self.assertEqual(result.board_minutes_spent, 0)

    def test_shortlist_holds_unknown_owner_candidate_until_measured_and_enforces_budget(self) -> None:
        finalist = lq.ShortlistFinalist(
            candidate_id="cand-unknown",
            hex_sha256="d" * 64,
            affected_workloads=("w_tight", "w_unknown"),
            predicted_headroom_us={"w_tight": 2_800.0},
            required_unknown_workloads=("w_unknown",),
        )
        tight_run = make_run(
            [make_slot("ForkFest", 0, "boot", end_frame=967, default_us=57_200)],
            hex_char="d",
        )

        held = lq.evaluate_device_shortlist(
            self.policy,
            [finalist],
            control_runs=self.controls,
            capture_ledger=lq.CaptureLedger(),
            candidate_runs_by_workload={("cand-unknown", "w_tight"): [tight_run]},
            objective="max_min",
        )
        trial_held = trial_of(held, "cand-unknown")
        self.assertEqual(trial_held.evaluation_order, ("w_unknown", "w_tight"))
        self.assertEqual(trial_held.status, "held_pending_measurement")
        self.assertEqual(trial_held.missing_workloads, ("w_unknown",))
        self.assertIsNone(held.winner_id)
        self.assertTrue(held.retain_incumbent)

        unknown_run = make_run(
            [make_slot("IslamicStars", 3, "Knotwork", end_frame=967, default_us=51_100)],
            hex_char="d",
        )
        budget_blocked = lq.evaluate_device_shortlist(
            self.policy,
            [finalist],
            control_runs=self.controls,
            capture_ledger=lq.CaptureLedger(),
            candidate_runs_by_workload={
                ("cand-unknown", "w_unknown"): [unknown_run],
                ("cand-unknown", "w_tight"): [tight_run],
            },
            device_budget_minutes=1.5,
            objective="max_min",
        )
        self.assertTrue(budget_blocked.budget_exhausted)
        self.assertEqual(trial_of(budget_blocked, "cand-unknown").status, "budget_exhausted")
        self.assertIsNone(budget_blocked.winner_id)

        qualified = lq.evaluate_device_shortlist(
            self.policy,
            [finalist],
            control_runs=self.controls,
            capture_ledger=lq.CaptureLedger(),
            candidate_runs_by_workload={
                ("cand-unknown", "w_unknown"): [unknown_run],
                ("cand-unknown", "w_tight"): [tight_run],
            },
            device_budget_minutes=3.0,
            objective="max_min",
        )
        self.assertEqual(qualified.winner_id, "cand-unknown")
        self.assertEqual(qualified.winner_min_headroom_us, 2_800)

    def test_selection_runs_registered_in_ledger_are_rejected_when_reused_for_acceptance(self) -> None:
        roster = ["ForkFest", "AshCloud"]
        commit_sha = "2" * 40
        tree_sha = "1" * 40
        baseline_hex = "3" * 64
        build_meta: dict[str, str] = {"commit": commit_sha, "key": "winner"}

        selection_dir = self.root / "selection_sweeps"
        logs = write_sweep_dir(
            selection_dir,
            build_meta,
            (53_000, 52_000),
            {"hex": b"sel-hex", "elf": b"sel-elf", "map": b"sel-map"},
        )
        parsed_selection_runs = [lq.parse_hardware_capture(log, roster) for log in logs]

        ctrl_a = replace(
            make_run([make_slot("ForkFest", 0, "boot", end_frame=2, default_us=54_500)], board_serial="SER-1"),
            hex_sha256=baseline_hex,
        )
        ctrl_b = replace(
            make_run([make_slot("AshCloud", 1, "boot", end_frame=2, default_us=52_000)], board_serial="SER-2"),
            hex_sha256=baseline_hex,
        )
        shortlist_policy = lq.EvaluationPolicy(
            policy_id="sel-to-accept-boot",
            workloads=(
                lq.ProtectedWorkload("w_fork", "ForkFest", 0, "boot"),
                lq.ProtectedWorkload("w_ash", "AshCloud", 1, "boot"),
            ),
            allowances_us={("w_fork", "*"): 200, ("w_ash", "*"): 200},
            target_min_gains_us={"w_fork": 500},
        )
        finalist = lq.ShortlistFinalist(
            candidate_id="winner-1",
            hex_sha256=build_meta["hex_sha256"],
            affected_workloads=("w_fork", "w_ash"),
            predicted_headroom_us={"w_fork": 7_000.0, "w_ash": 8_000.0},
        )
        capture_ledger = lq.CaptureLedger()
        selection = lq.evaluate_device_shortlist(
            shortlist_policy,
            [finalist],
            control_runs={name: [ctrl_a, ctrl_b] for name in lq.REQUIRED_CONTROLS},
            capture_ledger=capture_ledger,
            candidate_runs_by_workload={
                ("winner-1", "w_fork"): [parsed_selection_runs[0]],
                ("winner-1", "w_ash"): [parsed_selection_runs[1]],
            },
            objective="max_min",
        )
        self.assertEqual(selection.winner_id, "winner-1")

        copied_accept_dir = self.root / "reused_selection_for_accept"
        shutil.copytree(selection_dir, copied_accept_dir)
        for name in ("full-sweep-COM3.log", "full-sweep-COM4.log"):
            p = copied_accept_dir / name
            p.write_text(p.read_text(encoding="utf-8") + "profile provenance: tag=copied\n", encoding="utf-8")

        reg_report = lq.evaluate_candidate_against_controls(
            shortlist_policy,
            parsed_selection_runs,
            {name: [ctrl_a, ctrl_b] for name in lq.REQUIRED_CONTROLS},
        )
        challenge = lq.FrozenChallenge(
            winner_hex_sha256=build_meta["hex_sha256"],
            winner_recipe={"schema": 1, "intervals": []},
            source_tree=tree_sha,
            source_commit=commit_sha,
            baseline_hex_sha256=baseline_hex,
            policy_sha256=shortlist_policy.policy_digest(),
        )
        decision = lq.verify_acceptance_challenge(
            challenge,
            build_meta=build_meta,
            evidence_dir=copied_accept_dir,
            roster=roster,
            capture_ledger=capture_ledger,
            regression_report=reg_report,
            current_source_tree=tree_sha,
            current_source_commit=commit_sha,
            current_baseline_hex_sha256=baseline_hex,
        )
        self.assertFalse(decision.recommend)
        self.assertTrue(decision.rejected_reuse)
        self.assertEqual(decision.status, "retain_incumbent")


if __name__ == "__main__":
    unittest.main()
