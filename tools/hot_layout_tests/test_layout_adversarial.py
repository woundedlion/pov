# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""End-to-end adversarial acceptance suite covering all 17 section 8 safeguards."""

from __future__ import annotations

from dataclasses import replace
import hashlib
import json
from pathlib import Path
import struct
import sys
import tempfile
import unittest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
import armv7m_trace as at  # noqa: E402
import hot_layout as hl  # noqa: E402
import layout_audit  # noqa: E402
import layout_model as lm  # noqa: E402
import layout_qualify as lq  # noqa: E402
import layout_records as lr  # noqa: E402
import layout_search as ls  # noqa: E402
import qualify_phantasm as qp  # noqa: E402


def _make_trace(
    workload_id: str,
    runs: tuple[lr.ByteRun, ...],
    *,
    anchor_us: float = 56_000.0,
    trace_source: str = "armv7em_emulator",
    evidence_level: str = "ordered",
    device_validated: bool = True,
    has_device_observation: bool = True,
) -> lr.TraceRecord:
    spans = tuple(
        lr.InstructionSpan(
            selector=r.selector,
            offset=r.offset,
            size=r.length,
            diagnostic_address=r.diagnostic_address or 0x60010000,
        )
        for r in runs
    )
    return lr.TraceRecord(
        diagnostic_image_sha256="d" * 64,
        workload_id=workload_id,
        evidence_level=evidence_level,
        sampling_method=trace_source,
        rate_hz=None,
        lost_events=lr.LostEvents(),
        symbols=(workload_id,),
        spans=spans,
        device_validated=device_validated,
        has_device_observation=has_device_observation,
        windows=(lr.FrameTraceWindow(frame=2, runs=runs, anchor_us=anchor_us),),
        trace_source=trace_source,
    )


def _make_slot(
    effect: str,
    slot_index: int,
    predecessor: str = "boot",
    *,
    end_frame: int = 40,
    default_us: int = 48_000,
    overrides: dict[int, int] | None = None,
    dma_overruns: int = 0,
    complete: bool = True,
) -> lq.SlotCapture:
    frames = {f: default_us for f in range(2, end_frame + 1)}
    if overrides:
        frames.update(overrides)
    spills = sum(d > lq.SPILL_WINDOW_US for d in frames.values())
    return lq.SlotCapture(
        effect=effect,
        slot_index=slot_index,
        observed_predecessor=predecessor,
        segment=0,
        rpm=480,
        mode="standalone",
        setup_us=4_000,
        margin_us=45_000,
        frames_by_number=frames,
        spills=spills,
        dma_overruns=dma_overruns,
        window_us=4_500,
        budget_us=49_500,
        complete=complete,
    )


def _make_run(
    slots: list[lq.SlotCapture],
    *,
    hex_sha: str = "b" * 64,
    source_sha: str = "a" * 40,
    board_serial: str = "BOARD-1",
    dma_overruns: int = 0,
    run_order: int = 1,
    complete: bool = True,
) -> lq.HardwareRun:
    return lq.HardwareRun(
        source_sha=source_sha,
        hex_sha256=hex_sha,
        slots=tuple(slots),
        port="COM3",
        board_serial=board_serial,
        dma_overruns=dma_overruns,
        run_order=run_order,
        complete=complete,
    )


class AdversarialAcceptanceSuite(unittest.TestCase):
    def test_01_joint_replay_detects_combined_third_line_across_consumers(self) -> None:
        # Reference: A in set 0 (0x60010000), B in set 1 (+16K+32), C in set 1 (+32K+32).
        # Move 1 swaps B into set 0 (+16K): A-B-A fits in 2 ways!
        # Move 2 swaps C into set 0 (+32K): A-C-A fits in 2 ways!
        # Combined Move 1+2 puts A, B, and C all in set 0 -> A-B-C-A thrashes on every reuse!
        ref = ls.build_reference_zones(
            zones={
                "hot": [
                    "sec_a",
                    16_384 - 32,
                    "pad_b",
                    "sec_b",
                    16_384 - 64,
                    "pad_c",
                    "sec_c",
                ],
                "warm": [],
                "cold": [],
            },
            sizes={"sec_a": 32, "pad_b": 32, "sec_b": 32, "pad_c": 32, "sec_c": 32},
            alignments={k: 32 for k in ("sec_a", "pad_b", "sec_b", "pad_c", "sec_c")},
            gated=("sec_a",),
            start=0x60010000,
        )
        runs_w1 = tuple(
            r
            for _ in range(40)
            for r in (
                lr.ByteRun("sec_a", 0, 32, 1, 0x60010000),
                lr.ByteRun("sec_b", 0, 32, 1, 0x60014020),
                lr.ByteRun("sec_c", 0, 32, 1, 0x60018020),
            )
        )
        runs_w2 = tuple(
            r
            for _ in range(25)
            for r in (
                lr.ByteRun("sec_c", 0, 32, 1, 0x60018020),
                lr.ByteRun("sec_b", 0, 32, 1, 0x60014020),
                lr.ByteRun("sec_a", 0, 32, 1, 0x60010000),
            )
        )
        k_pb = ref.key_by_selector["pad_b"]
        k_b = ref.key_by_selector["sec_b"]
        k_pc = ref.key_by_selector["pad_c"]
        k_c = ref.key_by_selector["sec_c"]

        m1_recipe = ls.build_recipe_from_intervals(ref, {("hot", 2, 4): ((k_b, k_pb), "previous_end")})
        m2_recipe = ls.build_recipe_from_intervals(ref, {("hot", 5, 7): ((k_c, k_pc), "previous_end")})
        m12_recipe = ls.build_recipe_from_intervals(
            ref,
            {
                ("hot", 2, 4): ((k_b, k_pb), "previous_end"),
                ("hot", 5, 7): ((k_c, k_pc), "previous_end"),
            },
        )
        res_m1 = ls.resolve_recipe_against_reference(ref, m1_recipe)
        res_m2 = ls.resolve_recipe_against_reference(ref, m2_recipe)
        res_m12 = ls.resolve_recipe_against_reference(ref, m12_recipe)

        for runs in (runs_w1, runs_w2):
            st_ref = lm.full_replay_two_way(runs, ref.reference_placement)
            st_m1 = lm.incremental_replay_two_way(st_ref, runs, res_m1.placement)
            st_m2 = lm.incremental_replay_two_way(st_ref, runs, res_m2.placement)
            st_m12 = lm.incremental_replay_two_way(st_ref, runs, res_m12.placement)
            # Isolated moves each produce zero recurrent misses (only 3 cold first touches).
            self.assertEqual(st_m1.refills, 3)
            self.assertEqual(st_m2.refills, 3)
            # Joint replay detects the 3rd competing line in set 0 for every consumer!
            self.assertGreater(st_m12.refills, 70)

        model = lr.ModelRecord("lru", True, (10.0, 10.0), (10.0, 10.0), True)
        search_res = ls.run_seeded_local_search(
            ref,
            [
                ls.SearchWorkload("w1", "ForkFest", trace=_make_trace("w1", runs_w1, anchor_us=55_000.0), allowances_us=100.0),
                ls.SearchWorkload("w2", "AshCloud", trace=_make_trace("w2", runs_w2, anchor_us=54_000.0), allowances_us=100.0),
            ],
            model=model,
            seeds=(1,),
            budgets=ls.SearchBudgets(max_candidates=16, max_steps_per_seed=6),
        )
        for cand in search_res.shortlist:
            self.assertNotEqual(cand.resolved.canonical_key, res_m12.canonical_key)

    def test_02_shared_physical_line_counted_once_and_straddling_thumb2_counted_in_both_lines(self) -> None:
        # `sec_left` [0x60010000, 0x60010010) and `sec_right` [0x60010010, 0x60010022) share line
        # 0x60010000 // 32; `sec_right` places a 4-byte Thumb-2 instruction (`MOVW r0, #1`) at
        # byte 30 (offset 14 of `sec_right` => address 0x6001001E..0x60010022), straddling into
        # the next 32-byte line!
        base = 0x60010000
        left_code = struct.pack("<8H", *([0xBF00] * 8))  # 16 B of NOPs at [0x00, 0x10)
        # 7 NOPs (14 B -> 0x10..0x1E), MOVW r0, #1 (4 B -> 0x1E..0x22), BX LR (2 B -> 0x22..0x24)
        movw_bytes = struct.pack("<HH", 0xF240, 0x0001)
        right_code = struct.pack("<7H", *([0xBF00] * 7)) + movw_bytes + struct.pack("<H", 0x4770)

        manifest = {
            "schema": 1,
            "playlist": ["ForkFest"],
            "regions": {
                hl.FLASH_OUTPUT: [
                    base,
                    len(left_code) + len(right_code),
                    hashlib.sha256(left_code + right_code).hexdigest(),
                ]
            },
            "inputs": {
                "sec_left": {
                    "address": base,
                    "size": len(left_code),
                    "owners": ["ForkFest"],
                    "sha256": hashlib.sha256(left_code).hexdigest(),
                },
                "sec_right": {
                    "address": base + len(left_code),
                    "size": len(right_code),
                    "owners": ["ForkFest"],
                    "sha256": hashlib.sha256(right_code).hexdigest(),
                },
            },
            "veneers": {},
            "gates": {},
        }
        mem = at.MemoryHarness({base: left_code + right_code})
        emu = at.Armv7mEmulator(mem, at.SelectorAddressMap.from_manifest(manifest))
        frame_res = emu.run_function(base, frame=2)
        self.assertEqual(frame_res.return_value, 1)

        placement = lm.placement_from_manifest(manifest)
        line0 = base // 32
        line1 = line0 + 1
        # Straddling 4-byte Thumb-2 instruction at [0x6001001E, 0x60010022) touches BOTH lines.
        self.assertEqual(lm.instruction_flash_lines(base + 30, 4), (line0, line1))

        # Both sections occupy `line0`, and `sec_right` crosses into `line1`: total distinct lines = 2!
        replay = lm.full_replay_two_way(frame_res.window.runs, placement)
        self.assertEqual(replay.first_touches, 2)
        self.assertEqual(replay.refills, 2)
        static = lm.score_static_workload(
            [lm.StaticScenario("live", ("sec_left", "sec_right"))],
            placement,
        )
        self.assertEqual(static.distinct_lines, 2)

    def test_03_equal_length_different_alignment_changed_callee_displaced_veneer_or_inactive_recipe_rejected(self) -> None:
        base_manifest = {
            "schema": 1,
            "playlist": ["ForkFest"],
            "regions": {hl.FLASH_OUTPUT: [0x60010000, 0x20000, "r" * 64]},
            "inputs": {
                "a": {"address": 0x60010000, "size": 32, "owners": ["ForkFest"], "sha256": "1" * 64},
                "b": {"address": 0x60014000, "size": 32, "owners": ["ForkFest"], "sha256": "2" * 64},
            },
            "veneers": {
                "v": {"address": 0x60010020, "size": 8, "owners": ["ForkFest"], "sha256": "3" * 64},
            },
            "gates": {"ForkFest": ["b"]},
        }
        runs = tuple(
            r
            for _ in range(30)
            for r in (
                lr.ByteRun("a", 0, 32, 1, 0x60010000, call_targets=("veneer:v",)),
                lr.ByteRun("b", 0, 32, 1, 0x60014000),
                lr.ByteRun("veneer:v", 0, 8, 1, 0x60010020),
            )
        )
        trace = _make_trace("w_fork", runs, anchor_us=58_000.0)

        # (a) Equal length with changed alignment -> rejected!
        with self.assertRaises(lr.TraceTransferError):
            lr.transfer_trace(
                trace,
                base_manifest,
                base_manifest,
                diagnostic_alignments={"a": 4, "b": 32},
                target_alignments={"a": 8, "b": 32},
            )

        # (b) Changed call target -> rejected!
        with self.assertRaises(lr.TraceTransferError):
            lr.transfer_trace(
                trace,
                base_manifest,
                base_manifest,
                diagnostic_callees={"veneer:v": ("itcm:fast_a",)},
                target_callees={"veneer:v": ("itcm:fast_b",)},
            )

        # (c) Inactive / unapplied recipe fallback -> rejected!
        with self.assertRaises(lr.TraceTransferError):
            lr.transfer_trace(
                trace,
                base_manifest,
                base_manifest,
                recipe_status="reference layout, requalify: changed neighborhood",
            )

        # (d) Displaced veneer on relink lands in set 0 (0x60018000), forming a 3-way conflict
        # with `a` (0x60010000) and `b` (0x60014000) -> detected and rejected before measurement!
        displaced_manifest = json.loads(json.dumps(base_manifest))
        displaced_manifest["veneers"]["v"]["address"] = 0x60018000
        img_ref = lr.ImageRecord(
            "t" * 40, "c" * 40, "gcc", ("-O2",), {"o": "1" * 64}, ("ForkFest",),
            {"schema": 1, "inputs": {}, "intervals": []}, "applied",
            "e" * 64, "m" * 64, "a" * 64, "f" * 64,
        )
        ver = ls.verify_relinked_finalist(
            candidate_id="cand_veneer_clash",
            reference_image=img_ref,
            reference_manifest=base_manifest,
            finalist_image=img_ref,
            finalist_manifest=displaced_manifest,
            proposed_recipe={"schema": 1, "inputs": {}, "intervals": []},
            predicted_placement={"a": (0x60010000, 32), "b": (0x60014000, 32)},
            workloads=[ls.SearchWorkload("w_fork", "ForkFest", trace=trace, allowances_us=100.0)],
            model=lr.ModelRecord("lru", True, (25.0, 25.0), (25.0, 25.0), True),
        )
        self.assertFalse(ver.passed)

    def test_04_lost_owner_widens_coverage_despite_non_empty_owner_union(self) -> None:
        before = {
            "schema": 1,
            "playlist": ["ForkFest", "AshCloud", "Knotwork"],
            "regions": {hl.FLASH_OUTPUT: [0x60010000, 128, "r" * 64]},
            "inputs": {
                "shared_helper": {
                    "address": 0x60010000,
                    "size": 32,
                    "owners": ["ForkFest"],
                    "sha256": "1" * 64,
                }
            },
            "veneers": {},
            "gates": {},
        }
        after = json.loads(json.dumps(before))
        after["inputs"]["shared_helper"]["address"] = 0x60010020
        after["inputs"]["shared_helper"]["owners"] = []

        diff = layout_audit.compare(before, after)
        self.assertTrue(diff["unknown_owners"])
        self.assertEqual(diff["affected"], ["AshCloud", "ForkFest", "Knotwork"])

        policy = lq.EvaluationPolicy(
            "pol-4",
            (
                lq.ProtectedWorkload("w_fork", "ForkFest", 0, "boot"),
                lq.ProtectedWorkload("w_ash", "AshCloud", 1, "ForkFest"),
                lq.ProtectedWorkload("w_knot", "Knotwork", 2, "AshCloud"),
            ),
            {("w_fork", "*"): 200, ("w_ash", "*"): 200, ("w_knot", "*"): 200},
            {"w_fork": 300},
        )
        sched = lq.plan_measurements(
            policy,
            roster=("ForkFest", "AshCloud", "Knotwork"),
            boards=("SER-1",),
            audit_diff=diff,
        )
        self.assertEqual(
            {item.effect for item in sched},
            {"ForkFest", "AshCloud", "Knotwork"},
        )

    def test_05_sub_limit_59ms_slot_peak_does_not_mask_50_to_57ms_subgroup_regression(self) -> None:
        w_slot = lq.ProtectedWorkload("w_slot", "ForkFest", 0, "boot", frame_range=(2, None))
        w_sub = lq.ProtectedWorkload("w_sub", "ForkFest", 0, "boot", frame_range=(20, 40))
        policy = lq.EvaluationPolicy(
            "pol-5",
            (w_slot, w_sub),
            {("w_slot", "*"): 200, ("w_sub", "*"): 200},
            {"w_slot": 100},
        )
        # Control: frame 5 is 59,200 us, subgroup [20..40] is 50,000 us.
        ctrl_slot = _make_slot("ForkFest", 0, end_frame=45, default_us=50_000, overrides={5: 59_200})
        # Candidate: frame 5 improved to 59,000 us (< 60 ms!), but frame 25 jumped to 57,000 us (+7 ms!).
        cand_slot = _make_slot("ForkFest", 0, end_frame=45, default_us=50_000, overrides={5: 59_000, 25: 57_000})

        ctrl_run = _make_run([ctrl_slot], hex_sha="0" * 64, run_order=2)
        cand_run = _make_run([cand_slot], hex_sha="1" * 64, run_order=1)

        report = lq.evaluate_candidate_against_controls(
            policy,
            [cand_run],
            {ctrl: [ctrl_run] for ctrl in lq.REQUIRED_CONTROLS},
        )
        self.assertTrue(report.absolute_limits_passed)
        self.assertEqual(report.controls["reference"]["w_sub"].max_delta_us, 7_000)
        self.assertFalse(report.controls["reference"]["w_sub"].within_allowance)
        self.assertFalse(report.passed)
        self.assertFalse(report.recommend)

    def test_06_ten_successive_150us_losses_blocked_at_second_step_by_200us_fixed_baseline(self) -> None:
        w_target = lq.ProtectedWorkload("w_target", "ForkFest", 0, "boot")
        w_guard = lq.ProtectedWorkload("w_guard", "AshCloud", 1, "ForkFest")
        policy = lq.EvaluationPolicy(
            "pol-6",
            (w_target, w_guard),
            {("w_target", "*"): 200, ("w_guard", "*"): 200},
            {"w_target": 300},
        )
        initial_run = _make_run(
            [
                _make_slot("ForkFest", 0, "boot", default_us=56_000),
                _make_slot("AshCloud", 1, "ForkFest", default_us=50_000),
            ],
            hex_sha="0" * 64,
            run_order=2,
        )
        ledger = lq.BaselineLedger.from_initial_runs((w_target, w_guard), [initial_run])

        promoted_steps = 0
        blocked_step: int | None = None
        prev_ref_run = initial_run

        for step in range(1, 11):
            cand_run = _make_run(
                [
                    _make_slot("ForkFest", 0, "boot", default_us=56_000 - 400 * step),
                    _make_slot("AshCloud", 1, "ForkFest", default_us=50_000 + 150 * step),
                ],
                hex_sha=f"{step:064x}",
                run_order=1,
            )
            controls = ledger.as_control_runs(reference_runs=[prev_ref_run])
            report = lq.evaluate_candidate_against_controls(policy, [cand_run], controls)
            if not report.recommend:
                blocked_step = step
                # Adjacent comparison (`last_qualified`) was only +150 us (within 200 us),
                # while `fixed_baseline` caught +300 us > 200 us!
                self.assertTrue(report.controls["last_qualified"]["w_guard"].within_allowance)
                self.assertFalse(report.controls["fixed_baseline"]["w_guard"].within_allowance)
                self.assertEqual(report.controls["fixed_baseline"]["w_guard"].max_delta_us, 300)
                break
            ledger.promote_candidate(policy, [cand_run], report)
            prev_ref_run = replace(cand_run, run_order=2)
            promoted_steps += 1

        self.assertEqual(promoted_steps, 1)
        self.assertEqual(blocked_step, 2)

    def test_07_sweep_half_starting_at_boot_leaves_warm_transition_unverified_and_schedules_context(self) -> None:
        playlist = ("ForkFest", "AshCloud")
        cov_plan = lr.build_coverage_plan(
            playlist,
            sweep_boot_indices=(0, 1),
            protect_warm_transitions=True,
        )
        # Sweep half 2 booted directly into slot 1 (`AshCloud` with predecessor `"boot"`).
        cov_eval = lr.evaluate_coverage(
            cov_plan,
            observed_keys=[
                ("ForkFest", 0, "boot", 0, (2, None)),
                ("AshCloud", 0, "boot", 0, (2, None)),
            ],
        )
        self.assertFalse(cov_eval.complete)
        pending_ids = [w.workload_id for w in cov_eval.pending]
        self.assertEqual(
            pending_ids,
            ["transition:0:ForkFest#0:AshCloud", "transition:1:AshCloud#0:ForkFest"],
        )

        w_slot0 = lq.ProtectedWorkload("slot0", "ForkFest", 0, "boot")
        w_warm1 = lq.ProtectedWorkload("trans1", "AshCloud", 1, "ForkFest")
        policy = lq.EvaluationPolicy(
            "pol-7",
            (w_slot0, w_warm1),
            {("slot0", "*"): 200, ("trans1", "*"): 200},
            {"slot0": 300},
        )
        boot_half_run = _make_run(
            [
                _make_slot("ForkFest", 0, "boot", default_us=54_000),
                _make_slot("AshCloud", 1, "boot", default_us=52_000),
            ],
            hex_sha="1" * 64,
            run_order=1,
        )
        ctrl_run = _make_run(
            [
                _make_slot("ForkFest", 0, "boot", default_us=55_000),
                _make_slot("AshCloud", 1, "ForkFest", default_us=52_000),
            ],
            hex_sha="0" * 64,
            run_order=2,
        )
        rep = lq.evaluate_candidate_against_controls(
            policy,
            [boot_half_run],
            {c: [ctrl_run] for c in lq.REQUIRED_CONTROLS},
            roster=playlist,
        )
        self.assertIn("trans1", rep.unverified_workloads)
        self.assertFalse(rep.passed)
        self.assertTrue(any(s.workload_id == "trans1" and s.entry_slot_index == 0 for s in rep.scheduled_followups))

    def test_08_exact_60ms_peak_positive_dma_overrun_or_incomplete_slot_each_refuses_qualification(self) -> None:
        w = lq.ProtectedWorkload("w0", "ForkFest", 0, "boot")
        policy = lq.EvaluationPolicy("pol-8", (w,), {("w0", "*"): 5_000}, {"w0": 100})
        ctrl = _make_run([_make_slot("ForkFest", 0, "boot", default_us=59_500)], hex_sha="0" * 64, run_order=2)
        controls = {c: [ctrl] for c in lq.REQUIRED_CONTROLS}

        # (a) Exact 60,000 us peak with 0 spills (< 62,500 us spill window!) fails strict < 60,000 us.
        slot_60ms = _make_slot("ForkFest", 0, "boot", default_us=50_000, overrides={10: 60_000})
        self.assertEqual(slot_60ms.spills, 0)
        rep_60 = lq.evaluate_candidate_against_controls(policy, [_make_run([slot_60ms])], controls)
        self.assertFalse(rep_60.absolute_limits_passed)
        self.assertFalse(rep_60.passed)

        # (b) Positive DMA overrun count with fast 45 ms peak fails qualification.
        rep_dma = lq.evaluate_candidate_against_controls(
            policy,
            [_make_run([_make_slot("ForkFest", 0, "boot", default_us=45_000)], dma_overruns=1)],
            controls,
        )
        self.assertFalse(rep_dma.absolute_limits_passed)
        self.assertFalse(rep_dma.passed)

        # (c) Incomplete slot fails qualification.
        rep_inc = lq.evaluate_candidate_against_controls(
            policy,
            [_make_run([_make_slot("ForkFest", 0, "boot", default_us=45_000, complete=False)])],
            controls,
        )
        self.assertFalse(rep_inc.absolute_limits_passed)
        self.assertFalse(rep_inc.passed)

    def test_09_copied_tuning_log_under_new_name_rejected_for_acceptance(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            code_sha = "2" * 40
            tree_sha = "1" * 40
            base_hex = "3" * 64
            build_meta: dict[str, str] = {"commit": code_sha, "key": "win"}
            artifacts = {"hex": b"winner-hex", "elf": b"winner-elf", "map": b"winner-map"}

            ev_dir = root / "accept"
            ev_dir.mkdir()
            for idx, draw in enumerate((53_000, 52_000)):
                port = f"COM{idx + 3}"
                lp = ev_dir / f"full-sweep-{port}.log"
                img = ev_dir / f"{lp.stem}_image"
                img.mkdir()
                for ext, blob in artifacts.items():
                    t = img / f"firmware.{ext}"
                    t.write_bytes(blob)
                    build_meta[f"{ext}_sha256"] = qp.digest(t)
                h_sha = build_meta["hex_sha256"]
                payload = (
                    f"profile selected index={idx} segment=0 role=standalone rows=2 rpm=480\n"
                    f"build idx={idx} build=50 window=50 budget=100 margin=50 us\n"
                    f"ft {draw} 2\n"
                    f"build idx={1 - idx} build=30 window=40 budget=100 margin=60 us\n"
                )
                lp.write_text(
                    payload
                    + f"profile provenance: source_sha={code_sha}\n"
                    + f"profile provenance: phantasm_hex_sha256={h_sha}\n"
                    + f"profile provenance: port={port}\n",
                    encoding="utf-8",
                )
                lp.with_suffix(".run.log").write_text(
                    f"Phantasm firmware {h_sha} from {code_sha}\n"
                    f"device: {port} serial=SER-{idx + 1} location=usb\n"
                    f"firmware: firmware.hex sha256={h_sha}\n"
                    f"{payload}"
                    f"profile_capture: wrote {lp.name} ({len(payload.splitlines())} lines)\n",
                    encoding="utf-8",
                )

            # Copy COM3 log from an earlier tuning location under a different name before acceptance!
            tuning_copy = root / "tuning_trial_01.log"
            tuning_copy.write_text(
                (ev_dir / "full-sweep-COM3.log").read_text(encoding="utf-8")
                + "profile provenance: note=tuning_trial\n",
                encoding="utf-8",
            )
            ledger = lq.CaptureLedger()
            ledger.register_capture(tuning_copy)

            w0 = lq.ProtectedWorkload("w0", "ForkFest", 0, "boot")
            pol = lq.EvaluationPolicy("pol-9", (w0,), {("w0", "*"): 200}, {"w0": 500})
            ctrl = _make_run([_make_slot("ForkFest", 0, "boot", default_us=55_000)], hex_sha=base_hex, run_order=2)
            cand = _make_run([_make_slot("ForkFest", 0, "boot", default_us=53_000)], hex_sha=build_meta["hex_sha256"], run_order=1)
            reg = lq.evaluate_candidate_against_controls(pol, [cand], {c: [ctrl] for c in lq.REQUIRED_CONTROLS})

            challenge = lq.FrozenChallenge(
                winner_hex_sha256=build_meta["hex_sha256"],
                winner_recipe={"schema": 1, "inputs": {}, "intervals": []},
                source_tree=tree_sha,
                source_commit=code_sha,
                baseline_hex_sha256=base_hex,
                policy_sha256=pol.policy_digest(),
            )
            decision = lq.verify_acceptance_challenge(
                challenge,
                build_meta=build_meta,
                evidence_dir=ev_dir,
                roster=("ForkFest", "AshCloud"),
                capture_ledger=ledger,
                regression_report=reg,
                current_source_tree=tree_sha,
                current_source_commit=code_sha,
                current_baseline_hex_sha256=base_hex,
            )
            self.assertTrue(decision.rejected_reuse)
            self.assertFalse(decision.recommend)
            self.assertTrue(decision.preserve_baseline)

    def test_10_exhausted_search_budget_missing_evidence_or_superseded_source_preserves_baseline(self) -> None:
        ref = ls.build_reference_zones(
            zones={"hot": ["a", "b"], "warm": [], "cold": []},
            sizes={"a": 32, "b": 32},
            alignments={"a": 32, "b": 32},
        )
        tr = _make_trace("w0", (lr.ByteRun("a", 0, 32, 10, 0x60010000),), anchor_us=57_000.0)
        # (a) Exhausted candidate budget (`max_candidates=0`) -> 0 checked candidates, preserves baseline!
        exhausted = ls.run_seeded_local_search(
            ref,
            [ls.SearchWorkload("w0", "ForkFest", trace=tr)],
            model=lr.ModelRecord("lru", True, (5.0, 5.0), (5.0, 5.0), True),
            budgets=ls.SearchBudgets(max_candidates=0, max_steps_per_seed=5),
        )
        self.assertEqual(exhausted.status, "unresolved")
        self.assertEqual(exhausted.decision, "unresolved_budget_exhausted")
        self.assertTrue(exhausted.preserve_baseline)
        self.assertEqual(exhausted.shortlist, ())

        with tempfile.TemporaryDirectory() as tmp:
            missing_dir = Path(tmp) / "nonexistent"
            ledger = lq.CaptureLedger()
            # No checked candidate (`challenge=None`).
            d_none = lq.verify_acceptance_challenge(
                None,
                build_meta={"commit": "a" * 40},
                evidence_dir=missing_dir,
                roster=("ForkFest",),
                capture_ledger=ledger,
                regression_report=None,
                current_source_tree="t" * 40,
                current_source_commit="a" * 40,
                current_baseline_hex_sha256="0" * 64,
            )
            self.assertFalse(d_none.recommend)
            self.assertTrue(d_none.preserve_baseline)

            ch = lq.FrozenChallenge("f" * 64, {"schema": 1}, "t" * 40, "a" * 40, "0" * 64, "p" * 64)
            # (b) Missing evidence directory.
            d_missing = lq.verify_acceptance_challenge(
                ch,
                build_meta={"commit": "a" * 40, "hex_sha256": "f" * 64},
                evidence_dir=missing_dir,
                roster=("ForkFest",),
                capture_ledger=ledger,
                regression_report=None,
                current_source_tree="t" * 40,
                current_source_commit="a" * 40,
                current_baseline_hex_sha256="0" * 64,
            )
            self.assertEqual(d_missing.status, "retain_incumbent")
            self.assertTrue(d_missing.preserve_baseline)

            # (c) Newer source commit supersedes winner.
            d_sup = lq.verify_acceptance_challenge(
                ch,
                build_meta={"commit": "a" * 40, "hex_sha256": "f" * 64},
                evidence_dir=missing_dir,
                roster=("ForkFest",),
                capture_ledger=ledger,
                regression_report=None,
                current_source_tree="t" * 40,
                current_source_commit="b" * 40,
                current_baseline_hex_sha256="0" * 64,
            )
            self.assertEqual(d_sup.status, "superseded")
            self.assertFalse(d_sup.recommend)
            self.assertTrue(d_sup.preserve_baseline)

    def test_11_incremental_per_set_rescore_matches_full_replay_across_all_512_sets_and_workloads(self) -> None:
        ref = ls.build_reference_zones(
            zones={
                "hot": ["s0", "s1", 16_384 - 128, "s2", "s3", 16_384 - 128, "s4", "s5"],
                "warm": ["w0", "w1"],
                "cold": [],
            },
            sizes={k: 64 for k in ("s0", "s1", "s2", "s3", "s4", "s5", "w0", "w1")},
            alignments={k: 32 for k in ("s0", "s1", "s2", "s3", "s4", "s5", "w0", "w1")},
            start=0x60010000,
        )
        workloads_runs = {
            "wl_a": tuple(
                r
                for _ in range(15)
                for r in (
                    lr.ByteRun("s0", 0, 64, 1, 0x60010000),
                    lr.ByteRun("s2", 0, 64, 1, 0x60014000),
                    lr.ByteRun("s4", 0, 64, 1, 0x60018000),
                    lr.ByteRun("w0", 0, 64, 1, 0x60018080),
                )
            ),
            "wl_b": tuple(
                r
                for _ in range(12)
                for r in (
                    lr.ByteRun("s1", 16, 48, 2, 0x60010050),
                    lr.ByteRun("s3", 0, 64, 1, 0x60014040),
                    lr.ByteRun("w1", 0, 64, 1, 0x600180C0),
                )
            ),
        }
        k_s0 = ref.key_by_selector["s0"]
        k_s1 = ref.key_by_selector["s1"]
        k_w0 = ref.key_by_selector["w0"]
        k_w1 = ref.key_by_selector["w1"]
        recipe = ls.build_recipe_from_intervals(
            ref,
            {
                ("hot", 0, 2): ((k_s1, k_s0), "previous_end"),
                ("hot", 3, 4): ((k_w0,), "previous_end"),
                ("warm", 0, 2): ((k_w1, ref.key_by_selector["s2"]), "previous_end"),
            },
        )
        resolved = ls.resolve_recipe_against_reference(ref, recipe)

        for policy in ("lru", "round_robin", "plru"):
            for runs in workloads_runs.values():
                base_full = lm.full_replay_two_way(runs, ref.reference_placement, policy=policy)
                inc = lm.incremental_replay_two_way(base_full, runs, resolved.placement)
                cand_full = lm.full_replay_two_way(runs, resolved.placement, policy=policy)

                self.assertGreater(inc.reused_set_count, 500)
                self.assertEqual(inc.refills, cand_full.refills)
                self.assertEqual(inc.first_touches, cand_full.first_touches)
                self.assertEqual(inc.sequential_refills, cand_full.sequential_refills)
                self.assertEqual(inc.nonsequential_refills, cand_full.nonsequential_refills)
                self.assertEqual(inc.refills_by_set, cand_full.refills_by_set)
                self.assertEqual(inc.first_touches_by_set, cand_full.first_touches_by_set)

    def test_12_two_byte_shift_splitting_executed_byte_run_into_next_cache_line_recounted(self) -> None:
        # Before shift: `sec` starts at 0x60010010 (residue 16 mod 32). A 16-byte ByteRun at
        # offset 0 spans [0x60010010, 0x60010020), fitting cleanly inside 1 physical line!
        # After a 2-byte shift: `sec` starts at 0x60010012 (residue 18 mod 32), so the SAME
        # 16-byte ByteRun spans [0x60010012, 0x60010022), crossing into the next 32-byte line,
        # where `comp_a` and `comp_b` already occupy set 1!
        run_stream = tuple(
            r
            for _ in range(25)
            for r in (
                lr.ByteRun("sec", 0, 16, 1, 0x60010010),
                lr.ByteRun("comp_a", 0, 32, 1, 0x60014020),
                lr.ByteRun("comp_b", 0, 32, 1, 0x60018020),
            )
        )
        pl_before = {
            "sec": (0x60010010, 20),
            "comp_a": (0x60014020, 32),
            "comp_b": (0x60018020, 32),
        }
        pl_shifted = {
            "sec": (0x60010012, 20),
            "comp_a": (0x60014020, 32),
            "comp_b": (0x60018020, 32),
        }
        lines_before = lm.resolve_run_lines(run_stream, pl_before)
        lines_shifted = lm.resolve_run_lines(run_stream, pl_shifted)
        self.assertEqual(len(lines_before), 75)
        self.assertEqual(len(lines_shifted), 100)

        st_before = lm.full_replay_two_way(run_stream, pl_before)
        st_shifted = lm.incremental_replay_two_way(st_before, run_stream, pl_shifted)
        self.assertEqual(st_before.first_touches, 3)
        self.assertEqual(st_before.refills, 3)
        self.assertEqual(st_shifted.first_touches, 4)
        # Set 1 now sees 3 distinct lines every iteration (sec's spilled tail + comp_a + comp_b)!
        self.assertGreater(st_shifted.refills, 70)

    def test_13_two_way_placement_beating_fully_associative_lru_reported_while_belady_floor_holds(self) -> None:
        # 1,025 distinct lines cycled 3 times:
        # Sets 0..510 each get 2 lines (fit in 2 ways with 0 recurrent misses!).
        # Only set 511 gets 3 lines. Meanwhile 1,024-line FA-LRU misses on EVERY single access!
        base_line = 0x60010000 // 32
        base_line -= base_line % 512
        one_pass: list[int] = []
        for s in range(512):
            one_pass.append(base_line + s)
        for s in range(512):
            one_pass.append(base_line + 512 + s)
        one_pass.append(base_line + 1024 + 511)  # 1,025th distinct line in set 511
        stream = one_pass * 3

        floor = lm.compute_workload_floor(stream, upper_refill_cost_us=5.0)
        self.assertEqual(floor.distinct_lines, 1_025)
        self.assertEqual(floor.fa_lru_refills, len(stream))
        self.assertTrue(floor.beats_fa_lru)
        self.assertLess(floor.two_way_refills, floor.fa_lru_refills)
        self.assertGreater(floor.vs_fa_lru.two_way_hit_fa_miss, 2_000)
        # Unrestricted Belady optimal floor still strictly holds!
        self.assertLessEqual(floor.optimal_refills, floor.two_way_refills)

    def test_14_host_or_instrumented_trace_offered_as_ordered_downgraded_to_sampled_and_ranks_nothing(self) -> None:
        ref = ls.build_reference_zones(
            zones={"hot": ["a", "b"], "warm": [], "cold": []},
            sizes={"a": 32, "b": 32},
            alignments={"a": 32, "b": 32},
        )
        for non_shipping in ("host", "host_build", "instrumented", "instrumented_build"):
            offered = _make_trace(
                "w_fork",
                (lr.ByteRun("a", 0, 32, 10, 0x60010000),),
                trace_source=non_shipping,
                evidence_level="ordered",
                device_validated=True,
                has_device_observation=True,
            )
            self.assertEqual(offered.evidence_level, "sampled")
            self.assertEqual(offered.offered_evidence_level, "ordered")
            self.assertFalse(offered.device_validated)

            val = at.validate_ordered_trace_against_device(
                offered,
                {"source": "teensy40_hardware"},
            )
            self.assertEqual(val.status, "downgraded_to_sampled")

            res = ls.run_seeded_local_search(
                ref,
                [ls.SearchWorkload("w_fork", "ForkFest", trace=offered)],
                model=lr.ModelRecord("lru", True, (5.0, 5.0), (5.0, 5.0), True),
            )
            self.assertEqual(res.status, "insufficient_evidence")
            self.assertEqual(res.ranking.status, "insufficient_evidence")
            self.assertEqual(res.ranking.ranked, ())

    def test_15_candidate_moving_input_owned_by_untraced_workload_held_for_direct_measurement(self) -> None:
        # Swapping `fork_hot` with `islamic_partner` cures ForkFest's 3-way set conflict,
        # but `islamic_partner` is owned by `IslamicStars`, which has no validated ordered trace!
        ref = ls.build_reference_zones(
            zones={
                "hot": ["fork_hot", "islamic_partner", 16_384 - 64, "g1", 16_384 - 32, "g2"],
                "warm": [],
                "cold": [],
            },
            sizes={"fork_hot": 32, "islamic_partner": 32, "g1": 32, "g2": 32},
            alignments={k: 32 for k in ("fork_hot", "islamic_partner", "g1", "g2")},
            owners={
                "fork_hot": ("ForkFest",),
                "islamic_partner": ("IslamicStars",),
                "g1": ("ForkFest",),
                "g2": ("ForkFest",),
            },
            gated=("g1", "g2"),
            start=0x60010000,
        )
        fork_runs = tuple(
            r
            for _ in range(40)
            for r in (
                lr.ByteRun("fork_hot", 0, 32, 1, 0x60010000),
                lr.ByteRun("g1", 0, 32, 1, 0x60014000),
                lr.ByteRun("g2", 0, 32, 1, 0x60018000),
            )
        )
        res = ls.run_seeded_local_search(
            ref,
            [
                ls.SearchWorkload("w_fork", "ForkFest", trace=_make_trace("w_fork", fork_runs, anchor_us=58_000.0)),
                ls.SearchWorkload("w_islamic", "IslamicStars", trace=None),
            ],
            model=lr.ModelRecord("lru", True, (10.0, 10.0), (10.0, 10.0), True),
            min_gain_us=100.0,
            seeds=(1,),
            budgets=ls.SearchBudgets(max_candidates=12, max_steps_per_seed=5),
        )
        self.assertEqual(res.shortlist, ())
        self.assertGreaterEqual(len(res.held_candidates), 1)
        self.assertIn("w_islamic", res.ranking.scheduled_measurements)

        # Device shortlist also holds the candidate until `w_islamic` has a hardware run.
        held_cand = res.held_candidates[0]
        finalist = lq.ShortlistFinalist(
            candidate_id=held_cand.candidate_id,
            hex_sha256="c" * 64,
            affected_workloads=("w_fork",),
            predicted_headroom_us={"w_fork": 5_000.0},
            required_unknown_workloads=("w_islamic",),
        )
        pol = lq.EvaluationPolicy(
            "pol-15",
            (
                lq.ProtectedWorkload("w_fork", "ForkFest", 0, "boot"),
                lq.ProtectedWorkload("w_islamic", "IslamicStars", 1, "ForkFest"),
            ),
            {("w_fork", "*"): 200, ("w_islamic", "*"): 200},
            {"w_fork": 300},
        )
        ctrl = _make_run(
            [
                _make_slot("ForkFest", 0, "boot", default_us=58_000),
                _make_slot("IslamicStars", 1, "ForkFest", default_us=51_000),
            ],
            hex_sha="0" * 64,
            run_order=2,
        )
        fork_only_cand = _make_run(
            [_make_slot("ForkFest", 0, "boot", default_us=54_000)],
            hex_sha="c" * 64,
            run_order=1,
        )
        sel = lq.evaluate_device_shortlist(
            pol,
            [finalist],
            control_runs={c: [ctrl] for c in lq.REQUIRED_CONTROLS},
            capture_ledger=lq.CaptureLedger(),
            candidate_runs_by_workload={(held_cand.candidate_id, "w_fork"): [fork_only_cand]},
        )
        self.assertTrue(sel.retain_incumbent)
        self.assertEqual(sel.trials[0].status, "held_pending_measurement")
        self.assertEqual(sel.trials[0].evaluation_order[0], "w_islamic")

    def test_16_predicted_gain_measuring_slower_on_development_pair_quarantines_workload(self) -> None:
        # Development pair predicted -1,400 us gain on `w_ash`, yet device measured +520 us slower!
        quarantined = lm.quarantine_falsified_workloads([
            {"workload_id": "w_ash", "predicted_delta_us": -1_400.0, "measured_delta_us": 520.0},
            {"workload_id": "w_fork", "predicted_delta_us": -2_100.0, "measured_delta_us": -1_950.0},
        ])
        self.assertEqual(quarantined, frozenset({"w_ash"}))

        ref = ls.build_reference_zones(
            zones={"hot": ["ash_a", "ash_b", 16_384 - 64, "g1", 16_384 - 32, "g2"], "warm": [], "cold": []},
            sizes={"ash_a": 32, "ash_b": 32, "g1": 32, "g2": 32},
            alignments={k: 32 for k in ("ash_a", "ash_b", "g1", "g2")},
            owners={"ash_a": ("AshCloud",), "ash_b": ("AshCloud",), "g1": ("AshCloud",), "g2": ("AshCloud",)},
            gated=("g1", "g2"),
        )
        ash_runs = tuple(
            r
            for _ in range(30)
            for r in (
                lr.ByteRun("ash_a", 0, 32, 1, 0x60010000),
                lr.ByteRun("g1", 0, 32, 1, 0x60014000),
                lr.ByteRun("g2", 0, 32, 1, 0x60018000),
            )
        )
        res = ls.run_seeded_local_search(
            ref,
            [ls.SearchWorkload("w_ash", "AshCloud", trace=_make_trace("w_ash", ash_runs, anchor_us=57_500.0))],
            model=lr.ModelRecord("lru", True, (10.0, 10.0), (10.0, 10.0), True),
            quarantined_workloads=quarantined,
        )
        self.assertEqual(res.status, "insufficient_evidence")
        self.assertIn("w_ash", res.ranking.quarantined_workloads)
        self.assertIn("w_ash", res.ranking.unknown_workloads)
        self.assertEqual(res.ranking.modeled_workloads, ())

    def test_17_large_gain_on_loose_workload_cannot_offset_small_allowed_loss_on_tightest_workload(self) -> None:
        # Loose workload: 12,000 us headroom (U = 48,000 us) -> gains 2,000 us (U = 46,000 us, headroom 14,000 us).
        # Tight workload: 1,500 us headroom (U = 58,500 us) -> loses 100 us (U = 58,600 us, headroom 1,400 us),
        # which is within Tight's 200 us allowance (`admissible=True`), yet ranks BELOW `reference`!
        ref_cand = lm.CandidateLayout(
            "reference",
            {
                "w_loose": lm.WorkloadEvaluation(
                    evidence_level="ordered",
                    validated=True,
                    predicted_peak_u_us=48_000.0,
                    anchor_peak_us=48_000.0,
                    allowances_us=200.0,
                ),
                "w_tight": lm.WorkloadEvaluation(
                    evidence_level="ordered",
                    validated=True,
                    predicted_peak_u_us=58_500.0,
                    anchor_peak_us=58_500.0,
                    allowances_us=200.0,
                ),
            },
        )
        tradeoff_cand = lm.CandidateLayout(
            "cand_tradeoff",
            {
                "w_loose": lm.WorkloadEvaluation(
                    evidence_level="ordered",
                    validated=True,
                    predicted_peak_u_us=46_000.0,
                    anchor_peak_us=48_000.0,
                    allowances_us=200.0,
                ),
                "w_tight": lm.WorkloadEvaluation(
                    evidence_level="ordered",
                    validated=True,
                    predicted_peak_u_us=58_600.0,
                    anchor_peak_us=58_500.0,
                    allowances_us=200.0,
                ),
            },
            moved_bytes=64,
        )
        ranking = lm.rank_candidates([ref_cand, tradeoff_cand])
        self.assertEqual([c.candidate_id for c in ranking.ranked], ["reference", "cand_tradeoff"])
        tradeoff_ranked = ranking.ranked[1]
        self.assertTrue(tradeoff_ranked.admissible)
        self.assertAlmostEqual(tradeoff_ranked.min_headroom_us, 1_400.0)
        self.assertLess(tradeoff_ranked.min_headroom_us, ranking.ranked[0].min_headroom_us)


if __name__ == "__main__":
    unittest.main()
