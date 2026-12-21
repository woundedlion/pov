# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Contracts for flash layout records, coverage plans and diagnostic trace transfer."""

import copy
from dataclasses import FrozenInstanceError
import json
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import layout_records as lr


def _sample_manifests():
    diag = {
        "schema": 1,
        "playlist": ["ForkFest", "AshCloud"],
        "regions": {
            ".text.code": [0x60001000, 0x4000, "code_diag"],
            ".text.itcm": [0x00000000, 0x1000, "itcm_same"],
        },
        "inputs": {
            "src/ForkFest.cpp.o||.text.hot.step": {
                "address": 0x60001000,
                "size": 64,
                "owners": ["ForkFest"],
                "sha256": "aaa111",
            },
            "src/ForkFest.cpp.o||.text.hot.leaf": {
                "address": 0x60001040,
                "size": 32,
                "owners": ["ForkFest"],
                "sha256": "bbb222",
            },
            "lib/shared.a|math.o|.text.helper": {
                "address": 0x60001080,
                "size": 32,
                "owners": ["ForkFest"],
                "sha256": "ccc333",
            },
        },
        "veneers": {
            "__leaf_veneer": {
                "address": 0x60001100,
                "size": 8,
                "owners": ["ForkFest"],
                "sha256": "vvv444",
            },
        },
        "gates": {"ForkFest": ["src/ForkFest.cpp.o||.text.hot.step"]},
    }
    targ = copy.deepcopy(diag)
    targ["regions"][".text.code"] = [0x60001000, 0x4000, "code_targ"]
    targ["inputs"]["src/ForkFest.cpp.o||.text.hot.step"]["address"] = 0x60002000
    targ["inputs"]["src/ForkFest.cpp.o||.text.hot.leaf"]["address"] = 0x60002020
    targ["inputs"]["lib/shared.a|math.o|.text.helper"]["address"] = 0x60002040
    targ["veneers"]["__leaf_veneer"]["address"] = 0x60002200
    return diag, targ


class RecordIdentityTests(unittest.TestCase):
    def test_image_record_roundtrip_immutability_and_digest(self):
        digests = {"a.o": "111", "b.o": "222"}
        recipe = {"schema": 1, "inputs": {}, "intervals": []}
        image = lr.ImageRecord(
            source_tree="tree123",
            source_commit="commit456",
            toolchain="arm-none-eabi-gcc 11.3.1",
            flags=("-O2", "-mthumb"),
            object_digests=digests,
            playlist=("ForkFest", "AshCloud"),
            recipe=recipe,
            recipe_status="applied",
            elf_sha256="elf_h",
            map_sha256="map_h",
            hex_sha256="hex_h",
            manifest_sha256="man_h",
        )
        digests["c.o"] = "333"
        recipe["schema"] = 99
        self.assertNotIn("c.o", image.object_digests)
        self.assertEqual(image.recipe["schema"], 1)
        with self.assertRaises(FrozenInstanceError):
            image.toolchain = "other"  # type: ignore[misc]

        reloaded = lr.ImageRecord.from_dict(json.loads(json.dumps(image.to_dict())))
        self.assertEqual(reloaded, image)
        reordered = lr.ImageRecord(
            source_tree="tree123",
            source_commit="commit456",
            toolchain="arm-none-eabi-gcc 11.3.1",
            flags=("-O2", "-mthumb"),
            object_digests={"b.o": "222", "a.o": "111"},
            playlist=("ForkFest", "AshCloud"),
            recipe={"intervals": [], "inputs": {}, "schema": 1},
            recipe_status="applied",
            elf_sha256="elf_h",
            map_sha256="map_h",
            hex_sha256="hex_h",
            manifest_sha256="man_h",
        )
        self.assertEqual(lr.record_digest(image), lr.record_digest(reordered))
        self.assertEqual(lr.record_digest(image), lr.record_digest(image.to_dict()))

        for bad_kwargs in (
            {"schema": 2},
            {"playlist": ()},
            {"toolchain": "  "},
            {"hex_sha256": ""},
        ):
            payload = image.to_dict()
            payload.update(bad_kwargs)
            with self.assertRaises(ValueError):
                lr.ImageRecord.from_dict(payload)

    def test_model_record_asymmetric_interval_costs_and_measured_invariants(self):
        provisional = lr.ModelRecord(
            replacement_policy="unmeasured",
            policy_measured=False,
            sequential_refill_cost_us=(0.10, 0.25),
            nonsequential_refill_cost_us=(0.20, 0.45),
            refill_cost_measured=False,
        )
        self.assertAlmostEqual(provisional.cost_for_delta(10, sequential=True), 2.5)
        self.assertAlmostEqual(provisional.cost_for_delta(-10, sequential=True), -1.0)
        self.assertAlmostEqual(provisional.cost_for_delta(10, sequential=False), 4.5)
        self.assertAlmostEqual(provisional.cost_for_delta(-10, sequential=False), -2.0)
        self.assertEqual(provisional.cost_for_delta(0, sequential=False), 0.0)
        self.assertAlmostEqual(provisional.upper_refill_cost_us(), 0.45)
        self.assertEqual(lr.ModelRecord.from_dict(provisional.to_dict()), provisional)

        measured = lr.ModelRecord(
            replacement_policy="lru",
            policy_measured=True,
            sequential_refill_cost_us=(0.18, 0.18),
            nonsequential_refill_cost_us=(0.34, 0.34),
            refill_cost_measured=True,
            calibration_report={"held_out_max_error_us": 42.0},
        )
        self.assertEqual(
            lr.ModelRecord.from_dict(json.loads(json.dumps(measured.to_dict()))),
            measured,
        )

        with self.assertRaises(ValueError):
            lr.ModelRecord(replacement_policy="unmeasured", policy_measured=True)
        with self.assertRaises(ValueError):
            lr.ModelRecord(
                replacement_policy="lru",
                policy_measured=True,
                sequential_refill_cost_us=(0.10, 0.20),
                nonsequential_refill_cost_us=(0.30, 0.30),
                refill_cost_measured=True,
            )
        with self.assertRaises(ValueError):
            lr.ModelRecord(sequential_refill_cost_us=(0.30, 0.20))

    def test_microbenchmark_only_costs_need_held_out_calibration(self):
        """A measured point cost remains provisional before held-out validation."""
        model = lr.ModelRecord(
            refill_cost_measured=True,
            nonsequential_refill_cost_us=(0.8, 0.8),
            calibration_report={"microbenchmark_only": True},
        )
        self.assertFalse(model.calibrated)
        self.assertAlmostEqual(model.cost_for_delta(10, sequential=False), 10)
        self.assertAlmostEqual(model.cost_for_delta(-10, sequential=False), -6)
        data = model.to_dict()
        data["calibration_report"]["held_out_workloads"] = ["ForkFest"]
        calibrated = lr.ModelRecord.from_dict(data)
        self.assertFalse(calibrated.calibrated)
        self.assertAlmostEqual(calibrated.cost_for_delta(-10, sequential=False), -6)
        self.assertFalse(lr.ModelRecord(refill_cost_measured=True).calibrated)

    def test_trial_record_roundtrip_and_validation(self):
        model = lr.ModelRecord(
            replacement_policy="lru",
            policy_measured=True,
            sequential_refill_cost_us=(0.15, 0.20),
            nonsequential_refill_cost_us=(0.30, 0.40),
            refill_cost_measured=False,
        )
        trial = lr.TrialRecord(
            policy_version="v1",
            seeds=(7, 11),
            budgets={"candidates": 64, "relinks": 8, "board_minutes": 12.5},
            parent_layout_sha256="parent_sha",
            proposed_intervals=({"zone": "hot", "before": ["a"], "after": ["a"]},),
            search_order=("ForkFest", "AshCloud"),
            solver_version="local-search-v1",
            solver_status="completed",
            static_checks={"hot_gate": True, "itcm_bytes": 195000},
            workload_scores={"slot:0:ForkFest#0:boot": {"headroom_us": 5400.0}},
            unknowns=("absent_owners:stub",),
            timings={"search_ms": 42},
            evidence_refs=("trace_sha_1",),
            decision="retain",
            model=model,
            workload_floors={
                "slot:0:ForkFest#0:boot": {"optimal_refills": 2949, "recoverable_us": 1800.0}
            },
        )
        reloaded = lr.TrialRecord.from_dict(json.loads(json.dumps(trial.to_dict())))
        self.assertEqual(reloaded, trial)
        self.assertEqual(reloaded.model, model)
        self.assertEqual(
            reloaded.workload_floors["slot:0:ForkFest#0:boot"]["optimal_refills"], 2949
        )
        self.assertEqual(len(lr.record_digest(trial)), 64)

        bad = trial.to_dict()
        bad["budgets"] = {"candidates": -1}
        with self.assertRaises(ValueError):
            lr.TrialRecord.from_dict(bad)


class CoverageAndPlaylistTests(unittest.TestCase):
    def test_diff_playlists_tracks_repeated_occurrences_and_changed_predecessors(self):
        before = ["Alpha", "Beta", "Alpha", "Gamma"]
        after = ["Alpha", "Delta", "Beta", "Alpha"]
        diff = lr.diff_playlists(before, after)
        self.assertTrue(diff.has_changes)
        self.assertEqual([e.key for e in diff.added], [("Delta", 0)])
        self.assertEqual([e.key for e in diff.removed], [("Gamma", 0)])
        self.assertEqual([p.key for p in diff.moved], [("Beta", 0), ("Alpha", 1)])
        self.assertEqual(
            [(p.key, p.before_predecessor, p.after_predecessor) for p in diff.changed_predecessors],
            [(("Alpha", 0), "Gamma", "Alpha"), (("Beta", 0), "Alpha", "Delta")],
        )
        self.assertEqual(
            [(p.key, p.before_index, p.after_index, p.after_predecessor) for p in diff.matched],
            [(("Alpha", 1), 2, 3, "Beta")],
        )
        self.assertEqual(
            len(diff.removed) + len(diff.matched) + len(diff.changed_predecessors),
            len(before),
        )
        self.assertEqual(
            len(diff.added) + len(diff.matched) + len(diff.changed_predecessors),
            len(after),
        )
        self.assertEqual(lr.PlaylistDiff.from_dict(diff.to_dict()), diff)

        singleton = lr.diff_playlists(["Solo"], ["Solo"])
        self.assertFalse(singleton.has_changes)
        self.assertEqual(singleton.matched[0].after_predecessor, "boot")

    def test_coverage_plan_keeps_warm_transition_and_subgroups_pending_after_boot_slot(self):
        playlist = ["Alpha", "Beta", "Gamma", "Beta"]
        subgroups = (
            lr.SubgroupSpec(
                effect="Beta",
                occurrence=0,
                kind="hold",
                name="p2_hold",
                frame_range=(120, 240),
                preset=2,
            ),
            lr.SubgroupSpec(
                effect="Gamma",
                occurrence=0,
                kind="preset",
                name="warm_p1",
                frame_range=(40, 90),
                preset=1,
                require_warm_predecessor=True,
            ),
            lr.SubgroupSpec(
                effect="Beta",
                occurrence=1,
                kind="preset",
                name="unmapped_preset",
                preset=3,
            ),
        )
        plan = lr.build_coverage_plan(
            playlist,
            subgroups=subgroups,
            sweep_boot_indices=(0, 2),
            protect_warm_transitions=True,
        )
        self.assertEqual(lr.CoveragePlan.from_dict(plan.to_dict()), plan)

        # Boot-started sweep covers all 4 slots (with slot 0 and slot 2 starting from boot).
        boot_sweep_observations = [
            ("Alpha", 0, "boot", 0, (2, None)),
            ("Beta", 0, "Alpha", 0, (2, None)),
            ("Gamma", 0, "boot", 0, (2, None)),
            ("Beta", 1, "Gamma", 0, (2, None)),
        ]
        status = lr.evaluate_coverage(plan, boot_sweep_observations)
        self.assertFalse(status.complete)
        pending_kinds = {(w.effect, w.occurrence, w.kind, w.predecessor, w.frame_range)
                         for w in status.pending}
        self.assertEqual(
            pending_kinds,
            {
                ("Alpha", 0, "transition", "Beta", (2, None)),
                ("Gamma", 0, "transition", "Beta", (2, None)),
                ("Beta", 0, "hold", "Alpha", (120, 240)),
                ("Gamma", 0, "preset", "Beta", (40, 90)),
                ("Beta", 1, "preset", "Gamma", (2, None)),
            },
        )

        # Observing warm transitions and frame-windowed subgroups leaves only unmapped_preset pending.
        extended = boot_sweep_observations + [
            ("Alpha", 0, "Beta", 0, (2, None)),
            ("Gamma", 0, "Beta", 0, (2, None)),
            ("Beta", 0, "Alpha", 0, (120, 240)),
            ("Gamma", 0, "Beta", 0, (40, 90)),
        ]
        partial = lr.evaluate_coverage(plan, extended)
        self.assertEqual([w.kind for w in partial.pending], ["preset"])
        unmapped_id = partial.pending[0].workload_id
        self.assertEqual(len(lr.pending_workloads(plan, [unmapped_id])), len(plan.workloads) - 1)

        complete = lr.evaluate_coverage(plan, extended, validated_workload_ids=[unmapped_id])
        self.assertTrue(complete.complete)

        with self.assertRaises(ValueError):
            lr.WorkloadRecord("bad", "Alpha", 0, 0, "boot", frame_range=(1, 10))
        with self.assertRaises(ValueError):
            lr.build_coverage_plan(["Alpha"], subgroups=(lr.SubgroupSpec(effect="Missing"),))

    def test_promote_failing_frame_clamps_to_first_live_frame_and_deduplicates(self):
        plan = lr.build_coverage_plan(["ForkFest", "AshCloud"])
        slot = plan.workloads[0]
        promoted = lr.promote_failing_frame(plan, slot, failing_frame=10, radius=16)
        self.assertEqual(len(promoted.workloads), 3)
        reg = promoted.workloads[-1]
        self.assertEqual(reg.kind, "regression")
        self.assertEqual(reg.frame_range, (2, 26))
        self.assertEqual(lr.promote_failing_frame(promoted, slot, failing_frame=10, radius=16),
                         promoted)
        with self.assertRaises(ValueError):
            lr.promote_failing_frame(plan, slot, failing_frame=1)


class ThumbAndTraceTransferTests(unittest.TestCase):
    def test_thumb_instruction_size_and_stream_decoding(self):
        for hw in (0x0000, 0x4770, 0xB510, 0xDF00, 0xE7FE):
            self.assertEqual(lr.thumb_instruction_size(hw), 2)
        for hw in (0xE800, 0xEB00, 0xF000, 0xF7FF, 0xF800, 0xFFFF):
            self.assertEqual(lr.thumb_instruction_size(hw), 4)

        # 16-bit NOP (0xBF00), 32-bit BL (0xF000, 0xF801), 16-bit BX LR (0x4770)
        stream = (
            (0xBF00).to_bytes(2, "little")
            + (0xF000).to_bytes(2, "little")
            + (0xF801).to_bytes(2, "little")
            + (0x4770).to_bytes(2, "little")
        )
        self.assertEqual(lr.decode_thumb_stream(stream, base_offset=12),
                         [(12, 2), (14, 4), (18, 2)])
        with self.assertRaises(ValueError):
            lr.decode_thumb_stream(b"\x00\xbf\x00")
        with self.assertRaises(ValueError):
            lr.decode_thumb_stream((0xBF00).to_bytes(2, "little") + (0xF000).to_bytes(2, "little"))

    def test_four_byte_thumb_instruction_at_byte_30_crosses_two_lines_and_merges_shared_line(self):
        diag, targ = _sample_manifests()
        # step placed at 0x60002000 (line 0x3000100); offset 30..34 straddles into 0x3000101.
        # leaf placed at 0x60002020 (line 0x3000101); shares line 0x3000101 with step's tail.
        span_cross = lr.InstructionSpan(
            selector="src/ForkFest.cpp.o||.text.hot.step",
            offset=30,
            size=4,
            diagnostic_address=0x6000101E,
        )
        span_shared = lr.InstructionSpan(
            selector="src/ForkFest.cpp.o||.text.hot.leaf",
            offset=0,
            size=2,
            diagnostic_address=0x60001040,
        )
        span_itcm = lr.InstructionSpan(
            selector="itcm:fast_inner",
            offset=0,
            size=4,
            diagnostic_address=0x00000020,
        )
        trace = lr.TraceRecord(
            diagnostic_image_sha256="diag_sha",
            workload_id="slot:0:ForkFest#0:boot",
            evidence_level="ordered",
            sampling_method="arm_harness",
            rate_hz=None,
            lost_events=lr.LostEvents(),
            symbols=("ForkFest::step",),
            spans=(span_cross, span_shared, span_itcm),
            device_validated=True,
            has_device_observation=True,
        )
        transferred = lr.transfer_trace(trace, diag, targ, target_image_sha256="targ_sha")
        base_line = 0x60002000 // 32
        self.assertEqual(transferred.shipping_lines(span_cross), (base_line, base_line + 1))
        self.assertEqual(transferred.shipping_lines(span_shared), (base_line + 1,))
        self.assertEqual(transferred.shipping_lines(span_itcm), ())
        self.assertEqual(
            transferred.distinct_flash_lines((span_cross, span_shared, span_itcm)),
            (base_line, base_line + 1),
        )

    def test_simulator_self_check_cannot_claim_device_validation(self):
        base = dict(
            diagnostic_image_sha256="diag_sha",
            workload_id="slot:0:ForkFest#0:boot",
            evidence_level="ordered",
            sampling_method="arm_harness",
            rate_hz=None,
            lost_events=lr.LostEvents(),
            symbols=("ForkFest::step",),
            spans=(),
        )
        with self.assertRaises(ValueError):
            lr.TraceRecord(**base, device_validated=True, has_device_observation=True,
                           simulator_self_check_only=True)
        with self.assertRaises(ValueError):
            lr.TraceRecord(**base, device_validated=True, has_device_observation=False)
        with self.assertRaises(ValueError):
            lr.TraceRecord(**base, device_validated=True, has_device_observation=True,
                           control_flow_matched=False)
        with self.assertRaises(ValueError):
            lr.TraceRecord(**base, device_validated=True, has_device_observation=True,
                           render_output_matched=False)

        hypo = lr.TraceRecord(**base, has_device_observation=False)
        self.assertEqual(lr.effective_ordered_validation(hypo), "hypothetical")
        sim_only = lr.TraceRecord(**base, has_device_observation=True,
                                  simulator_self_check_only=True)
        self.assertEqual(lr.effective_ordered_validation(sim_only), "hypothetical")
        divergent = lr.TraceRecord(**base, has_device_observation=True, render_output_matched=False)
        self.assertEqual(lr.effective_ordered_validation(divergent), "divergent")
        valid = lr.TraceRecord(**base, device_validated=True, has_device_observation=True)
        self.assertEqual(lr.effective_ordered_validation(valid), "validated")

    def test_transfer_trace_maps_shipping_addresses_separately_and_collects_unknowns(self):
        diag, targ = _sample_manifests()
        targ["inputs"]["lib/shared.a|math.o|.text.helper"]["owners"] = []
        span_main = lr.InstructionSpan(
            selector="src/ForkFest.cpp.o||.text.hot.step",
            offset=8,
            size=4,
            diagnostic_address=0x60001008,
            call_targets=("veneer:__leaf_veneer",),
            indirect_targets=("lib/shared.a|math.o|.text.helper",),
            unresolved_call=True,
        )
        path_span = lr.InstructionSpan(
            selector="veneer:__leaf_veneer",
            offset=0,
            size=4,
            diagnostic_address=0x60001100,
            call_targets=("src/ForkFest.cpp.o||.text.hot.leaf",),
        )
        trace = lr.TraceRecord(
            diagnostic_image_sha256="diag_sha",
            workload_id="slot:0:ForkFest#0:boot",
            evidence_level="ordered",
            sampling_method="arm_harness",
            rate_hz=2000,
            lost_events=lr.LostEvents(deferred=1, truncated=True),
            symbols=("ForkFest::step",),
            spans=(span_main,),
            sampled_paths=(lr.SampledPath("hot_branch", 0.75, "pc_2khz", (path_span,)),),
            device_validated=False,
            unknowns=("unsampled_tail",),
        )
        self.assertEqual(lr.TraceRecord.from_dict(trace.to_dict()), trace)

        transferred = lr.transfer_trace(trace, diag, targ, target_image_sha256="targ_sha")
        self.assertEqual(
            transferred.shipping_addresses[("src/ForkFest.cpp.o||.text.hot.step", 8)],
            0x60002008,
        )
        self.assertEqual(
            transferred.diagnostic_addresses[("src/ForkFest.cpp.o||.text.hot.step", 8)],
            0x60001008,
        )
        self.assertEqual(transferred.shipping_addresses[("veneer:__leaf_veneer", 0)], 0x60002200)
        self.assertEqual(
            transferred.unknowns,
            (
                "unsampled_tail",
                "lost_ticks",
                "truncated_tail",
                "absent_owners:lib/shared.a|math.o|.text.helper",
                "unresolved_call:src/ForkFest.cpp.o||.text.hot.step+8",
                "hypothetical_stream",
            ),
        )
        self.assertEqual(lr.TransferredTrace.from_dict(transferred.to_dict()), transferred)

    def test_transfer_trace_rejects_inactive_recipe_and_divergent_ordered_window(self):
        diag, targ = _sample_manifests()
        span = lr.InstructionSpan("src/ForkFest.cpp.o||.text.hot.step", 0, 4, 0x60001000)
        trace = lr.TraceRecord(
            diagnostic_image_sha256="diag_sha",
            workload_id="slot:0:ForkFest#0:boot",
            evidence_level="sampled",
            sampling_method="pc_sampler",
            rate_hz=2000,
            lost_events=lr.LostEvents(),
            symbols=("ForkFest::step",),
            spans=(span,),
        )
        with self.assertRaisesRegex(lr.TraceTransferError, "inactive or unapplied recipe"):
            lr.transfer_trace(
                trace,
                diag,
                targ,
                recipe_status="reference layout, requalify: drift",
            )

        divergent = lr.TraceRecord(
            diagnostic_image_sha256="diag_sha",
            workload_id="slot:0:ForkFest#0:boot",
            evidence_level="ordered",
            sampling_method="arm_harness",
            rate_hz=None,
            lost_events=lr.LostEvents(),
            symbols=("ForkFest::step",),
            spans=(span,),
            control_flow_matched=False,
        )
        with self.assertRaisesRegex(lr.TraceTransferError, "divergent ordered window"):
            lr.transfer_trace(divergent, diag, targ)

    def test_transfer_trace_rejects_equal_size_with_different_bytes_or_alignment(self):
        diag, targ = _sample_manifests()
        sel = "src/ForkFest.cpp.o||.text.hot.step"
        span = lr.InstructionSpan(sel, 0, 4, 0x60001000)
        trace = lr.TraceRecord(
            diagnostic_image_sha256="diag_sha",
            workload_id="slot:0:ForkFest#0:boot",
            evidence_level="sampled",
            sampling_method="pc_sampler",
            rate_hz=2000,
            lost_events=lr.LostEvents(),
            symbols=("ForkFest::step",),
            spans=(span,),
        )

        # Equal size, different sha256.
        bad_bytes = copy.deepcopy(targ)
        bad_bytes["inputs"][sel]["sha256"] = "different_instructions"
        with self.assertRaises(lr.TraceTransferError):
            lr.transfer_trace(trace, diag, bad_bytes)

        # Equal size and sha256, different alignment.
        with self.assertRaises(lr.TraceTransferError):
            lr.transfer_trace(
                trace,
                diag,
                targ,
                diagnostic_alignments={sel: 4},
                target_alignments={sel: 8},
            )

    def test_transfer_trace_rejects_changed_callees_displaced_veneers_and_itcm_drift(self):
        diag, targ = _sample_manifests()
        sel = "src/ForkFest.cpp.o||.text.hot.step"
        leaf = "src/ForkFest.cpp.o||.text.hot.leaf"
        span = lr.InstructionSpan(sel, 0, 4, 0x60001000, call_targets=(leaf,))
        trace = lr.TraceRecord(
            diagnostic_image_sha256="diag_sha",
            workload_id="slot:0:ForkFest#0:boot",
            evidence_level="sampled",
            sampling_method="pc_sampler",
            rate_hz=2000,
            lost_events=lr.LostEvents(),
            symbols=("ForkFest::step",),
            spans=(span,),
        )

        # Previously direct call rerouted through a veneer.
        with self.assertRaises(lr.TraceTransferError):
            lr.transfer_trace(
                trace,
                diag,
                targ,
                diagnostic_callees={sel: (leaf,)},
                target_callees={sel: ("veneer:__leaf_veneer",)},
            )

        # Referenced veneer changes target in target_callees.
        veneer_span = lr.InstructionSpan(sel, 0, 4, 0x60001000,
                                         call_targets=("veneer:__leaf_veneer",))
        veneer_trace = lr.TraceRecord(
            diagnostic_image_sha256="diag_sha",
            workload_id="slot:0:ForkFest#0:boot",
            evidence_level="sampled",
            sampling_method="pc_sampler",
            rate_hz=2000,
            lost_events=lr.LostEvents(),
            symbols=("ForkFest::step",),
            spans=(veneer_span,),
        )
        with self.assertRaises(lr.TraceTransferError):
            lr.transfer_trace(
                veneer_trace,
                diag,
                targ,
                diagnostic_callees={
                    sel: ("veneer:__leaf_veneer",),
                    "veneer:__leaf_veneer": (leaf,),
                },
                target_callees={
                    sel: ("veneer:__leaf_veneer",),
                    "veneer:__leaf_veneer": ("lib/shared.a|math.o|.text.helper",),
                },
            )

        # Referenced veneer disappears from target manifest.
        missing_veneer = copy.deepcopy(targ)
        missing_veneer["veneers"].pop("__leaf_veneer")
        with self.assertRaises(lr.TraceTransferError):
            lr.transfer_trace(veneer_trace, diag, missing_veneer)

        # Ambiguous selector present in both inputs and veneers.
        ambiguous = copy.deepcopy(targ)
        ambiguous["veneers"][sel] = copy.deepcopy(ambiguous["veneers"]["__leaf_veneer"])
        with self.assertRaises(lr.TraceTransferError):
            lr.transfer_trace(trace, diag, ambiguous)

        # Out-of-bounds span offset + size > entry["size"].
        oob_trace = lr.TraceRecord(
            diagnostic_image_sha256="diag_sha",
            workload_id="slot:0:ForkFest#0:boot",
            evidence_level="sampled",
            sampling_method="pc_sampler",
            rate_hz=2000,
            lost_events=lr.LostEvents(),
            symbols=("ForkFest::step",),
            spans=(lr.InstructionSpan(sel, 62, 4, 0x6000103E),),
        )
        with self.assertRaises(lr.TraceTransferError):
            lr.transfer_trace(oob_trace, diag, targ)

        # ITCM region hash drift when trace touches an ITCM selector.
        itcm_trace = lr.TraceRecord(
            diagnostic_image_sha256="diag_sha",
            workload_id="slot:0:ForkFest#0:boot",
            evidence_level="sampled",
            sampling_method="pc_sampler",
            rate_hz=2000,
            lost_events=lr.LostEvents(),
            symbols=("fast_fn",),
            spans=(lr.InstructionSpan("itcm:fast_fn", 0, 4, 0x00000010),),
        )
        itcm_drifted = copy.deepcopy(targ)
        itcm_drifted["regions"][".text.itcm"][2] = "itcm_changed"
        with self.assertRaises(lr.TraceTransferError):
            lr.transfer_trace(itcm_trace, diag, itcm_drifted)
        transfer = lr.transfer_trace(itcm_trace, diag, itcm_drifted, relinked_finalist=True)
        self.assertEqual(transfer.shipping_addresses[("itcm:fast_fn", 0)], 0x10)
        for field in (0, 1):
            moved = copy.deepcopy(itcm_drifted)
            moved["regions"][".text.itcm"][field] += 4
            with self.assertRaisesRegex(lr.TraceTransferError, "ITCM region changed"):
                lr.transfer_trace(itcm_trace, diag, moved, relinked_finalist=True)

    def test_host_or_instrumented_trace_offered_as_ordered_downgrades_to_sampled(self):
        for source in ("host", "host_build", "instrumented", "instrumented_build", "pc_sampler"):
            self.assertEqual(lr.classify_trace_evidence(source, "ordered"), ("sampled", True))
            trace = lr.TraceRecord(
                diagnostic_image_sha256="diag_sha",
                workload_id="slot:0:ForkFest#0:boot",
                evidence_level="ordered",
                sampling_method=source,
                rate_hz=None,
                lost_events=lr.LostEvents(),
                symbols=("ForkFest::step",),
                spans=(),
                device_validated=True,
                has_device_observation=True,
                trace_source=source,
            )
            self.assertEqual(trace.evidence_level, "sampled")
            self.assertEqual(trace.offered_evidence_level, "ordered")
            self.assertFalse(trace.device_validated)
            self.assertIn("non_shipping_trace_downgraded_to_sampled", trace.unknowns)
            self.assertEqual(lr.effective_ordered_validation(trace), "hypothetical")
            reloaded = lr.TraceRecord.from_dict(json.loads(json.dumps(trace.to_dict())))
            self.assertEqual(reloaded, trace)

        for shipping_source in lr.SHIPPING_ORDERED_SOURCES:
            self.assertEqual(
                lr.classify_trace_evidence(shipping_source, "ordered"), ("ordered", False)
            )
            valid = lr.TraceRecord(
                diagnostic_image_sha256="diag_sha",
                workload_id="slot:0:ForkFest#0:boot",
                evidence_level="ordered",
                sampling_method=shipping_source,
                rate_hz=None,
                lost_events=lr.LostEvents(),
                symbols=("ForkFest::step",),
                spans=(),
                device_validated=True,
                has_device_observation=True,
                trace_source=shipping_source,
            )
            self.assertEqual(valid.evidence_level, "ordered")
            self.assertIsNone(valid.offered_evidence_level)
            self.assertEqual(lr.effective_ordered_validation(valid), "validated")

    def test_byte_runs_compression_and_two_byte_shift_line_splitting(self):
        sel = "src/ForkFest.cpp.o||.text.hot.step"
        events = [
            # Entry prologue: 2 + 4 = 6 contiguous bytes at offset 0.
            (sel, 0, 2, 0x60001000),
            (sel, 2, 4, 0x60001002),
            # 3 iterations of a 16-byte loop body at offset 16..32.
            (sel, 16, 4, 0x60001010),
            (sel, 20, 4, 0x60001014),
            (sel, 24, 8, 0x60001018),
            (sel, 16, 4, 0x60001010),
            (sel, 20, 4, 0x60001014),
            (sel, 24, 8, 0x60001018),
            (sel, 16, 4, 0x60001010),
            (sel, 20, 4, 0x60001014),
            (sel, 24, 8, 0x60001018),
        ]
        runs = lr.compress_executed_pc_runs(events)
        self.assertEqual(
            runs,
            (
                lr.ByteRun(sel, offset=0, length=6, repeat=1, diagnostic_address=0x60001000),
                lr.ByteRun(sel, offset=16, length=16, repeat=3, diagnostic_address=0x60001010),
            ),
        )

        loop_run = runs[1]
        aligned_base = 0x60002000
        shifted_base = 0x60002002
        base_line = aligned_base // 32
        self.assertEqual(loop_run.placed_flash_lines(aligned_base), (base_line,))
        self.assertEqual(loop_run.placed_flash_lines(shifted_base), (base_line, base_line + 1))

        diag, targ = _sample_manifests()
        targ["inputs"][sel]["address"] = shifted_base
        window = lr.FrameTraceWindow(frame=2, runs=runs, anchor_us=54120.0, phase="steady")
        trace = lr.TraceRecord(
            diagnostic_image_sha256="diag_sha",
            workload_id="slot:0:ForkFest#0:boot",
            evidence_level="ordered",
            sampling_method="armv7em_emulator",
            rate_hz=None,
            lost_events=lr.LostEvents(),
            symbols=("ForkFest::step",),
            spans=(),
            windows=(window,),
            device_validated=True,
            has_device_observation=True,
        )
        self.assertEqual(lr.TraceRecord.from_dict(trace.to_dict()), trace)
        transferred = lr.transfer_trace(trace, diag, targ, target_image_sha256="targ_sha")
        self.assertEqual(
            transferred.shipping_run_lines(loop_run), (base_line, base_line + 1)
        )

    def test_relinked_finalist_updates_veneer_position_while_rejecting_changed_callee(self):
        diag, targ = _sample_manifests()
        sel = "src/ForkFest.cpp.o||.text.hot.step"
        leaf = "src/ForkFest.cpp.o||.text.hot.leaf"
        # Relinked finalist relocates __leaf_veneer and updates its encoded branch literal.
        targ["veneers"]["__leaf_veneer"]["address"] = 0x60003400
        targ["veneers"]["__leaf_veneer"]["sha256"] = "relinked_stub_bytes"

        stub_run = lr.ByteRun(
            selector="veneer:__leaf_veneer",
            offset=0,
            length=8,
            repeat=4,
            diagnostic_address=0x60001100,
            call_targets=(leaf,),
        )
        trace = lr.TraceRecord(
            diagnostic_image_sha256="diag_sha",
            workload_id="slot:0:ForkFest#0:boot",
            evidence_level="ordered",
            sampling_method="armv7em_emulator",
            rate_hz=None,
            lost_events=lr.LostEvents(),
            symbols=("ForkFest::step",),
            spans=(),
            windows=(lr.FrameTraceWindow(frame=3, runs=(stub_run,)),),
            device_validated=True,
            has_device_observation=True,
        )
        callees = {sel: ("veneer:__leaf_veneer",), "veneer:__leaf_veneer": (leaf,)}

        with self.assertRaises(lr.TraceTransferError):
            lr.transfer_trace(
                trace,
                diag,
                targ,
                diagnostic_callees=callees,
                target_callees=callees,
                relinked_finalist=False,
            )

        transferred = lr.transfer_trace(
            trace,
            diag,
            targ,
            diagnostic_callees=callees,
            target_callees=callees,
            relinked_finalist=True,
        )
        self.assertEqual(
            transferred.shipping_addresses[("veneer:__leaf_veneer", 0)], 0x60003400
        )
        self.assertEqual(
            transferred.diagnostic_addresses[("veneer:__leaf_veneer", 0)], 0x60001100
        )

        # Even on a relinked finalist, a veneer rerouted to a different destination is rejected.
        wrong_callees = {
            sel: ("veneer:__leaf_veneer",),
            "veneer:__leaf_veneer": ("lib/shared.a|math.o|.text.helper",),
        }
        with self.assertRaises(lr.TraceTransferError):
            lr.transfer_trace(
                trace,
                diag,
                targ,
                diagnostic_callees=callees,
                target_callees=wrong_callees,
                relinked_finalist=True,
            )


if __name__ == "__main__":
    unittest.main()
