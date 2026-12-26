# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Contracts for flash layout records and diagnostic trace transfer."""

import copy
from dataclasses import FrozenInstanceError, replace
import json
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import armv7m_trace as at
import layout_model as lm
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


def _trace(**overrides):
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
    base.update(overrides)
    return lr.TraceRecord(**base)


def _placed_lines(run, address):
    """Distinct flash lines of `run` when its first byte is at `address`."""
    placement = {run.selector: (address - run.offset, run.offset + run.length)}
    return set(lm.resolve_run_lines([run], placement))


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

    def test_loss_and_model_records_reject_unknown_keys(self):
        for record, key in ((lr.LostEvents, "lost_tick"), (lr.ModelRecord, "policy_mesured")):
            with self.subTest(record=record.__name__), self.assertRaisesRegex(ValueError, key):
                record.from_dict({key: 1})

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
        held_out_only = lr.ModelRecord.from_dict(data)
        self.assertFalse(held_out_only.calibrated)
        self.assertAlmostEqual(held_out_only.cost_for_delta(-10, sequential=False), -6)
        self.assertFalse(lr.ModelRecord(refill_cost_measured=True).calibrated)

    def test_trial_record_serialization_and_validation(self):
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
            decision="retain",
            model=model,
            workload_floors={
                "slot:0:ForkFest#0:boot": {"optimal_refills": 2949, "recoverable_us": 1800.0}
            },
        )
        stored = json.loads(json.dumps(trial.to_dict()))
        self.assertEqual(lr.ModelRecord.from_dict(stored.pop("model")), model)
        self.assertEqual(stored["seeds"], [7, 11])
        self.assertEqual(stored["proposed_intervals"], list(trial.proposed_intervals))
        self.assertEqual(stored["search_order"], ["ForkFest", "AshCloud"])
        self.assertEqual(stored["unknowns"], ["absent_owners:stub"])
        for name in ("budgets", "static_checks", "workload_scores", "workload_floors", "timings"):
            self.assertEqual(stored[name], getattr(trial, name))
        self.assertEqual(len(lr.record_digest(trial)), 64)

        for change, message in (({"budgets": {"candidates": -1}}, "budgets"),
                                ({"model": model.to_dict()}, "model must be a ModelRecord")):
            with self.subTest(message), self.assertRaisesRegex(ValueError, message):
                replace(trial, **change)


class ManifestSpanTests(unittest.TestCase):
    def test_every_reader_rejects_a_malformed_manifest(self) -> None:
        span = {"address": 0x60000000, "size": 4}
        other = {"address": 0x60000100, "size": 4}
        for manifest, message in (
            ({"schema": 2}, "unsupported layout manifest schema 2"),
            ({"inputs": {"a": span}}, "unsupported layout manifest schema None"),
            ({"schema": 1, "inputs": {"a": {**span, "size": 0}}}, "non-positive size"),
            ({"schema": 1, "veneers": {"a": {**span, "size": -4}}}, "non-positive size"),
            ({"schema": 1, "veneers": {"a": span, "veneer:a": other}}, "duplicate manifest selector"),
        ):
            for read in (lm.placement_from_manifest, at.SelectorAddressMap.from_manifest):
                with self.subTest(manifest=manifest, read=read), self.assertRaisesRegex(ValueError, message):
                    read(manifest)


class ThumbAndTraceTransferTests(unittest.TestCase):
    def test_thumb_instruction_size(self):
        for hw in (0x0000, 0x4770, 0xB510, 0xDF00, 0xE7FE):
            self.assertEqual(lr.thumb_instruction_size(hw), 2)
        for hw in (0xE800, 0xEB00, 0xF000, 0xF7FF, 0xF800, 0xFFFF):
            self.assertEqual(lr.thumb_instruction_size(hw), 4)

    def test_four_byte_thumb_instruction_at_byte_30_shares_second_line_with_leaf(self):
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
        base_line = 0x60002000 // 32
        placement = lm.placement_from_manifest(targ)
        for span, lines in ((span_cross, {base_line, base_line + 1}), (span_shared, {base_line + 1})):
            run = lr.ByteRun(span.selector, span.offset, span.size)
            self.assertEqual(set(lm.resolve_run_lines([run], placement)), lines)
        lr.transfer_trace(_trace(spans=(span_cross, span_shared)), diag, targ)

    def test_simulator_self_check_cannot_claim_device_validation(self):
        with self.assertRaises(ValueError):
            _trace(device_validated=True, has_device_observation=True, simulator_self_check_only=True)
        with self.assertRaises(ValueError):
            _trace(device_validated=True, has_device_observation=False)
        with self.assertRaises(ValueError):
            _trace(device_validated=True, has_device_observation=True, control_flow_matched=False)
        with self.assertRaises(ValueError):
            _trace(device_validated=True, has_device_observation=True, render_output_matched=False)

        hypo = _trace(has_device_observation=False)
        self.assertFalse(lr.trace_device_validated(hypo))
        sim_only = _trace(has_device_observation=True, simulator_self_check_only=True)
        self.assertFalse(lr.trace_device_validated(sim_only))
        divergent = _trace(has_device_observation=True, render_output_matched=False)
        self.assertFalse(lr.trace_device_validated(divergent))
        valid = _trace(device_validated=True, has_device_observation=True)
        self.assertTrue(lr.trace_device_validated(valid))

    def test_transfer_trace_checks_selectors_and_addresses(self):
        diag, targ = _sample_manifests()
        leaf = "src/ForkFest.cpp.o||.text.hot.leaf"
        span_main = lr.InstructionSpan(
            selector="src/ForkFest.cpp.o||.text.hot.step",
            offset=8,
            size=4,
            diagnostic_address=0x60001008,
        )
        veneer_span = lr.InstructionSpan(
            selector="veneer:__leaf_veneer",
            offset=0,
            size=4,
            diagnostic_address=0x60001100,
        )
        trace = _trace(
            rate_hz=2000,
            lost_events=lr.LostEvents(deferred=1, truncated=True),
            spans=(span_main, veneer_span),
            windows=(lr.FrameTraceWindow(frame=2, runs=(lr.ByteRun(leaf, 0, 4),)),),
            unknowns=("unsampled_tail",),
        )
        self.assertEqual(lr.TraceRecord.from_dict(trace.to_dict()), trace)
        stored = trace.to_dict()
        stored["sampled_paths"] = [{"name": "branch", "weight": 1.0, "provenance": "pc", "spans": stored["spans"]}]
        for item in (*stored["spans"], *stored["windows"][0]["runs"]):
            item.update(call_targets=["veneer:gone"], indirect_targets=[])
        self.assertEqual(lr.TraceRecord.from_dict(stored), trace)

        lr.transfer_trace(trace, diag, targ)
        for table, name in (("inputs", leaf), ("veneers", "__leaf_veneer")):
            missing = copy.deepcopy(targ)
            del missing[table][name]
            with self.subTest(name), self.assertRaisesRegex(lr.TraceTransferError, "missing .*target manifest"):
                lr.transfer_trace(trace, diag, missing)
        moved = replace(span_main, diagnostic_address=0x6000100C)
        with self.assertRaisesRegex(lr.TraceTransferError, "conflicting diagnostic_address"):
            lr.transfer_trace(replace(trace, spans=(span_main, moved)), diag, targ)

    def test_transfer_trace_rejects_inactive_recipe_and_divergent_ordered_window(self):
        diag, targ = _sample_manifests()
        span = lr.InstructionSpan("src/ForkFest.cpp.o||.text.hot.step", 0, 4, 0x60001000)
        trace = _trace(
            evidence_level="sampled",
            sampling_method="pc_sampler",
            rate_hz=2000,
            spans=(span,),
        )
        with self.assertRaisesRegex(lr.TraceTransferError, "inactive or unapplied recipe"):
            lr.transfer_trace(
                trace,
                diag,
                targ,
                recipe_status="reference layout, requalify: drift",
            )

        divergent = _trace(spans=(span,), control_flow_matched=False)
        with self.assertRaisesRegex(lr.TraceTransferError, "divergent ordered window"):
            lr.transfer_trace(divergent, diag, targ)

    def test_transfer_trace_rejects_equal_size_with_different_bytes(self):
        diag, targ = _sample_manifests()
        sel = "src/ForkFest.cpp.o||.text.hot.step"
        span = lr.InstructionSpan(sel, 0, 4, 0x60001000)
        trace = _trace(
            evidence_level="sampled",
            sampling_method="pc_sampler",
            rate_hz=2000,
            spans=(span,),
        )

        bad_bytes = copy.deepcopy(targ)
        bad_bytes["inputs"][sel]["sha256"] = "different_instructions"
        with self.assertRaises(lr.TraceTransferError):
            lr.transfer_trace(trace, diag, bad_bytes)

    def test_transfer_trace_accepts_relocated_bytes_only_in_a_relinked_finalist(self):
        diag, relocated = _sample_manifests()
        sel = "src/ForkFest.cpp.o||.text.hot.step"
        trace = _trace(spans=(lr.InstructionSpan(sel, 0, 4, 0x60001000),))
        relocated["inputs"][sel]["sha256"] = "relocated"
        lr.transfer_trace(trace, diag, relocated, relinked_finalist=True)
        with self.assertRaisesRegex(lr.TraceTransferError, "instruction sha256 changed"):
            lr.transfer_trace(trace, diag, relocated)
        for field, value in (("size", 68), ("sha256", "")):
            invalid = copy.deepcopy(relocated)
            invalid["inputs"][sel][field] = value
            with self.subTest(field=field), self.assertRaisesRegex(lr.TraceTransferError, f"{field} changed"):
                lr.transfer_trace(trace, diag, invalid, relinked_finalist=True)

    def test_transfer_trace_rejects_missing_or_ambiguous_veneers_and_itcm_drift(self):
        diag, targ = _sample_manifests()
        sel = "src/ForkFest.cpp.o||.text.hot.step"
        span = lr.InstructionSpan(sel, 0, 4, 0x60001000)
        trace = _trace(
            evidence_level="sampled",
            sampling_method="pc_sampler",
            rate_hz=2000,
            spans=(span,),
        )

        veneer_span = lr.InstructionSpan("veneer:__leaf_veneer", 0, 4, 0x60001100)
        veneer_trace = _trace(
            evidence_level="sampled",
            sampling_method="pc_sampler",
            rate_hz=2000,
            spans=(veneer_span,),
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
        oob_trace = _trace(
            evidence_level="sampled",
            sampling_method="pc_sampler",
            rate_hz=2000,
            spans=(lr.InstructionSpan(sel, 62, 4, 0x6000103E),),
        )
        with self.assertRaises(lr.TraceTransferError):
            lr.transfer_trace(oob_trace, diag, targ)

        # ITCM region hash drift when trace touches an ITCM selector.
        itcm_trace = _trace(
            evidence_level="sampled",
            sampling_method="pc_sampler",
            rate_hz=2000,
            symbols=("fast_fn",),
            spans=(lr.InstructionSpan("itcm:fast_fn", 0, 4, 0x00000010),),
        )
        itcm_drifted = copy.deepcopy(targ)
        itcm_drifted["regions"][".text.itcm"][2] = "itcm_changed"
        with self.assertRaises(lr.TraceTransferError):
            lr.transfer_trace(itcm_trace, diag, itcm_drifted)
        lr.transfer_trace(itcm_trace, diag, itcm_drifted, relinked_finalist=True)
        for lacking in ((diag,), (targ,), (diag, targ)):
            manifests = copy.deepcopy((diag, targ))
            for manifest, original in zip(manifests, (diag, targ)):
                if any(original is item for item in lacking):
                    del manifest["regions"][".text.itcm"]
            for relinked in (False, True):
                with self.assertRaisesRegex(lr.TraceTransferError, "in both manifests"):
                    lr.transfer_trace(itcm_trace, *manifests, relinked_finalist=relinked)
        for offset, inside in ((0xFFC, True), (0xFFE, False)):
            run = lr.ByteRun("itcm:fast_fn", offset, 4)
            window = lr.FrameTraceWindow(frame=2, runs=(run,))
            unaddressed = replace(itcm_trace, spans=(), windows=(window,))
            with self.subTest(offset=offset):
                if inside:
                    lr.transfer_trace(unaddressed, diag, targ)
                else:
                    with self.assertRaisesRegex(lr.TraceTransferError, "ITCM range out of bounds"):
                        lr.transfer_trace(unaddressed, diag, targ)
        for field in (0, 1):
            moved = copy.deepcopy(itcm_drifted)
            moved["regions"][".text.itcm"][field] += 4
            with self.assertRaisesRegex(lr.TraceTransferError, "ITCM region changed"):
                lr.transfer_trace(itcm_trace, diag, moved, relinked_finalist=True)

    def test_repeated_frame_windows_are_rejected(self):
        window = lr.FrameTraceWindow(frame=2, runs=(lr.ByteRun("a", 0, 2),))
        trace = _trace(windows=(window, replace(window, frame=3)))
        payload = trace.to_dict()
        payload["windows"][1]["frame"] = 2
        with self.assertRaisesRegex(ValueError, "distinct frame numbers"):
            lr.TraceRecord.from_dict(payload)

    def test_host_or_instrumented_trace_offered_as_ordered_downgrades_to_sampled(self):
        for source in ("host", "host_build", "instrumented", "instrumented_build", "pc_sampler"):
            self.assertEqual(lr.downgrade_trace_evidence(source, "ordered"), ("sampled", True))
            trace = _trace(
                sampling_method=source,
                device_validated=True,
                has_device_observation=True,
                trace_source=source,
            )
            self.assertEqual(trace.evidence_level, "sampled")
            self.assertEqual(trace.offered_evidence_level, "ordered")
            self.assertFalse(trace.device_validated)
            self.assertIn("non_shipping_trace_downgraded_to_sampled", trace.unknowns)
            self.assertFalse(lr.trace_device_validated(trace))
            reloaded = lr.TraceRecord.from_dict(json.loads(json.dumps(trace.to_dict())))
            self.assertEqual(reloaded, trace)

        for shipping_source in lr.SHIPPING_ORDERED_SOURCES:
            self.assertEqual(
                lr.downgrade_trace_evidence(shipping_source, "ordered"), ("ordered", False)
            )
            valid = _trace(
                sampling_method=shipping_source,
                device_validated=True,
                has_device_observation=True,
                trace_source=shipping_source,
            )
            self.assertEqual(valid.evidence_level, "ordered")
            self.assertIsNone(valid.offered_evidence_level)
            self.assertTrue(lr.trace_device_validated(valid))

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
        self.assertEqual(_placed_lines(loop_run, aligned_base + loop_run.offset), {base_line})
        self.assertEqual(_placed_lines(loop_run, shifted_base + loop_run.offset), {base_line, base_line + 1})

        diag, targ = _sample_manifests()
        targ["inputs"][sel]["address"] = shifted_base
        window = lr.FrameTraceWindow(frame=2, runs=runs, anchor_us=54120.0, phase="steady")
        trace = _trace(
            sampling_method="armv7em_emulator",
            windows=(window,),
            device_validated=True,
            has_device_observation=True,
        )
        self.assertEqual(lr.TraceRecord.from_dict(trace.to_dict()), trace)
        lr.transfer_trace(trace, diag, targ)
        self.assertEqual(set(lm.resolve_run_lines([loop_run], lm.placement_from_manifest(targ))),
                         {base_line, base_line + 1})

    def test_relinked_finalist_accepts_a_moved_veneer(self):
        diag, targ = _sample_manifests()
        # Relinked finalist relocates __leaf_veneer and updates its encoded branch literal.
        targ["veneers"]["__leaf_veneer"]["address"] = 0x60003400
        targ["veneers"]["__leaf_veneer"]["sha256"] = "relinked_stub_bytes"

        stub_run = lr.ByteRun(
            selector="veneer:__leaf_veneer",
            offset=0,
            length=8,
            repeat=4,
            diagnostic_address=0x60001100,
        )
        trace = _trace(
            sampling_method="armv7em_emulator",
            windows=(lr.FrameTraceWindow(frame=3, runs=(stub_run,)),),
            device_validated=True,
            has_device_observation=True,
        )

        with self.assertRaises(lr.TraceTransferError):
            lr.transfer_trace(trace, diag, targ, relinked_finalist=False)

        lr.transfer_trace(trace, diag, targ, relinked_finalist=True)


if __name__ == "__main__":
    unittest.main()
