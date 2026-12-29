# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Tests for ARMv7E-M trace capture and import."""

from __future__ import annotations

from dataclasses import replace
import hashlib
import json
from pathlib import Path
import struct
import sys
import unittest
from unittest.mock import MagicMock, patch

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
import armv7m_emulator as ae  # noqa: E402
import armv7m_trace as at  # noqa: E402
import elf32  # noqa: E402
from fixtures import TempDirCase, build_minimal_elf32, make_trace, pack_thumb16  # noqa: E402
import flash_layout as fl_cli  # noqa: E402
import hot_layout as hl  # noqa: E402
import layout_model as lm  # noqa: E402
import layout_records as lr  # noqa: E402
import stub_order  # noqa: E402

SEGMENT_ID_SYMBOL = "_ZN12POVSegmentedILi288ELi4ELi480EE10segment_idE"


def _encode_bl(pc: int, target: int) -> bytes:
    return struct.pack("<HH", *stub_order.encode_branch(pc, target, 0xD000))


def _encode_mov16_r5(opcode: int, imm16: int) -> bytes:
    imm4 = (imm16 >> 12) & 0xF
    i_bit = (imm16 >> 11) & 1
    imm3 = (imm16 >> 8) & 0x7
    imm8 = imm16 & 0xFF
    hw1 = opcode | (i_bit << 10) | imm4
    hw2 = (imm3 << 12) | (5 << 8) | imm8
    return struct.pack("<HH", hw1, hw2)


def _encode_movw_r5(imm16: int) -> bytes:
    return _encode_mov16_r5(0xF240, imm16)


def _encode_movt_r5(imm16: int) -> bytes:
    return _encode_mov16_r5(0xF2C0, imm16)


class Armv7mTraceHarnessTests(TempDirCase):
    def _build_shipping_fixture(self) -> tuple[bytes, dict]:
        # Flash function at 0x60010000 calling flash veneer at 0x60010040 -> ITCM at 0x00000100.
        # Loop 4 times: call veneer (adds literal 7 to r4), store word to DTCM 0x20001000.
        flash_base = 0x60010000
        veneer_addr = 0x60010040
        itcm_addr = 0x00000100

        code = bytearray()
        code.extend(pack_thumb16(0xB530))  # 0x00: push {r4, r5, lr}
        code.extend(_encode_movw_r5(0x1000))  # 0x02: movw r5, #0x1000
        code.extend(_encode_movt_r5(0x2000))  # 0x06: movt r5, #0x2000 (r5 = 0x20001000)
        code.extend(pack_thumb16(0x2400))  # 0x0A: movs r4, #0
        # Loop body starts at 0x0C (r0 = loop count passed as arg 0)
        code.extend(_encode_bl(flash_base + 0x0C, veneer_addr))  # 0x0C: bl veneer
        code.extend(pack_thumb16(0x3801))  # 0x10: subs r0, #1
        code.extend(pack_thumb16(0xD1FB))  # 0x12: bne 0x0C (pc=0x16 + (-5*2) = 0x0C)
        # IT block at 0x14: cmp r4, #10; ite ge; addge r4, r4, #1; sublt r4, r4, #1
        code.extend(pack_thumb16(0x2C0A))  # 0x14: cmp r4, #10
        code.extend(pack_thumb16(0xBFAC))  # 0x16: ite ge (firstcond=0xA, mask=0b1100)
        code.extend(pack_thumb16(0x1C64))  # 0x18: adds r4, r4, #1 (no flag change in IT)
        code.extend(pack_thumb16(0x1E64))  # 0x1A: subs r4, r4, #1
        code.extend(pack_thumb16(0x602C))  # 0x1C: str r4, [r5, #0]
        code.extend(pack_thumb16(0x4620))  # 0x1E: mov r0, r4
        code.extend(pack_thumb16(0xBD30))  # 0x20: pop {r4, r5, pc}
        code.extend(pack_thumb16(0xBF00))  # 0x22: nop pad to 0x24
        main_bytes = bytes(code)

        # GNU ld Thumb-2 long-branch veneer: ldr.w pc, [pc, #0]; .word (itcm_addr | 1)
        veneer_bytes = struct.pack("<HHI", 0xF8DF, 0xF000, itcm_addr | 1)

        # ITCM helper at 0x00000100: ldr r2, [pc, #4]; add r4, r2; bx lr; nop; .word 7
        itcm_bytes = pack_thumb16(0x4A01, 0x4414, 0x4770, 0xBF00) + struct.pack("<I", 7)

        flash_section = bytearray(0x48)
        flash_section[0 : len(main_bytes)] = main_bytes
        flash_section[0x40 : 0x40 + len(veneer_bytes)] = veneer_bytes

        elf_blob = build_minimal_elf32([
            (hl.FLASH_OUTPUT, flash_base, bytes(flash_section)),
            (lr.ITCM_REGION, itcm_addr, itcm_bytes),
        ])
        manifest = {
            "schema": 1,
            "playlist": ["ForkFest"],
            "regions": {
                hl.FLASH_OUTPUT: [
                    flash_base,
                    len(flash_section),
                    hashlib.sha256(flash_section).hexdigest(),
                ],
                lr.ITCM_REGION: [
                    itcm_addr,
                    len(itcm_bytes),
                    hashlib.sha256(itcm_bytes).hexdigest(),
                ],
            },
            "inputs": {
                "src/ForkFest.cpp.o||.text.hot.step": {
                    "address": flash_base,
                    "size": len(main_bytes),
                    "owners": ["ForkFest"],
                    "sha256": hashlib.sha256(main_bytes).hexdigest(),
                }
            },
            "veneers": {
                "__itcm_add7_veneer": {
                    "address": veneer_addr,
                    "size": len(veneer_bytes),
                    "owners": ["ForkFest"],
                    "sha256": hashlib.sha256(veneer_bytes).hexdigest(),
                }
            },
            "gates": {"ForkFest": []},
        }
        return elf_blob, manifest

    def _capture_shipping_fixture(self) -> at.EmulatedWorkloadCapture:
        elf_blob, manifest = self._build_shipping_fixture()
        memory = at.MemoryHarness.from_elf(elf_blob)
        sel_map = at.SelectorAddressMap.from_manifest(manifest)
        emu = ae.Armv7mEmulator(memory, sel_map)

        return emu.capture_workload_trace(
            diagnostic_image_sha256="1" * 64,
            workload_id="slot:0:ForkFest#0:boot",
            entry_pc=0x60010000,
            frame_numbers=(2, 3),
            frame_args={2: (4,), 3: (1,)},
            anchor_us_by_frame={2: 54_000.0, 3: 51_000.0},
            render_buffer=(0x20001000, 4),
        )

    def test_emulator_executes_shipping_elf_bytes_veneers_itcm(self) -> None:
        capture = self._capture_shipping_fixture()
        # Frame 2: 4 * 7 = 28 >= 10 -> ITE takes THEN (+1) => 29.
        # Frame 3: 1 * 7 = 7 < 10 -> ITE takes ELSE (-1) => 6.
        self.assertEqual(capture.frames[0].return_value, 29)
        self.assertEqual(capture.frames[1].return_value, 6)

        selectors_f2 = [run.selector for run in capture.frames[0].window.runs]
        self.assertIn("src/ForkFest.cpp.o||.text.hot.step", selectors_f2)
        self.assertIn("veneer:__itcm_add7_veneer", selectors_f2)
        self.assertIn("itcm:.text.itcm", selectors_f2)

    def test_validate_emulator_capture_against_device(self) -> None:
        capture = self._capture_shipping_fixture()
        # Without device observation -> hypothetical.
        hypo = at.validate_ordered_trace_against_device(capture, None)
        self.assertEqual(hypo.status, "hypothetical")
        self.assertFalse(hypo.trace.device_validated)
        self.assertEqual(
            lm.classify_trace_evidence(
                hypo.trace.evidence_level, trace_source=hypo.trace.trace_source,
                validated=lr.trace_device_validated(hypo.trace),
            ),
            "unvalidated_ordered",
        )

        # Simulator self-check never counts as device validation.
        self_chk = at.validate_ordered_trace_against_device(
            capture,
            {"source": "armv7em_emulator", "branch_counts": capture.branch_counts},
        )
        self.assertEqual(self_chk.status, "hypothetical")
        self.assertTrue(self_chk.trace.simulator_self_check_only)
        self.assertFalse(self_chk.trace.device_validated)

        # Device observation matching frame 2 and diverging on frame 3 discards frame 3.
        dev_obs = {
            "source": "teensy40_hardware",
            "frames": {
                2: {
                    "branch_counts": capture.frames[0].branch_counts,
                    "render_hash": capture.frames[0].render_hash,
                },
                3: {
                    "branch_counts": capture.frames[1].branch_counts,
                    "render_hash": "0" * 64,
                },
            },
        }
        partial = at.validate_ordered_trace_against_device(capture, dev_obs)
        self.assertEqual(partial.status, "validated")
        self.assertTrue(partial.trace.device_validated)
        self.assertEqual(partial.trace.unknowns, ("discarded_divergent_window:3",))
        self.assertEqual(tuple(w.frame for w in partial.trace.windows), (2,))

        with self.assertRaises(at.TraceValidationError):
            at.validate_ordered_trace_against_device(capture, dev_obs, strict=True)

    def test_sorted_trace_reads_image_from_header(self) -> None:
        digest = "a" * 64
        path = self.root / "trace.json.gz"
        at.write_trace_json(path, dict(
            schema=1, diagnostic_image_sha256=digest, control_flow_matched=True, device_validated=True,
        ))
        with patch.object(at, "read_trace_json", side_effect=AssertionError("decoded full trace")):
            self.assertEqual(at.trace_image(path), digest)

    def test_nested_digest_does_not_override_trace_image(self) -> None:
        path = self.root / "trace.json"
        at.write_trace_json(path, dict(
            detail={"diagnostic_image_sha256": "a" * 64}, diagnostic_image_sha256="b" * 64,
        ))
        self.assertEqual(at.trace_image(path), "b" * 64)

    def test_trace_image_requires_top_level_digest(self) -> None:
        path = self.root / "trace.json"
        at.write_trace_json(path, dict(detail={"diagnostic_image_sha256": "a" * 64}))
        with self.assertRaisesRegex(ValueError, "invalid trace image digest"):
            at.trace_image(path)

    def test_trace_image_past_header(self) -> None:
        path = self.root / "trace.json.gz"
        at.write_trace_json(path, dict(detail="x" * 512, diagnostic_image_sha256="c" * 64))
        self.assertEqual(at.trace_image(path), "c" * 64)

    def test_trace_gzip_is_byte_identical_for_equal_payloads(self) -> None:
        first = self.root / "first.json.gz"
        second = self.root / "second.json.gz"
        payload = {"frame": 2}
        with patch("time.time", return_value=1):
            at.write_trace_json(first, payload)
        with patch("time.time", return_value=2):
            at.write_trace_json(second, dict(payload))
        self.assertEqual(first.read_bytes(), second.read_bytes())
        self.assertEqual(at.read_trace_json(second), payload)

    def test_memory_harness_ignores_non_allocated_elf_sections(self) -> None:
        itcm = pack_thumb16(0x4770, 0xBF00)
        elf = build_minimal_elf32(
            [(lr.ITCM_REGION, 0, itcm), (".comment", 0, b"non-loaded bytes")],
            non_allocated=(".comment",),
        )
        self.assertEqual(at.MemoryHarness.from_elf(elf).read_bytes(0, len(itcm)), itcm)

    def test_allocated_sections_require_a_complete_table_and_payload(self) -> None:
        elf = bytearray(build_minimal_elf32([(lr.ITCM_REGION, 0, pack_thumb16(0x4770))]))
        with self.assertRaisesRegex(elf32.ElfFormatError, "section header table"):
            at.read_alloc_progbits(elf[:-1])
        shoff = struct.unpack_from("<I", elf, 32)[0]
        struct.pack_into("<I", elf, shoff + 40 + 16, len(elf))  # first section's sh_offset
        with self.assertRaisesRegex(at.TraceCaptureError, "truncated ELF section"):
            at.read_alloc_progbits(elf)

    def test_rrx_rotates_through_carry(self) -> None:
        base = 0x60010000
        code = pack_thumb16(0xEA5F, 0x0030, 0x4770)  # movs.w r0, r0, rrx; bx lr
        address_map = at.SelectorAddressMap((at.MappedRange(base, base + len(code), "rrx"),))
        emu = ae.Armv7mEmulator(at.MemoryHarness({base: code}), address_map)
        for carry_in, operand, expected, carry_out in ((0, 3, 1, 1), (1, 2, 0x80000001, 0)):
            with self.subTest(carry_in=carry_in):
                emu.flag_c = carry_in
                result = emu.run_function(base, args=(operand,))
                self.assertEqual(result.return_value, expected)
                self.assertEqual(emu.flag_c, carry_out)

    def test_memory_hints_fall_through_without_a_data_read(self) -> None:
        base = 0x60010000
        operand = 0x10000000  # unmapped, so a data read raises
        for hw1 in (0xF890, 0xF990, 0xF8B0):  # PLD, PLI, PLDW
            with self.subTest(hw1=hw1):
                code = pack_thumb16(hw1, 0xF000, 0x4770)
                address_map = at.SelectorAddressMap((at.MappedRange(base, base + len(code), "hint"),))
                emu = ae.Armv7mEmulator(at.MemoryHarness({base: code}), address_map)
                result = emu.run_function(base, args=(operand,))
                self.assertEqual(result.return_value, operand)
                self.assertEqual(result.step_count, 2)

    def test_reserved_load_store_encodings_are_unsupported(self) -> None:
        base = 0x60010000
        for hw1, hw2 in (
            (0xE810, 0x0006),  # multiple transfer with P=0, U=0
            (0xE980, 0x0006),  # multiple transfer with P=1, U=1
            (0xF8F0, 0x1000),  # size 3
            (0xF9D0, 0x1000),  # signed word load
            (0xF980, 0x1000),  # signed store
            (0xF8CF, 0x1000),  # PC-relative store
            (0xF850, 0x1800),  # imm8 without indexing or writeback
        ):
            with self.subTest(hw1=hw1, hw2=hw2):
                code = pack_thumb16(hw1, hw2, 0x4770)
                address_map = at.SelectorAddressMap((at.MappedRange(base, base + len(code), "reserved"),))
                emu = ae.Armv7mEmulator(at.MemoryHarness({base: code}), address_map)
                with self.assertRaisesRegex(at.TraceCaptureError, "unsupported 32-bit Thumb-2 instruction"):
                    emu.run_function(base, args=(0x20000100,))

    def test_wide_push_and_pop_preserve_the_callers_stack(self) -> None:
        base = 0x60010000
        sp = 0x2007F000
        code = (
            pack_thumb16(0xB510, 0x242A)  # push {r4, lr}; movs r4, #42
            + _encode_bl(base + 4, base + 12)
            + pack_thumb16(0x4620, 0xBD10)  # mov r0, r4; pop {r4, pc}
            + pack_thumb16(0xE92D, 0x4F10)  # push.w {r4, r8-r11, lr}
            + pack_thumb16(0x2402)  # movs r4, #2
            + pack_thumb16(0xE8BD, 0x8F10)  # pop.w {r4, r8-r11, pc}
        )
        memory = at.MemoryHarness({base: code})
        address_map = at.SelectorAddressMap((at.MappedRange(base, base + len(code), "caller"),))
        emu = ae.Armv7mEmulator(memory, address_map)
        emu.regs[4] = 17
        result = emu.run_function(base, sp=sp)
        self.assertEqual(result.return_value, 42)
        self.assertEqual(emu.regs[4], 17)
        self.assertEqual(emu.regs[13], sp)

    def test_device_validation_excludes_windows_without_checks(self) -> None:
        trace = make_trace("ForkFest", (lr.ByteRun("section", 0, 2),), anchor_us=55_000.0)
        trace = replace(
            trace, windows=(*trace.windows, replace(trace.windows[0], frame=3))
        )
        for frames in ({2: {"render_hash": "a" * 64}},
                       {2: {"render_hash": "a" * 64}, 3: {"anchor_us": 12_000.0}}):
            with self.subTest(frames=frames):
                obs = {"frames": frames}
                kwargs = {"recorded_render_hashes": {2: "a" * 64}}
                result = at.validate_ordered_trace_against_device(trace, obs, **kwargs)
                self.assertTrue(result.trace.device_validated)
                self.assertEqual(tuple(win.frame for win in result.trace.windows), (2,))
                self.assertEqual(result.trace.unknowns, ("discarded_divergent_window:3",))
                self.assertEqual(result.reasons, ("frame 3: no device check",))
                with self.assertRaisesRegex(at.TraceValidationError, "frame 3: no device check"):
                    at.validate_ordered_trace_against_device(trace, obs, strict=True, **kwargs)

    def test_strict_validation_rejects_traces_without_device_evidence(self) -> None:
        shipping = make_trace("ForkFest", (lr.ByteRun("section", 0, 2),), anchor_us=55_000.0)
        sampled = replace(shipping, evidence_level="sampled")
        device = {"render_hash": "a" * 64}
        no_check = "no control-flow counts or render_hash for a traced frame"
        for trace, obs, status, reason, message in (
            (sampled, device, "downgraded_to_sampled", "non_shipping_trace_downgraded_to_sampled", None),
            (shipping, None, "hypothetical", "missing_device_observation", None),
            (shipping, {"source": "simulator", **device}, "hypothetical", "simulator_self_check_rejected", None),
            (shipping, {"frames": {2: {"anchor_us": 1.0}}}, "hypothetical", "missing_control_flow_or_render_check",
             no_check),
            (shipping, {"frames": {"3": device}}, "hypothetical", "missing_control_flow_or_render_check",
             no_check),
        ):
            with self.subTest(reason=reason, obs=obs):
                kwargs = {"recorded_render_hashes": "a" * 64}
                result = at.validate_ordered_trace_against_device(trace, obs, **kwargs)
                self.assertEqual((result.status, result.reasons), (status, (reason,)))
                self.assertFalse(result.trace.device_validated)
                with self.assertRaisesRegex(at.TraceValidationError, message or reason):
                    at.validate_ordered_trace_against_device(trace, obs, strict=True, **kwargs)

    def test_only_a_board_observation_can_validate_a_trace(self) -> None:
        trace = make_trace("ForkFest", (lr.ByteRun("section", 0, 2),), anchor_us=55_000.0)
        device = {"render_hash": "a" * 64}
        kwargs = {"recorded_render_hashes": "a" * 64}
        for source in ("unicorn", trace.trace_source, lr.UNICORN_SAMPLING_METHOD):
            with self.subTest(source=source):
                result = at.validate_ordered_trace_against_device(trace, {"source": source, **device}, **kwargs)
                self.assertFalse(result.trace.device_validated)
                self.assertTrue(result.trace.simulator_self_check_only)
        for source in ("emulater", ""):
            with self.subTest(source=source), self.assertRaisesRegex(ValueError, "observation source"):
                at.validate_ordered_trace_against_device(trace, {"source": source, **device}, **kwargs)

    def test_divergent_trace_records_which_check_failed(self) -> None:
        trace = make_trace("ForkFest", (lr.ByteRun("section", 0, 2),), anchor_us=55_000.0)
        trace = replace(trace, windows=(*trace.windows, replace(trace.windows[0], frame=3)))
        good = {"step_count": 1, "render_hash": "same"}
        steps = {"step_count": 2, "render_hash": "same"}
        render = {"step_count": 1, "render_hash": "other"}
        for frames, cf_ok, render_ok in (
            ({2: render, 3: render}, True, False),
            ({2: steps, 3: steps}, False, True),
            ({2: render, 3: steps}, False, False),
            ({2: render}, False, False),
            ({2: good, 3: good}, True, True),
        ):
            with self.subTest(frames=frames):
                result = at.validate_ordered_trace_against_device(
                    trace, {"source": "teensy40_hardware", "frames": frames},
                    recorded_frame_step_counts={2: 1, 3: 1}, recorded_render_hashes={2: "same", 3: "same"},
                )
                self.assertEqual(result.status, "validated" if cf_ok and render_ok else "divergent")
                self.assertEqual(result.trace.control_flow_matched, cf_ok)
                self.assertEqual(result.trace.render_output_matched, render_ok)

        for name in ("branch_counts", "block_counts"):
            recorded = {f"recorded_{name}": {"section+0": 5}}
            device = {name: {"section+0": 6}}
            single = replace(trace, windows=trace.windows[:1])
            for observed, obs, prefix in ((trace, device, "workload"), (single, {"frames": {2: device}}, "frame 2:")):
                with self.subTest(obs=obs):
                    result = at.validate_ordered_trace_against_device(observed, obs, **recorded)
                    self.assertEqual((result.status, result.reasons),
                                     ("divergent", (f"{prefix} {name} diverged from device",)))
                    self.assertFalse(result.trace.control_flow_matched)
                    self.assertTrue(result.trace.render_output_matched)

    def test_incomplete_trace_is_not_validated_by_a_matching_observation(self) -> None:
        trace = make_trace("ForkFest", (lr.ByteRun("section", 0, 2),), anchor_us=55_000.0)
        trace = replace(trace, device_validated=False, has_device_observation=False)
        obs = {"render_hash": "a" * 64}
        kwargs = {"recorded_render_hashes": "a" * 64}
        for lost in ({"dropped": 1}, {"deferred": 1}, {"missed": 1}, {"truncated": True}):
            with self.subTest(lost=lost):
                lossy = replace(trace, lost_events=lr.LostEvents(**lost))
                result = at.validate_ordered_trace_against_device(lossy, obs, **kwargs)
                self.assertEqual(result.status, "divergent")
                self.assertEqual(result.reasons, ("trace lost samples or was truncated",))
                self.assertEqual(result.trace.windows, ())
                self.assertFalse(lr.trace_device_validated(result.trace))
                with self.assertRaisesRegex(at.TraceValidationError, "trace lost samples or was truncated"):
                    at.validate_ordered_trace_against_device(lossy, obs, strict=True, **kwargs)
                with self.assertRaisesRegex(ValueError, "without lost or truncated samples"):
                    lr.TraceRecord.from_dict({**lossy.to_dict(), "device_validated": True,
                                              "has_device_observation": True})

    def test_trace_without_windows_is_divergent(self) -> None:
        trace = make_trace("ForkFest", (lr.ByteRun("section", 0, 2),), anchor_us=55_000.0)
        trace = replace(trace, windows=())
        kwargs = {"recorded_branch_counts": {"loop": 1}}
        for obs in ({"branch_counts": {"loop": 1}}, {"frames": {2: {"anchor_us": 1.0}}}):
            with self.subTest(obs=obs):
                result = at.validate_ordered_trace_against_device(trace, obs, **kwargs)
                self.assertEqual((result.status, result.reasons), ("divergent", ("trace has no windows",)))
                self.assertFalse(result.trace.device_validated)
                with self.assertRaisesRegex(at.TraceValidationError, "trace has no windows"):
                    at.validate_ordered_trace_against_device(trace, obs, strict=True, **kwargs)

    def test_empty_count_map_is_not_a_device_check(self) -> None:
        trace = make_trace("ForkFest", (lr.ByteRun("section", 0, 2),), anchor_us=55_000.0)
        for field in ("block_counts", "branch_counts"):
            for obs in ({field: {}}, {"frames": {2: {field: {}}}}):
                with self.subTest(obs=obs):
                    kwargs = {f"recorded_{field}": {"section+0": 5}, "recorded_render_hashes": {2: "a" * 64}}
                    result = at.validate_ordered_trace_against_device(trace, obs, **kwargs)
                    self.assertEqual(result.status, "hypothetical")
                    self.assertEqual(result.reasons, ("missing_control_flow_or_render_check",))
                    self.assertEqual(result.trace.windows, trace.windows)
                    hashed = {**obs, "render_hash": "a" * 64}
                    result = at.validate_ordered_trace_against_device(trace, hashed, strict=True, **kwargs)
                    self.assertEqual(result.trace.windows, trace.windows)

    def test_device_match_clears_an_earlier_self_check(self) -> None:
        trace = make_trace("ForkFest", (lr.ByteRun("section", 0, 2),), anchor_us=55_000.0)
        obs = {"render_hash": "a" * 64}
        kwargs = {"recorded_render_hashes": "a" * 64}
        checked = at.validate_ordered_trace_against_device(trace, {"source": "emulator", **obs}, **kwargs).trace
        self.assertIn("simulator_self_check_only", checked.unknowns)
        result = at.validate_ordered_trace_against_device(checked, obs, strict=True, **kwargs)
        self.assertTrue(lr.trace_device_validated(result.trace))
        self.assertEqual(result.trace.unknowns, ())

    def test_observation_naming_another_frame_is_refused(self) -> None:
        trace = make_trace("ForkFest", (lr.ByteRun("section", 0, 2),), anchor_us=55_000.0)
        kwargs = {"recorded_render_hashes": {2: "a" * 64}}
        frames = {"2": {"frame": 7, "render_hash": "a" * 64}}
        with self.assertRaisesRegex(ValueError, "frame 2: observation names frame 7"):
            at.validate_ordered_trace_against_device(trace, {"frames": frames}, **kwargs)
        frames["2"]["frame"] = 2
        result = at.validate_ordered_trace_against_device(trace, {"frames": frames}, strict=True, **kwargs)
        self.assertTrue(result.trace.device_validated)

    def test_unknown_observation_keys_are_refused(self) -> None:
        trace = make_trace("ForkFest", (lr.ByteRun("section", 0, 2),), anchor_us=55_000.0)
        kwargs = {"recorded_block_counts": {"section+0": 5}}
        checked = {"block_counts": {"section+0": 5}}
        misspelled = {**checked, "render_hsh": "a" * 64}
        for obs, message in (
            (misspelled, "device observation keys: render_hsh"),
            ({"frames": {2: misspelled}}, "frame 2 observation keys: render_hsh"),
            ({**checked, "frames": {9: misspelled}}, "frame 9 observation keys: render_hsh"),
        ):
            with self.subTest(obs=obs), self.assertRaisesRegex(ValueError, message):
                at.validate_ordered_trace_against_device(trace, obs, **kwargs)
        context = {"predecessor": "boot", "setup_us": 50, "complete": True}
        result = at.validate_ordered_trace_against_device(trace, {**checked, **context}, strict=True, **kwargs)
        self.assertTrue(result.trace.device_validated)

    def test_recorded_frame_hash_stands_for_the_workload_only_when_it_covers_the_whole_trace(self) -> None:
        single = make_trace("ForkFest", (lr.ByteRun("section", 0, 2),), anchor_us=55_000.0)
        window = single.windows[0]
        double = replace(single, windows=(window, replace(window, frame=window.frame + 1)))
        obs = {"render_hash": "a" * 64}
        for trace, frame, kept in ((single, window.frame, single.windows), (double, window.frame, ()),
                                   (single, window.frame + 1, ())):
            with self.subTest(windows=len(trace.windows), frame=frame):
                result = at.validate_ordered_trace_against_device(
                    trace, obs, recorded_render_hashes={frame: "a" * 64})
                self.assertEqual(result.trace.windows, kept)
                self.assertEqual(result.trace.device_validated, bool(kept))
                self.assertEqual(
                    result.reasons, () if kept else ("workload render_hash diverged from device",))

    def test_missing_exact_symbol_does_not_resolve_to_another(self) -> None:
        tracer = object.__new__(at.UnicornPhantasmTracer)
        tracer.symbols = {"_stack_end": (0x20050000, 0), "delay_micros": (0x60010001, 8)}
        self.assertIsNone(at._find_symbol(tracer.symbols, exact=("micros",)))
        with self.assertRaisesRegex(at.TraceCaptureError, "missing required symbol for _estack"):
            tracer._must_find("_estack", exact=("_estack",))
        self.assertEqual(at._find_symbol(tracer.symbols, contains=("delay", "micros")),
                         ("delay_micros", 0x60010001, 8))

    def test_tracer_requires_sized_canvas_and_factory_symbols(self) -> None:
        tracer = object.__new__(at.UnicornPhantasmTracer)
        tracer.symbols = {}
        for symbol, size in (("Effect::buffer_a", 0), ("EFFECT_FACTORIES", 3)):
            with self.subTest(symbol=symbol), self.assertRaisesRegex(at.TraceCaptureError, symbol):
                tracer._must_find = lambda label, **kwargs: (0, size if label == symbol else 28)
                tracer._resolve_required_symbols()

    def test_unicorn_checks_segment_and_rpm_against_the_elf(self) -> None:
        tracer = object.__new__(at.UnicornPhantasmTracer)
        tracer.symbols = {SEGMENT_ID_SYMBOL: (0x20000100, 4)}
        tracer.segment, tracer.rpm = 3, 480
        self.assertEqual(tracer._resolve_segment_id(), 0x20000100)
        for segment, rpm, reason in ((4, 480, "segment 4"), (3, 600, "rpm 600")):
            with self.subTest(segment=segment, rpm=rpm), self.assertRaisesRegex(at.TraceCaptureError, reason):
                tracer.segment, tracer.rpm = segment, rpm
                tracer._resolve_segment_id()
        tracer.symbols = {"POVSegmented::segment_id": (0x20000100, 4)}
        with self.assertRaisesRegex(at.TraceCaptureError, "cannot decode"):
            tracer._resolve_segment_id()

    def test_unicorn_requires_cortex_m7_and_translation_cache_control(self) -> None:
        for name in ("UC_CPU_ARM_CORTEX_M7", "ctl_set_cpu_model", "ctl_remove_cache"):
            module = MagicMock()
            delattr(module.arm_const if name == "UC_CPU_ARM_CORTEX_M7" else module.Uc, name)
            with self.subTest(name=name), patch.dict(sys.modules, {"unicorn": module}):
                with self.assertRaisesRegex(at.TraceCaptureError, name):
                    at._import_unicorn()

    def test_unicorn_blocks_collapse_multi_block_loops_in_access_order(self) -> None:
        tracer = object.__new__(at.UnicornPhantasmTracer)
        tracer.address_map = at.SelectorAddressMap([at.MappedRange(0x60010000, 0x60010080, "a")])
        blocks = [(0x60010000, 2)] + [(0x60010010, 16), (0x60010020, 8)] * 3 + [(0x60010040, 4)] * 2
        window, record = tracer._compress_blocks_to_window(2, blocks)
        self.assertEqual(window.runs, (
            lr.ByteRun("a", 0, 2), lr.ByteRun("a", 0x10, 24, 3), lr.ByteRun("a", 0x40, 4, 2),
        ))
        self.assertEqual([0x60010000 + run.offset + byte for run in window.runs
                          for _ in range(run.repeat) for byte in range(run.length)],
                         [addr + byte for addr, size in blocks for byte in range(size)])
        self.assertIsNone(record.step_count)

    def _call_tracer(self, uc, arm) -> at.UnicornPhantasmTracer:
        tracer = object.__new__(at.UnicornPhantasmTracer)
        tracer._uc, tracer._arm = uc, arm
        tracer._fatal_error = tracer._sym_systick_millis = None
        tracer._sim_us = 0
        return tracer

    def test_unicorn_call_is_limited_by_time_and_not_by_instruction_count(self) -> None:
        for end_pc in (at._UNICORN_STOP_ADDR, 0x60010000):
            with self.subTest(end_pc=hex(end_pc)):
                uc = MagicMock()
                uc.reg_read.return_value = end_pc
                tracer = self._call_tracer(uc, MagicMock())
                tracer._call_timeout_s = 2.5
                if end_pc == at._UNICORN_STOP_ADDR:
                    tracer._call(0x60010000)
                else:
                    with self.assertRaisesRegex(
                            at.TraceCaptureError, "2.5 s time limit at pc=0x60010000"):
                        tracer._call(0x60010000)
                limits = uc.emu_start.call_args.kwargs
                self.assertEqual(limits.get("timeout"), 2_500_000)
                self.assertEqual(limits.get("count", 0), 0)

    @unittest.skipUnless(at.unicorn_available(), "Unicorn is optional")
    def test_unicorn_stops_a_runaway_call(self) -> None:
        unicorn, arm = at._import_unicorn()
        base = 0x60010000
        uc = unicorn.Uc(unicorn.UC_ARCH_ARM, unicorn.UC_MODE_THUMB)
        uc.mem_map(base, 0x1000)
        uc.mem_map(at._ITCM_BASE, at._ITCM_SIZE)
        uc.mem_map(at._SCS_BASE, at._SCS_SIZE)
        uc.mem_write(base, pack_thumb16(0xE7FE, 0x4770))  # b .; bx lr
        tracer = self._call_tracer(uc, arm)
        tracer._call_timeout_s = 0.05
        with self.assertRaisesRegex(at.TraceCaptureError, "0.05 s time limit at pc=0x60010000"):
            tracer._call(base)
        tracer._call_timeout_s = 60.0
        self.assertEqual(tracer._call(base + 2, r0=7), 7)

    @unittest.skipUnless(at.unicorn_available(), "Unicorn is optional")
    def test_failed_check_reports_its_source_location(self) -> None:
        unicorn, arm = at._import_unicorn()
        base = 0x60010000
        uc = unicorn.Uc(unicorn.UC_ARCH_ARM, unicorn.UC_MODE_THUMB)
        uc.mem_map(base, 0x1000)
        uc.mem_map(at._SCS_BASE, at._SCS_SIZE)
        uc.mem_write(base, pack_thumb16(0x4770))
        uc.mem_write(base + 0x100, b"canvas.h:123\0")
        uc.mem_write(base + 0x200, b"width %d\0")
        tracer = self._call_tracer(uc, arm)
        tracer._unicorn = unicorn
        tracer.symbols = {"_ZN2hs10check_failEPKcS1_z": (base | 1, 2)}
        tracer._call_timeout_s = 60.0
        tracer._install_runtime_hooks()
        with self.assertRaisesRegex(at.TraceCaptureError, "HS_CHECK failed at canvas.h:123: 'width %d'"):
            tracer._call(base, r0=base + 0x100, r1=base + 0x200)

    def _unicorn_image(self) -> tuple[Path, dict]:
        flash, effect, vtable = at._FLASH_BASE, at._RAM2_BASE, at._DTCM_BASE
        factory = pack_thumb16(
            0x4801,          # ldr r0, [pc, #4] (effect)
            0x69C1, 0x6181,  # copy systick to canvas[2] at construction
            0x4770,          # bx lr
        ) + struct.pack("<I", effect)
        draw = pack_thumb16(
            0x6901, 0x3101, 0x6101,  # increment canvas[0] in RAM2
            0x6B81, 0x6141,          # copy handoff + 24 to canvas[1]
            0x4770,                  # bx lr
        )
        draw_addr = flash + len(factory)
        free = pack_thumb16(0xF8D0, 0x1004, 0xF8D0, 0x2008, 0x4770)  # prev/next at +4/+8
        stub = draw_addr + len(draw) + len(free)
        image = self.root / "counter.elf"
        image.write_bytes(build_minimal_elf32([
            (hl.FLASH_OUTPUT, flash, factory + draw + free + pack_thumb16(0x4770)),
            (".data", vtable + 28, struct.pack("<I", draw_addr | 1)),
            (".data.ram2", effect, struct.pack("<I", vtable)),
        ]))
        symbols = {
            "_estack": (vtable + 4096, 0),
            "__init_array_start": (flash, 0), "__init_array_end": (flash, 0),
            "init_geometry_luts": (stub, 2), "POVSegmented::configure_segment": (stub, 2),
            SEGMENT_ID_SYMBOL: (vtable + 32, 4),
            "POVSegmented::handoff": (effect + 32, 28),
            "EFFECT_FACTORIES": (flash, 4), "HS_PHANTASM_EFFECT_SEEDS": (flash, 4),
            "POVSegmented::build_show_effect": (flash, len(factory)),
            "_ZN7Counter10draw_frameEv": (draw_addr | 1, len(draw)),
            "_ZNK6Effect11buffer_freeEv": (draw_addr + len(draw), len(free)),
            "_ZN6Effect8buffer_aE": (effect + 16, 16), "_ZN6Effect8buffer_bE": (effect + 64, 16),
            "systick_millis_count": (effect + 28, 4),
        }
        self.enterContext(patch.object(at, "read_elf_symbols", return_value=symbols))
        return image, {"schema": 1, "playlist": ["Counter"], "inputs": {
            "draw": {"address": draw_addr, "size": len(draw), "sha256": hashlib.sha256(draw).hexdigest()},
        }}

    @unittest.skipUnless(at.unicorn_available(), "Unicorn is optional")
    def test_unicorn_propagates_fpu_setup_errors(self) -> None:
        image, manifest = self._unicorn_image()
        unicorn, arm = at._import_unicorn()
        reg_write = unicorn.Uc.reg_write
        for register in (arm.UC_ARM_REG_C1_C0_2, arm.UC_ARM_REG_FPEXC):
            def write(uc, reg, value):
                if reg == register:
                    raise RuntimeError("FPU register write failed")
                reg_write(uc, reg, value)

            with self.subTest(register=register), patch.object(unicorn.Uc, "reg_write", write):
                with self.assertRaisesRegex(RuntimeError, "FPU register write failed"):
                    at.UnicornPhantasmTracer(image, manifest)

    @unittest.skipUnless(at.unicorn_available(), "Unicorn is optional")
    def test_unicorn_restores_state_and_advances_untraced_frames(self) -> None:
        image, manifest = self._unicorn_image()
        tracer = at.UnicornPhantasmTracer(image, manifest)
        single = tracer.trace_effect(0, frames=[4])
        tracer._write_u32(at._DTCM_BASE + 28, 0)  # overwrite the saved object's draw slot
        repeat = tracer.trace_effect(0, frames=[4])
        pair = tracer.trace_effect(0, frames=[2, 4])
        self.assertEqual(single.trace.windows, repeat.trace.windows)
        self.assertEqual(single.frame_records, repeat.frame_records)
        self.assertEqual(pair.frame_records[-1], single.frame_records[0])
        odd = tracer.trace_effect(0, frames=[3])
        draw_size = manifest["inputs"]["draw"]["size"]
        for frame, record in zip((2, 4, 3), pair.frame_records + odd.frame_records, strict=True):
            self.assertEqual(record.frame, frame)
            self.assertEqual(record.window.runs, (lr.ByteRun("draw", 0, draw_size),))
            handoff = ((frame - 2) << 1) | (frame % 2 == 0)
            millis = (frame - 1) * lr.frame_period_us(lr.SHIPPING_RPM) // 1000
            canvas = struct.pack("<4I", frame - 1, handoff, 0, millis)
            self.assertEqual(record.render_hash, hashlib.sha256(canvas).hexdigest())

    @unittest.skipUnless(at.unicorn_available(), "Unicorn is optional")
    def test_unicorn_cli_writes_only_requested_live_frames(self) -> None:
        image, manifest = self._unicorn_image()
        spec, output = self.root / "spec.json", self.root / "trace.json"
        spec.write_text(json.dumps({
            "mode": "unicorn", "elf": str(image), "manifest": manifest,
            "effect": "Counter", "frame_numbers": [2, 4],
        }), encoding="utf-8")
        self.assertEqual(fl_cli.main(["trace", "--input", str(spec), "--output", str(output)]), 0)
        trace = lr.TraceRecord.from_dict(at.read_trace_json(output))
        self.assertEqual([w.frame for w in trace.windows], [2, 4])
        self.assertEqual(trace.sampling_method, lr.UNICORN_SAMPLING_METHOD)

    def test_unicorn_requires_external_branch_and_instruction_counts(self) -> None:
        trace = make_trace("ForkFest", (lr.ByteRun("section", 0, 2),), anchor_us=None)
        record = at.FrameExecutionResult(
            frame=2, window=trace.windows[0],
            branch_counts={}, block_counts={"section+0": 1},
            render_hash="a" * 64,
        )
        capture = at.UnicornTraceCapture(
            trace=trace, frame_records=(record,), traced_frames=(2,), wall_seconds=0.0,
        )
        for field, obs in (
            ("branch_counts", {"branch_counts": {"loop": 3}}),
            ("branch_counts", {"frames": {2: {"branch_counts": {"loop": 3}}}}),
            ("step_count", {"frames": {2: {"step_count": 1}}}),
            ("frame_step_counts", {"frame_step_counts": {2: 1}}),
        ):
            with self.subTest(obs=obs), self.assertRaisesRegex(ValueError, field):
                at.validate_ordered_trace_against_device(capture, obs)

        obs = {"branch_counts": {}, "frame_step_counts": {},
               "frames": {2: {"branch_counts": {}, "render_hash": record.render_hash}}}
        result = at.validate_ordered_trace_against_device(capture, obs, strict=True)
        self.assertTrue(result.trace.device_validated)
        result = at.validate_ordered_trace_against_device(
            capture,
            {"frames": {2: {"branch_counts": {"loop": 3}, "step_count": 12}}},
            recorded_branch_counts={"loop": 3}, recorded_frame_step_counts={2: 12}, strict=True,
        )
        self.assertTrue(result.trace.device_validated)

    def test_per_frame_counts_without_a_per_frame_record_are_refused(self) -> None:
        single = make_trace("ForkFest", (lr.ByteRun("section", 0, 2),), anchor_us=None)
        trace = replace(single, windows=(*single.windows, replace(single.windows[0], frame=3)))
        capture = at.UnicornTraceCapture(
            trace=trace, frame_records=(), traced_frames=(2, 3), wall_seconds=0.0,
        )
        kwargs = {"recorded_branch_counts": {"loop": 5}, "recorded_block_counts": {"section+0": 5}}
        for source, field, count in (
            (trace, "branch_counts", "loop"),
            (trace, "block_counts", "section+0"),
            (capture, "branch_counts", "loop"),
        ):
            with self.subTest(source=type(source).__name__, field=field):
                frames = {frame: {field: {count: n}} for frame, n in ((2, 3), (3, 2))}
                with self.assertRaisesRegex(ValueError, f"no per-frame {field}.*workload-level {field}"):
                    at.validate_ordered_trace_against_device(source, {"frames": frames}, **kwargs)
                result = at.validate_ordered_trace_against_device(
                    source, {field: {count: 5}}, strict=True, **kwargs)
                self.assertEqual(tuple(win.frame for win in result.trace.windows), (2, 3))
        result = at.validate_ordered_trace_against_device(
            single, {"frames": {2: {"branch_counts": {"loop": 5}}}}, strict=True, **kwargs)
        self.assertTrue(result.trace.device_validated)

    def test_debug_monitor_cli_preserves_named_itcm_ranges_and_lost_events(self) -> None:
        spec_path = self.root / "trace-spec.json"
        output_path = self.root / "trace.json.gz"
        spec_path.write_text(json.dumps({
            "mode": "debug_monitor",
            "manifest": {"schema": 1},
            "segments": {"0x100": "7047"},
            "itcm_ranges": {"helper": ["0x100", 2]},
            "lost_events": {"dropped": 1},
            "frames": [{"frame": 2, "pcs": [0x100]}],
            "diagnostic_image_sha256": "2" * 64,
            "workload_id": "ForkFest",
        }), encoding="utf-8")
        self.assertEqual(fl_cli.main([
            "trace", "--input", str(spec_path), "--output", str(output_path)
        ]), 0)
        trace = lr.TraceRecord.from_dict(at.read_trace_json(output_path))
        self.assertEqual(trace.windows[0].runs[0].selector, "itcm:helper")
        self.assertEqual(trace.lost_events.lost_ticks, 1)

    def test_debug_monitor_importer_decodes_shipping_pcs_and_checks_sha256(self) -> None:
        elf_blob, manifest = self._build_shipping_fixture()
        trace = at.ingest_debug_monitor_trace(
            [
                {
                    "frame": 2,
                    "pcs": [0x60010000, 0x60010002, 0x60010006, 0x6001000A],
                    "anchor_us": 49_500.0,
                }
            ],
            elf_blob,
            manifest,
            diagnostic_image_sha256="2" * 64,
            workload_id="slot:0:ForkFest#0:boot",
            trace_source="debug_monitor_step",
        )
        self.assertEqual(trace.evidence_level, "ordered")
        self.assertEqual(len(trace.windows[0].runs), 1)
        # 2 + 4 + 4 + 2 = 12 contiguous bytes.
        self.assertEqual(trace.windows[0].runs[0].length, 12)

        def ingest(checked: dict) -> lr.TraceRecord:
            return at.ingest_debug_monitor_trace(
                [{"frame": 2, "pcs": [0x100]}], elf_blob, checked,
                diagnostic_image_sha256="2" * 64, workload_id="ForkFest",
                itcm_ranges={"helper": (0x100, 6)},
            )

        self.assertEqual(ingest(manifest).windows[0].runs[0].selector, "itcm:helper")
        bad_manifest = json.loads(json.dumps(manifest))
        bad_manifest["regions"][lr.ITCM_REGION][2] = "f" * 64
        with self.assertRaisesRegex(at.TraceCaptureError, "sha256 mismatch for 'itcm:.text.itcm'"):
            ingest(bad_manifest)

        bad_manifest = json.loads(json.dumps(manifest))
        bad_manifest["inputs"]["src/ForkFest.cpp.o||.text.hot.step"]["sha256"] = "f" * 64
        with self.assertRaises(at.TraceCaptureError):
            at.ingest_debug_monitor_trace(
                [{"frame": 2, "pcs": [0x60010000]}],
                elf_blob,
                bad_manifest,
                diagnostic_image_sha256="2" * 64,
                workload_id="slot:0:ForkFest#0:boot",
            )


if __name__ == "__main__":
    unittest.main()
