# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Tests for shipping ARMv7E-M trace capture, seeded local search, relink checks and CLI."""

from __future__ import annotations

from contextlib import redirect_stderr
from dataclasses import replace
import hashlib
import io
import json
from pathlib import Path
import random
import struct
import sys
import tempfile
import unittest
from unittest.mock import patch

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
import armv7m_trace as at  # noqa: E402
import elf32  # noqa: E402
import flash_layout as fl_cli  # noqa: E402
import hot_layout as hl  # noqa: E402
import layout_cache as lc  # noqa: E402
import layout_coverage as cov  # noqa: E402
import layout_model as lm  # noqa: E402
import layout_records as lr  # noqa: E402
import layout_relink  # noqa: E402
import layout_search as ls  # noqa: E402
import layout_telemetry as telemetry  # noqa: E402
from test_layout_qualify import make_trace, write_capture, write_sweep_dir  # noqa: E402


def _pack_thumb16(*halfwords: int) -> bytes:
    return b"".join(struct.pack("<H", hw & 0xFFFF) for hw in halfwords)


def _encode_bl(pc: int, target: int) -> bytes:
    offset = target - (pc + 4)
    s = 1 if offset < 0 else 0
    if s:
        offset += 1 << 25
    i1 = (offset >> 23) & 1
    i2 = (offset >> 22) & 1
    j1 = (~i1 ^ s) & 1
    j2 = (~i2 ^ s) & 1
    imm10 = (offset >> 12) & 0x3FF
    imm11 = (offset >> 1) & 0x7FF
    hw1 = 0xF000 | (s << 10) | imm10
    hw2 = 0xD000 | (j1 << 13) | (j2 << 11) | imm11
    return struct.pack("<HH", hw1, hw2)


def _encode_movw(rd: int, imm16: int) -> bytes:
    imm4 = (imm16 >> 12) & 0xF
    i_bit = (imm16 >> 11) & 1
    imm3 = (imm16 >> 8) & 0x7
    imm8 = imm16 & 0xFF
    hw1 = 0xF240 | (i_bit << 10) | imm4
    hw2 = (imm3 << 12) | ((rd & 0xF) << 8) | imm8
    return struct.pack("<HH", hw1, hw2)


def _encode_movt(rd: int, imm16: int) -> bytes:
    imm4 = (imm16 >> 12) & 0xF
    i_bit = (imm16 >> 11) & 1
    imm3 = (imm16 >> 8) & 0x7
    imm8 = imm16 & 0xFF
    hw1 = 0xF2C0 | (i_bit << 10) | imm4
    hw2 = (imm3 << 12) | ((rd & 0xF) << 8) | imm8
    return struct.pack("<HH", hw1, hw2)


def _build_minimal_elf32(
    sections: list[tuple[str, int, bytes]], *, non_allocated: tuple[str, ...] = ()
) -> bytes:
    """Build a valid little-endian ELF32 image with `SHT_PROGBITS` sections."""
    shstr = bytearray(b"\x00")
    name_offsets: list[int] = []
    for name, _, _ in sections:
        name_offsets.append(len(shstr))
        shstr.extend(name.encode("utf-8") + b"\x00")
    shstr_name_off = len(shstr)
    shstr.extend(b".shstrtab\x00")

    ehdr_size = 52
    body = bytearray()
    sec_records: list[tuple[int, int, int, int, int]] = []
    for idx, (_, vma, payload) in enumerate(sections):
        off = ehdr_size + len(body)
        body.extend(payload)
        while len(body) % 4:
            body.append(0)
        sec_records.append((name_offsets[idx], 1, vma, off, len(payload)))

    shstr_off = ehdr_size + len(body)
    body.extend(shstr)
    while len(body) % 4:
        body.append(0)

    shoff = ehdr_size + len(body)
    shentsize = 40
    shnum = 1 + len(sections) + 1
    shstrndx = shnum - 1

    shdrs = bytearray()
    shdrs.extend(struct.pack("<IIIIIIIIII", 0, 0, 0, 0, 0, 0, 0, 0, 0, 0))
    for (name, _, _), (n_off, kind, addr, off, size) in zip(sections, sec_records, strict=True):
        flags = 0 if name in non_allocated else 0x6
        shdrs.extend(struct.pack("<IIIIIIIIII", n_off, kind, flags, addr, off, size, 0, 0, 4, 0))
    shdrs.extend(
        struct.pack("<IIIIIIIIII", shstr_name_off, 3, 0, 0, shstr_off, len(shstr), 0, 0, 1, 0)
    )

    e_ident = b"\x7fELF" + bytes([1, 1, 1]) + b"\x00" * 9
    ehdr = e_ident + struct.pack(
        "<HHIIIIIHHHHHH",
        2,
        40,
        1,
        sections[0][1] | 1,
        0,
        shoff,
        0x05000000,
        ehdr_size,
        0,
        0,
        shentsize,
        shnum,
        shstrndx,
    )
    return bytes(ehdr + body + shdrs)


class AuthoredTimingTests(unittest.TestCase):
    def test_timing_tables_must_exist_and_match_the_preset_count(self) -> None:
        blob = _build_minimal_elf32([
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

    def test_missing_preset_schedule_warns_and_exports_slot(self):
        import qualify_phantasm as qp

        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            output = root / "phases.csv"
            names = ["Fixed", "Dynamic"]
            boards = []
            for i, name in enumerate(names):
                (root / f"full-sweep-{i}.log").write_text("build idx=0\nbuild idx=1\n")
                boards.append({"slots": [{"effect": name, "frames": 8}]})
            errors = io.StringIO()
            with patch.object(sys, "argv", ["export", "--profile", temp, "--output", str(output)]), \
                    patch.object(hl, "phantasm_playlist", return_value=names), \
                    patch.object(qp, "digest", return_value="image"), \
                    patch.object(qp, "certificate", return_value={"boards": boards}), \
                    patch.object(cov, "authored_timings", return_value={"Fixed": [], "Dynamic": None}), \
                    redirect_stderr(errors):
                cov.main()
            self.assertIn("Dynamic: no static preset schedule", errors.getvalue())
            self.assertNotIn("Fixed", errors.getvalue())
            self.assertEqual(cov.read_phases(output, "image")["Dynamic"], [cov.Phase(None, "slot", 2, 9)])


class Armv7mTraceHarnessTests(unittest.TestCase):
    def _build_shipping_fixture(self) -> tuple[bytes, dict]:
        # Flash function at 0x60010000 calling flash veneer at 0x60010040 -> ITCM at 0x00000100.
        # Loop 4 times: call veneer (adds literal 7 to r4), store word to DTCM 0x20001000.
        flash_base = 0x60010000
        veneer_addr = 0x60010040
        itcm_addr = 0x00000100

        code = bytearray()
        code.extend(_pack_thumb16(0xB530))  # 0x00: push {r4, r5, lr}
        code.extend(_encode_movw(5, 0x1000))  # 0x02: movw r5, #0x1000
        code.extend(_encode_movt(5, 0x2000))  # 0x06: movt r5, #0x2000 (r5 = 0x20001000)
        code.extend(_pack_thumb16(0x2400))  # 0x0A: movs r4, #0
        # Loop body starts at 0x0C (r0 = loop count passed as arg 0)
        code.extend(_encode_bl(flash_base + 0x0C, veneer_addr))  # 0x0C: bl veneer
        code.extend(_pack_thumb16(0x3801))  # 0x10: subs r0, #1
        code.extend(_pack_thumb16(0xD1FB))  # 0x12: bne 0x0C (pc=0x16 + (-5*2) = 0x0C)
        # IT block at 0x14: cmp r4, #10; ite ge; addge r4, r4, #1; sublt r4, r4, #1
        code.extend(_pack_thumb16(0x2C0A))  # 0x14: cmp r4, #10
        code.extend(_pack_thumb16(0xBFAC))  # 0x16: ite ge (firstcond=0xA, mask=0b1100)
        code.extend(_pack_thumb16(0x1C64))  # 0x18: adds r4, r4, #1 (no flag change in IT)
        code.extend(_pack_thumb16(0x1E64))  # 0x1A: subs r4, r4, #1
        code.extend(_pack_thumb16(0x602C))  # 0x1C: str r4, [r5, #0]
        code.extend(_pack_thumb16(0x4620))  # 0x1E: mov r0, r4
        code.extend(_pack_thumb16(0xBD30))  # 0x20: pop {r4, r5, pc}
        code.extend(_pack_thumb16(0xBF00))  # 0x22: nop pad to 0x24
        main_bytes = bytes(code)

        # GNU ld Thumb-2 long-branch veneer: ldr.w pc, [pc, #0]; .word (itcm_addr | 1)
        veneer_bytes = struct.pack("<HHI", 0xF8DF, 0xF000, itcm_addr | 1)

        # ITCM helper at 0x00000100: ldr r2, [pc, #4]; add r4, r2; bx lr; nop; .word 7
        itcm_bytes = _pack_thumb16(0x4A01, 0x4414, 0x4770, 0xBF00) + struct.pack("<I", 7)

        flash_section = bytearray(0x48)
        flash_section[0 : len(main_bytes)] = main_bytes
        flash_section[0x40 : 0x40 + len(veneer_bytes)] = veneer_bytes

        elf_blob = _build_minimal_elf32([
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

    def test_emulator_executes_shipping_elf_bytes_veneers_itcm_and_validates_device(self) -> None:
        elf_blob, manifest = self._build_shipping_fixture()
        memory = at.MemoryHarness.from_elf(elf_blob)
        sel_map = at.SelectorAddressMap.from_manifest(manifest)
        emu = at.Armv7mEmulator(memory, sel_map)

        capture = emu.capture_workload_trace(
            diagnostic_image_sha256="1" * 64,
            workload_id="slot:0:ForkFest#0:boot",
            entry_pc=0x60010000,
            frame_numbers=(2, 3),
            frame_args={2: (4,), 3: (1,)},
            anchor_us_by_frame={2: 54_000.0, 3: 51_000.0},
            render_buffer=(0x20001000, 4),
        )
        # Frame 2: 4 * 7 = 28 >= 10 -> ITE takes THEN (+1) => 29.
        # Frame 3: 1 * 7 = 7 < 10 -> ITE takes ELSE (-1) => 6.
        self.assertEqual(capture.frames[0].return_value, 29)
        self.assertEqual(capture.frames[1].return_value, 6)
        self.assertGreater(capture.frames[0].data_accesses.dtcm_bytes, 0)

        selectors_f2 = [run.selector for run in capture.frames[0].window.runs]
        self.assertIn("src/ForkFest.cpp.o||.text.hot.step", selectors_f2)
        self.assertIn("veneer:__itcm_add7_veneer", selectors_f2)
        self.assertIn("itcm:.text.itcm", selectors_f2)

        # Without device observation -> hypothetical.
        hypo = at.validate_ordered_trace_against_device(capture, None)
        self.assertEqual(hypo.status, "hypothetical")
        self.assertFalse(hypo.trace.device_validated)
        self.assertEqual(
            lm.classify_trace_evidence(
                hypo.trace.evidence_level, trace_source=hypo.trace.trace_source,
                validated=lm.trace_device_validated(hypo.trace),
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
        self.assertEqual(partial.divergent_windows, (3,))
        self.assertEqual(tuple(w.frame for w in partial.kept_windows), (2,))

        with self.assertRaises(at.TraceValidationError):
            at.validate_ordered_trace_against_device(capture, dev_obs, strict=True)

    def test_sorted_trace_reads_image_from_header(self) -> None:
        digest = "a" * 64
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "trace.json.gz"
            at.write_trace_json(path, dict(
                schema=1, diagnostic_image_sha256=digest, control_flow_matched=True, device_validated=True,
            ))
            with patch.object(at, "read_trace_json", side_effect=AssertionError("decoded full trace")):
                self.assertEqual(at.trace_image(path), digest)

    def test_nested_digest_does_not_override_trace_image(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "trace.json"
            at.write_trace_json(path, dict(
                detail={"diagnostic_image_sha256": "a" * 64}, diagnostic_image_sha256="b" * 64,
            ))
            self.assertEqual(at.trace_image(path), "b" * 64)

    def test_trace_image_requires_top_level_digest(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "trace.json"
            at.write_trace_json(path, dict(detail={"diagnostic_image_sha256": "a" * 64}))
            with self.assertRaisesRegex(ValueError, "invalid trace image digest"):
                at.trace_image(path)

    def test_trace_image_past_header(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "trace.json.gz"
            at.write_trace_json(path, dict(detail="x" * 512, diagnostic_image_sha256="c" * 64))
            self.assertEqual(at.trace_image(path), "c" * 64)

    def test_trace_gzip_is_byte_identical_for_equal_payloads(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            first = Path(tmp) / "first.json.gz"
            second = Path(tmp) / "second.json.gz"
            payload = {"frame": 2}
            with patch("time.time", return_value=1):
                at.write_trace_json(first, payload)
            with patch("time.time", return_value=2):
                at.write_trace_json(second, dict(payload))
            self.assertEqual(first.read_bytes(), second.read_bytes())
            self.assertEqual(at.read_trace_json(second), payload)

    def test_memory_harness_ignores_non_allocated_elf_sections(self) -> None:
        itcm = _pack_thumb16(0x4770, 0xBF00)
        elf = _build_minimal_elf32(
            [(lr.ITCM_REGION, 0, itcm), (".comment", 0, b"non-loaded bytes")],
            non_allocated=(".comment",),
        )
        self.assertEqual(at.MemoryHarness.from_elf(elf).read_bytes(0, len(itcm)), itcm)

    def test_allocated_sections_require_a_complete_table_and_payload(self) -> None:
        elf = bytearray(_build_minimal_elf32([(lr.ITCM_REGION, 0, _pack_thumb16(0x4770))]))
        with self.assertRaisesRegex(elf32.ElfFormatError, "section header table"):
            at.read_alloc_progbits(elf[:-1])
        shoff = struct.unpack_from("<I", elf, 32)[0]
        struct.pack_into("<I", elf, shoff + 40 + 16, len(elf))  # first section's sh_offset
        with self.assertRaisesRegex(at.TraceCaptureError, "truncated ELF section"):
            at.read_alloc_progbits(elf)

    def test_rrx_rotates_through_carry(self) -> None:
        base = 0x60010000
        code = _pack_thumb16(0xEA5F, 0x0030, 0x4770)  # movs.w r0, r0, rrx; bx lr
        address_map = at.SelectorAddressMap((at.MappedRange(base, base + len(code), "rrx"),))
        emu = at.Armv7mEmulator(at.MemoryHarness({base: code}), address_map)
        for carry_in, operand, expected, carry_out in ((0, 3, 1, 1), (1, 2, 0x80000001, 0)):
            with self.subTest(carry_in=carry_in):
                emu.flag_c = carry_in
                result = emu.run_function(base, args=(operand,))
                self.assertEqual(result.return_value, expected)
                self.assertEqual(emu.flag_c, carry_out)

    def test_memory_hints_fall_through_without_a_data_read(self) -> None:
        base = 0x60010000
        operand = 0x20000100
        for hw1 in (0xF890, 0xF990, 0xF8B0):  # PLD, PLI, PLDW
            with self.subTest(hw1=hw1):
                code = _pack_thumb16(hw1, 0xF000, 0x4770)
                address_map = at.SelectorAddressMap((at.MappedRange(base, base + len(code), "hint"),))
                emu = at.Armv7mEmulator(at.MemoryHarness({base: code}), address_map)
                result = emu.run_function(base, args=(operand,))
                self.assertEqual(result.return_value, operand)
                self.assertEqual(result.step_count, 2)
                self.assertEqual(result.data_accesses.dtcm_bytes, 0)

    def test_reserved_load_store_size_is_unsupported(self) -> None:
        base = 0x60010000
        code = _pack_thumb16(0xF8F0, 0x1000, 0x4770)
        address_map = at.SelectorAddressMap((at.MappedRange(base, base + len(code), "reserved"),))
        emu = at.Armv7mEmulator(at.MemoryHarness({base: code}), address_map)
        with self.assertRaisesRegex(at.TraceCaptureError, "unsupported 32-bit Thumb-2 instruction"):
            emu.run_function(base, args=(0x20000100,))

    def test_wide_push_and_pop_preserve_the_callers_stack(self) -> None:
        base = 0x60010000
        sp = 0x2007F000
        code = (
            _pack_thumb16(0xB510, 0x242A)  # push {r4, lr}; movs r4, #42
            + _encode_bl(base + 4, base + 12)
            + _pack_thumb16(0x4620, 0xBD10)  # mov r0, r4; pop {r4, pc}
            + _pack_thumb16(0xE92D, 0x4F10)  # push.w {r4, r8-r11, lr}
            + _pack_thumb16(0x2402)  # movs r4, #2
            + _pack_thumb16(0xE8BD, 0x8F10)  # pop.w {r4, r8-r11, pc}
        )
        memory = at.MemoryHarness({base: code})
        address_map = at.SelectorAddressMap((at.MappedRange(base, base + len(code), "caller"),))
        emu = at.Armv7mEmulator(memory, address_map)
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
                self.assertEqual(result.divergent_windows, (3,))
                self.assertEqual(result.reasons, ("frame 3: no device check",))
                with self.assertRaisesRegex(at.TraceValidationError, "frame 3: no device check"):
                    at.validate_ordered_trace_against_device(trace, obs, strict=True, **kwargs)

    def test_unicorn_requires_external_branch_and_instruction_counts(self) -> None:
        trace = make_trace("ForkFest", (lr.ByteRun("section", 0, 2),), anchor_us=None)
        record = at.FrameExecutionResult(
            frame=2, window=trace.windows[0], step_count=1, return_value=0,
            branch_counts={}, block_counts={"section+0": 1}, data_accesses=lm.DataAccessSummary(),
            render_hash="a" * 64,
        )
        capture = at.UnicornTraceCapture(
            effect="ForkFest", slot_index=0, workload_id=trace.workload_id, trace=trace,
            frame_records=(record,), traced_frames=(2,), warmup_frames=0,
            wall_seconds=0.0, flash_blocks_recorded=1,
        )
        for field, obs in (
            ("branch_counts", {"branch_counts": {"loop": 3}}),
            ("branch_counts", {"frames": {2: {"branch_counts": {"loop": 3}}}}),
            ("step_count", {"frames": {2: {"step_count": 1}}}),
            ("frame_draw_counts", {"frame_draw_counts": {2: 1}}),
        ):
            with self.subTest(obs=obs), self.assertRaisesRegex(ValueError, field):
                at.validate_ordered_trace_against_device(capture, obs)

        obs = {"branch_counts": {}, "frame_draw_counts": {},
               "frames": {2: {"branch_counts": {}, "render_hash": record.render_hash}}}
        result = at.validate_ordered_trace_against_device(capture, obs, strict=True)
        self.assertTrue(result.trace.device_validated)
        result = at.validate_ordered_trace_against_device(
            capture,
            {"frames": {2: {"branch_counts": {"loop": 3}, "step_count": 12}}},
            recorded_branch_counts={"loop": 3}, recorded_frame_draw_counts={2: 12}, strict=True,
        )
        self.assertTrue(result.trace.device_validated)

    def test_debug_monitor_cli_preserves_named_itcm_ranges_and_lost_events(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            spec_path = Path(tmp) / "trace-spec.json"
            output_path = Path(tmp) / "trace.json"
            spec_path.write_text(json.dumps({
                "mode": "debug_monitor",
                "manifest": {},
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


class ShortlistTests(unittest.TestCase):
    @staticmethod
    def candidate(name, *, interval=None, shifted=0):
        placement = {
            str(i): (0x60010000 + 64 * i + (32 if i < shifted else 0), 32)
            for i in range(16)
        }
        recipe = ls.ResolvedRecipe(
            recipe={"schema": 1 if interval else 2}, zones={}, placement=placement,
            padding_bytes=0, moved_bytes=0, changed_selectors=frozenset(), canonical_key=(),
        )
        return ls.EvaluatedSearchCandidate(
            candidate_id=name, resolved=recipe, layout=lm.CandidateLayout(name, {}),
            frame_replays={}, total_refills_by_workload={},
            changed_interval_signature=frozenset({("hot", (interval,))} if interval else ()),
        )

    def test_defers_covered_intervals_until_space_remains(self):
        first = self.candidate("first", interval="a")
        same = self.candidate("same", interval="a")
        other = self.candidate("other", interval="b")
        ranked = [first, same, other]
        self.assertEqual(ls._select_shortlist(ranked, 2, set()), [first, other])
        self.assertEqual(ls._select_shortlist(ranked, 3, set()), [first, other, same])

    def test_global_plans_require_sixteen_distinct_active_colors(self):
        first = self.candidate("first")
        near = self.candidate("near", shifted=15)
        far = self.candidate("far", shifted=16)
        active = set(first.resolved.placement)
        self.assertEqual(ls._select_shortlist([first, near, far], 3, active), [first, far])
        self.assertEqual(ls._select_shortlist([first, far], 2, active - {"0"}), [first])


class AlignmentHoleFillAndSearchTests(unittest.TestCase):
    def test_matching_order_keeps_the_linkers_split_stub_islands(self):
        ref = ls.build_reference_zones({"hot": ["a"]}, {"a": 32}, {"a": 32})
        incumbent = {**ref.reference_placement, "crt||.fini": (0x60004000, 4),
                     "veneer:a": (0x60001000, 8)}
        # A trailing .fini in the probe cannot predict the two linked islands.
        fini = hl.Section(hl.FLASH_OUTPUT, ".fini", hl.Origin("crt", ""), 0x60002000, 4)
        program = hl.Program([], [fini], [])

        def extras():
            return ls._reference_extras(
                program, incumbent, ref.key_by_selector, {fini.key: 4}, 0x60000000, (),
                0x60000020, 0x60002000, reference=ref.reference_placement,
            )

        self.assertEqual(extras(), {"crt||.fini": (0x60004000, 4), "veneer:a": (0x60001000, 8)})
        incumbent["a"] = (0x60003000, 32)
        self.assertEqual(extras()["crt||.fini"], (0x60002000, 4))

    def test_empty_global_search_replays_local_moves_with_measured_stub_group(self):
        ref = ls.build_reference_zones(
            {"hot": ["a", "pad", 16320, "b", 16352, "c"]},
            dict.fromkeys(("a", "pad", "b", "c"), 32),
            dict.fromkeys(("a", "pad", "b", "c"), 32),
        )
        runs = tuple(lr.ByteRun(name, 0, 32, 1, ref.reference_placement[name][0])
                     for name in "abc" * 20)
        trace = make_trace("k", runs, anchor_us=59000)
        with patch("layout_trg.build_trg", return_value=([], {})):
            result = ls.run_seeded_local_search(
                ref, [ls.SearchWorkload("k", "Knotwork", trace=trace)],
                model=lr.ModelRecord("round_robin", True, (10, 10), (10, 10), True),
                solver="cpsat", incumbent_recipe={"schema": 1, "inputs": {}, "intervals": [],
                                                 "stub_group_bytes": 1164008},
                budgets=ls.SearchBudgets(max_candidates=2, max_steps_per_seed=4),
            )
        self.assertTrue(result.shortlist)
        self.assertEqual(result.shortlist[0].resolved.recipe["stub_group_bytes"], 1164008)

    def test_wildcard_and_named_controls_share_solver_and_ranking_limits(self) -> None:
        controls = {"fixed": 56_000}
        for overrides, limit in (({"*": 200}, 56_200), ({"*": 200, "fixed": 0}, 56_000)):
            wl = ls.SearchWorkload("w", "W", allowances_us=overrides, control_peaks_us=controls)
            self.assertEqual(ls._peak_limit(wl, 56_100, "max_min"), limit)
            ev = lm.WorkloadEvaluation("ordered", predicted_peak_u_us=limit,
                                       control_peaks_us=controls, allowances_us=overrides)
            self.assertEqual(lm._check_control_allowances("w", ev, 56_100, "max_min"), [])
            over = replace(ev, predicted_peak_u_us=limit + 1)
            self.assertIn("vs fixed", lm._check_control_allowances("w", over, 56_100, "max_min")[0])
        missing = lm.WorkloadEvaluation("ordered", predicted_peak_u_us=56_000,
                                        allowances_us={"*": 200, "absent": 100})
        self.assertEqual(lm._check_control_allowances("w", missing, 56_100, "max_min"),
                         ["w: missing control peak for 'absent'"])

    def test_alignment_hole_fill_requires_first_input_anchor_and_excludes_gated(self) -> None:
        # At cursor = 0x60010004: `a` (8 B @ align 8) spans [0x60010008, 0x60010010).
        # Replacing `a` with `b` (4 B @ 4) + `c` (4 B @ 4) requires `anchor="first_input"`.
        ref = ls.build_reference_zones(
            zones={"hot": ["a", "gated_sec", "b", "c"], "warm": [], "cold": ["cold_x", "cold_y"]},
            sizes={"a": 8, "gated_sec": 32, "b": 4, "c": 4, "cold_x": 8, "cold_y": 8},
            alignments={"a": 8, "gated_sec": 4, "b": 4, "c": 4, "cold_x": 8, "cold_y": 4},
            gated=("gated_sec",),
            start=0x60010004,
        )
        k_a = ref.key_by_selector["a"]
        k_b = ref.key_by_selector["b"]
        k_c = ref.key_by_selector["c"]
        k_cx = ref.key_by_selector["cold_x"]

        self.assertEqual(ls.find_valid_anchor(ref, "hot", 0, (k_a,), (k_b, k_c)), "first_input")
        # The cold spans both end at 8 for residue 0 and diverge to 16 and 12 for residue 4.
        self.assertIsNone(ls.find_valid_anchor(ref, "cold", 0, (k_cx,), (k_b, k_c)))

        proposals = ls.propose_neighbor_moves(
            ref,
            {},
            rng=ls.random.Random(7),
            max_proposals=32,
        )
        found_first_input = False
        for active in proposals:
            recipe = ls.build_recipe_from_intervals(ref, active)
            self.assertNotIn("gated_sec", recipe["inputs"])
            resolved = ls.resolve_recipe_against_reference(ref, recipe)
            if any(g["anchor"] == "first_input" for g in recipe["intervals"]):
                found_first_input = True
                self.assertEqual(resolved.placement["gated_sec"], ref.reference_placement["gated_sec"])
        self.assertTrue(found_first_input)

    def test_incompatible_incumbent_rejected_whole_without_blocking_fresh_search(self) -> None:
        names = ("s1", "s2", "g1", "g2")
        ref = ls.build_reference_zones(
            zones={"hot": ["s1", "s2", 16_384 - 64, "g1", 16_384 - 32, "g2"], "warm": [], "cold": []},
            sizes=dict.fromkeys(names, 32),
            alignments=dict.fromkeys(names, 32),
            gated=("g1", "g2"),
        )
        swapped = (ref.key_by_selector["s2"], ref.key_by_selector["s1"])
        incumbent = ls.build_recipe_from_intervals(ref, {("hot", 0, 2): (swapped, "previous_end")})
        self.assertTrue(ls.check_incumbent_recipe(ref, incumbent).compatible)
        incumbent["inputs"]["s1"][1] = 64
        runs = tuple(lr.ByteRun(name, 0, 32, 1, ref.reference_placement[name][0])
                     for name in ("s1", "g1", "g2") * 30)
        trace = make_trace("w_fork", runs, anchor_us=58_000.0)
        with tempfile.TemporaryDirectory() as tmp:
            result = ls.run_seeded_local_search(
                ref, [ls.SearchWorkload("w_fork", "ForkFest", trace=trace)],
                model=lr.ModelRecord("round_robin", True, (10, 10), (10, 10), True),
                incumbent_recipe=incumbent, checkpoint_path=Path(tmp) / "search.json",
                budgets=ls.SearchBudgets(max_candidates=2, max_steps_per_seed=4),
            )
        self.assertEqual(result.status, "shortlisted")
        self.assertFalse(result.incumbent_check.compatible)
        self.assertIn("requalify", result.incumbent_check.status)
        self.assertNotIn("incumbent", [candidate.candidate_id for candidate in result.evaluated_candidates])

    def test_ordered_trace_without_windows_requires_measurement(self):
        ref = ls.build_reference_zones(
            {"hot": ["a"], "warm": [], "cold": []}, {"a": 32}, {"a": 32},
        )
        trace = make_trace("w", (lr.ByteRun("a", 0, 32),), anchor_us=59000)
        result = ls.run_seeded_local_search(
            ref, [ls.SearchWorkload("w", "W", trace=replace(trace, windows=()))],
            model=lr.ModelRecord("lru", True, (10, 10), (10, 10), False),
        )
        self.assertEqual(result.ranking.unknown_workloads, ("w",))
        self.assertFalse(result.reference_candidate.layout.workload_evaluations["w"].validated)

    def test_sampled_trace_path_preserves_evidence(self):
        ref = ls.build_reference_zones(
            {"hot": ["a"], "warm": [], "cold": []}, {"a": 32}, {"a": 32},
        )
        trace = make_trace("w", (lr.ByteRun("a", 0, 32),), anchor_us=59000,
                           evidence_level="sampled", trace_source="host")
        trace = replace(trace, unknowns=("lost_ticks",))
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "w.json"
            path.write_text(json.dumps(trace.to_dict()))
            result = ls.run_seeded_local_search(
                ref, [ls.SearchWorkload("w", "W", trace_path=path)],
                model=lr.ModelRecord("lru", True, (10, 10), (10, 10), False),
            )
        ev = result.reference_candidate.layout.workload_evaluations["w"]
        self.assertEqual(result.ranking.unknown_workloads, ("w",))
        self.assertEqual(ev.evidence_level, trace.evidence_level)
        self.assertEqual(ev.trace_source, trace.trace_source)
        self.assertTrue(ev.validated)
        self.assertEqual(ev.unknowns, trace.unknowns)

    def test_manifest_anchor_charges_lost_departure_in_reference_and_compact_replay(self):
        ref = ls.build_reference_zones(
            {"hot": ["a", "pad", 16320, "b", 16352, "c"], "warm": [], "cold": []},
            dict.fromkeys(("a", "pad", "b", "c"), 32),
            dict.fromkeys(("a", "pad", "b", "c"), 32),
        )
        runs = tuple(lr.ByteRun(name, 0, 32, 1, ref.reference_placement[name][0])
                     for name in "abc" * 20)
        trace = make_trace("k", runs, anchor_us=59000)
        incumbent = dict(ref.reference_placement)
        incumbent["a"], incumbent["pad"] = incumbent["pad"], incumbent["a"]
        model = lr.ModelRecord("round_robin", True, (10, 10), (10, 10), True,
                               calibration_report={"microbenchmark_only": True})
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "k.json"
            path.write_text(json.dumps(trace.to_dict()))
            for wl in (ls.SearchWorkload("k", "Knotwork", trace=trace),
                       ls.SearchWorkload("k", "Knotwork", trace_path=path)):
                result = ls.run_seeded_local_search(
                    ref, [wl], model=model, incumbent_placement=incumbent,
                    incumbent_recipe={"schema": 1, "inputs": {}, "intervals": []},
                    budgets=ls.SearchBudgets(max_candidates=1),
                )
                self.assertEqual(result.reference_candidate.total_refills_by_workload["k"], 60)
                self.assertEqual(result.evaluated_candidates[0].total_refills_by_workload["k"], 3)
                if wl.trace_path:
                    ev = result.evaluated_candidates[0].layout.workload_evaluations["k"]
                    separation = (incumbent["c"][0] - incumbent["a"][0]) // hl.CACHE_LINE_BYTES
                    self.assertEqual(ev.jump_distance, 39 * separation)
                peaks = {r.candidate_id: r.workload_u_us["k"] for r in result.ranking.ranked}
                self.assertEqual(peaks, {"reference": 59712.5, "incumbent": 59000.0})
                self.assertEqual(result.workload_floors["k"].two_way_refills, 3)
                self.assertFalse(result.shortlist)

    def test_local_search_continues_from_the_best_improving_proposal(self):
        ref = ls.build_reference_zones(
            {"hot": ["a", "d", "p", 16384 - 96, "b", "e", 16384 - 64, "c", "f"],
             "warm": [], "cold": []},
            dict.fromkeys("abcdefp", 32), dict.fromkeys("abcdefp", 32),
        )
        runs = tuple(lr.ByteRun(name, 0, 32, 1, ref.reference_placement[name][0])
                     for name in "abc" * 10 + "def" * 20)
        trace = make_trace("w", runs, anchor_us=59000)
        model = lr.ModelRecord("lru", True, (10, 10), (10, 10), False)
        # Swap the unused line into one of two thrashing sets.
        trials = [
            {("hot", 0, 3): (tuple(ref.key_by_selector[k] for k in order), "previous_end")}
            for order in ("pda", "apd")
        ]
        with patch.object(ls, "propose_neighbor_moves", side_effect=[trials, []]) as propose:
            ls.run_seeded_local_search(
                ref, [ls.SearchWorkload("w", "W", trace=trace)], model=model,
                min_gain_us=1, budgets=ls.SearchBudgets(max_steps_per_seed=2),
            )
        self.assertEqual(propose.call_args_list[1].args[1], trials[1])

    def test_historical_forkfest_ashcloud_knotwork_and_provisional_costs(self) -> None:
        # ForkFest's `write_block`, `midpoint` and `powf` share set 0 at offsets 0, 16 and 32 KiB.
        ref_fork = ls.build_reference_zones(
            zones={
                "hot": [
                    "write_block",
                    "measure_reach",
                    16_384 - 64,
                    "midpoint",
                    16_384 - 32,
                    "powf_hot",
                ],
                "warm": [],
                "cold": [],
            },
            sizes={"write_block": 32, "measure_reach": 32, "midpoint": 32, "powf_hot": 32},
            alignments={"write_block": 32, "measure_reach": 32, "midpoint": 32, "powf_hot": 32},
            owners={
                "write_block": ("ForkFest",),
                "measure_reach": ("ForkFest",),
                "midpoint": ("ForkFest",),
                "powf_hot": ("ForkFest",),
            },
            gated=("midpoint", "powf_hot"),
            start=0x60010000,
        )
        fork_runs: list[lr.ByteRun] = []
        for _ in range(200):
            fork_runs.extend([
                lr.ByteRun("write_block", 0, 32, 1, 0x60010000),
                lr.ByteRun("midpoint", 0, 32, 1, 0x60014000),
                lr.ByteRun("powf_hot", 0, 32, 1, 0x60018000),
            ])
        fork_trace = make_trace("w_fork", tuple(fork_runs), anchor_us=61_540.0)
        dev_costs = (2_681.0 / 240, 6_944.0 / 600)
        model = lr.ModelRecord(
            replacement_policy="lru",
            policy_measured=True,
            sequential_refill_cost_us=dev_costs,
            nonsequential_refill_cost_us=dev_costs,
            refill_cost_measured=False,
        )
        res_fork = ls.run_seeded_local_search(
            ref_fork,
            [ls.SearchWorkload("w_fork", "ForkFest", trace=fork_trace, allowances_us=200.0)],
            model=model,
            min_gain_us=500.0,
            seeds=(1, 2),
            budgets=ls.SearchBudgets(max_candidates=20, max_steps_per_seed=8),
        )
        self.assertEqual(res_fork.status, "shortlisted")
        best_fork = res_fork.shortlist[0]
        self.assertEqual(best_fork.total_refills_by_workload["w_fork"], 3)
        self.assertGreater(res_fork.ranking.ranked[0].min_headroom_us, 5_000.0)

        # AshCloud's warm pair `sample` and `timed` exchanges with multiple cold inputs.
        ref_ash = ls.build_reference_zones(
            zones={
                "hot": ["ash_gate_a", 16_384 - 64, "ash_gate_b", 16_384 - 64],
                "warm": ["sample", "timed"],
                "cold": ["c1", "c2", "c3", "c4"],
            },
            sizes={
                "ash_gate_a": 64,
                "ash_gate_b": 64,
                "sample": 64,
                "timed": 32,
                "c1": 32,
                "c2": 32,
                "c3": 16,
                "c4": 16,
            },
            alignments={
                "ash_gate_a": 4,
                "ash_gate_b": 4,
                "sample": 4,
                "timed": 4,
                "c1": 4,
                "c2": 4,
                "c3": 2,
                "c4": 2,
            },
            owners={
                "ash_gate_a": ("AshCloud",),
                "ash_gate_b": ("AshCloud",),
                "sample": ("AshCloud",),
                "timed": ("AshCloud",),
            },
            gated=("ash_gate_a", "ash_gate_b"),
            start=0x60010000,
            cold_offset=256,
        )
        ash_runs: list[lr.ByteRun] = []
        for _ in range(150):
            ash_runs.extend([
                lr.ByteRun("ash_gate_a", 0, 32, 1, 0x60010000),
                lr.ByteRun("ash_gate_b", 0, 32, 1, 0x60014000),
                lr.ByteRun("sample", 0, 32, 1, 0x60018000),
            ])
        ash_trace = make_trace("w_ash", tuple(ash_runs), anchor_us=61_317.0)
        res_ash = ls.run_seeded_local_search(
            ref_ash,
            [ls.SearchWorkload("w_ash", "AshCloud", trace=ash_trace, allowances_us=200.0)],
            model=model,
            min_gain_us=500.0,
            seeds=(3, 5),
            budgets=ls.SearchBudgets(max_candidates=32, max_steps_per_seed=10),
        )
        self.assertEqual(res_ash.status, "shortlisted")
        self.assertEqual(res_ash.shortlist[0].total_refills_by_workload["w_ash"], 3)

        # Knotwork callback ExtTSP ordering places hot common callbacks contiguously.
        ordered = ls.cache_directed_chain_order(
            ["cb_ornament", "cb_common_2", "cb_common_1"],
            {"cb_ornament": 64, "cb_common_1": 64, "cb_common_2": 64},
            {("cb_common_1", "cb_common_2"): 5_000.0, ("cb_common_2", "cb_ornament"): 10.0},
        )
        self.assertEqual(ordered, ["cb_common_1", "cb_common_2", "cb_ornament"])

    def test_floor_skip_diverse_shortlist_and_wider_moves_diagnostic(self) -> None:
        # `w_sat` reaches the Belady floor with two lines in set 0.
        # `w_triple` pins three gated lines in set 2 and needs wider moves.
        # `w_mov` admits fixes in two distinct intervals.
        ref = ls.build_reference_zones(
            zones={
                "hot": [
                    "m_hot",
                    "m_pad1",
                    16_384 - 64,
                    "g1",
                    32,
                    "p_a",
                    16_384 - 96,
                    "g2",
                    32,
                    "p_b",
                    16_384 - 32,
                    "p_c",
                ],
                "warm": ["w_partner_1", "w_partner_2"],
                "cold": ["c_partner_1", "c_partner_2"],
            },
            sizes={
                "m_hot": 32,
                "m_pad1": 32,
                "g1": 32,
                "p_a": 32,
                "g2": 32,
                "p_b": 32,
                "p_c": 32,
                "w_partner_1": 32,
                "w_partner_2": 32,
                "c_partner_1": 32,
                "c_partner_2": 32,
            },
            alignments={k: 32 for k in (
                "m_hot", "m_pad1", "g1", "p_a", "g2", "p_b", "p_c",
                "w_partner_1", "w_partner_2", "c_partner_1", "c_partner_2",
            )},
            gated=("g1", "g2", "p_a", "p_b", "p_c"),
            start=0x60010000,
            cold_offset=256,
        )
        sat_runs = (
            lr.ByteRun("g1", 0, 32, 10, 0x60014000),
            lr.ByteRun("g2", 0, 32, 10, 0x60018000),
        )
        triple_runs = tuple(
            run
            for _ in range(50)
            for run in (
                lr.ByteRun("p_a", 0, 32, 1, 0x60014040),
                lr.ByteRun("p_b", 0, 32, 1, 0x60018040),
                lr.ByteRun("p_c", 0, 32, 1, 0x6001C040),
            )
        )
        mov_runs = tuple(
            run
            for _ in range(50)
            for run in (
                lr.ByteRun("m_hot", 0, 32, 1, 0x60010000),
                lr.ByteRun("g1", 0, 32, 1, 0x60014000),
                lr.ByteRun("g2", 0, 32, 1, 0x60018000),
            )
        )
        model = lr.ModelRecord("lru", True, (10.0, 10.0), (10.0, 10.0), True)
        res = ls.run_seeded_local_search(
            ref,
            [
                ls.SearchWorkload("w_sat", "Sat", trace=make_trace("w_sat", sat_runs, anchor_us=45_000.0)),
                ls.SearchWorkload("w_triple", "Triple", trace=make_trace("w_triple", triple_runs, anchor_us=56_000.0)),
                ls.SearchWorkload("w_mov", "Mov", trace=make_trace("w_mov", mov_runs, anchor_us=58_000.0)),
            ],
            model=model,
            min_gain_us=100.0,
            seeds=(1, 2, 3),
            shortlist_size=3,
            budgets=ls.SearchBudgets(max_candidates=24, max_steps_per_seed=8),
        )
        self.assertIn("w_sat", res.skipped_below_floor_workloads)
        wider_ids = [w.workload_id for w in res.wider_moves_candidates]
        self.assertIn("w_triple", wider_ids)
        self.assertGreaterEqual(len(res.shortlist), 2)
        self.assertNotEqual(
            res.shortlist[0].changed_interval_signature,
            res.shortlist[1].changed_interval_signature,
        )


class FinalistRelinkTests(unittest.TestCase):
    def test_relink_benchmark_requires_the_complete_shortlist_and_evidence(self):
        roster = ["Knotwork", *(f"effect{i}" for i in range(45))]
        manifest = {"playlist": roster, "gates": {e: ["g"] for e in [*roster, "Knotwork.columns"]}}
        workloads = [ls.SearchWorkload(e, e) for e in roster]
        reports = {str(i): {
            "completed": True, "passed": True,
            "shortlist_finalist": {"candidate_id": str(i), "hex_sha256": str(i) * 64},
            "finalist_hex_sha256": str(i) * 64, "recomputed_floors": {
                w: {"two_way_refills": 3, "optimal_refills": 2, "accesses": 10} for w in roster
            },
        } for i in range(4)}
        self.assertEqual(layout_relink.relink_qualification(reports, manifest, workloads)["status"], "pass")
        pair = {key: reports[key] for key in ("0", "1")}
        qualification = layout_relink.relink_qualification(pair, manifest, workloads, expected_finalists=2)
        self.assertEqual(qualification["status"], "pass")
        self.assertEqual(qualification["verified_finalist_ids"], ["0", "1"])
        failing = {**pair, "0": {**pair["0"], "passed": False}}
        qualification = layout_relink.relink_qualification(failing, manifest, workloads, expected_finalists=2)
        self.assertEqual(qualification["status"], "fail")
        self.assertFalse(qualification["roster_reasons"])
        self.assertEqual(qualification["verified_finalist_ids"], ["1"])
        self.assertEqual(layout_relink.relink_qualification(reports, manifest, [])["status"], "unverified")
        workloads[0] = replace(workloads[0], is_transition=True)
        self.assertEqual(layout_relink.relink_qualification(reports, manifest, workloads)["status"], "unverified")
        workloads[0] = replace(workloads[0], warmup_runs=(lr.ByteRun("g", 0, 2),))
        self.assertEqual(layout_relink.relink_qualification(reports, manifest, workloads)["status"], "pass")
        del reports["0"]["recomputed_floors"]["Knotwork"]
        self.assertEqual(layout_relink.relink_qualification(reports, manifest, workloads)["status"], "unverified")
        reports["0"]["passed"] = False
        self.assertEqual(layout_relink.relink_qualification(reports, manifest, workloads)["status"], "fail")
        del reports["0"]
        self.assertEqual(layout_relink.relink_qualification(reports, manifest, workloads)["status"], "unverified")

    def test_relinked_gates_count_distinct_physical_lines(self):
        manifest = {"inputs": {s: {} for s in "abc"}, "gates": {"Knotwork.columns": list("abc")}}
        placement = {"a": (0x60000000, 8), "b": (0x60000008, 8), "c": (0x60004000, 8)}
        self.assertFalse(layout_relink._relink_manifest_issues(manifest, placement))
        placement["b"] = (0x60008000, 8)
        self.assertIn("Knotwork.columns", layout_relink._relink_manifest_issues(manifest, placement)[0])

    def test_verify_relinked_finalist_updates_veneers_and_recomputes_floor(self) -> None:
        recipe = {
            "schema": 1,
            "inputs": {"a": ["1" * 64, 32, 32, ["ForkFest"]], "b": ["2" * 64, 32, 32, ["ForkFest"]]},
            "intervals": [{"zone": "hot", "anchor": "previous_end", "before": ["a", "b"], "after": ["b", "a"]}],
        }
        ref_img = lr.ImageRecord(
            source_tree="t" * 40,
            source_commit="c" * 40,
            toolchain="gcc-11",
            flags=("-O2",),
            object_digests={"ForkFest.o": "d" * 64},
            playlist=("ForkFest",),
            recipe={"schema": 1, "inputs": {}, "intervals": []},
            recipe_status="applied",
            elf_sha256="e1" * 32,
            map_sha256="m1" * 32,
            hex_sha256="a1" * 32,
            manifest_sha256="f1" * 32,
        )
        fin_img = lr.ImageRecord(
            source_tree="t" * 40,
            source_commit="c" * 40,
            toolchain="gcc-11",
            flags=("-O2",),
            object_digests={"ForkFest.o": "d" * 64},
            playlist=("ForkFest",),
            recipe=recipe,
            recipe_status="applied",
            elf_sha256="e2" * 32,
            map_sha256="m2" * 32,
            hex_sha256="a2" * 32,
            manifest_sha256="f2" * 32,
        )
        ref_manifest = {
            "schema": 1,
            "playlist": ["ForkFest"],
            "regions": {hl.FLASH_OUTPUT: [0x60010000, 0x10000, "r" * 64]},
            "inputs": {
                "a": {"address": 0x60010000, "size": 32, "owners": ["ForkFest"], "sha256": "s1" * 32},
                "b": {"address": 0x60010020, "size": 32, "owners": ["ForkFest"], "sha256": "s2" * 32},
                "g": {"address": 0x60014000, "size": 32, "owners": ["ForkFest"], "sha256": "s3" * 32},
            },
            "veneers": {
                "v_stub": {"address": 0x60018000, "size": 8, "owners": ["ForkFest"], "sha256": "v1" * 32},
            },
            "gates": {"ForkFest": ["g"]},
        }
        # Relink places `a` in set 1 and `v_stub` in set 2.
        fin_manifest = json.loads(json.dumps(ref_manifest))
        fin_manifest["inputs"]["b"]["address"] = 0x60010000
        fin_manifest["inputs"]["a"]["address"] = 0x60010020
        fin_manifest["veneers"]["v_stub"]["address"] = 0x60018040

        runs = tuple(
            r
            for _ in range(20)
            for r in (
                lr.ByteRun("a", 0, 32, 1, 0x60010000),
                lr.ByteRun("g", 0, 32, 1, 0x60014000),
                lr.ByteRun("veneer:v_stub", 0, 8, 1, 0x60018000),
            )
        )
        trace = make_trace("w_fork", runs, anchor_us=57_000.0)
        model = lr.ModelRecord("lru", True, (5.0, 5.0), (5.0, 5.0), True)
        predicted_pl = {
            "b": (0x60010000, 32),
            "a": (0x60010020, 32),
            "g": (0x60014000, 32),
        }
        ver = layout_relink.verify_relinked_finalist(
            candidate_id="cand_01",
            reference_image=ref_img,
            reference_manifest=ref_manifest,
            finalist_image=fin_img,
            finalist_manifest=fin_manifest,
            proposed_recipe=recipe,
            predicted_placement=predicted_pl,
            workloads=[ls.SearchWorkload("w_fork", "ForkFest", trace=trace, allowances_us=200.0)],
            model=model,
        )
        self.assertTrue(ver.passed)
        self.assertIn("w_fork", ver.recomputed_floors)
        self.assertIsNotNone(ver.shortlist_finalist)
        assert ver.shortlist_finalist is not None
        self.assertEqual(ver.shortlist_finalist.affected_workloads, ("w_fork",))

        schema2 = {"schema": 2, "zones": {"hot": ["g"], "warm": [], "cold": ["a", "b"]}}
        final = replace(fin_img, recipe=schema2)
        placement = lm.placement_from_manifest(fin_manifest)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "fork.json"
            trace = replace(trace, windows=trace.windows + (replace(trace.windows[0], frame=3),))
            path.write_text(json.dumps(trace.to_dict()))
            args = dict(
                candidate_id="global", reference_image=ref_img, reference_manifest=ref_manifest,
                finalist_image=final, finalist_manifest=fin_manifest, proposed_recipe=schema2,
                predicted_placement=placement, cold_selectors=("a", "b"),
                workloads=[ls.SearchWorkload("w_fork", "ForkFest", trace_path=path)],
                schema2_extra_placement={"veneer:v_stub": placement["veneer:v_stub"]}, model=model,
            )
            checked = layout_relink.verify_relinked_finalist(**args)
            self.assertTrue(checked.passed, checked.reasons)
            floor = checked.recomputed_floors["w_fork"]
            self.assertEqual(floor.two_way_refills, 6)
            self.assertEqual(floor.vs_optimal.two_way_misses, 6)
            warm = replace(args["workloads"][0], is_transition=True, warmup_runs=(lr.ByteRun("a", 0, 32),))
            checked = layout_relink.verify_relinked_finalist(**dict(args, workloads=[warm]))
            self.assertTrue(checked.passed, checked.reasons)
            self.assertEqual(checked.recomputed_floors["w_fork"].two_way_refills, 4)
            previous = replace(warm, warmup_runs=(), warmup_path=path, warmup_frame=3)
            checked = layout_relink.verify_relinked_finalist(**dict(args, workloads=[previous]))
            self.assertTrue(checked.passed, checked.reasons)
            self.assertEqual(checked.recomputed_floors["w_fork"].two_way_refills, 0)
            bad_frame = replace(previous, warmup_frame=99)
            self.assertFalse(layout_relink.verify_relinked_finalist(**dict(args, workloads=[bad_frame])).passed)
            bad = replace(warm, warmup_runs=(lr.ByteRun("veneer:deleted", 0, 2),))
            self.assertFalse(layout_relink.verify_relinked_finalist(**dict(args, workloads=[bad])).passed)
            missing_hash = {**fin_manifest, "veneers": {"v_stub": {"address": 0x60018040, "size": 8}}}
            rejected = layout_relink.verify_relinked_finalist(**dict(args, finalist_manifest=missing_hash))
            self.assertFalse(rejected.passed)
            self.assertIn("invalid relinked veneer", rejected.reasons[0])
            drift = layout_relink.verify_relinked_finalist(
                **args, diagnostic_callees={"a": ("b",)}, target_callees={"a": ("g",)}
            )
            self.assertFalse(drift.passed)
            self.assertTrue(any("callees" in r for r in drift.reasons))
            missing = layout_relink.verify_relinked_finalist(
                **dict(args, reference_manifest={**ref_manifest, "veneers": {}})
            )
            self.assertFalse(missing.passed)
            self.assertTrue(any("missing trace selector" in r for r in missing.reasons))
            args["schema2_extra_placement"] = {"veneer:v_stub": (0x60018000, 8)}
            args["predicted_placement"] = {**placement, "a": (0x60010024, 32)}
            rejected = layout_relink.verify_relinked_finalist(**args)
            self.assertFalse(rejected.passed)
            self.assertTrue(any("phase" in r for r in rejected.reasons))
            self.assertTrue(any("'a' drifted" in r for r in rejected.reasons))


class FlashLayoutCliTests(unittest.TestCase):
    def setUp(self) -> None:
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def _write_log(self, name: str, hex_sha: str, draw0: int, draw1: int, *, segment: int = 0) -> Path:
        payload = (
            f"profile selected index=0 segment={segment} role=standalone rows=2 rpm=480\n"
            "build idx=0 build=50 window=50 budget=100 margin=50 us\n"
            f"ft {draw0} 2\n"
            "build idx=1 build=40 window=50 budget=100 margin=50 us\n"
            f"ft {draw1} 2\n"
            "build idx=0 build=50 window=50 budget=100 margin=50 us\n"
        )
        return write_capture(self.root / name, payload, hex_sha256=hex_sha, serial="SER-1")

    def replay(self, spec: dict) -> dict:
        replay_in = self.root / "replay.json"
        replay_out = self.root / "report.json"
        replay_in.write_text(json.dumps(spec), encoding="utf-8")
        self.assertEqual(fl_cli.main([
            "replay", "--input", str(replay_in), "--output", str(replay_out)
        ]), 0)
        return json.loads(replay_out.read_text(encoding="utf-8"))

    def test_replay_floors_sum_independent_windows(self) -> None:
        placement = {s: [0x60010000 + i * hl.CACHE_WAY_BYTES, 32] for i, s in enumerate("abc")}
        runs = tuple(lr.ByteRun(s, 0, 32, 1, address) for s, (address, _) in placement.items())
        trace = make_trace("ForkFest", runs, anchor_us=55_000.0)
        window = trace.windows[0]
        trace = replace(trace, windows=(window, replace(window, frame=window.frame + 1)))
        report = self.replay({
            "reference": placement,
            "workloads": [{"workload_id": trace.workload_id, "trace": trace.to_dict()}],
        })
        floor = report["floors"][trace.workload_id]
        self.assertEqual(floor["two_way_refills"], 6)
        self.assertEqual(floor["optimal_refills"], 6)
        self.assertEqual(floor["fa_lru_refills"], 6)
        self.assertEqual(floor["refills_above_floor"], 0)
        self.assertEqual(floor["recoverable_us"], 0)

    def test_validate_and_replay_read_compressed_traces(self) -> None:
        trace = make_trace("ForkFest", (lr.ByteRun("a", 0, 32, 1, 0x60010000),), anchor_us=55_000.0)
        path = self.root / "trace.json.gz"
        at.write_trace_json(path, trace.to_dict())
        spec = self.root / "validate.json"
        out = self.root / "validated.json"
        spec.write_text(json.dumps({
            "mode": "validate",
            "trace": str(path),
            "device_observation": {"frame_draw_counts": {"2": 1}},
            "recorded_frame_draw_counts": {"2": 1},
        }), encoding="utf-8")
        self.assertEqual(fl_cli.main(["trace", "--input", str(spec), "--output", str(out)]), 0)
        self.assertTrue(json.loads(out.read_text(encoding="utf-8"))["device_validated"])
        report = self.replay({
            "reference": {"a": [0x60010000, 32]},
            "workloads": [{"workload_id": trace.workload_id, "trace": str(path)}],
        })
        self.assertEqual(report["floors"][trace.workload_id]["two_way_refills"], 1)

    def test_replay_holds_only_moves_affecting_unknown_workloads(self) -> None:
        base = 0x60010000
        trace = make_trace("ForkFest", (lr.ByteRun("a", 0, 16, 1, base),), anchor_us=50_000)
        unknown = make_trace("AshCloud:s0", (lr.ByteRun("b", 0, 16, 1, base + 64),), anchor_us=45_000)

        def manifest(a: int, b: int) -> dict:
            return {
                "schema": 1, "playlist": ["ForkFest", "AshCloud"],
                "regions": {}, "gates": {}, "veneers": {},
                "inputs": {
                    "a": {"address": a, "size": 16, "sha256": "a" * 64, "owners": ["ForkFest"]},
                    "b": {"address": b, "size": 16, "sha256": "b" * 64, "owners": ["AshCloud"]},
                },
            }

        for quarantined in (False, True):
            with self.subTest(quarantined=quarantined):
                ranking = self.replay({
                    "reference": manifest(base, base + 64),
                    "candidates": {
                        "private": manifest(base + 32, base + 64),
                        "moved": manifest(base, base + 96),
                        "shared": manifest(base + 80, base + 64),
                    },
                    "workloads": [
                        {"workload_id": trace.workload_id, "trace": trace.to_dict()},
                        {"workload_id": unknown.workload_id, "trace": unknown.to_dict() if quarantined else None},
                    ],
                    "quarantined_workloads": [unknown.workload_id] if quarantined else [],
                })["ranking"]
                self.assertCountEqual(ranking["held_candidates"], ["moved", "shared"])
                self.assertEqual(ranking["scheduled_measurements"], [unknown.workload_id])

    def test_replay_holds_unknowns_on_moves_without_a_full_audit(self) -> None:
        for reference, moved in (
            ({"a": [0x60010000, 32]}, {"a": [0x60010020, 32]}),
            ({"inputs": {"a": {"address": 0x60010000, "size": 32}}},
             {"inputs": {"a": {"address": 0x60010020, "size": 32}}}),
        ):
            with self.subTest(reference=reference):
                ranking = self.replay({
                    "reference": reference,
                    "candidates": {"moved": moved, "same": reference},
                    "workloads": [{"workload_id": "AshCloud"}],
                })["ranking"]
                self.assertEqual(ranking["held_candidates"], ["moved"])
                self.assertEqual(ranking["scheduled_measurements"], ["AshCloud"])

    def test_replay_requires_frame_or_workload_anchor(self) -> None:
        trace = make_trace("ForkFest", (lr.ByteRun("a", 0, 32, 1, 0x60010000),), anchor_us=None)
        workload = {"workload_id": trace.workload_id, "trace": trace.to_dict()}
        spec = {"reference": {"a": [0x60010000, 32]}, "workloads": [workload]}
        replay_in = self.root / "replay.json"
        replay_out = self.root / "report.json"
        replay_in.write_text(json.dumps(spec), encoding="utf-8")
        with redirect_stderr(io.StringIO()) as stderr:
            self.assertEqual(fl_cli.main([
                "replay", "--input", str(replay_in), "--output", str(replay_out)
            ]), 2)
        self.assertIn("missing frame or slot anchor_us", stderr.getvalue())
        self.assertFalse(replay_out.exists())

        workload["anchor_peak_us"] = 51_000
        self.assertEqual(self.replay(spec)["ranking"]["ranked"][0]["max_u_us"], 51_000)

    def test_replay_uses_objective_for_control_allowance(self) -> None:
        reference = {"a": [0x60010000, 32], "b": [0x60014000, 32], "c": [0x60018020, 32]}
        conflict = {**reference, "c": [0x60018000, 32]}
        runs = tuple(lr.ByteRun(s, 0, 32, 1, reference[s][0]) for s in "abcabc")
        trace = make_trace("ForkFest", runs, anchor_us=45_000)
        spec = {
            "reference": reference,
            "candidates": {"conflict": conflict},
            "workloads": [{"workload_id": trace.workload_id, "trace": trace.to_dict()}],
            "model": {
                "replacement_policy": "lru",
                "policy_measured": True,
                "sequential_refill_cost_us": [1000, 1000],
                "nonsequential_refill_cost_us": [1000, 1000],
                "refill_cost_measured": True,
            },
        }
        for options, rejected in (({}, []), ({"objective": "headroom_value"}, []),
                                  ({"objective": "max_min"}, ["conflict"])):
            with self.subTest(options=options):
                ranking = self.replay({**spec, **options})["ranking"]
                self.assertEqual(ranking["inadmissible_candidates"], rejected)

    def test_replay_rejects_unsupported_trace_and_warmup_inputs(self) -> None:
        replay_in = self.root / "replay.json"
        replay_out = self.root / "report.json"
        for field, value in (
            ("trace_path", "capture.json.gz"),
            ("warmup_runs", [lr.ByteRun("predecessor", 0, 2).to_dict()]),
            ("warmup_path", "predecessor.json.gz"),
            ("is_transition", True),
        ):
            with self.subTest(field=field), redirect_stderr(io.StringIO()) as stderr:
                replay_in.write_text(json.dumps({
                    "reference": {},
                    "workloads": [{"workload_id": "ForkFest", field: value}],
                }), encoding="utf-8")
                self.assertEqual(fl_cli.main([
                    "replay", "--input", str(replay_in), "--output", str(replay_out)
                ]), 2)
                self.assertIn("ForkFest: replay does not support", stderr.getvalue())
                self.assertFalse(replay_out.exists())

    def test_search_rejects_unsupported_budgets(self) -> None:
        spec = self.root / "spec.json"
        spec.write_text(json.dumps({"budgets": {"max_relinks": 2}}), encoding="utf-8")
        with redirect_stderr(io.StringIO()) as stderr:
            self.assertEqual(fl_cli.main([
                "search", "--input", str(spec), "--output-dir", str(self.root / "out"),
            ]), 2)
        self.assertIn("unsupported search budgets: max_relinks", stderr.getvalue())

    def test_search_rejects_baseline_options_without_private_mode(self) -> None:
        sweep = ["--baseline-sweep", str(self.root)]
        digest = ["--baseline-hex", "a" * 64]
        for options in (sweep, digest, sweep + digest):
            with self.subTest(options=options), redirect_stderr(io.StringIO()) as stderr:
                self.assertEqual(fl_cli.main([
                    "search", "--input", str(self.root / "spec.json"),
                    "--output-dir", str(self.root / "out"), *options,
                ]), 2)
                self.assertIn("require --isolate-effect or --measured-private", stderr.getvalue())

    def test_cli_refuses_overwriting_shipping_phantasm_layout_json(self) -> None:
        shipping = TOOLS / "phantasm_layout.json"
        before = shipping.read_bytes()
        dummy_in = self.root / "in.json"
        dummy_in.write_text("{}", encoding="utf-8")
        for command, options in (
            ("replay", ["--output", str(shipping)]),
            ("search", ["--output-dir", str(self.root / "out"), "--recipe-out", str(shipping)]),
        ):
            with self.subTest(command=command), redirect_stderr(io.StringIO()) as stderr:
                self.assertEqual(fl_cli.main([command, "--input", str(dummy_in), *options]), 2)
                self.assertIn("refusing to overwrite shipping baseline recipe", stderr.getvalue())
                self.assertEqual(shipping.read_bytes(), before)

    def test_cli_all_eight_subcommands_end_to_end(self) -> None:
        # 1. `trace`
        code_bytes = _pack_thumb16(0x2005, 0x4770)  # movs r0, #5; bx lr
        manifest = {
            "schema": 1,
            "playlist": ["ForkFest", "AshCloud"],
            "regions": {hl.FLASH_OUTPUT: [0x60010000, 32, hashlib.sha256(code_bytes).hexdigest()]},
            "inputs": {
                "a": {
                    "address": 0x60010000,
                    "size": len(code_bytes),
                    "owners": ["ForkFest"],
                    "sha256": hashlib.sha256(code_bytes).hexdigest(),
                }
            },
            "veneers": {},
            "gates": {},
        }
        trace_spec = self.root / "trace_spec.json"
        trace_out = self.root / "trace_out.json"
        trace_spec.write_text(
            json.dumps({
                "mode": "emulator",
                "segments": {"0x60010000": code_bytes.hex()},
                "manifest": manifest,
                "diagnostic_image_sha256": "1" * 64,
                "workload_id": "w_fork",
                "entry_pc": "0x60010000",
                "frame_numbers": [2],
                "anchor_us_by_frame": {"2": 56_000.0},
                "device_observation": {"source": "teensy40_hardware", "frame_draw_counts": {"2": 2}},
            }),
            encoding="utf-8",
        )
        self.assertEqual(fl_cli.main(["trace", "--input", str(trace_spec), "--output", str(trace_out)]), 0)
        tr_json = json.loads(trace_out.read_text(encoding="utf-8"))
        self.assertTrue(tr_json["device_validated"])

        # 2. `replay`
        replay_spec = self.root / "replay_spec.json"
        replay_out = self.root / "replay_out.json"
        replay_spec.write_text(
            json.dumps({
                "model": {
                    "replacement_policy": "lru",
                    "policy_measured": True,
                    "sequential_refill_cost_us": [5.0, 5.0],
                    "nonsequential_refill_cost_us": [5.0, 5.0],
                    "refill_cost_measured": True,
                },
                "reference": {"a": [0x60010000, 4]},
                "candidates": {"cand_1": {"a": [0x60010020, 4]}},
                "workloads": [{"workload_id": "w_fork", "effect": "ForkFest", "trace": str(trace_out)}],
            }),
            encoding="utf-8",
        )
        self.assertEqual(fl_cli.main(["replay", "--input", str(replay_spec), "--output", str(replay_out)]), 0)
        self.assertEqual(json.loads(replay_out.read_text(encoding="utf-8"))["ranking"]["status"], "ranked")

        # 3. `search`
        hot_trace = make_trace(
            "w_fork",
            tuple(
                r
                for _ in range(30)
                for r in (
                    lr.ByteRun("s1", 0, 32, 1, 0x60010000),
                    lr.ByteRun("g1", 0, 32, 1, 0x60014000),
                    lr.ByteRun("g2", 0, 32, 1, 0x60018000),
                )
            ),
            anchor_us=58_000.0,
        )
        search_spec = self.root / "search_spec.json"
        search_dir = self.root / "search_out"
        search_spec.write_text(
            json.dumps({
                "zones": {
                    "hot": ["s1", "s2", 16_384 - 64, "g1", 16_384 - 32, "g2"],
                    "warm": [],
                    "cold": [],
                },
                "sizes": {"s1": 32, "s2": 32, "g1": 32, "g2": 32},
                "alignments": {"s1": 32, "s2": 32, "g1": 32, "g2": 32},
                "gated": ["g1", "g2"],
                "model": {
                    "replacement_policy": "lru",
                    "policy_measured": True,
                    "sequential_refill_cost_us": [10.0, 10.0],
                    "nonsequential_refill_cost_us": [10.0, 10.0],
                    "refill_cost_measured": True,
                },
                "min_gain_us": 100.0,
                "workloads": [{"workload_id": "w_fork", "effect": "ForkFest", "trace": hot_trace.to_dict()}],
            }),
            encoding="utf-8",
        )
        self.assertEqual(
            fl_cli.main(["search", "--input", str(search_spec), "--output-dir", str(search_dir),
                         "--cpsat-time-limit-s", "0"]),
            0,
        )
        s_rep = json.loads((search_dir / "search_report.json").read_text(encoding="utf-8"))
        self.assertEqual(s_rep["status"], "shortlisted")
        self.assertIs(s_rep["preserve_baseline"], True)
        best = json.loads((search_dir / s_rep["shortlist_files"][0]).read_text())
        self.assertEqual(best["schema"], 2)
        trial = json.loads((search_dir / "trial_record.json").read_text())
        self.assertEqual(len(trial["proposed_intervals"]), sum(map(len, best["zones"].values())))
        self.assertTrue((search_dir / "trial_record.json").is_file())

        # 4. `schedule`
        policy_dict = {
            "policy_id": "pol-cli",
            "workloads": [
                {"workload_id": "w_fork", "effect": "ForkFest", "slot_index": 0, "required_predecessor": "boot"},
                {"workload_id": "w_ash", "effect": "AshCloud", "slot_index": 1, "required_predecessor": "ForkFest"},
            ],
            "allowances_us": [["w_fork", "*", 200], ["w_ash", "*", 200]],
            "target_min_gains_us": {"w_fork": 500},
        }
        sched_spec = self.root / "sched_spec.json"
        sched_out = self.root / "sched_out.json"
        sched_spec.write_text(
            json.dumps({
                "policy": policy_dict,
                "roster": ["ForkFest", "AshCloud"],
                "boards": ["SER-1", "SER-2"],
                "high_risk_workloads": ["w_fork"],
            }),
            encoding="utf-8",
        )
        self.assertEqual(fl_cli.main(["schedule", "--input", str(sched_spec), "--output", str(sched_out)]), 0)
        self.assertGreaterEqual(json.loads(sched_out.read_text(encoding="utf-8"))["count"], 1)

        # 5 & 6. `select` & `compare`
        ctrl_log = self._write_log("ctrl.log", "0" * 64, 56_000, 52_000)
        winner_hex = b"win-hex-bytes"
        winner_sha = hashlib.sha256(winner_hex).hexdigest()
        sel_log = self._write_log("sel_cand.log", winner_sha, 54_000, 52_000)
        ledger_json = self.root / "ledger.json"
        select_spec = self.root / "select_spec.json"
        select_out = self.root / "select_out.json"
        select_spec.write_text(
            json.dumps({
                "policy": policy_dict,
                "roster": ["ForkFest", "AshCloud"],
                "finalists": [{
                    "candidate_id": "cand_1",
                    "hex_sha256": winner_sha,
                    "affected_workloads": ["w_fork"],
                    "predicted_headroom_us": {"w_fork": 6_000.0},
                }],
                "control_logs": {
                    "reference": [str(ctrl_log)],
                    "last_qualified": [str(ctrl_log)],
                    "fixed_baseline": [str(ctrl_log)],
                },
                "candidate_logs_by_workload": {"cand_1:w_fork": [str(sel_log)]},
                "ledger_out": str(ledger_json),
            }),
            encoding="utf-8",
        )
        self.assertEqual(fl_cli.main(["select", "--input", str(select_spec), "--output", str(select_out)]), 0)
        self.assertEqual(json.loads(select_out.read_text(encoding="utf-8"))["winner_id"], "cand_1")

        untargeted = json.loads(select_spec.read_bytes())
        del untargeted["policy"]["target_min_gains_us"]
        select_spec.write_text(json.dumps(untargeted), encoding="utf-8")
        self.assertEqual(fl_cli.main(["select", "--input", str(select_spec), "--output", str(select_out)]), 0)
        refused = json.loads(select_out.read_bytes())
        self.assertIsNone(refused["winner_id"])
        self.assertEqual(refused["policy_issues"], ["missing predeclared target_min_gains_us"])
        self.assertEqual(refused["quarantined_workloads"], [])

        cmp_spec = self.root / "cmp_spec.json"
        cmp_out = self.root / "cmp_out.json"
        cmp_spec.write_text(
            json.dumps({
                "policy": policy_dict,
                "roster": ["ForkFest", "AshCloud"],
                "candidate_logs": [{"path": str(sel_log), "run_order": 1}],
                "control_logs": {
                    "reference": [{"path": str(ctrl_log), "run_order": 2}],
                    "last_qualified": [{"path": str(ctrl_log), "run_order": 2}],
                    "fixed_baseline": [{"path": str(ctrl_log), "run_order": 2}],
                },
            }),
            encoding="utf-8",
        )
        self.assertEqual(
            fl_cli.main(["compare", "--input", str(cmp_spec), "--output", str(cmp_out), "--strict"]),
            0,
        )

        # Recommendation uses sweep logs outside the selection ledger.
        ev_dir = self.root / "fresh_sweep"
        build_meta = {"commit": "a" * 40, "key": "win"}
        write_sweep_dir(
            ev_dir,
            build_meta,
            (53_500, 51_800),
            {"hex": winner_hex, "elf": b"win-elf", "map": b"win-map"},
            serial_prefix="SER-A",
            first_build_us=55,
            next_build_us=35,
        )
        fresh_cand_log = self._write_log("fresh_cand.log", build_meta["hex_sha256"], 53_500, 51_800)
        pol_obj = fl_cli._parse_policy(policy_dict)
        rec_spec = self.root / "rec_spec.json"
        rec_out = self.root / "rec_out.json"
        rec_spec.write_text(
            json.dumps({
                "roster": ["ForkFest", "AshCloud"],
                "challenge": {
                    "winner_hex_sha256": build_meta["hex_sha256"],
                    "winner_recipe": {"schema": 1, "inputs": {}, "intervals": []},
                    "source_tree": "e" * 40,
                    "source_commit": "a" * 40,
                    "baseline_hex_sha256": "0" * 64,
                    "policy_sha256": pol_obj.policy_digest(),
                },
                "build_meta": build_meta,
                "evidence_dir": str(ev_dir),
                "ledger_file": str(ledger_json),
                "current_source_tree": "e" * 40,
                "current_source_commit": "a" * 40,
                "current_baseline_hex_sha256": "0" * 64,
                "regression": {
                    "policy": policy_dict,
                    "candidate_logs": [{"path": str(fresh_cand_log), "run_order": 1}],
                    "control_logs": {
                        "reference": [{"path": str(ctrl_log), "run_order": 2}],
                        "last_qualified": [{"path": str(ctrl_log), "run_order": 2}],
                        "fixed_baseline": [{"path": str(ctrl_log), "run_order": 2}],
                    },
                },
            }),
            encoding="utf-8",
        )
        recommend = ["recommend", "--input", str(rec_spec), "--output", str(rec_out), "--strict"]
        self.assertEqual(fl_cli.main(recommend), 0)
        self.assertTrue(json.loads(rec_out.read_text(encoding="utf-8"))["recommend"])

        challenge_spec = json.loads(rec_spec.read_text(encoding="utf-8"))
        challenge_spec["challenge"]["required_segments"] = [0, 1]
        seg_log = self._write_log("segment1.log", winner_sha, 53_500, 51_800, segment=1)
        challenge_spec["segment_logs"] = {"1": [str(seg_log)]}
        rec_spec.write_text(json.dumps(challenge_spec), encoding="utf-8")
        self.assertEqual(fl_cli.main(recommend), 0)
        self.assertEqual(json.loads(rec_out.read_text(encoding="utf-8"))["verified_segments"], [0, 1])

        challenge_spec["regression"]["candidate_logs"] = [str(sel_log)]
        rec_spec.write_text(json.dumps(challenge_spec), encoding="utf-8")
        with redirect_stderr(io.StringIO()) as stderr:
            self.assertEqual(fl_cli.main(recommend), 2)
        self.assertIn("reused or copied tuning/prior capture", stderr.getvalue())

        # 8. `falsify`
        fals_spec = self.root / "fals_spec.json"
        fals_out = self.root / "fals_out.json"
        fals_spec.write_text(
            json.dumps({
                "shortlist_size": 1,
                "strategies": ["temporal", "planner"],
                "cases": [{
                    "case_id": "c1",
                    "family": "fam_holdout",
                    "held_out": True,
                    "layouts": [
                        {
                            "layout_id": "l_good",
                            "worst_peak_us": 54_000.0,
                            "predicted_peak_us": 54_200.0,
                            "safe_gain": True,
                            "independently_qualified": True,
                            "device_minutes": 1.0,
                        },
                        {
                            "layout_id": "l_bad",
                            "worst_peak_us": 60_500.0,
                            "predicted_peak_us": 58_000.0,
                            "allowance_violated": True,
                            "device_minutes": 1.0,
                        },
                    ],
                    "strategy_rankings": {"temporal": ["l_good", "l_bad"], "planner": ["l_bad", "l_good"]},
                }],
            }),
            encoding="utf-8",
        )
        self.assertEqual(fl_cli.main(["falsify", "--input", str(fals_spec), "--output", str(fals_out)]), 0)
        self.assertEqual(json.loads(fals_out.read_text(encoding="utf-8"))["verdict"], "advance")

    def _compact_trace_fixture(self) -> tuple[lr.TraceRecord, Path, Path]:
        runs = tuple(
            r
            for _ in range(30)
            for r in (
                lr.ByteRun("s1", 0, 32, 1, 0x60010000),
                lr.ByteRun("itcm:helper", 0, 4, 2, 0x10),
                lr.ByteRun("g1", 0, 32, 1, 0x60014000),
                lr.ByteRun("g2", 0, 32, 1, 0x60018000),
            )
        )
        trace = make_trace("w_fork", runs, anchor_us=58_000.0)
        trace_file = self.root / "w_fork.json.gz"
        at.write_trace_json(trace_file, trace.to_dict())
        return trace, trace_file, self.root / "compact_cache"

    def test_compact_trace_replay_matches_reference(self) -> None:
        trace, trace_file, cache_dir = self._compact_trace_fixture()
        cmeta = ls._ensure_compact_trace(trace_file, cache_dir)
        self.assertEqual(cmeta.workload_id, "w_fork")
        self.assertEqual(len(cmeta.windows), 1)
        runs_arr = ls._load_compact_window_runs(cmeta, cmeta.windows[0])

        pl_ref = {
            "s1": (0x60010000, 32),
            "s2": (0x60010020, 32),
            "g1": (0x60014000, 32),
            "g2": (0x60018000, 32),
        }
        pl_new = {
            "s1": (0x60010020, 32),
            "s2": (0x60010000, 32),
            "g1": (0x60014000, 32),
            "g2": (0x60018000, 32),
        }
        ref_lm = lm.full_replay_two_way(trace.windows[0].runs, pl_ref, policy="round_robin")
        ref_cmp, crossings, distance = ls._full_replay_compact_two_way(
            runs_arr, cmeta.selectors, pl_ref, policy="round_robin"
        )
        self.assertEqual(ref_cmp.refills, ref_lm.refills)
        self.assertEqual(ref_cmp.sequential_refills, ref_lm.sequential_refills)
        self.assertEqual(ref_cmp.nonsequential_refills, ref_lm.nonsequential_refills)
        self.assertEqual(ref_cmp.refills_by_set, ref_lm.refills_by_set)

        inc_lm = lm.incremental_replay_two_way(
            ref_lm, trace.windows[0].runs, pl_new, changed_selectors={"s1", "s2"}
        )
        inc_cmp, _, _ = ls._incremental_replay_compact_two_way(
            ref_cmp, runs_arr, cmeta.selectors, pl_new, changed_selectors={"s1", "s2"}
        )
        self.assertEqual(inc_cmp.refills, inc_lm.refills)
        self.assertEqual(inc_cmp.sequential_refills, inc_lm.sequential_refills)
        self.assertEqual(inc_cmp.refill_events_by_set, inc_lm.refill_events_by_set)
        with self.assertRaisesRegex(KeyError, "g1"):
            ls._bucket_compact_runs(runs_arr, cmeta.selectors, {k: v for k, v in pl_new.items() if k != "g1"})
        window = cmeta.windows[0]
        inputs = ("w_fork", str(cmeta.runs_bin_path), ((window.frame, window.byte_offset, window.n_runs),),
                  cmeta.selectors, {window.frame: ref_cmp})
        unchanged = (*inputs, pl_ref, frozenset(), True, False)
        replay = ls._score_compact_wl_worker((*unchanged, False))
        self.assertEqual(replay[3:5], (crossings, distance))
        self.assertEqual(ls._score_compact_wl_worker((*unchanged, True)), replay)
        args = (*inputs, pl_new, frozenset({"s1"}), True, False)
        before = ls._window_index.cache_info()
        full = ls._score_compact_wl_worker((*args, False))
        self.assertEqual(ls._score_compact_wl_worker((*args, True)), full)
        self.assertEqual(ls._score_compact_wl_worker((*args, True)), full)
        self.assertGreater(ls._window_index.cache_info().hits, before.hits)
        self.assertEqual(inc_cmp.nonsequential_refills, inc_lm.nonsequential_refills)
        self.assertEqual(inc_cmp.refills_by_set, inc_lm.refills_by_set)

    def test_compact_search_checkpoints_resume(self) -> None:
        trace, trace_file, cache_dir = self._compact_trace_fixture()
        runs = trace.windows[0].runs
        ref_state = ls.build_reference_zones(
            zones={
                "hot": ["s1", "s2", 16_384 - 64, "g1", 16_384 - 32, "g2"],
                "warm": [],
                "cold": [],
            },
            sizes={"s1": 32, "s2": 32, "g1": 32, "g2": 32},
            alignments={"s1": 32, "s2": 32, "g1": 32, "g2": 32},
            gated=["g1", "g2"],
        )
        model = lr.ModelRecord("round_robin", True, (10.0, 10.0), (10.0, 10.0), True)
        wl_lazy = ls.SearchWorkload("w_fork", "ForkFest", trace=None, trace_path=trace_file)
        cp_path = self.root / "search_cp.json"

        res1 = ls.run_seeded_local_search(
            ref_state,
            [wl_lazy],
            model=model,
            min_gain_us=100.0,
            seeds=(1,),
            budgets=ls.SearchBudgets(max_candidates=1, max_steps_per_seed=2),
            objective="headroom_value",
            checkpoint_path=cp_path,
            trace_cache_dir=cache_dir,
        )
        self.assertTrue(cp_path.is_file())
        cp_data = json.loads(cp_path.read_text(encoding="utf-8"))
        self.assertEqual(len(cp_data["candidates"]), len(res1.evaluated_candidates))
        for candidate, entry in zip(res1.evaluated_candidates, cp_data["candidates"], strict=True):
            self.assertEqual(candidate.frame_replays, {})
            self.assertEqual(ls._candidate_from_checkpoint(entry, candidate.resolved), candidate)

        res2 = ls.run_seeded_local_search(
            ref_state,
            [wl_lazy],
            model=model,
            min_gain_us=100.0,
            seeds=(1,),
            budgets=ls.SearchBudgets(max_candidates=2, max_steps_per_seed=4),
            objective="headroom_value",
            checkpoint_path=cp_path,
            trace_cache_dir=cache_dir,
        )
        self.assertGreaterEqual(len(res2.evaluated_candidates), len(res1.evaluated_candidates))
        self.assertEqual(res2.status, "shortlisted")

        global_options = dict(
            model=model, solver="cpsat", cpsat_time_limit_s=0, min_gain_us=100.0,
            checkpoint_path=cp_path, trace_cache_dir=cache_dir, objective="headroom_value",
        )
        first = ls.run_seeded_local_search(ref_state, [wl_lazy], **global_options)
        self.assertTrue(first.shortlist)
        log = io.StringIO()
        resumed = ls.run_seeded_local_search(ref_state, [wl_lazy], progress_stream=log, **global_options)
        self.assertIn("resuming exact replay", log.getvalue())
        self.assertEqual(first.ranking, resumed.ranking)
        events = self.root / "candidates.jsonl"
        predecessor = replace(trace, windows=(
            replace(trace.windows[0], runs=(runs[0],)),
        ))
        predecessor_path = self.root / "predecessor.json.gz"
        at.write_trace_json(predecessor_path, predecessor.to_dict())
        warm = replace(
            wl_lazy, warmup_path=predecessor_path, warmup_frame=predecessor.windows[0].frame,
            is_transition=True,
        )
        experiment = dict(global_options, candidate_log_path=events, indexed_replay=True,
                          search_variant="population", coverage_revision="warm", minimum_margin_us=25)
        result = ls.run_seeded_local_search(ref_state, [warm], **experiment)
        self.assertFalse((predecessor_path.parent / ".compact_traces").exists())
        trial = lr.TrialRecord.from_dict(result.trial_record.to_dict())
        self.assertEqual(trial.coverage_revision, "warm")
        self.assertEqual(trial.candidate_log, str(events))
        self.assertTrue(result.shortlist)
        self.assertEqual(trial.static_checks["verified_windows"], len(result.shortlist))
        ls.run_seeded_local_search(ref_state, [warm], **experiment)
        rows = [json.loads(line) for line in events.read_text().splitlines()]
        completed = [row["proposal_id"] for row in rows if row["event"] == "complete"]
        self.assertEqual(len(completed), len(set(completed)))
        self.assertEqual(rows[-1]["proposal_ids"], [item.candidate_id for item in result.shortlist])
        exact_events = self.root / "exact.jsonl"
        exact = dict(experiment, search_variant="population-exact", candidate_log_path=exact_events,
                     checkpoint_path=self.root / "exact.json",
                     elite_recipes=[result.shortlist[0].resolved.recipe])
        refined = ls.run_seeded_local_search(ref_state, [warm], **exact)
        self.assertTrue(refined.shortlist)
        self.assertEqual(refined.ranking, ls.run_seeded_local_search(ref_state, [warm], **exact).ranking)
        records = [json.loads(line) for line in exact_events.read_text().splitlines()]
        self.assertTrue(any(r.get("operator") == "exact-start" for r in records))
        self.assertTrue(any(r["event"] == "exact_private" for r in records))
        experiment["minimum_margin_us"] = 10_000
        blocked = ls.run_seeded_local_search(ref_state, [warm], **experiment)
        self.assertFalse(blocked.shortlist)
        self.assertTrue(blocked.trial_record.static_checks["frontier"]["empty_tested_pool"])
        last = next(row for row in map(json.loads, reversed(events.read_text().splitlines()))
                    if row["event"] == "complete")
        self.assertFalse(last["exact"]["admissible"])
        events.unlink()
        ls.run_seeded_local_search(ref_state, [warm], **experiment)
        self.assertIn('"event":"complete"', events.read_text())
        for stage in ("trg", "search"):
            log = io.StringIO()
            ls.run_seeded_local_search(
                ref_state, [wl_lazy], progress_stream=log, **global_options,
                cache=lc.StageCache(self.root / "cache", bypass=(stage,)),
            )
            self.assertNotIn("resumed", log.getvalue())
            self.assertIn("polishing", log.getvalue())

    def test_move_quotas_allow_distant_swaps_and_conflict_coloring(self) -> None:
        # 12 sections in hot + 4 in warm: Move 1 alone could generate >16 local swaps,
        # so reserved quotas must still emit distant cross-zone swaps into free sets.
        hot_names = [f"h{i}" for i in range(12)]
        warm_names = [f"w{i}" for i in range(4)]
        all_names = hot_names + warm_names
        ref_state = ls.build_reference_zones(
            zones={"hot": hot_names, "warm": warm_names, "cold": []},
            sizes={name: 32 for name in all_names},
            alignments={name: 32 for name in all_names},
            gated=[],
        )
        h0_key = ref_state.key_by_selector["h0"]
        h0_set = (ref_state.reference_placement["h0"][0] >> 5) & 511
        w3_set = (ref_state.reference_placement["w3"][0] >> 5) & 511
        props = ls.propose_neighbor_moves(
            ref_state,
            {},
            focus_keys=frozenset({h0_key}),
            rng=random.Random(7),
            max_proposals=16,
            conflicting_sets=frozenset({h0_set}),
            free_sets=frozenset({w3_set}),
        )
        self.assertGreater(len(props), 4)
        # At least one proposal must be a 2-slot distant swap touching warm.
        has_cross_zone = any(
            len(p) == 2 and any(slot[0] == "warm" for slot in p)
            for p in props
        )
        self.assertTrue(has_cross_zone, "expected Move 2 distant cross-zone swap under quotas")

    def test_cold_swap_prefers_a_free_cache_set(self) -> None:
        names = ("hot_section", "cold_conflict", "cold_free")
        ref = ls.build_reference_zones(
            {"hot": names[:1], "cold": names[1:]},
            sizes=dict.fromkeys(names, 32),
            alignments=dict.fromkeys(names, 32),
        )
        focus = ref.key_by_selector["hot_section"]
        conflict = (ref.reference_placement["cold_conflict"][0] >> 5) % lm.CACHE_SETS
        free = (ref.reference_placement["cold_free"][0] >> 5) % lm.CACHE_SETS
        proposals = ls.propose_neighbor_moves(
            ref, {}, focus_keys=frozenset({focus}), rng=random.Random(1),
            conflicting_sets=frozenset({conflict}), free_sets=frozenset({free}),
        )
        self.assertEqual(proposals[0][("cold", 1, 2)][0], (focus,))
        self.assertEqual(proposals[1][("cold", 0, 1)][0], (focus,))

    def test_allow_gated_unlocks_gated_moves_while_enforcing_two_lines_per_set(self) -> None:
        # g3 can move to s_ok in set 2. At s_bad in set 0 it would join g1 and g2.
        ref_state = ls.build_reference_zones(
            zones={
                "hot": ["g1", 16_384 - 32, "g2", "g3", "s_ok", 16_384 - 96, "s_bad"],
                "warm": [],
                "cold": [],
            },
            sizes={"g1": 32, "g2": 32, "g3": 32, "s_ok": 32, "s_bad": 32},
            alignments={"g1": 32, "g2": 32, "g3": 32, "s_ok": 32, "s_bad": 32},
            owners={"g1": {"EffectA"}, "g2": {"EffectA"}, "g3": {"EffectA"}},
            gated=["g1", "g2", "g3"],
        )
        g3_key = ref_state.key_by_selector["g3"]
        s_ok_key = ref_state.key_by_selector["s_ok"]
        s_bad_key = ref_state.key_by_selector["s_bad"]
        g3_idx = ref_state.zones["hot"].index(g3_key)
        s_ok_idx = ref_state.zones["hot"].index(s_ok_key)
        s_bad_idx = ref_state.zones["hot"].index(s_bad_key)

        # Safe swap: g3 <-> s_ok (EffectA stays <= 2 lines/set).
        safe_recipe = ls.build_recipe_from_intervals(
            ref_state,
            {
                ("hot", g3_idx, g3_idx + 1): ((s_ok_key,), "previous_end"),
                ("hot", s_ok_idx, s_ok_idx + 1): ((g3_key,), "previous_end"),
            },
        )
        self.assertTrue(safe_recipe.get("allow_gated"))
        resolved = ls.resolve_recipe_against_reference(ref_state, safe_recipe)
        self.assertIn("g3", resolved.changed_selectors)

        # Without allow_gated, hot_layout.recipe_inputs still rejects moving g3.
        no_gate_recipe = {k: v for k, v in safe_recipe.items() if k != "allow_gated"}
        with self.assertRaises(hl.RecipeDrift):
            ls.resolve_recipe_against_reference(ref_state, no_gate_recipe)

        # Unsafe swap: g3 <-> s_bad puts g1, g2, g3 all on set 0 (3 > 2 lines/set) -> LayoutError.
        bad_recipe = ls.build_recipe_from_intervals(
            ref_state,
            {
                ("hot", g3_idx, g3_idx + 1): ((s_bad_key,), "previous_end"),
                ("hot", s_bad_idx, s_bad_idx + 1): ((g3_key,), "previous_end"),
            },
        )
        with self.assertRaises(hl.LayoutError):
            ls.resolve_recipe_against_reference(ref_state, bad_recipe)

    def test_warm_start_from_pruned_checkpoint_reconstructs_intervals_and_avoids_id_collision(
        self,
    ) -> None:
        ref_state = ls.build_reference_zones(
            zones={
                "hot": ["s1", "s2", "s3", 16_384 - 96, "g1", 16_384 - 32, "g2"],
                "warm": [],
                "cold": [],
            },
            sizes={"s1": 32, "s2": 32, "s3": 32, "g1": 32, "g2": 32},
            alignments={"s1": 32, "s2": 32, "s3": 32, "g1": 32, "g2": 32},
            gated=["g1", "g2"],
        )
        s1_k = ref_state.key_by_selector["s1"]
        s2_k = ref_state.key_by_selector["s2"]
        act = {("hot", 0, 2): ((s2_k, s1_k), "previous_end")}
        rec = ls.build_recipe_from_intervals(ref_state, act)
        reconstructed = ls._active_intervals_from_recipe(ref_state, rec)
        self.assertEqual(reconstructed, act)

        runs = tuple(
            r
            for _ in range(30)
            for r in (
                lr.ByteRun("s1", 0, 32, 1, 0x60010000),
                lr.ByteRun("g1", 0, 32, 1, 0x60014000),
                lr.ByteRun("g2", 0, 32, 1, 0x60018000),
            )
        )
        trace = make_trace("w_fork", runs, anchor_us=58_000.0)
        model = lr.ModelRecord("round_robin", True, (10.0, 10.0), (10.0, 10.0), True)
        wl = ls.SearchWorkload("w_fork", "ForkFest", trace=trace)
        cp_path = self.root / "pruned_cp.json"
        journal_path = self.root / "pruned_cp.jsonl"

        ls.run_seeded_local_search(
            ref_state,
            [wl],
            model=model,
            min_gain_us=100.0,
            seeds=(1,),
            budgets=ls.SearchBudgets(max_candidates=2, max_steps_per_seed=2),
            objective="headroom_value",
            checkpoint_path=cp_path,
            candidate_log_path=journal_path,
        )
        cp_raw = json.loads(cp_path.read_text(encoding="utf-8"))
        cp_raw["candidates"] = cp_raw["candidates"][-1:]
        self.assertEqual(cp_raw["candidates"][0]["candidate_id"], "cand_s1_002")
        cp_path.write_text(json.dumps(cp_raw), encoding="utf-8")

        start = telemetry.read_events(journal_path)[0]
        journal = telemetry.CandidateLog(
            journal_path, start["search_key"], start["seed"], start["coverage_revision"],
            objective=start["objective"],
        )
        journal.propose("cand_s1_003", "cand_s1_002", "local", ("unfinished-recipe",))

        log_buf = io.StringIO()
        res = ls.run_seeded_local_search(
            ref_state,
            [wl],
            model=model,
            min_gain_us=100.0,
            seeds=(1, 2),
            budgets=ls.SearchBudgets(max_candidates=4, max_steps_per_seed=4),
            objective="headroom_value",
            checkpoint_path=cp_path,
            candidate_log_path=journal_path,
            progress_stream=log_buf,
        )
        self.assertIn("warm-starting from cand_s1_002", log_buf.getvalue())
        ids = [c.candidate_id for c in res.evaluated_candidates]
        self.assertEqual(len(ids), len(set(ids)))
        self.assertGreater(len(ids), len(cp_raw["candidates"]))
        self.assertNotIn("cand_s1_003", ids)


if __name__ == "__main__":
    unittest.main()
