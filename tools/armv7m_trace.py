# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Shipping-object ARMv7E-M Thumb trace harness, DebugMonitor importer and validator."""

from __future__ import annotations

import bisect
from collections import Counter
from collections.abc import Callable, Iterable, Mapping, Sequence
import csv
from dataclasses import dataclass, field
import gzip
import hashlib
import json
from pathlib import Path
import re
import struct
import time
from typing import Any

from elf32 import SHT_PROGBITS, read_sections
from layout_model import DataAccessSummary
import layout_records as lr
from teensy_memory import region_for_address

MASK32 = 0xFFFFFFFF
SENTINEL_LR = 0xFFFFFFFE
DWT_CYCCNT_ADDR = 0xE0001004
DEMCR_ADDR = 0xE000EDFC
NON_DEVICE_OBSERVATION_SOURCES = frozenset({
    "simulator",
    "emulator",
    "armv7em_emulator",
    "self_check",
    "simulator_self_check",
})


class TraceCaptureError(RuntimeError):
    """Raised when shipping instruction bytes cannot be decoded, mapped or stepped."""


class TraceValidationError(ValueError):
    """Raised when an ordered trace diverges from device control-flow or render output."""

    def __init__(self, message: str, *, divergent_windows: Sequence[int] = ()) -> None:
        super().__init__(message)
        self.divergent_windows = tuple(int(f) for f in divergent_windows)


@dataclass(frozen=True)
class MappedRange:
    """Contiguous runtime address range mapped to one manifest selector."""

    start: int
    end: int
    selector: str
    sha256: str | None = None


class SelectorAddressMap:
    """Binary-searchable VMA-to-selector mapper derived from a layout audit manifest."""

    def __init__(self, ranges: Sequence[MappedRange]) -> None:
        ordered = sorted(ranges, key=lambda item: (item.start, item.end))
        for idx, item in enumerate(ordered):
            if item.end <= item.start:
                raise ValueError(f"non-positive range for {item.selector!r}")
            if idx > 0 and item.start < ordered[idx - 1].end:
                prev = ordered[idx - 1]
                raise ValueError(
                    f"overlapping mapped ranges: {prev.selector!r} and {item.selector!r}"
                )
        self._ranges = tuple(ordered)
        self._starts = tuple(item.start for item in self._ranges)

    @property
    def ranges(self) -> tuple[MappedRange, ...]:
        return self._ranges

    @classmethod
    def from_manifest(
        cls,
        manifest: Mapping[str, Any],
        *,
        itcm_ranges: Mapping[str, tuple[int, int]] | None = None,
    ) -> SelectorAddressMap:
        if manifest.get("schema", 1) != 1:
            raise ValueError(f"unsupported manifest schema: {manifest.get('schema')!r}")
        ranges: list[MappedRange] = []
        for selector, entry in manifest.get("inputs", {}).items():
            addr = int(entry["address"])
            size = int(entry["size"])
            ranges.append(
                MappedRange(
                    start=addr,
                    end=addr + size,
                    selector=str(selector),
                    sha256=entry.get("sha256"),
                )
            )
        for name, entry in manifest.get("veneers", {}).items():
            addr = int(entry["address"])
            size = int(entry["size"])
            sel = str(name) if str(name).startswith("veneer:") else f"veneer:{name}"
            ranges.append(
                MappedRange(
                    start=addr,
                    end=addr + size,
                    selector=sel,
                    sha256=entry.get("sha256"),
                )
            )
        if itcm_ranges:
            for name, (addr, size) in itcm_ranges.items():
                sel = str(name) if str(name).startswith("itcm:") else f"itcm:{name}"
                ranges.append(MappedRange(start=int(addr), end=int(addr) + int(size), selector=sel))
        elif lr.ITCM_REGION in manifest.get("regions", {}):
            itcm_addr, itcm_size, itcm_sha = manifest["regions"][lr.ITCM_REGION]
            if int(itcm_size) > 0:
                ranges.append(
                    MappedRange(
                        start=int(itcm_addr),
                        end=int(itcm_addr) + int(itcm_size),
                        selector=f"itcm:{lr.ITCM_REGION}",
                        sha256=str(itcm_sha) if itcm_sha else None,
                    )
                )
        return cls(ranges)

    def resolve(self, address: int, size: int) -> tuple[str, int]:
        """Map `[address, address + size)` to `(selector, relative_offset)`."""
        idx = bisect.bisect_right(self._starts, address) - 1
        if idx < 0:
            raise TraceCaptureError(f"unmapped instruction address 0x{address:08x}")
        entry = self._ranges[idx]
        if address < entry.start or address + size > entry.end:
            raise TraceCaptureError(
                f"instruction [0x{address:08x}, 0x{address + size:08x}) crosses outside "
                f"{entry.selector!r} [0x{entry.start:08x}, 0x{entry.end:08x})"
            )
        return entry.selector, address - entry.start

    def verify_memory_digests(self, memory: MemoryHarness) -> None:
        """Verify shipping bytes in `memory` match every manifest SHA-256."""
        for entry in self._ranges:
            if not entry.sha256:
                continue
            blob = memory.read_bytes(entry.start, entry.end - entry.start, track_data=False)
            digest = hashlib.sha256(blob).hexdigest()
            if digest != entry.sha256:
                raise TraceCaptureError(
                    f"shipping byte sha256 mismatch for {entry.selector!r}: "
                    f"{digest} != {entry.sha256}"
                )


class MemoryHarness:
    """Deterministic memory and MMIO backing store for shipping ARMv7E-M objects."""

    def __init__(
        self,
        segments: Mapping[int, bytes | bytearray] | None = None,
        *,
        writable_ranges: Sequence[tuple[int, int]] = (
            (0x20000000, 0x20080000),
            (0x20200000, 0x20280000),
        ),
        mmio_reads: Mapping[int, Callable[[int, int], int]] | None = None,
        mmio_writes: Mapping[int, Callable[[int, int, int], None]] | None = None,
    ) -> None:
        self._pages: dict[int, bytearray] = {}
        self._mapped_spans: list[tuple[int, int]] = []
        self._writable_ranges = tuple((int(lo), int(hi)) for lo, hi in writable_ranges)
        self._mmio_reads: dict[int, Callable[[int, int], int]] = dict(mmio_reads or {})
        self._mmio_writes: dict[int, Callable[[int, int, int], None]] = dict(mmio_writes or {})
        self.cycle_counter = 0
        self.demcr = 0
        self.dtcm_bytes = 0
        self.ocram_bytes = 0
        self.flash_rodata_bytes = 0
        self.dma_stall_events = 0

        self._mmio_reads.setdefault(DWT_CYCCNT_ADDR, lambda _a, _w: self.cycle_counter & MASK32)
        self._mmio_reads.setdefault(DEMCR_ADDR, lambda _a, _w: self.demcr & MASK32)
        self._mmio_writes.setdefault(
            DWT_CYCCNT_ADDR,
            lambda _a, _w, val: setattr(self, "cycle_counter", val & MASK32),
        )
        self._mmio_writes.setdefault(
            DEMCR_ADDR,
            lambda _a, _w, val: setattr(self, "demcr", val & MASK32),
        )

        if segments:
            for base, payload in segments.items():
                self.load_segment(int(base), bytes(payload))

    @classmethod
    def from_elf(
        cls,
        elf_or_bytes: bytes | Path,
        *,
        writable_ranges: Sequence[tuple[int, int]] = (
            (0x20000000, 0x20080000),
            (0x20200000, 0x20280000),
        ),
    ) -> MemoryHarness:
        blob = elf_or_bytes.read_bytes() if isinstance(elf_or_bytes, Path) else bytes(elf_or_bytes)
        read_sections(blob)
        segments = {address: data for _, address, data in _read_alloc_progbits(blob)}
        return cls(segments, writable_ranges=writable_ranges)

    def load_segment(self, address: int, data: bytes) -> None:
        if address < 0:
            raise ValueError("negative segment address")
        if not data:
            return
        self._mapped_spans.append((address, address + len(data)))
        pos = 0
        total = len(data)
        while pos < total:
            cur = address + pos
            page_id = cur >> 12
            page_off = cur & 0xFFF
            chunk = min(total - pos, 0x1000 - page_off)
            page = self._pages.setdefault(page_id, bytearray(0x1000))
            page[page_off : page_off + chunk] = data[pos : pos + chunk]
            pos += chunk

    def _is_writable(self, address: int, size: int) -> bool:
        end = address + size
        return any(lo <= address and end <= hi for lo, hi in self._writable_ranges)

    def _is_readable(self, address: int, size: int) -> bool:
        if self._is_writable(address, size):
            return True
        end = address + size
        return any(lo <= address and end <= hi for lo, hi in self._mapped_spans)

    def _account_data_access(self, address: int, size: int) -> None:
        region = region_for_address(address)
        if region == "DTCM":
            self.dtcm_bytes += size
        elif region == "OCRAM":
            self.ocram_bytes += size
        elif region == "FLASH":
            self.flash_rodata_bytes += size

    def data_summary(self) -> DataAccessSummary:
        return DataAccessSummary(
            dtcm_bytes=self.dtcm_bytes,
            ocram_bytes=self.ocram_bytes,
            flash_rodata_bytes=self.flash_rodata_bytes,
            dma_stall_events=self.dma_stall_events,
        )

    def reset_data_counters(self) -> None:
        self.dtcm_bytes = 0
        self.ocram_bytes = 0
        self.flash_rodata_bytes = 0
        self.dma_stall_events = 0

    def read_bytes(self, address: int, size: int, *, track_data: bool = True) -> bytes:
        if size <= 0:
            raise ValueError("read size must be positive")
        if address in self._mmio_reads and size in (1, 2, 4):
            val = self._mmio_reads[address](address, size)
            return int(val & ((1 << (8 * size)) - 1)).to_bytes(size, "little")
        if not self._is_readable(address, size):
            # Allow multi-span contiguous reads across adjacent sections.
            for off in range(size):
                if not self._is_readable(address + off, 1):
                    raise TraceCaptureError(f"unmapped memory read at 0x{address + off:08x}")
        if track_data:
            self._account_data_access(address, size)
        out = bytearray(size)
        pos = 0
        while pos < size:
            cur = address + pos
            page = self._pages.get(cur >> 12)
            page_off = cur & 0xFFF
            chunk = min(size - pos, 0x1000 - page_off)
            if page is not None:
                out[pos : pos + chunk] = page[page_off : page_off + chunk]
            pos += chunk
        return bytes(out)

    def write_bytes(self, address: int, payload: bytes) -> None:
        size = len(payload)
        if size <= 0:
            return
        if address in self._mmio_writes and size in (1, 2, 4):
            val = int.from_bytes(payload, "little")
            self._mmio_writes[address](address, size, val)
            return
        if not self._is_writable(address, size):
            raise TraceCaptureError(f"write to non-writable address 0x{address:08x} ({size} B)")
        self._account_data_access(address, size)
        pos = 0
        while pos < size:
            cur = address + pos
            page = self._pages.setdefault(cur >> 12, bytearray(0x1000))
            page_off = cur & 0xFFF
            chunk = min(size - pos, 0x1000 - page_off)
            page[page_off : page_off + chunk] = payload[pos : pos + chunk]
            pos += chunk

    def read_u8(self, address: int, *, track_data: bool = True) -> int:
        return self.read_bytes(address, 1, track_data=track_data)[0]

    def read_u16(self, address: int, *, track_data: bool = True) -> int:
        return int.from_bytes(self.read_bytes(address, 2, track_data=track_data), "little")

    def read_u32(self, address: int, *, track_data: bool = True) -> int:
        return int.from_bytes(self.read_bytes(address, 4, track_data=track_data), "little")

    def write_u8(self, address: int, value: int) -> None:
        self.write_bytes(address, bytes((value & 0xFF,)))

    def write_u16(self, address: int, value: int) -> None:
        self.write_bytes(address, int(value & 0xFFFF).to_bytes(2, "little"))

    def write_u32(self, address: int, value: int) -> None:
        self.write_bytes(address, int(value & MASK32).to_bytes(4, "little"))

    def render_hash(self, address: int, length: int) -> str:
        """SHA-256 digest of a render output buffer in emulated RAM."""
        return hashlib.sha256(self.read_bytes(address, length, track_data=False)).hexdigest()


def _sign_extend(value: int, bits: int) -> int:
    sign_bit = 1 << (bits - 1)
    return (value ^ sign_bit) - sign_bit


def _add_with_carry(a: int, b: int, carry_in: int) -> tuple[int, int, int, int, int]:
    ua = a & MASK32
    ub = b & MASK32
    cin = 1 if carry_in else 0
    unsigned_sum = ua + ub + cin
    result = unsigned_sum & MASK32
    carry_out = 1 if unsigned_sum > MASK32 else 0
    sa = ua - 0x100000000 if (ua & 0x80000000) else ua
    sb = ub - 0x100000000 if (ub & 0x80000000) else ub
    sr = result - 0x100000000 if (result & 0x80000000) else result
    overflow = 1 if (sa + sb + cin) != sr else 0
    neg = (result >> 31) & 1
    zero = 1 if result == 0 else 0
    return result, neg, zero, carry_out, overflow


def _shift_c(value: int, shift_type: int, amount: int, carry_in: int) -> tuple[int, int]:
    val = value & MASK32
    if amount == 0:
        return val, carry_in
    if shift_type == 0:  # LSL
        if amount < 32:
            return (val << amount) & MASK32, (val >> (32 - amount)) & 1
        if amount == 32:
            return 0, val & 1
        return 0, 0
    if shift_type == 1:  # LSR
        if amount < 32:
            return val >> amount, (val >> (amount - 1)) & 1
        if amount == 32:
            return 0, (val >> 31) & 1
        return 0, 0
    if shift_type == 2:  # ASR
        sign = (val >> 31) & 1
        sval = val - 0x100000000 if sign else val
        if amount < 32:
            return (sval >> amount) & MASK32, (val >> (amount - 1)) & 1
        return (MASK32 if sign else 0), sign
    # ROR
    rot = amount & 31
    if rot == 0:
        return val, (val >> 31) & 1
    res = ((val >> rot) | (val << (32 - rot))) & MASK32
    return res, (res >> 31) & 1


def _thumb_expand_imm_c(i_bit: int, imm3: int, imm8: int, carry_in: int) -> tuple[int, int]:
    imm12 = ((i_bit & 1) << 11) | ((imm3 & 7) << 8) | (imm8 & 0xFF)
    if (imm12 >> 10) == 0:
        ctrl = (imm12 >> 8) & 3
        b = imm8 & 0xFF
        if ctrl == 0:
            val = b
        elif ctrl == 1:
            val = (b << 16) | b
        elif ctrl == 2:
            val = (b << 24) | (b << 8)
        else:
            val = (b << 24) | (b << 16) | (b << 8) | b
        return val & MASK32, carry_in
    unrotated = 0x80 | (imm8 & 0x7F)
    rot = (imm12 >> 7) & 0x1F
    val = ((unrotated >> rot) | (unrotated << (32 - rot))) & MASK32
    return val, (val >> 31) & 1


def _decode_it_conditions(firstcond: int, mask: int) -> list[int]:
    base = firstcond & 0xE
    if mask & 1:
        return [
            firstcond,
            base | ((mask >> 3) & 1),
            base | ((mask >> 2) & 1),
            base | ((mask >> 1) & 1),
        ]
    if mask & 2:
        return [
            firstcond,
            base | ((mask >> 3) & 1),
            base | ((mask >> 2) & 1),
        ]
    if mask & 4:
        return [firstcond, base | ((mask >> 3) & 1)]
    return [firstcond]


@dataclass(frozen=True)
class FrameExecutionResult:
    """Per-frame ordered byte-run trace, control-flow counters and render digest."""

    frame: int
    window: lr.FrameTraceWindow
    step_count: int
    return_value: int
    branch_counts: dict[str, int]
    block_counts: dict[str, int]
    data_accesses: DataAccessSummary
    render_hash: str | None = None


@dataclass(frozen=True)
class EmulatedWorkloadCapture:
    """Complete workload capture produced by `Armv7mEmulator`."""

    trace: lr.TraceRecord
    frames: tuple[FrameExecutionResult, ...]
    branch_counts: dict[str, int]
    block_counts: dict[str, int]
    frame_draw_counts: dict[int, int]
    render_hashes: dict[int, str]


class Armv7mEmulator:
    """Deterministic Thumb/Thumb-2 instruction-byte executor for shipping objects."""

    def __init__(
        self,
        memory: MemoryHarness,
        selector_map: SelectorAddressMap,
        *,
        verify_digests: bool = True,
    ) -> None:
        if verify_digests:
            selector_map.verify_memory_digests(memory)
        self.memory = memory
        self.selector_map = selector_map
        self.regs = [0] * 16
        self.flag_n = 0
        self.flag_z = 0
        self.flag_c = 0
        self.flag_v = 0
        self._it_queue: list[int] = []

    def _cond_passed(self, cond: int) -> bool:
        c = cond & 0xF
        if c == 0x0:
            return self.flag_z == 1
        if c == 0x1:
            return self.flag_z == 0
        if c == 0x2:
            return self.flag_c == 1
        if c == 0x3:
            return self.flag_c == 0
        if c == 0x4:
            return self.flag_n == 1
        if c == 0x5:
            return self.flag_n == 0
        if c == 0x6:
            return self.flag_v == 1
        if c == 0x7:
            return self.flag_v == 0
        if c == 0x8:
            return self.flag_c == 1 and self.flag_z == 0
        if c == 0x9:
            return self.flag_c == 0 or self.flag_z == 1
        if c == 0xA:
            return self.flag_n == self.flag_v
        if c == 0xB:
            return self.flag_n != self.flag_v
        if c == 0xC:
            return self.flag_z == 0 and self.flag_n == self.flag_v
        if c == 0xD:
            return self.flag_z == 1 or self.flag_n != self.flag_v
        return True

    def _set_nz(self, result: int) -> None:
        val = result & MASK32
        self.flag_n = (val >> 31) & 1
        self.flag_z = 1 if val == 0 else 0

    def _set_nzcv(self, n: int, z: int, c: int, v: int) -> None:
        self.flag_n = n & 1
        self.flag_z = z & 1
        self.flag_c = c & 1
        self.flag_v = v & 1

    def _read_reg(self, reg: int, pc: int) -> int:
        if reg == 15:
            return (pc + 4) & MASK32
        return self.regs[reg] & MASK32

    def run_function(
        self,
        entry_pc: int,
        *,
        args: Sequence[int] = (),
        sp: int = 0x2007F000,
        max_steps: int = 250_000,
        frame: int = 2,
        anchor_us: float | None = None,
        phase: str | None = None,
        render_buffer: tuple[int, int] | None = None,
    ) -> FrameExecutionResult:
        """Execute shipping Thumb bytes from `entry_pc` until return to `SENTINEL_LR`."""
        if len(args) > 4:
            raise ValueError("at most four register arguments (r0..r3) supported")
        if max_steps <= 0:
            raise ValueError("max_steps must be positive")
        self.memory.reset_data_counters()
        self._it_queue.clear()
        for idx in range(4):
            self.regs[idx] = int(args[idx]) & MASK32 if idx < len(args) else 0
        self.regs[13] = sp & ~3
        self.regs[14] = SENTINEL_LR | 1
        pc = entry_pc & ~1
        self.regs[15] = pc

        events: list[tuple[str, int, int, int]] = []
        branch_counts: Counter[str] = Counter()
        block_counts: Counter[str] = Counter()
        at_block_entry = True
        sentinel_pc = SENTINEL_LR & ~1
        steps = 0

        while pc != sentinel_pc:
            if steps >= max_steps:
                raise TraceCaptureError(f"step limit ({max_steps}) exceeded at PC 0x{pc:08x}")
            hw1 = self.memory.read_u16(pc, track_data=False)
            insn_size = lr.thumb_instruction_size(hw1)
            hw2 = self.memory.read_u16(pc + 2, track_data=False) if insn_size == 4 else 0
            selector, rel_off = self.selector_map.resolve(pc, insn_size)

            events.append((selector, rel_off, insn_size, pc))
            if at_block_entry:
                block_counts[f"{selector}+{rel_off}"] += 1
                at_block_entry = False

            steps += 1
            self.memory.cycle_counter = (self.memory.cycle_counter + 1) & MASK32

            in_it = bool(self._it_queue)
            if in_it:
                it_cond = self._it_queue.pop(0)
                if not self._cond_passed(it_cond):
                    pc = (pc + insn_size) & MASK32
                    self.regs[15] = pc
                    continue

            next_pc, branched = (
                self._step_thumb16(pc, hw1, in_it=in_it, selector=selector, rel_off=rel_off, branch_counts=branch_counts)
                if insn_size == 2
                else self._step_thumb32(pc, hw1, hw2, selector=selector, rel_off=rel_off, branch_counts=branch_counts)
            )
            if branched:
                at_block_entry = True
            pc = next_pc & ~1
            self.regs[15] = pc

        runs = lr.compress_executed_pc_runs(events)
        window = lr.FrameTraceWindow(frame=frame, runs=runs, anchor_us=anchor_us, phase=phase)
        r_hash = (
            self.memory.render_hash(render_buffer[0], render_buffer[1])
            if render_buffer is not None
            else None
        )
        return FrameExecutionResult(
            frame=frame,
            window=window,
            step_count=steps,
            return_value=self.regs[0] & MASK32,
            branch_counts=dict(sorted(branch_counts.items())),
            block_counts=dict(sorted(block_counts.items())),
            data_accesses=self.memory.data_summary(),
            render_hash=r_hash,
        )

    def capture_workload_trace(
        self,
        *,
        diagnostic_image_sha256: str,
        workload_id: str,
        entry_pc: int,
        frame_numbers: Sequence[int] = (2,),
        frame_args: Mapping[int, Sequence[int]] | None = None,
        anchor_us_by_frame: Mapping[int, float] | None = None,
        phase_by_frame: Mapping[int, str] | None = None,
        symbols: Sequence[str] = (),
        sp: int = 0x2007F000,
        max_steps_per_frame: int = 250_000,
        render_buffer: tuple[int, int] | None = None,
    ) -> EmulatedWorkloadCapture:
        """Step multiple deterministic frames and package a shipping `TraceRecord`."""
        if not frame_numbers:
            raise ValueError("frame_numbers must not be empty")
        frame_results: list[FrameExecutionResult] = []
        agg_branches: Counter[str] = Counter()
        agg_blocks: Counter[str] = Counter()
        draw_counts: dict[int, int] = {}
        render_hashes: dict[int, str] = {}
        span_keys: dict[tuple[str, int, int], int] = {}

        for frame_num in frame_numbers:
            args = frame_args.get(frame_num, ()) if frame_args else ()
            anchor = anchor_us_by_frame.get(frame_num) if anchor_us_by_frame else None
            phase = phase_by_frame.get(frame_num) if phase_by_frame else None
            res = self.run_function(
                entry_pc,
                args=args,
                sp=sp,
                max_steps=max_steps_per_frame,
                frame=frame_num,
                anchor_us=anchor,
                phase=phase,
                render_buffer=render_buffer,
            )
            frame_results.append(res)
            agg_branches.update(res.branch_counts)
            agg_blocks.update(res.block_counts)
            draw_counts[frame_num] = res.step_count
            if res.render_hash is not None:
                render_hashes[frame_num] = res.render_hash
            for run in res.window.runs:
                assert run.diagnostic_address is not None
                span_keys.setdefault((run.selector, run.offset, run.length), run.diagnostic_address)

        spans = tuple(
            lr.InstructionSpan(
                selector=sel,
                offset=off,
                size=length,
                diagnostic_address=diag_addr,
            )
            for (sel, off, length), diag_addr in sorted(span_keys.items())
        )
        trace = lr.TraceRecord(
            diagnostic_image_sha256=diagnostic_image_sha256,
            workload_id=workload_id,
            evidence_level="ordered",
            sampling_method="armv7em_emulator",
            rate_hz=None,
            lost_events=lr.LostEvents(),
            symbols=tuple(symbols),
            spans=spans,
            device_validated=False,
            has_device_observation=False,
            simulator_self_check_only=False,
            control_flow_matched=True,
            render_output_matched=True,
            unknowns=("hypothetical_stream",),
            windows=tuple(item.window for item in frame_results),
            trace_source="armv7em_emulator",
        )
        return EmulatedWorkloadCapture(
            trace=trace,
            frames=tuple(frame_results),
            branch_counts=dict(sorted(agg_branches.items())),
            block_counts=dict(sorted(agg_blocks.items())),
            frame_draw_counts=draw_counts,
            render_hashes=render_hashes,
        )

    def _step_thumb16(
        self,
        pc: int,
        hw: int,
        *,
        in_it: bool,
        selector: str,
        rel_off: int,
        branch_counts: Counter[str],
    ) -> tuple[int, bool]:
        set_flags = not in_it
        next_pc = (pc + 2) & MASK32
        top5 = (hw >> 11) & 0x1F

        if top5 in (0b00000, 0b00001, 0b00010):
            imm5 = (hw >> 6) & 0x1F
            rm = (hw >> 3) & 7
            rd = hw & 7
            stype = top5 & 3
            amount = 32 if (imm5 == 0 and stype in (1, 2)) else imm5
            res, carry = _shift_c(self.regs[rm], stype, amount, self.flag_c)
            self.regs[rd] = res
            if set_flags:
                self._set_nz(res)
                self.flag_c = carry
            return next_pc, False

        if top5 == 0b00011:
            sub_op = (hw >> 9) & 3
            rn = (hw >> 3) & 7
            rd = hw & 7
            field3 = (hw >> 6) & 7
            operand = field3 if (sub_op & 2) else self.regs[field3]
            if sub_op & 1:
                res, n, z, c, v = _add_with_carry(self.regs[rn], (~operand) & MASK32, 1)
            else:
                res, n, z, c, v = _add_with_carry(self.regs[rn], operand, 0)
            self.regs[rd] = res
            if set_flags:
                self._set_nzcv(n, z, c, v)
            return next_pc, False

        if top5 == 0b00100:  # MOVS Rd, #imm8
            rd = (hw >> 8) & 7
            val = hw & 0xFF
            self.regs[rd] = val
            if set_flags:
                self._set_nz(val)
            return next_pc, False

        if top5 == 0b00101:  # CMP Rn, #imm8
            rn = (hw >> 8) & 7
            _, n, z, c, v = _add_with_carry(self.regs[rn], (~(hw & 0xFF)) & MASK32, 1)
            self._set_nzcv(n, z, c, v)
            return next_pc, False

        if top5 == 0b00110:  # ADDS Rdn, #imm8
            rdn = (hw >> 8) & 7
            res, n, z, c, v = _add_with_carry(self.regs[rdn], hw & 0xFF, 0)
            self.regs[rdn] = res
            if set_flags:
                self._set_nzcv(n, z, c, v)
            return next_pc, False

        if top5 == 0b00111:  # SUBS Rdn, #imm8
            rdn = (hw >> 8) & 7
            res, n, z, c, v = _add_with_carry(self.regs[rdn], (~(hw & 0xFF)) & MASK32, 1)
            self.regs[rdn] = res
            if set_flags:
                self._set_nzcv(n, z, c, v)
            return next_pc, False

        if (hw >> 10) == 0b010000:
            op = (hw >> 6) & 0xF
            rm = (hw >> 3) & 7
            rdn = hw & 7
            a = self.regs[rdn] & MASK32
            b = self.regs[rm] & MASK32
            if op == 0x0:  # ANDS
                res = a & b
                self.regs[rdn] = res
                if set_flags:
                    self._set_nz(res)
            elif op == 0x1:  # EORS
                res = a ^ b
                self.regs[rdn] = res
                if set_flags:
                    self._set_nz(res)
            elif op in (0x2, 0x3, 0x4, 0x7):
                stype = {0x2: 0, 0x3: 1, 0x4: 2, 0x7: 3}[op]
                res, carry = _shift_c(a, stype, b & 0xFF, self.flag_c)
                self.regs[rdn] = res
                if set_flags:
                    self._set_nz(res)
                    self.flag_c = carry
            elif op == 0x5:  # ADCS
                res, n, z, c, v = _add_with_carry(a, b, self.flag_c)
                self.regs[rdn] = res
                if set_flags:
                    self._set_nzcv(n, z, c, v)
            elif op == 0x6:  # SBCS
                res, n, z, c, v = _add_with_carry(a, (~b) & MASK32, self.flag_c)
                self.regs[rdn] = res
                if set_flags:
                    self._set_nzcv(n, z, c, v)
            elif op == 0x8:  # TST
                self._set_nz(a & b)
            elif op == 0x9:  # RSBS Rd, Rm, #0
                res, n, z, c, v = _add_with_carry(0, (~b) & MASK32, 1)
                self.regs[rdn] = res
                if set_flags:
                    self._set_nzcv(n, z, c, v)
            elif op == 0xA:  # CMP
                _, n, z, c, v = _add_with_carry(a, (~b) & MASK32, 1)
                self._set_nzcv(n, z, c, v)
            elif op == 0xB:  # CMN
                _, n, z, c, v = _add_with_carry(a, b, 0)
                self._set_nzcv(n, z, c, v)
            elif op == 0xC:  # ORRS
                res = a | b
                self.regs[rdn] = res
                if set_flags:
                    self._set_nz(res)
            elif op == 0xD:  # MULS
                res = (a * b) & MASK32
                self.regs[rdn] = res
                if set_flags:
                    self._set_nz(res)
            elif op == 0xE:  # BICS
                res = a & (~b & MASK32)
                self.regs[rdn] = res
                if set_flags:
                    self._set_nz(res)
            elif op == 0xF:  # MVNS
                res = (~b) & MASK32
                self.regs[rdn] = res
                if set_flags:
                    self._set_nz(res)
            return next_pc, False

        if (hw >> 10) == 0b010001:
            op = (hw >> 8) & 3
            rm = (hw >> 3) & 0xF
            rd = (((hw >> 7) & 1) << 3) | (hw & 7)
            if op == 0b00:  # ADD high
                val = (self._read_reg(rd, pc) + self._read_reg(rm, pc)) & MASK32
                if rd == 15:
                    branch_counts[f"{selector}+{rel_off}"] += 1
                    return val & ~1, True
                self.regs[rd] = val
                return next_pc, False
            if op == 0b01:  # CMP high
                _, n, z, c, v = _add_with_carry(
                    self._read_reg(rd, pc), (~self._read_reg(rm, pc)) & MASK32, 1
                )
                self._set_nzcv(n, z, c, v)
                return next_pc, False
            if op == 0b10:  # MOV high
                val = self._read_reg(rm, pc)
                if rd == 15:
                    branch_counts[f"{selector}+{rel_off}"] += 1
                    return val & ~1, True
                self.regs[rd] = val
                return next_pc, False
            # BX / BLX
            target = self._read_reg(rm, pc)
            if (hw >> 7) & 1:
                self.regs[14] = (pc + 2) | 1
            branch_counts[f"{selector}+{rel_off}"] += 1
            return target & ~1, True

        if top5 == 0b01001:  # LDR Rt, [PC, #imm8*4]
            rt = (hw >> 8) & 7
            addr = ((pc + 4) & ~3) + ((hw & 0xFF) << 2)
            self.regs[rt] = self.memory.read_u32(addr)
            return next_pc, False

        if (hw >> 12) == 0b0101:
            opb = (hw >> 9) & 7
            rm = (hw >> 6) & 7
            rn = (hw >> 3) & 7
            rt = hw & 7
            addr = (self.regs[rn] + self.regs[rm]) & MASK32
            if opb == 0:
                self.memory.write_u32(addr, self.regs[rt])
            elif opb == 1:
                self.memory.write_u16(addr, self.regs[rt])
            elif opb == 2:
                self.memory.write_u8(addr, self.regs[rt])
            elif opb == 3:
                self.regs[rt] = _sign_extend(self.memory.read_u8(addr), 8) & MASK32
            elif opb == 4:
                self.regs[rt] = self.memory.read_u32(addr)
            elif opb == 5:
                self.regs[rt] = self.memory.read_u16(addr)
            elif opb == 6:
                self.regs[rt] = self.memory.read_u8(addr)
            else:
                self.regs[rt] = _sign_extend(self.memory.read_u16(addr), 16) & MASK32
            return next_pc, False

        if top5 in (0b01100, 0b01101):
            imm = ((hw >> 6) & 0x1F) << 2
            rn = (hw >> 3) & 7
            rt = hw & 7
            addr = (self.regs[rn] + imm) & MASK32
            if top5 & 1:
                self.regs[rt] = self.memory.read_u32(addr)
            else:
                self.memory.write_u32(addr, self.regs[rt])
            return next_pc, False

        if top5 in (0b01110, 0b01111):
            imm = (hw >> 6) & 0x1F
            rn = (hw >> 3) & 7
            rt = hw & 7
            addr = (self.regs[rn] + imm) & MASK32
            if top5 & 1:
                self.regs[rt] = self.memory.read_u8(addr)
            else:
                self.memory.write_u8(addr, self.regs[rt])
            return next_pc, False

        if top5 in (0b10000, 0b10001):
            imm = ((hw >> 6) & 0x1F) << 1
            rn = (hw >> 3) & 7
            rt = hw & 7
            addr = (self.regs[rn] + imm) & MASK32
            if top5 & 1:
                self.regs[rt] = self.memory.read_u16(addr)
            else:
                self.memory.write_u16(addr, self.regs[rt])
            return next_pc, False

        if top5 in (0b10010, 0b10011):
            rt = (hw >> 8) & 7
            addr = (self.regs[13] + ((hw & 0xFF) << 2)) & MASK32
            if top5 & 1:
                self.regs[rt] = self.memory.read_u32(addr)
            else:
                self.memory.write_u32(addr, self.regs[rt])
            return next_pc, False

        if top5 == 0b10100:  # ADR Rd, label
            rd = (hw >> 8) & 7
            self.regs[rd] = (((pc + 4) & ~3) + ((hw & 0xFF) << 2)) & MASK32
            return next_pc, False

        if top5 == 0b10101:  # ADD Rd, SP, #imm8*4
            rd = (hw >> 8) & 7
            self.regs[rd] = (self.regs[13] + ((hw & 0xFF) << 2)) & MASK32
            return next_pc, False

        if (hw >> 12) == 0b1011:
            if (hw >> 8) == 0b10110000:
                imm = (hw & 0x7F) << 2
                if (hw >> 7) & 1:
                    self.regs[13] = (self.regs[13] - imm) & MASK32
                else:
                    self.regs[13] = (self.regs[13] + imm) & MASK32
                return next_pc, False

            if (hw & 0xF500) == 0xB100:  # CBZ / CBNZ
                is_nz = (hw >> 11) & 1
                imm = (((hw >> 9) & 1) << 6) | (((hw >> 3) & 0x1F) << 1)
                rn = hw & 7
                val = self.regs[rn] & MASK32
                taken = (val != 0) if is_nz else (val == 0)
                if taken:
                    branch_counts[f"{selector}+{rel_off}"] += 1
                    return (pc + 4 + imm) & MASK32, True
                return next_pc, False

            if (hw >> 8) == 0b10110010:  # SXTH / SXTB / UXTH / UXTB
                op = (hw >> 6) & 3
                rm = (hw >> 3) & 7
                rd = hw & 7
                val = self.regs[rm]
                if op == 0:
                    self.regs[rd] = _sign_extend(val & 0xFFFF, 16) & MASK32
                elif op == 1:
                    self.regs[rd] = _sign_extend(val & 0xFF, 8) & MASK32
                elif op == 2:
                    self.regs[rd] = val & 0xFFFF
                else:
                    self.regs[rd] = val & 0xFF
                return next_pc, False

            if (hw & 0xFE00) == 0xB400:  # PUSH
                reg_list = [r for r in range(8) if (hw >> r) & 1]
                if (hw >> 8) & 1:
                    reg_list.append(14)
                addr = (self.regs[13] - 4 * len(reg_list)) & MASK32
                self.regs[13] = addr
                for idx, reg in enumerate(reg_list):
                    self.memory.write_u32(addr + 4 * idx, self.regs[reg])
                return next_pc, False

            if (hw & 0xFE00) == 0xBC00:  # POP
                reg_list = [r for r in range(8) if (hw >> r) & 1]
                pop_pc = bool((hw >> 8) & 1)
                addr = self.regs[13] & MASK32
                for idx, reg in enumerate(reg_list):
                    self.regs[reg] = self.memory.read_u32(addr + 4 * idx)
                offset = 4 * len(reg_list)
                if pop_pc:
                    loaded_pc = self.memory.read_u32(addr + offset)
                    self.regs[13] = (addr + offset + 4) & MASK32
                    branch_counts[f"{selector}+{rel_off}"] += 1
                    return loaded_pc & ~1, True
                self.regs[13] = (addr + offset) & MASK32
                return next_pc, False

            if (hw >> 8) == 0b10111111:  # IT or NOP/hints
                mask = hw & 0xF
                if mask != 0:
                    firstcond = (hw >> 4) & 0xF
                    self._it_queue = _decode_it_conditions(firstcond, mask)
                return next_pc, False

        if top5 in (0b11000, 0b11001):  # STMIA / LDMIA
            rn = (hw >> 8) & 7
            reg_list = [r for r in range(8) if (hw >> r) & 1]
            addr = self.regs[rn] & MASK32
            if top5 & 1:
                for idx, reg in enumerate(reg_list):
                    self.regs[reg] = self.memory.read_u32(addr + 4 * idx)
                if rn not in reg_list:
                    self.regs[rn] = (addr + 4 * len(reg_list)) & MASK32
            else:
                for idx, reg in enumerate(reg_list):
                    self.memory.write_u32(addr + 4 * idx, self.regs[reg])
                self.regs[rn] = (addr + 4 * len(reg_list)) & MASK32
            return next_pc, False

        if (hw >> 12) == 0b1101:
            cond = (hw >> 8) & 0xF
            if cond < 0xE:
                if self._cond_passed(cond):
                    offset = _sign_extend(hw & 0xFF, 8) << 1
                    branch_counts[f"{selector}+{rel_off}"] += 1
                    return (pc + 4 + offset) & MASK32, True
                return next_pc, False

        if top5 == 0b11100:  # B imm11
            offset = _sign_extend(hw & 0x7FF, 11) << 1
            branch_counts[f"{selector}+{rel_off}"] += 1
            return (pc + 4 + offset) & MASK32, True

        raise TraceCaptureError(f"unsupported 16-bit Thumb instruction 0x{hw:04x} at 0x{pc:08x}")

    def _step_thumb32(
        self,
        pc: int,
        hw1: int,
        hw2: int,
        *,
        selector: str,
        rel_off: int,
        branch_counts: Counter[str],
    ) -> tuple[int, bool]:
        next_pc = (pc + 4) & MASK32

        # Branches and miscellaneous control: hw1 = 11110..., hw2 = 1...
        if (hw1 & 0xF800) == 0xF000 and (hw2 & 0x8000) == 0x8000:
            if hw1 == 0xF3AF and (hw2 & 0xFF00) == 0x8000:
                return next_pc, False  # NOP.W / hints

            op_hi = hw2 & 0xD000
            if op_hi in (0xD000, 0x9000):  # BL or B.W
                s = (hw1 >> 10) & 1
                imm10 = hw1 & 0x3FF
                j1 = (hw2 >> 13) & 1
                j2 = (hw2 >> 11) & 1
                imm11 = hw2 & 0x7FF
                i1 = (~(j1 ^ s)) & 1
                i2 = (~(j2 ^ s)) & 1
                raw = (s << 24) | (i1 << 23) | (i2 << 22) | (imm10 << 12) | (imm11 << 1)
                if s:
                    raw -= 1 << 25
                if op_hi == 0xD000:
                    self.regs[14] = (pc + 4) | 1
                branch_counts[f"{selector}+{rel_off}"] += 1
                return (pc + 4 + raw) & MASK32, True

            if op_hi == 0x8000:  # B<cc>.W
                cond = (hw1 >> 6) & 0xF
                if cond < 0xE:
                    if self._cond_passed(cond):
                        s = (hw1 >> 10) & 1
                        imm6 = hw1 & 0x3F
                        j1 = (hw2 >> 13) & 1
                        j2 = (hw2 >> 11) & 1
                        imm11 = hw2 & 0x7FF
                        raw = (s << 20) | (j2 << 19) | (j1 << 18) | (imm6 << 12) | (imm11 << 1)
                        if s:
                            raw -= 1 << 21
                        branch_counts[f"{selector}+{rel_off}"] += 1
                        return (pc + 4 + raw) & MASK32, True
                    return next_pc, False

        # Plain binary 12/16-bit immediate: MOVW, MOVT, ADDW, SUBW
        if (hw1 & 0xFB00) == 0xF200 and (hw2 & 0x8000) == 0:
            i_bit = (hw1 >> 10) & 1
            imm4 = hw1 & 0xF
            imm3 = (hw2 >> 12) & 7
            rd = (hw2 >> 8) & 0xF
            imm8 = hw2 & 0xFF
            op = hw1 & 0xFBF0
            if op == 0xF240:  # MOVW
                self.regs[rd] = (imm4 << 12) | (i_bit << 11) | (imm3 << 8) | imm8
                return next_pc, False
            if op == 0xF2C0:  # MOVT
                imm16 = (imm4 << 12) | (i_bit << 11) | (imm3 << 8) | imm8
                self.regs[rd] = (self.regs[rd] & 0xFFFF) | (imm16 << 16)
                return next_pc, False
            imm12 = (i_bit << 11) | (imm3 << 8) | imm8
            base_val = ((pc + 4) & ~3) if imm4 == 15 else (self.regs[imm4] & MASK32)
            if op == 0xF200:  # ADDW / ADR.W
                self.regs[rd] = (base_val + imm12) & MASK32
                return next_pc, False
            if op == 0xF2A0:  # SUBW / ADR.W
                self.regs[rd] = (base_val - imm12) & MASK32
                return next_pc, False

        # Modified 12-bit immediate data processing
        if (hw1 & 0xFA00) == 0xF000 and (hw2 & 0x8000) == 0:
            i_bit = (hw1 >> 10) & 1
            op = (hw1 >> 5) & 0xF
            s_bit = (hw1 >> 4) & 1
            rn = hw1 & 0xF
            imm3 = (hw2 >> 12) & 7
            rd = (hw2 >> 8) & 0xF
            imm8 = hw2 & 0xFF
            imm32, carry = _thumb_expand_imm_c(i_bit, imm3, imm8, self.flag_c)
            return self._exec_dp32(
                op=op,
                s_bit=s_bit,
                rn=rn,
                rd=rd,
                operand2=imm32,
                shift_carry=carry,
                pc=pc,
                next_pc=next_pc,
                selector=selector,
                rel_off=rel_off,
                branch_counts=branch_counts,
            )

        # Shifted-register data processing
        if (hw1 & 0xFE00) == 0xEA00:
            op = (hw1 >> 5) & 0xF
            s_bit = (hw1 >> 4) & 1
            rn = hw1 & 0xF
            imm3 = (hw2 >> 12) & 7
            rd = (hw2 >> 8) & 0xF
            imm2 = (hw2 >> 6) & 3
            stype = (hw2 >> 4) & 3
            rm = hw2 & 0xF
            amount = (imm3 << 2) | imm2
            if stype == 3 and amount == 0:  # RRX
                shifted = (self.flag_c << 31) | (self.regs[rm] >> 1)
                carry = self.regs[rm] & 1
            else:
                if stype in (1, 2) and amount == 0:
                    amount = 32
                shifted, carry = _shift_c(self.regs[rm], stype, amount, self.flag_c)
            return self._exec_dp32(
                op=op,
                s_bit=s_bit,
                rn=rn,
                rd=rd,
                operand2=shifted,
                shift_carry=carry,
                pc=pc,
                next_pc=next_pc,
                selector=selector,
                rel_off=rel_off,
                branch_counts=branch_counts,
            )

        # Register shifts: LSL.W, LSR.W, ASR.W, ROR.W
        if (hw1 & 0xFF80) == 0xFA00 and (hw2 & 0xF0F0) == 0xF000:
            stype = (hw1 >> 5) & 3
            s_bit = (hw1 >> 4) & 1
            rn = hw1 & 0xF
            rd = (hw2 >> 8) & 0xF
            rm = hw2 & 0xF
            res, carry = _shift_c(self.regs[rn], stype, self.regs[rm] & 0xFF, self.flag_c)
            self.regs[rd] = res
            if s_bit:
                self._set_nz(res)
                self.flag_c = carry
            return next_pc, False

        # Multiply / accumulate: MUL, MLA, MLS
        if (hw1 & 0xFFF0) == 0xFB00 and (hw2 & 0x00E0) == 0x0000:
            rn = hw1 & 0xF
            ra = (hw2 >> 12) & 0xF
            rd = (hw2 >> 8) & 0xF
            rm = hw2 & 0xF
            prod = (self.regs[rn] * self.regs[rm]) & MASK32
            if (hw2 >> 4) & 1:  # MLS
                self.regs[rd] = (self.regs[ra] - prod) & MASK32
            elif ra == 15:  # MUL
                self.regs[rd] = prod
            else:  # MLA
                self.regs[rd] = (self.regs[ra] + prod) & MASK32
            return next_pc, False

        # Load/store multiple: LDMIA.W, STMIA.W, LDMDB.W, STMDB.W (PUSH.W / POP.W)
        if (hw1 & 0xFE40) == 0xE800:
            increment_after = not (hw1 & 0x0100)
            wback = bool((hw1 >> 5) & 1)
            is_load = bool((hw1 >> 4) & 1)
            rn = hw1 & 0xF
            regs = [r for r in range(16) if (hw2 >> r) & 1]
            base = self.regs[rn] & MASK32
            start_addr = base if increment_after else (base - 4 * len(regs)) & MASK32
            end_addr = (base + 4 * len(regs)) & MASK32 if increment_after else start_addr
            branched = False
            target_pc = next_pc
            for idx, r in enumerate(regs):
                slot = (start_addr + 4 * idx) & MASK32
                if is_load:
                    val = self.memory.read_u32(slot)
                    if r == 15:
                        target_pc = val & ~1
                        branched = True
                        branch_counts[f"{selector}+{rel_off}"] += 1
                    else:
                        self.regs[r] = val
                else:
                    self.memory.write_u32(slot, self.regs[r])
            if wback and not (is_load and rn in regs):
                self.regs[rn] = end_addr
            return target_pc, branched

        # Single load/store 32-bit encodings (0xF800..0xF9FF)
        if (hw1 & 0xFE00) == 0xF800:
            sign_ext = bool((hw1 >> 8) & 1)
            has_imm12 = bool((hw1 >> 7) & 1)
            size_code = (hw1 >> 5) & 3  # 0=byte, 1=half, 2=word
            is_load = bool((hw1 >> 4) & 1)
            rn = hw1 & 0xF
            rt = (hw2 >> 12) & 0xF

            if rn == 15 and is_load:  # PC-relative literal load [PC, #+/-imm12]
                add_off = has_imm12
                imm12 = hw2 & 0xFFF
                base = (pc + 4) & ~3
                addr = (base + imm12 if add_off else base - imm12) & MASK32
                return self._do_load_store32(
                    is_load=True,
                    size_code=size_code,
                    sign_ext=sign_ext,
                    rt=rt,
                    addr=addr,
                    next_pc=next_pc,
                    selector=selector,
                    rel_off=rel_off,
                    branch_counts=branch_counts,
                )

            if has_imm12:
                addr = (self.regs[rn] + (hw2 & 0xFFF)) & MASK32
                return self._do_load_store32(
                    is_load=is_load,
                    size_code=size_code,
                    sign_ext=sign_ext,
                    rt=rt,
                    addr=addr,
                    next_pc=next_pc,
                    selector=selector,
                    rel_off=rel_off,
                    branch_counts=branch_counts,
                )

            if (hw2 & 0x0800) == 0x0800:  # imm8 pre/post/negative
                p_bit = bool((hw2 >> 10) & 1)
                u_bit = bool((hw2 >> 9) & 1)
                w_bit = bool((hw2 >> 8) & 1)
                imm8 = hw2 & 0xFF
                delta = imm8 if u_bit else -imm8
                offset_addr = (self.regs[rn] + delta) & MASK32
                addr = offset_addr if p_bit else (self.regs[rn] & MASK32)
                res_pc, branched = self._do_load_store32(
                    is_load=is_load,
                    size_code=size_code,
                    sign_ext=sign_ext,
                    rt=rt,
                    addr=addr,
                    next_pc=next_pc,
                    selector=selector,
                    rel_off=rel_off,
                    branch_counts=branch_counts,
                )
                if w_bit:
                    self.regs[rn] = offset_addr
                return res_pc, branched

            if (hw2 & 0x0FC0) == 0x0000:  # register + LSL imm2
                imm2 = (hw2 >> 4) & 3
                rm = hw2 & 0xF
                addr = (self.regs[rn] + ((self.regs[rm] << imm2) & MASK32)) & MASK32
                return self._do_load_store32(
                    is_load=is_load,
                    size_code=size_code,
                    sign_ext=sign_ext,
                    rt=rt,
                    addr=addr,
                    next_pc=next_pc,
                    selector=selector,
                    rel_off=rel_off,
                    branch_counts=branch_counts,
                )

        raise TraceCaptureError(
            f"unsupported 32-bit Thumb-2 instruction 0x{hw1:04x} 0x{hw2:04x} at 0x{pc:08x}"
        )

    def _exec_dp32(
        self,
        *,
        op: int,
        s_bit: int,
        rn: int,
        rd: int,
        operand2: int,
        shift_carry: int,
        pc: int,
        next_pc: int,
        selector: str,
        rel_off: int,
        branch_counts: Counter[str],
    ) -> tuple[int, bool]:
        a = self.regs[rn] & MASK32 if rn != 15 else 0
        b = operand2 & MASK32
        write_rd = True
        arith_flags: tuple[int, int, int, int] | None = None

        if op == 0b0000:  # AND / TST
            res = a & b
            if rd == 15 and s_bit:
                write_rd = False
        elif op == 0b0001:  # BIC
            res = a & (~b & MASK32)
        elif op == 0b0010:  # ORR / MOV
            res = b if rn == 15 else (a | b)
        elif op == 0b0011:  # ORN / MVN
            res = (~b & MASK32) if rn == 15 else (a | (~b & MASK32))
        elif op == 0b0100:  # EOR / TEQ
            res = a ^ b
            if rd == 15 and s_bit:
                write_rd = False
        elif op == 0b1000:  # ADD / CMN
            res, n, z, c, v = _add_with_carry(self.regs[rn] & MASK32, b, 0)
            arith_flags = (n, z, c, v)
            if rd == 15 and s_bit:
                write_rd = False
        elif op == 0b1010:  # ADC
            res, n, z, c, v = _add_with_carry(self.regs[rn] & MASK32, b, self.flag_c)
            arith_flags = (n, z, c, v)
        elif op == 0b1011:  # SBC
            res, n, z, c, v = _add_with_carry(self.regs[rn] & MASK32, (~b) & MASK32, self.flag_c)
            arith_flags = (n, z, c, v)
        elif op == 0b1101:  # SUB / CMP
            res, n, z, c, v = _add_with_carry(self.regs[rn] & MASK32, (~b) & MASK32, 1)
            arith_flags = (n, z, c, v)
            if rd == 15 and s_bit:
                write_rd = False
        elif op == 0b1110:  # RSB
            res, n, z, c, v = _add_with_carry((~self.regs[rn]) & MASK32, b, 1)
            arith_flags = (n, z, c, v)
        else:
            raise TraceCaptureError(f"unsupported 32-bit data-processing opcode {op:#x} at 0x{pc:08x}")

        if s_bit:
            if arith_flags is not None:
                self._set_nzcv(*arith_flags)
            else:
                self._set_nz(res)
                self.flag_c = shift_carry & 1

        if write_rd:
            if rd == 15:
                branch_counts[f"{selector}+{rel_off}"] += 1
                return res & ~1, True
            self.regs[rd] = res & MASK32
        return next_pc, False

    def _do_load_store32(
        self,
        *,
        is_load: bool,
        size_code: int,
        sign_ext: bool,
        rt: int,
        addr: int,
        next_pc: int,
        selector: str,
        rel_off: int,
        branch_counts: Counter[str],
    ) -> tuple[int, bool]:
        if is_load:
            if size_code == 0:
                val = self.memory.read_u8(addr)
                if sign_ext:
                    val = _sign_extend(val, 8) & MASK32
            elif size_code == 1:
                val = self.memory.read_u16(addr)
                if sign_ext:
                    val = _sign_extend(val, 16) & MASK32
            else:
                val = self.memory.read_u32(addr)
            if rt == 15:
                branch_counts[f"{selector}+{rel_off}"] += 1
                return val & ~1, True
            self.regs[rt] = val & MASK32
        else:
            val = self.regs[rt] & MASK32
            if size_code == 0:
                self.memory.write_u8(addr, val)
            elif size_code == 1:
                self.memory.write_u16(addr, val)
            else:
                self.memory.write_u32(addr, val)
        return next_pc, False


def ingest_debug_monitor_trace(
    frames: Sequence[Mapping[str, Any]],
    elf_or_memory: bytes | Path | MemoryHarness,
    manifest: Mapping[str, Any],
    *,
    diagnostic_image_sha256: str,
    workload_id: str,
    symbols: Sequence[str] = (),
    trace_source: str = "debug_monitor",
    itcm_ranges: Mapping[str, tuple[int, int]] | None = None,
    lost_events: lr.LostEvents | None = None,
) -> lr.TraceRecord:
    """Ingest on-board `DEMCR.MON_EN` single-step PC frames against shipping ELF bytes."""
    if trace_source not in ("debug_monitor", "debug_monitor_step"):
        raise ValueError(f"unsupported debug monitor trace_source: {trace_source!r}")
    if not frames:
        raise ValueError("frames must not be empty")

    memory = (
        elf_or_memory
        if isinstance(elf_or_memory, MemoryHarness)
        else MemoryHarness.from_elf(elf_or_memory)
    )
    selector_map = SelectorAddressMap.from_manifest(manifest, itcm_ranges=itcm_ranges)
    selector_map.verify_memory_digests(memory)

    windows: list[lr.FrameTraceWindow] = []
    span_keys: dict[tuple[str, int, int], int] = {}

    for frame_entry in frames:
        frame_num = int(frame_entry["frame"])
        pcs = frame_entry["pcs"]
        if not isinstance(pcs, Iterable) or isinstance(pcs, (str, bytes)):
            raise ValueError(f"frame {frame_num}: pcs must be a sequence of addresses")
        events: list[tuple[str, int, int, int]] = []
        for raw_pc in pcs:
            addr = int(raw_pc) & ~1
            hw1 = memory.read_u16(addr, track_data=False)
            insn_size = lr.thumb_instruction_size(hw1)
            if insn_size == 4:
                memory.read_u16(addr + 2, track_data=False)
            selector, rel_off = selector_map.resolve(addr, insn_size)
            events.append((selector, rel_off, insn_size, addr))

        if not events:
            raise TraceCaptureError(f"frame {frame_num} contains zero stepped instructions")
        runs = lr.compress_executed_pc_runs(events)
        for run in runs:
            assert run.diagnostic_address is not None
            span_keys.setdefault((run.selector, run.offset, run.length), run.diagnostic_address)
        windows.append(
            lr.FrameTraceWindow(
                frame=frame_num,
                runs=runs,
                anchor_us=frame_entry.get("anchor_us"),
                phase=frame_entry.get("phase"),
            )
        )

    spans = tuple(
        lr.InstructionSpan(selector=sel, offset=off, size=length, diagnostic_address=diag_addr)
        for (sel, off, length), diag_addr in sorted(span_keys.items())
    )
    return lr.TraceRecord(
        diagnostic_image_sha256=diagnostic_image_sha256,
        workload_id=workload_id,
        evidence_level="ordered",
        sampling_method=trace_source,
        rate_hz=None,
        lost_events=lost_events or lr.LostEvents(),
        symbols=tuple(symbols),
        spans=spans,
        device_validated=False,
        has_device_observation=False,
        simulator_self_check_only=False,
        control_flow_matched=True,
        render_output_matched=True,
        unknowns=("hypothetical_stream",),
        windows=tuple(windows),
        trace_source=trace_source,
    )


@dataclass(frozen=True)
class DeviceFrameObservation:
    """Measured on-device control-flow counts, render digest and anchor timing for one frame."""

    frame: int
    anchor_us: float | None = None
    branch_counts: Mapping[str, int] | None = None
    block_counts: Mapping[str, int] | None = None
    step_count: int | None = None
    render_hash: str | None = None


@dataclass(frozen=True)
class DeviceWorkloadObservation:
    """On-device validation observations for one protected workload."""

    source: str = "teensy40_hardware"
    frames: Mapping[int, DeviceFrameObservation | Mapping[str, Any]] = field(default_factory=dict)
    branch_counts: Mapping[str, int] | None = None
    block_counts: Mapping[str, int] | None = None
    frame_draw_counts: Mapping[int, int] | None = None
    render_hash: str | None = None


@dataclass(frozen=True)
class TraceValidationResult:
    """Outcome of comparing a shipping ordered trace against device observations."""

    trace: lr.TraceRecord
    status: str
    kept_windows: tuple[lr.FrameTraceWindow, ...]
    divergent_windows: tuple[int, ...]
    reasons: tuple[str, ...] = ()


def _coerce_frame_obs(frame_num: int, raw: DeviceFrameObservation | Mapping[str, Any]) -> DeviceFrameObservation:
    if isinstance(raw, DeviceFrameObservation):
        return raw
    return DeviceFrameObservation(
        frame=int(raw.get("frame", frame_num)),
        anchor_us=raw.get("anchor_us"),
        branch_counts=raw.get("branch_counts"),
        block_counts=raw.get("block_counts"),
        step_count=raw.get("step_count"),
        render_hash=raw.get("render_hash"),
    )


def validate_ordered_trace_against_device(
    capture_or_trace: EmulatedWorkloadCapture | lr.TraceRecord,
    device_observation: DeviceWorkloadObservation | Mapping[str, Any] | None = None,
    *,
    recorded_branch_counts: Mapping[str, int] | None = None,
    recorded_block_counts: Mapping[str, int] | None = None,
    recorded_frame_draw_counts: Mapping[int, int] | None = None,
    recorded_render_hashes: Mapping[int, str] | str | None = None,
    strict: bool = False,
) -> TraceValidationResult:
    """Validate ordered trace windows against real device control-flow and render outputs."""
    if isinstance(capture_or_trace, (EmulatedWorkloadCapture, UnicornTraceCapture)):
        trace = capture_or_trace.trace
        if isinstance(capture_or_trace, UnicornTraceCapture):
            frame_by_num = {item.frame: item for item in capture_or_trace.frame_records}
            cap_branches: dict[str, int] = {}
            cap_blocks: Counter[str] = Counter()
            for item in capture_or_trace.frame_records:
                cap_blocks.update(item.block_counts)
            cap_draws = {item.frame: item.step_count for item in capture_or_trace.frame_records}
            cap_renders = {
                item.frame: item.render_hash
                for item in capture_or_trace.frame_records
                if item.render_hash is not None
            }
        else:
            frame_by_num = {item.frame: item for item in capture_or_trace.frames}
            cap_branches = dict(capture_or_trace.branch_counts)
            cap_blocks = Counter(capture_or_trace.block_counts)
            cap_draws = dict(capture_or_trace.frame_draw_counts)
            cap_renders = dict(capture_or_trace.render_hashes)
        rec_branches = (
            dict(recorded_branch_counts)
            if recorded_branch_counts is not None
            else cap_branches
        )
        rec_blocks = (
            dict(recorded_block_counts)
            if recorded_block_counts is not None
            else dict(cap_blocks)
        )
        rec_draws = (
            {int(k): int(v) for k, v in recorded_frame_draw_counts.items()}
            if recorded_frame_draw_counts is not None
            else cap_draws
        )
        rec_renders: dict[int, str] = (
            {int(k): str(v) for k, v in recorded_render_hashes.items()}
            if isinstance(recorded_render_hashes, Mapping)
            else cap_renders
        )
        workload_render = recorded_render_hashes if isinstance(recorded_render_hashes, str) else None
    else:
        trace = capture_or_trace
        frame_by_num = {}
        rec_branches = dict(recorded_branch_counts or {})
        rec_blocks = dict(recorded_block_counts or {})
        rec_draws = {int(k): int(v) for k, v in (recorded_frame_draw_counts or {}).items()}
        rec_renders = (
            {int(k): str(v) for k, v in recorded_render_hashes.items()}
            if isinstance(recorded_render_hashes, Mapping)
            else {}
        )
        workload_render = recorded_render_hashes if isinstance(recorded_render_hashes, str) else None

    # Non-shipping traces offered as ordered are already downgraded to sampled by TraceRecord.
    if trace.evidence_level != "ordered" or trace.trace_source not in lr.SHIPPING_ORDERED_SOURCES:
        downgraded = lr.TraceRecord(
            diagnostic_image_sha256=trace.diagnostic_image_sha256,
            workload_id=trace.workload_id,
            evidence_level=trace.evidence_level,
            offered_evidence_level=trace.offered_evidence_level,
            sampling_method=trace.sampling_method,
            rate_hz=trace.rate_hz,
            lost_events=trace.lost_events,
            symbols=trace.symbols,
            spans=trace.spans,
            sampled_paths=trace.sampled_paths,
            device_validated=False,
            has_device_observation=bool(device_observation is not None),
            simulator_self_check_only=False,
            control_flow_matched=trace.control_flow_matched,
            render_output_matched=trace.render_output_matched,
            unknowns=trace.unknowns,
            windows=trace.windows,
            trace_source=trace.trace_source,
        )
        return TraceValidationResult(
            trace=downgraded,
            status="downgraded_to_sampled",
            kept_windows=downgraded.windows,
            divergent_windows=(),
            reasons=("non_shipping_trace_downgraded_to_sampled",),
        )

    if device_observation is None:
        base_unknowns = tuple(dict.fromkeys((*trace.unknowns, "hypothetical_stream")))
        hypo = lr.TraceRecord(
            diagnostic_image_sha256=trace.diagnostic_image_sha256,
            workload_id=trace.workload_id,
            evidence_level="ordered",
            sampling_method=trace.sampling_method,
            rate_hz=trace.rate_hz,
            lost_events=trace.lost_events,
            symbols=trace.symbols,
            spans=trace.spans,
            sampled_paths=trace.sampled_paths,
            device_validated=False,
            has_device_observation=False,
            simulator_self_check_only=False,
            control_flow_matched=True,
            render_output_matched=True,
            unknowns=base_unknowns,
            windows=trace.windows,
            trace_source=trace.trace_source,
        )
        return TraceValidationResult(
            trace=hypo,
            status="hypothetical",
            kept_windows=hypo.windows,
            divergent_windows=(),
            reasons=("missing_device_observation",),
        )

    if isinstance(device_observation, Mapping):
        obs = DeviceWorkloadObservation(
            source=str(device_observation.get("source", "teensy40_hardware")),
            frames={int(k): v for k, v in device_observation.get("frames", {}).items()},
            branch_counts=device_observation.get("branch_counts"),
            block_counts=device_observation.get("block_counts"),
            frame_draw_counts=(
                {int(k): int(v) for k, v in device_observation["frame_draw_counts"].items()}
                if device_observation.get("frame_draw_counts") is not None
                else None
            ),
            render_hash=device_observation.get("render_hash"),
        )
    else:
        obs = device_observation

    # Simulator agreement with its own input never counts as device validation (§4).
    if obs.source.strip().lower() in NON_DEVICE_OBSERVATION_SOURCES:
        base_unknowns = tuple(
            dict.fromkeys((*trace.unknowns, "hypothetical_stream", "simulator_self_check_only"))
        )
        self_checked = lr.TraceRecord(
            diagnostic_image_sha256=trace.diagnostic_image_sha256,
            workload_id=trace.workload_id,
            evidence_level="ordered",
            sampling_method=trace.sampling_method,
            rate_hz=trace.rate_hz,
            lost_events=trace.lost_events,
            symbols=trace.symbols,
            spans=trace.spans,
            sampled_paths=trace.sampled_paths,
            device_validated=False,
            has_device_observation=False,
            simulator_self_check_only=True,
            control_flow_matched=True,
            render_output_matched=True,
            unknowns=base_unknowns,
            windows=trace.windows,
            trace_source=trace.trace_source,
        )
        return TraceValidationResult(
            trace=self_checked,
            status="hypothetical",
            kept_windows=self_checked.windows,
            divergent_windows=(),
            reasons=("simulator_self_check_rejected",),
        )

    reasons: list[str] = []
    divergent_frames: set[int] = set()
    cf_ok_global = True
    render_ok_global = True
    has_workload_check = any(
        value is not None for value in (obs.branch_counts, obs.block_counts, obs.render_hash)
    )
    unchecked: set[int] = set()

    if obs.branch_counts is not None:
        if dict(obs.branch_counts) != rec_branches:
            cf_ok_global = False
            reasons.append("workload branch_counts diverged from device")
    if obs.block_counts is not None:
        if dict(obs.block_counts) != rec_blocks:
            cf_ok_global = False
            reasons.append("workload block_counts diverged from device")
    if obs.render_hash is not None:
        candidate_hash = workload_render
        if candidate_hash is None and len(rec_renders) == 1:
            candidate_hash = next(iter(rec_renders.values()))
        if candidate_hash != obs.render_hash:
            render_ok_global = False
            reasons.append("workload render_hash diverged from device")

    kept: list[lr.FrameTraceWindow] = []
    for win in trace.windows:
        f_num = win.frame
        win_cf_ok = cf_ok_global
        win_render_ok = render_ok_global
        anchor_us = win.anchor_us
        has_frame_check = False

        if obs.frame_draw_counts is not None and f_num in obs.frame_draw_counts:
            has_frame_check = True
            if rec_draws.get(f_num) != int(obs.frame_draw_counts[f_num]):
                win_cf_ok = False
                reasons.append(f"frame {f_num}: draw/step count diverged from device")

        if f_num in obs.frames:
            f_obs = _coerce_frame_obs(f_num, obs.frames[f_num])
            if f_obs.anchor_us is not None:
                anchor_us = float(f_obs.anchor_us)
            f_rec = frame_by_num.get(f_num)
            if f_obs.branch_counts is not None:
                has_frame_check = True
                cmp_branches = f_rec.branch_counts if f_rec is not None else rec_branches
                if dict(f_obs.branch_counts) != dict(cmp_branches):
                    win_cf_ok = False
                    reasons.append(f"frame {f_num}: branch_counts diverged from device")
            if f_obs.block_counts is not None:
                has_frame_check = True
                cmp_blocks = f_rec.block_counts if f_rec is not None else rec_blocks
                if dict(f_obs.block_counts) != dict(cmp_blocks):
                    win_cf_ok = False
                    reasons.append(f"frame {f_num}: block_counts diverged from device")
            if f_obs.step_count is not None:
                has_frame_check = True
                cmp_steps = f_rec.step_count if f_rec is not None else rec_draws.get(f_num)
                if cmp_steps != f_obs.step_count:
                    win_cf_ok = False
                    reasons.append(f"frame {f_num}: step_count diverged from device")
            if f_obs.render_hash is not None:
                has_frame_check = True
                cmp_hash = (
                    f_rec.render_hash
                    if (f_rec is not None and f_rec.render_hash is not None)
                    else rec_renders.get(f_num, workload_render)
                )
                if cmp_hash != f_obs.render_hash:
                    win_render_ok = False
                    reasons.append(f"frame {f_num}: render_hash diverged from device")

        if not (has_workload_check or has_frame_check):
            unchecked.add(f_num)
        if not (win_cf_ok and win_render_ok):
            divergent_frames.add(f_num)
        else:
            kept.append(
                lr.FrameTraceWindow(
                    frame=win.frame,
                    runs=win.runs,
                    anchor_us=anchor_us,
                    phase=win.phase,
                )
            )

    has_device_check = has_workload_check or any(win.frame not in unchecked for win in trace.windows)
    if has_device_check and unchecked:
        divergent_frames.update(unchecked)
        reasons.extend(f"frame {frame}: no device check" for frame in sorted(unchecked))
        kept = [win for win in kept if win.frame not in unchecked]

    divergent_sorted = tuple(sorted(divergent_frames))
    if strict and (divergent_sorted or not cf_ok_global or not render_ok_global):
        raise TraceValidationError(
            "; ".join(reasons) or f"divergent windows: {divergent_sorted}",
            divergent_windows=divergent_sorted,
        )

    # Timing-only observations (anchor_us without control-flow or render checks)
    # cannot claim §4 device validation; attach anchors but keep hypothetical.
    if not has_device_check:
        if strict:
            raise TraceValidationError(
                "device observation contains neither control-flow counts nor render_hash",
                divergent_windows=(),
            )
        timing_unknowns = tuple(
            dict.fromkeys((*trace.unknowns, "hypothetical_stream", "missing_control_flow_or_render_check"))
        )
        anchored_hypo = lr.TraceRecord(
            diagnostic_image_sha256=trace.diagnostic_image_sha256,
            workload_id=trace.workload_id,
            evidence_level="ordered",
            sampling_method=trace.sampling_method,
            rate_hz=trace.rate_hz,
            lost_events=trace.lost_events,
            symbols=trace.symbols,
            spans=trace.spans,
            sampled_paths=trace.sampled_paths,
            device_validated=False,
            has_device_observation=True,
            simulator_self_check_only=False,
            control_flow_matched=False,
            render_output_matched=False,
            unknowns=timing_unknowns,
            windows=tuple(kept),
            trace_source=trace.trace_source,
        )
        return TraceValidationResult(
            trace=anchored_hypo,
            status="hypothetical",
            kept_windows=tuple(kept),
            divergent_windows=(),
            reasons=("missing_control_flow_or_render_check",),
        )

    cleaned_unknowns = [
        u for u in trace.unknowns
        if u not in ("hypothetical_stream", "missing_control_flow_or_render_check")
    ]
    for f_num in divergent_sorted:
        cleaned_unknowns.append(f"discarded_divergent_window:{f_num}")

    if not kept or not cf_ok_global or not render_ok_global:
        failed_trace = lr.TraceRecord(
            diagnostic_image_sha256=trace.diagnostic_image_sha256,
            workload_id=trace.workload_id,
            evidence_level="ordered",
            sampling_method=trace.sampling_method,
            rate_hz=trace.rate_hz,
            lost_events=trace.lost_events,
            symbols=trace.symbols,
            spans=trace.spans,
            sampled_paths=trace.sampled_paths,
            device_validated=False,
            has_device_observation=True,
            simulator_self_check_only=False,
            control_flow_matched=cf_ok_global and not divergent_sorted,
            render_output_matched=render_ok_global and not divergent_sorted,
            unknowns=tuple(dict.fromkeys((*cleaned_unknowns, "divergent_stream"))),
            windows=tuple(kept),
            trace_source=trace.trace_source,
        )
        return TraceValidationResult(
            trace=failed_trace,
            status="divergent",
            kept_windows=tuple(kept),
            divergent_windows=divergent_sorted,
            reasons=tuple(reasons),
        )

    validated_trace = lr.TraceRecord(
        diagnostic_image_sha256=trace.diagnostic_image_sha256,
        workload_id=trace.workload_id,
        evidence_level="ordered",
        sampling_method=trace.sampling_method,
        rate_hz=trace.rate_hz,
        lost_events=trace.lost_events,
        symbols=trace.symbols,
        spans=trace.spans,
        sampled_paths=trace.sampled_paths,
        device_validated=True,
        has_device_observation=True,
        simulator_self_check_only=False,
        control_flow_matched=True,
        render_output_matched=True,
        unknowns=tuple(dict.fromkeys(cleaned_unknowns)),
        windows=tuple(kept),
        trace_source=trace.trace_source,
    )
    return TraceValidationResult(
        trace=validated_trace,
        status="validated",
        kept_windows=tuple(kept),
        divergent_windows=divergent_sorted,
        reasons=tuple(reasons),
    )


SHT_SYMTAB = 2
SHT_STRTAB = 3
SHF_ALLOC = 0x2
_UNICORN_STOP_ADDR = 0x0007FFF0
_ITCM_BASE = 0x00000000
_ITCM_SIZE = 0x00080000
_DTCM_BASE = 0x20000000
_DTCM_SIZE = 0x00080000
_RAM2_BASE = 0x20200000
_RAM2_SIZE = 0x00080000
_FLASH_BASE = 0x60000000
_SCS_BASE = 0xE0000000
_SCS_SIZE = 0x00100000
_CPACR_ADDR = 0xE000ED88
_MMIO_BASE = 0x40000000
_MMIO_END = 0x40500000
# Pixel is 3 x uint16_t (6 bytes); 288 x 144 x 6 = 248,832 B.
_CANVAS_BYTES = 288 * 144 * 6
_DEFAULT_MAX_INSNS_PER_CALL = 100_000_000
DEFAULT_TRACE_FRAMES: tuple[int, ...] = (2, 16, 48)
_BUILD_IDX_RE = re.compile(r"build idx=(\d+)\b")


def write_trace_json(path: Path, payload: Mapping[str, Any]) -> None:
    """Write a trace JSON atomically, using compact gzip when suffix is `.gz`."""
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = path.with_name(f"{path.name}.tmp.{id(payload)}")
    raw = (json.dumps(payload, sort_keys=True, separators=(",", ":")) + "\n").encode("utf-8")
    try:
        if path.suffix.lower() == ".gz":
            with tmp_path.open("wb") as handle, gzip.GzipFile(
                filename="", mode="wb", fileobj=handle, compresslevel=5, mtime=0
            ) as stream:
                stream.write(raw)
        else:
            tmp_path.write_bytes(raw)
        tmp_path.replace(path)
    except Exception:
        if tmp_path.exists():
            tmp_path.unlink(missing_ok=True)
        raise


def read_trace_json(path: Path) -> dict[str, Any]:
    """Read a plain `.json` or gzip-compressed `.json.gz` trace record."""
    if path.suffix.lower() == ".gz":
        with gzip.open(path, "rb") as handle:
            data = json.loads(handle.read().decode("utf-8"))
    else:
        data = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(data, dict):
        raise ValueError(f"{path}: expected top-level JSON object")
    return data


def unicorn_available() -> bool:
    """Return True when the optional `unicorn` ARMv7E-M JIT engine is importable."""
    try:
        import unicorn  # noqa: F401
        return True
    except ImportError:
        return False


def _import_unicorn() -> tuple[Any, Any]:
    try:
        import unicorn
        from unicorn import arm_const
    except ImportError as exc:
        raise TraceCaptureError(
            "unicorn is not installed; install unicorn>=2.1 to trace shipping ARMv7E-M ELFs"
        ) from exc
    return unicorn, arm_const


def read_elf_symbols(elf_bytes: bytes) -> dict[str, tuple[int, int]]:
    """Read defined ELF32 symbol table entries as `{name: (address, size)}`."""
    if len(elf_bytes) < 52 or elf_bytes[:4] != b"\x7fELF":
        raise TraceCaptureError("input is not an ELF32 binary")
    shoff = struct.unpack_from("<I", elf_bytes, 32)[0]
    shentsize, shnum = struct.unpack_from("<HH", elf_bytes, 46)
    if shoff == 0 or shnum == 0 or shoff + shnum * shentsize > len(elf_bytes):
        raise TraceCaptureError("ELF32 has no valid section header table")

    headers = [
        struct.unpack_from("<IIIIIIIIII", elf_bytes, shoff + idx * shentsize)
        for idx in range(shnum)
    ]
    symbols: dict[str, tuple[int, int]] = {}
    for hdr in headers:
        sh_type, _flags, _addr, sh_offset, sh_size, sh_link, _info, _align, sh_entsize = hdr[1:]
        if sh_type != SHT_SYMTAB or sh_entsize < 16 or sh_link >= len(headers):
            continue
        str_off = headers[sh_link][4]
        str_size = headers[sh_link][5]
        strtab = elf_bytes[str_off : str_off + str_size]
        count = sh_size // sh_entsize
        for idx in range(count):
            st_name, st_value, st_size, _st_info, _st_other, st_shndx = struct.unpack_from(
                "<IIIBBH", elf_bytes, sh_offset + idx * sh_entsize
            )
            if st_shndx == 0 or st_name == 0 or st_name >= len(strtab):
                continue
            end = strtab.find(b"\0", st_name)
            if end <= st_name:
                continue
            name = strtab[st_name:end].decode("utf-8", "replace")
            if name not in symbols or st_size > symbols[name][1]:
                symbols[name] = (int(st_value), int(st_size))
    return symbols


def _read_alloc_progbits(elf_bytes: bytes) -> list[tuple[str, int, bytes]]:
    """Return `(name, vma, payload)` for every `SHF_ALLOC | SHT_PROGBITS` section."""
    shoff = struct.unpack_from("<I", elf_bytes, 32)[0]
    shentsize, shnum, shstrndx = struct.unpack_from("<HHH", elf_bytes, 46)
    headers = [
        struct.unpack_from("<IIIIIIIIII", elf_bytes, shoff + idx * shentsize)
        for idx in range(shnum)
    ]
    str_off, str_size = headers[shstrndx][4], headers[shstrndx][5]
    strtab = elf_bytes[str_off : str_off + str_size]
    out: list[tuple[str, int, bytes]] = []
    for name_off, kind, flags, addr, offset, size, *_rest in headers:
        if kind != SHT_PROGBITS or (flags & SHF_ALLOC) == 0 or size <= 0:
            continue
        if offset + size > len(elf_bytes):
            raise TraceCaptureError(f"truncated ELF section at offset 0x{offset:x}")
        end = strtab.find(b"\0", name_off)
        name = strtab[name_off:end].decode("utf-8", "replace") if end > name_off else ""
        out.append((name, int(addr), elf_bytes[offset : offset + size]))
    return out


def _find_symbol(
    symbols: Mapping[str, tuple[int, int]],
    *,
    exact: Sequence[str] = (),
    contains: Sequence[str] = (),
    exclude: Sequence[str] = ("_veneer",),
) -> tuple[str, int, int] | None:
    for name in exact:
        if name in symbols:
            addr, size = symbols[name]
            return name, addr, size
    for name, (addr, size) in symbols.items():
        if any(bad in name for bad in exclude):
            continue
        if all(part in name for part in contains):
            return name, addr, size
    return None


def _decode_buffer_free_offsets(uc: Any, buffer_free_addr: int) -> tuple[int, int]:
    """Decode `(prev_offset, next_offset)` from `Effect::buffer_free()` Thumb-2 code."""
    addr = buffer_free_addr & ~1
    raw = bytes(uc.mem_read(addr, 24))
    offsets: list[int] = []
    pos = 0
    while pos + 2 <= len(raw) and len(offsets) < 2:
        hw1 = struct.unpack_from("<H", raw, pos)[0]
        is_wide = (hw1 & 0xF800) in (0xE800, 0xF000, 0xF800)
        if is_wide:
            if pos + 4 > len(raw):
                break
            hw2 = struct.unpack_from("<H", raw, pos + 2)[0]
            # Thumb-2 LDR.W Rt, [R0, #imm12]: 0xF8D0, (Rt << 12) | imm12
            if hw1 == 0xF8D0:
                offsets.append(hw2 & 0xFFF)
            pos += 4
        else:
            pos += 2
    if len(offsets) != 2:
        raise TraceCaptureError(
            f"failed to decode Effect::buffer_free() prev/next offsets at 0x{addr:08x} "
            f"(decoded {offsets})"
        )
    return offsets[0], offsets[1]


@dataclass(frozen=True)
class UnicornTraceCapture:
    """Result of tracing one shipping Phantasm effect through Unicorn Cortex-M7."""

    effect: str
    slot_index: int
    workload_id: str
    trace: lr.TraceRecord
    frame_records: tuple[FrameExecutionResult, ...]
    traced_frames: tuple[int, ...]
    warmup_frames: int
    wall_seconds: float
    flash_blocks_recorded: int


class UnicornPhantasmTracer:
    """Execute shipping Phantasm ARMv7E-M ELF bytes via Unicorn Cortex-M7 JIT.

    Boots `.text.itcm`, `.data`, `.bss`, `.bss.dma`, and FLASH once, runs
    `__init_array` + `init_geometry_luts()` + `configure_segment()`, and
    snapshots post-init DTCM/RAM2 so each of the 46 playlist effects resets
    cleanly in milliseconds before tracing target frames.
    """

    def __init__(
        self,
        elf_path: Path | str,
        manifest: Mapping[str, Any],
        *,
        segment: int = 0,
        rpm: int = 480,
        verify_manifest_digests: bool = True,
    ) -> None:
        unicorn, arm_const = _import_unicorn()
        self._unicorn = unicorn
        self._arm = arm_const
        self.elf_path = Path(elf_path)
        self.manifest = manifest
        self.segment = int(segment)
        self.rpm = int(rpm)
        self._frame_us = 30_000_000 // max(1, self.rpm)

        elf_bytes = self.elf_path.read_bytes()
        self.elf_sha256 = hashlib.sha256(elf_bytes).hexdigest()
        self.address_map = SelectorAddressMap.from_manifest(manifest)
        self.symbols = read_elf_symbols(elf_bytes)
        self.playlist = self._resolve_playlist(manifest)

        self._uc = unicorn.Uc(unicorn.UC_ARCH_ARM, unicorn.UC_MODE_THUMB)
        if hasattr(arm_const, "UC_CPU_ARM_CORTEX_M7"):
            self._uc.ctl_set_cpu_model(arm_const.UC_CPU_ARM_CORTEX_M7)

        alloc_sections = _read_alloc_progbits(elf_bytes)
        flash_end = _FLASH_BASE + 0x00200000
        for _name, addr, payload in alloc_sections:
            if addr >= _FLASH_BASE:
                end = (addr + len(payload) + 0xFFF) & ~0xFFF
                if end > flash_end:
                    flash_end = end
        self._flash_end = flash_end

        self._uc.mem_map(_ITCM_BASE, _ITCM_SIZE)
        self._uc.mem_map(_DTCM_BASE, _DTCM_SIZE)
        self._uc.mem_map(_RAM2_BASE, _RAM2_SIZE)
        self._uc.mem_map(_FLASH_BASE, self._flash_end - _FLASH_BASE)
        self._uc.mem_map(_SCS_BASE, _SCS_SIZE)

        for _name, addr, payload in alloc_sections:
            self._uc.mem_write(addr, payload)

        if verify_manifest_digests:
            self._verify_manifest_bytes()

        # Enable Cortex-M7 VFPv5-D16 (CP10 + CP11 full access).
        self._write_u32(_CPACR_ADDR, 0x00F00000)
        if hasattr(arm_const, "UC_ARM_REG_C1_C0_2"):
            try:
                self._uc.reg_write(arm_const.UC_ARM_REG_C1_C0_2, 0x00F00000)
            except Exception:
                pass
        if hasattr(arm_const, "UC_ARM_REG_FPEXC"):
            try:
                self._uc.reg_write(arm_const.UC_ARM_REG_FPEXC, 0x40000000)
            except Exception:
                pass

        self._resolve_required_symbols()
        self._prev_off, self._next_off = _decode_buffer_free_offsets(
            self._uc, self._sym_buffer_free
        )

        self._sim_us = 0
        self._fatal_error: str | None = None
        self._install_runtime_hooks()
        self._boot_and_snapshot()

    @staticmethod
    def _resolve_playlist(manifest: Mapping[str, Any]) -> tuple[str, ...]:
        raw = manifest.get("playlist")
        if isinstance(raw, Sequence) and not isinstance(raw, (str, bytes)) and raw:
            return tuple(str(x) for x in raw)
        return ()

    def _verify_manifest_bytes(self) -> None:
        for entry in self.address_map.ranges:
            if not entry.sha256:
                continue
            blob = bytes(self._uc.mem_read(entry.start, entry.end - entry.start))
            digest = hashlib.sha256(blob).hexdigest()
            if digest != entry.sha256:
                raise TraceCaptureError(
                    f"shipping byte sha256 mismatch for {entry.selector!r}: "
                    f"{digest} != {entry.sha256}"
                )

    def _must_find(
        self,
        label: str,
        *,
        exact: Sequence[str] = (),
        contains: Sequence[str] = (),
    ) -> tuple[int, int]:
        hit = _find_symbol(self.symbols, exact=exact, contains=contains)
        if hit is None:
            raise TraceCaptureError(f"shipping ELF is missing required symbol for {label}")
        return hit[1], hit[2]

    def _resolve_required_symbols(self) -> None:
        self._estack, _ = self._must_find("_estack", exact=("_estack",))
        self._init_array_start, _ = self._must_find(
            "__init_array_start", exact=("__init_array_start",)
        )
        self._init_array_end, _ = self._must_find(
            "__init_array_end", exact=("__init_array_end",)
        )
        self._sym_init_luts, _ = self._must_find(
            "init_geometry_luts", contains=("init_geometry_luts",)
        )
        self._sym_configure_segment, _ = self._must_find(
            "configure_segment", contains=("POVSegmented", "configure_segment")
        )
        self._sym_segment_id, _ = self._must_find(
            "segment_id", contains=("POVSegmented", "segment_id")
        )
        self._sym_handoff, handoff_size = self._must_find(
            "handoff", contains=("POVSegmented", "handoff")
        )
        if handoff_size != 28:
            raise TraceCaptureError(f"unexpected POVSegmented handoff size: {handoff_size} bytes")
        self._sym_factories, self._factories_size = self._must_find(
            "EFFECT_FACTORIES", contains=("EFFECT_FACTORIES",)
        )
        self._sym_seeds, _ = self._must_find(
            "HS_PHANTASM_EFFECT_SEEDS", contains=("HS_PHANTASM_EFFECT_SEEDS",)
        )
        self._sym_build_lambda, _ = self._must_find(
            "run_show effect builder lambda",
            contains=("POVSegmented", "run_show", "UlvE1_clEv"),
        )
        self._sym_buffer_a, buf_a_size = self._must_find(
            "Effect::buffer_a", exact=("_ZN6Effect8buffer_aE",)
        )
        self._sym_buffer_b, _ = self._must_find(
            "Effect::buffer_b", exact=("_ZN6Effect8buffer_bE",)
        )
        self._canvas_bytes = buf_a_size if buf_a_size > 0 else _CANVAS_BYTES
        self._sym_buffer_free, _ = self._must_find(
            "Effect::buffer_free", exact=("_ZNK6Effect11buffer_freeEv",)
        )
        systick_hit = _find_symbol(self.symbols, exact=("systick_millis_count",))
        self._sym_systick_millis = systick_hit[1] if systick_hit is not None else None
        self._max_insns_per_call = _DEFAULT_MAX_INSNS_PER_CALL
        self.roster_count = self._factories_size // 4 if self._factories_size >= 4 else len(self.playlist)

    def _read_u32(self, addr: int) -> int:
        return struct.unpack("<I", bytes(self._uc.mem_read(addr, 4)))[0]

    def _write_u32(self, addr: int, val: int) -> None:
        self._uc.mem_write(addr, struct.pack("<I", val & MASK32))

    def _read_cstr(self, addr: int, max_len: int = 160) -> str:
        if addr == 0:
            return "<null>"
        try:
            raw = bytes(self._uc.mem_read(addr, max_len))
        except Exception:
            return f"<unreadable@0x{addr:08x}>"
        end = raw.find(b"\0")
        if end >= 0:
            raw = raw[:end]
        return raw.decode("utf-8", "replace")

    def _install_runtime_hooks(self) -> None:
        uc = self._uc
        unicorn = self._unicorn
        arm = self._arm

        # Allow peripheral MMIO reads/writes in 0x40000000..0x40500000 to return 0.
        def _on_unmapped(u: Any, access: int, address: int, size: int, value: int, _ud: Any) -> bool:
            if _MMIO_BASE <= address < _MMIO_END:
                page = address & ~0xFFF
                u.mem_map(page, 0x1000)
                return True
            self._fatal_error = (
                f"unmapped memory access={access} addr=0x{address:08x} size={size} "
                f"pc=0x{u.reg_read(arm.UC_ARM_REG_PC):08x}"
            )
            return False

        uc.hook_add(
            unicorn.UC_HOOK_MEM_READ_UNMAPPED | unicorn.UC_HOOK_MEM_WRITE_UNMAPPED,
            _on_unmapped,
        )

        # Hook hs::check_fail to surface exact assertion message immediately.
        chk = _find_symbol(self.symbols, exact=("_ZN2hs10check_failEPKcS1_z",))
        if chk is not None:
            chk_addr = chk[1] & ~1

            def _on_check_fail(u: Any, _addr: int, _size: int, _ud: Any) -> None:
                cond = self._read_cstr(u.reg_read(arm.UC_ARM_REG_R0))
                fmt = self._read_cstr(u.reg_read(arm.UC_ARM_REG_R1))
                self._fatal_error = f"HS_CHECK failed: cond={cond!r} msg={fmt!r}"
                u.emu_stop()

            uc.hook_add(unicorn.UC_HOOK_CODE, _on_check_fail, begin=chk_addr, end=chk_addr)

        # No-op stubs for serial/logging/delay/yield if any effect calls them.
        noop_targets = [
            "_ZN2hs3logEPKcz",
            "_ZN2hs12log_fragmentEPKcz",
            "delay",
            "yield",
        ]
        for sym_name in noop_targets:
            hit = _find_symbol(self.symbols, exact=(sym_name,))
            if hit is None:
                continue
            target = hit[1] & ~1

            def _on_noop(u: Any, _addr: int, _size: int, _ud: Any) -> None:
                u.reg_write(arm.UC_ARM_REG_PC, u.reg_read(arm.UC_ARM_REG_LR))

            uc.hook_add(unicorn.UC_HOOK_CODE, _on_noop, begin=target, end=target)

        # Deterministic micros() / millis() returning simulated frame time.
        micros_hit = _find_symbol(self.symbols, exact=("micros",))
        if micros_hit is not None:
            target = micros_hit[1] & ~1

            def _on_micros(u: Any, _addr: int, _size: int, _ud: Any) -> None:
                u.reg_write(arm.UC_ARM_REG_R0, self._sim_us & MASK32)
                u.reg_write(arm.UC_ARM_REG_PC, u.reg_read(arm.UC_ARM_REG_LR))

            uc.hook_add(unicorn.UC_HOOK_CODE, _on_micros, begin=target, end=target)

    def _sync_sim_clocks(self) -> None:
        if self._sym_systick_millis is not None:
            self._write_u32(self._sym_systick_millis, (self._sim_us // 1000) & MASK32)
        self._write_u32(DWT_CYCCNT_ADDR, (self._sim_us * 600) & MASK32)

    def _call(self, fn_addr: int, *, r0: int = 0, r1: int = 0, r2: int = 0, r3: int = 0) -> int:
        uc = self._uc
        arm = self._arm
        self._fatal_error = None
        self._sync_sim_clocks()
        uc.reg_write(arm.UC_ARM_REG_R0, r0 & MASK32)
        uc.reg_write(arm.UC_ARM_REG_R1, r1 & MASK32)
        uc.reg_write(arm.UC_ARM_REG_R2, r2 & MASK32)
        uc.reg_write(arm.UC_ARM_REG_R3, r3 & MASK32)
        uc.reg_write(arm.UC_ARM_REG_LR, (_UNICORN_STOP_ADDR | 1) & MASK32)
        try:
            uc.emu_start(fn_addr | 1, _UNICORN_STOP_ADDR, count=self._max_insns_per_call)
        except Exception as exc:
            if self._fatal_error:
                raise TraceCaptureError(self._fatal_error) from exc
            pc = uc.reg_read(arm.UC_ARM_REG_PC)
            lr_val = uc.reg_read(arm.UC_ARM_REG_LR)
            sp = uc.reg_read(arm.UC_ARM_REG_SP)
            raise TraceCaptureError(
                f"Unicorn execution failed at pc=0x{pc:08x} lr=0x{lr_val:08x} sp=0x{sp:08x}: {exc}"
            ) from exc
        if self._fatal_error:
            raise TraceCaptureError(self._fatal_error)
        end_pc = int(uc.reg_read(arm.UC_ARM_REG_PC)) & ~1
        if end_pc != _UNICORN_STOP_ADDR:
            raise TraceCaptureError(
                f"Unicorn call exceeded instruction cap ({self._max_insns_per_call}) at pc=0x{end_pc:08x}"
            )
        return int(uc.reg_read(arm.UC_ARM_REG_R0))

    def _boot_and_snapshot(self) -> None:
        self._uc.reg_write(self._arm.UC_ARM_REG_SP, self._estack & ~7)
        for ptr_addr in range(self._init_array_start, self._init_array_end, 4):
            fn = self._read_u32(ptr_addr)
            if fn:
                self._call(fn)
        self._write_u32(self._sym_segment_id, self.segment)
        self._call(self._sym_configure_segment)
        self._call(self._sym_init_luts)

        self._dtcm_snap_size = self._estack - _DTCM_BASE
        self._dtcm_snapshot = bytes(self._uc.mem_read(_DTCM_BASE, self._dtcm_snap_size))
        self._ram2_snapshot = bytes(self._uc.mem_read(_RAM2_BASE, _RAM2_SIZE))

    def _restore_snapshot(self) -> None:
        arm = self._arm
        self._uc.mem_write(_DTCM_BASE, self._dtcm_snapshot)
        self._uc.mem_write(_RAM2_BASE, self._ram2_snapshot)
        for reg_name in (
            "UC_ARM_REG_R0", "UC_ARM_REG_R1", "UC_ARM_REG_R2", "UC_ARM_REG_R3",
            "UC_ARM_REG_R4", "UC_ARM_REG_R5", "UC_ARM_REG_R6", "UC_ARM_REG_R7",
            "UC_ARM_REG_R8", "UC_ARM_REG_R9", "UC_ARM_REG_R10", "UC_ARM_REG_R11",
            "UC_ARM_REG_R12", "UC_ARM_REG_FPSCR",
        ):
            reg = getattr(arm, reg_name, None)
            if reg is not None:
                self._uc.reg_write(reg, 0)
        for idx in range(16):
            dreg = getattr(arm, f"UC_ARM_REG_D{idx}", None)
            if dreg is not None:
                self._uc.reg_write(dreg, 0)
        if hasattr(arm, "UC_ARM_REG_CPSR"):
            # Clear NZCV flags while preserving Thumb mode bit (T=0x20).
            self._uc.reg_write(arm.UC_ARM_REG_CPSR, 0x30)
        self._uc.reg_write(arm.UC_ARM_REG_SP, (self._estack - 64) & ~7)
        self._sim_us = 0
        self._sync_sim_clocks()

    def resolve_slot(self, effect_or_slot: str | int) -> tuple[int, str]:
        """Resolve an effect name or zero-based slot index to `(slot_index, effect_name)`."""
        if isinstance(effect_or_slot, int):
            slot = effect_or_slot
            if slot < 0 or slot >= self.roster_count:
                raise ValueError(f"slot index {slot} out of range 0..{self.roster_count - 1}")
            name = self.playlist[slot] if slot < len(self.playlist) else f"slot_{slot}"
            return slot, name
        name = str(effect_or_slot)
        if name in self.playlist:
            return self.playlist.index(name), name
        raise ValueError(f"effect {name!r} is not in manifest playlist ({len(self.playlist)} entries)")

    def _compress_blocks_to_window(
        self,
        frame_num: int,
        blocks: Sequence[tuple[int, int]],
    ) -> tuple[lr.FrameTraceWindow, FrameExecutionResult]:
        runs: list[lr.ByteRun] = []
        block_counts: Counter[str] = Counter()
        for addr, size in blocks:
            if size <= 0:
                continue
            sel, rel_off = self.address_map.resolve(addr, size)
            block_counts[f"{sel}+{rel_off}"] += 1
            if runs:
                prev = runs[-1]
                if (
                    prev.selector == sel
                    and prev.offset == rel_off
                    and prev.length == size
                ):
                    runs[-1] = lr.ByteRun(
                        selector=prev.selector,
                        offset=prev.offset,
                        length=prev.length,
                        repeat=prev.repeat + 1,
                    )
                    continue
                if (
                    prev.repeat == 1
                    and prev.selector == sel
                    and prev.offset + prev.length == rel_off
                ):
                    runs[-1] = lr.ByteRun(
                        selector=prev.selector,
                        offset=prev.offset,
                        length=prev.length + size,
                    )
                    continue
            runs.append(lr.ByteRun(selector=sel, offset=rel_off, length=size))
        window = lr.FrameTraceWindow(
            frame=frame_num,
            runs=tuple(runs),
            phase="live",
        )
        record = FrameExecutionResult(
            frame=frame_num,
            window=window,
            step_count=len(blocks),
            return_value=0,
            branch_counts={},
            block_counts=dict(block_counts),
            data_accesses=DataAccessSummary(),
        )
        return window, record

    def _hash_active_framebuffer(self, effect_ptr: int) -> str:
        next_idx = self._read_u32(effect_ptr + self._next_off)
        buf_addr = self._sym_buffer_b if (next_idx & 1) else self._sym_buffer_a
        pixels = bytes(self._uc.mem_read(buf_addr, self._canvas_bytes))
        return hashlib.sha256(pixels).hexdigest()

    def trace_effect(
        self,
        effect_or_slot: str | int,
        *,
        frames: Sequence[int] = DEFAULT_TRACE_FRAMES,
        workload_id: str | None = None,
    ) -> UnicornTraceCapture:
        """Trace target 1-based frames of one shipping Phantasm effect.

        Intermediate frames between traced targets execute unhooked at full JIT
        speed so later peak/ripple frames can be reached without recording overhead.
        """
        t0 = time.perf_counter()
        slot_idx, effect_name = self.resolve_slot(effect_or_slot)
        raw_frames = [int(f) for f in frames]
        if any(f < 2 for f in raw_frames):
            raise ValueError(
                f"traced live frames must be >= 2 (frame 1 is setup-only): got {raw_frames}"
            )
        target_frames = tuple(sorted(set(raw_frames)))
        if not target_frames:
            raise ValueError("frames must contain at least one live frame index >= 2")
        max_frame = target_frames[-1]
        target_set = set(target_frames)

        self._restore_snapshot()

        # Lay out the 3-word closure struct for run_show::{lambda()#3}::operator()()
        # in scratch DTCM right above the reset stack pointer.
        scratch = (self._estack - 48) & ~7
        idx_addr = scratch
        seeds_ptr_addr = scratch + 4
        closure_addr = scratch + 8
        self._write_u32(idx_addr, slot_idx)
        self._write_u32(seeds_ptr_addr, self._sym_seeds)
        self._write_u32(closure_addr, idx_addr)
        self._write_u32(closure_addr + 4, seeds_ptr_addr)
        self._write_u32(closure_addr + 8, self._sym_factories)

        flash_lo = _FLASH_BASE
        flash_hi = self._flash_end
        windows: list[lr.FrameTraceWindow] = []
        frame_records: list[FrameExecutionResult] = []
        total_flash_blocks = 0
        warmup_count = 0

        def _run_traced_call(fn_addr: int, arg0: int, frame_num: int) -> int:
            nonlocal total_flash_blocks
            blocks: list[tuple[int, int]] = []

            def _on_block(_u: Any, addr: int, size: int, _ud: Any) -> None:
                blocks.append((addr, size))

            # Flush cached FLASH translation blocks so hooks fire even for
            # blocks already JIT-compiled during unhooked warmup frames.
            if hasattr(self._uc, "ctl_remove_cache"):
                self._uc.ctl_remove_cache(flash_lo, flash_hi)
            hook_id = self._uc.hook_add(
                self._unicorn.UC_HOOK_BLOCK,
                _on_block,
                begin=flash_lo,
                end=flash_hi - 1,
            )
            try:
                ret = self._call(fn_addr, r0=arg0)
            finally:
                self._uc.hook_del(hook_id)
                if hasattr(self._uc, "ctl_remove_cache"):
                    self._uc.ctl_remove_cache(flash_lo, flash_hi)
            total_flash_blocks += len(blocks)
            win, rec = self._compress_blocks_to_window(frame_num, blocks)
            windows.append(win)
            frame_records.append(rec)
            return ret

        # Frame 1: construct effect and prime segment frame via shipping lambda.
        if 1 in target_set:
            cur_ptr = _run_traced_call(self._sym_build_lambda, closure_addr, 1)
            rhash = self._hash_active_framebuffer(cur_ptr)
            rec = frame_records[-1]
            frame_records[-1] = FrameExecutionResult(
                frame=rec.frame,
                window=rec.window,
                step_count=rec.step_count,
                return_value=rec.return_value,
                branch_counts=rec.branch_counts,
                block_counts=rec.block_counts,
                data_accesses=rec.data_accesses,
                render_hash=rhash,
            )
        else:
            cur_ptr = self._call(self._sym_build_lambda, r0=closure_addr)
            warmup_count += 1

        if cur_ptr == 0:
            raise TraceCaptureError(f"effect factory for slot {slot_idx} ({effect_name}) returned NULL")

        vtable_ptr = self._read_u32(cur_ptr)
        draw_frame_fn = self._read_u32(vtable_ptr + 28)
        if not any(
            "10draw_frameEv" in name and (address & ~1) == (draw_frame_fn & ~1)
            for name, (address, _) in self.symbols.items()
        ):
            raise TraceCaptureError(f"vtable draw_frame slot points to 0x{draw_frame_fn:08x}")

        for frame_num in range(2, max_frame + 1):
            next_idx = self._read_u32(cur_ptr + self._next_off)
            self._write_u32(cur_ptr + self._prev_off, next_idx)
            win_idx = frame_num - 2
            arm_a_left = 1 - (win_idx & 1)
            self._write_u32(self._sym_handoff + 24, (win_idx << 1) | arm_a_left)
            self._sim_us = (frame_num - 1) * self._frame_us

            if frame_num in target_set:
                _run_traced_call(draw_frame_fn, cur_ptr, frame_num)
                rhash = self._hash_active_framebuffer(cur_ptr)
                rec = frame_records[-1]
                frame_records[-1] = FrameExecutionResult(
                    frame=rec.frame,
                    window=rec.window,
                    step_count=rec.step_count,
                    return_value=rec.return_value,
                    branch_counts=rec.branch_counts,
                    block_counts=rec.block_counts,
                    data_accesses=rec.data_accesses,
                    render_hash=rhash,
                )
            else:
                self._call(draw_frame_fn, r0=cur_ptr)
                warmup_count += 1

        wl_id = workload_id or f"{effect_name}:s{self.segment}"
        seen_selectors = tuple(
            dict.fromkeys(run.selector for win in windows for run in win.runs)
        )
        trace = lr.TraceRecord(
            diagnostic_image_sha256=self.elf_sha256,
            workload_id=wl_id,
            evidence_level="ordered",
            sampling_method="unicorn_cortex_m7_block",
            rate_hz=600_000_000,
            lost_events=lr.LostEvents(),
            symbols=seen_selectors,
            spans=(),
            device_validated=False,
            has_device_observation=False,
            simulator_self_check_only=False,
            control_flow_matched=False,
            render_output_matched=False,
            unknowns=("hypothetical_stream",),
            windows=tuple(windows),
            trace_source="armv7em_emulator",
        )
        return UnicornTraceCapture(
            effect=effect_name,
            slot_index=slot_idx,
            workload_id=wl_id,
            trace=trace,
            frame_records=tuple(frame_records),
            traced_frames=target_frames,
            warmup_frames=warmup_count,
            wall_seconds=time.perf_counter() - t0,
            flash_blocks_recorded=total_flash_blocks,
        )


def load_peak_frames_from_profile(
    profile_path: Path | str,
    *,
    roster: Sequence[str] | None = None,
) -> dict[str, tuple[int, ...]]:
    """Extract per-effect live target frame numbers (>= 2) from a CSV, serial log, or sweep dir.

    Supports:
    - Profile CSVs (`Effect`, `Peak frame` columns).
    - Real Phantasm serial logs (`build idx=<N>` mapped via `roster`, or `# effect <name>`)
      with `ft <us> <frame>` lines.
    - Sweep directories containing `full-sweep-*.log` files.
    """
    path = Path(profile_path)
    if not path.exists():
        raise FileNotFoundError(f"profile path not found: {path}")

    if path.is_dir():
        merged: dict[str, tuple[int, ...]] = {}
        for log_file in sorted(path.glob("full-sweep-*.log")):
            if log_file.name.endswith(".run.log"):
                continue
            merged.update(load_peak_frames_from_profile(log_file, roster=roster))
        return merged

    out: dict[str, tuple[int, ...]] = {}
    if path.suffix.lower() == ".csv":
        with path.open("r", encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle)
            for row in reader:
                effect = (row.get("Effect") or row.get("effect") or "").strip()
                raw_peak = (row.get("Peak frame") or row.get("peak_frame") or "").strip()
                if not effect or not raw_peak:
                    continue
                try:
                    peak = int(raw_peak)
                except ValueError:
                    continue
                if peak < 2:
                    continue
                frames = {peak}
                if peak > 2:
                    frames.add(peak - 1)
                out[effect] = tuple(sorted(frames))
        return out

    # Raw serial log with `build idx=<N>` (real Phantasm firmware) or `# effect <name>`.
    current_effect: str | None = None
    best_by_effect: dict[str, tuple[int, int]] = {}
    for raw_line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        line = raw_line.strip()
        if line.startswith("effect ") or line.startswith("# effect "):
            current_effect = line.split()[-1].strip()
        elif line.startswith("build idx="):
            match = _BUILD_IDX_RE.match(line)
            if match is not None and roster is not None:
                idx = int(match.group(1))
                current_effect = roster[idx] if 0 <= idx < len(roster) else None
        elif line.startswith("ft ") and current_effect is not None:
            parts = line.split()
            if len(parts) >= 3:
                try:
                    draw_us = int(parts[1])
                    frame_num = int(parts[2])
                except ValueError:
                    continue
                if frame_num >= 2:
                    prev = best_by_effect.get(current_effect)
                    if prev is None or draw_us > prev[0]:
                        best_by_effect[current_effect] = (draw_us, frame_num)
    for effect, (_us, peak) in best_by_effect.items():
        frames = {peak}
        if peak > 2:
            frames.add(peak - 1)
        out[effect] = tuple(sorted(frames))
    return out
