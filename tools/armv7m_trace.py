# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Shipping-object ARMv7E-M Thumb trace harness, DebugMonitor importer and validator."""

from __future__ import annotations

import bisect
from collections import Counter
from collections.abc import Callable, Iterable, Iterator, Mapping, Sequence
from dataclasses import dataclass, fields, replace
import gzip
import hashlib
import io
import json
from pathlib import Path
import re
import struct
import time
from typing import Any

from elf32 import SHT_PROGBITS, read_sections, read_symbols
from layout_cache import read_json_object, write_bytes_atomic
import layout_records as lr
from teensy_memory import CPU_CYCLES_PER_US, CPU_HZ, REGION_BOUNDS

WRITABLE_RANGES = (REGION_BOUNDS["DTCM"], REGION_BOUNDS["OCRAM"])

MASK32 = 0xFFFFFFFF
# Page size of the emulated memory.
PAGE_BYTES = 0x1000
DWT_CYCCNT_ADDR = 0xE0001004
DEMCR_ADDR = 0xE000EDFC
NON_DEVICE_OBSERVATION_SOURCES = frozenset({
    "simulator",
    "emulator",
    lr.EMULATOR_TRACE_SOURCE,
    "unicorn",
    lr.UNICORN_SAMPLING_METHOD,
    "self_check",
    "simulator_self_check",
})


class TraceCaptureError(RuntimeError):
    """Raised when shipping instruction bytes cannot be decoded, mapped or stepped."""


class TraceValidationError(ValueError):
    """Raised when an ordered trace diverges from device control-flow or render output."""


@dataclass(frozen=True)
class MappedRange:
    """Contiguous runtime address range mapped to one manifest selector."""

    start: int
    end: int
    selector: str
    sha256: str | None = None


class SelectorAddressMap:
    """Binary-searchable VMA-to-selector mapper derived from a layout audit manifest."""

    def __init__(self, ranges: Sequence[MappedRange], *, regions: Sequence[MappedRange] = ()) -> None:
        """Map `ranges`; `regions` are only digest-checked and may overlap them."""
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
        self._digest_ranges = (*self._ranges, *regions)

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
        ranges = [
            MappedRange(start=address, end=address + size, selector=selector, sha256=sha256)
            for selector, address, size, sha256 in lr.manifest_spans(manifest)
        ]
        regions: list[MappedRange] = []
        if itcm_ranges:
            for name, (addr, size) in itcm_ranges.items():
                sel = str(name) if lr.is_itcm(str(name)) else f"itcm:{name}"
                ranges.append(MappedRange(start=int(addr), end=int(addr) + int(size), selector=sel))
        if lr.ITCM_REGION in manifest.get("regions", {}):
            itcm_addr, itcm_size, itcm_sha = manifest["regions"][lr.ITCM_REGION]
            if int(itcm_size) > 0:
                (regions if itcm_ranges else ranges).append(
                    MappedRange(
                        start=int(itcm_addr),
                        end=int(itcm_addr) + int(itcm_size),
                        selector=f"itcm:{lr.ITCM_REGION}",
                        sha256=str(itcm_sha) if itcm_sha else None,
                    )
                )
        return cls(ranges, regions=regions)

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

    def verify_memory_digests(self, read: Callable[[int, int], bytes]) -> None:
        """Verify bytes from `read(address, size)` match every manifest SHA-256."""
        for entry in self._digest_ranges:
            if not entry.sha256:
                continue
            blob = read(entry.start, entry.end - entry.start)
            digest = hashlib.sha256(blob).hexdigest()
            if digest != entry.sha256:
                raise TraceCaptureError(
                    f"shipping byte sha256 mismatch for {entry.selector!r}: "
                    f"{digest} != {entry.sha256}"
                )


def align_page(address: int) -> int:
    """Return the start of the memory page that holds `address`."""
    return address & -PAGE_BYTES


def _page_chunks(address: int, size: int) -> Iterator[tuple[int, int, int, int]]:
    """Split a range at memory pages into (page id, page offset, position in the range, length)."""
    pos = 0
    while pos < size:
        cur = address + pos
        page_off = cur % PAGE_BYTES
        chunk = min(size - pos, PAGE_BYTES - page_off)
        yield cur // PAGE_BYTES, page_off, pos, chunk
        pos += chunk


class MemoryHarness:
    """Deterministic memory and MMIO backing store for shipping ARMv7E-M objects."""

    def __init__(
        self,
        segments: Mapping[int, bytes | bytearray],
    ) -> None:
        self._pages: dict[int, bytearray] = {}
        self._mapped_spans: list[tuple[int, int]] = []
        self.cycle_counter = 0
        self.demcr = 0

        self._mmio_reads: dict[int, Callable[[int, int], int]] = {
            DWT_CYCCNT_ADDR: lambda _a, _w: self.cycle_counter & MASK32,
            DEMCR_ADDR: lambda _a, _w: self.demcr & MASK32,
        }
        self._mmio_writes: dict[int, Callable[[int, int, int], None]] = {
            DWT_CYCCNT_ADDR: lambda _a, _w, val: setattr(self, "cycle_counter", val & MASK32),
            DEMCR_ADDR: lambda _a, _w, val: setattr(self, "demcr", val & MASK32),
        }

        for base, payload in segments.items():
            self.load_segment(int(base), bytes(payload))

    @classmethod
    def from_elf(cls, elf_or_bytes: bytes | Path) -> MemoryHarness:
        blob = elf_or_bytes.read_bytes() if isinstance(elf_or_bytes, Path) else bytes(elf_or_bytes)
        segments = {address: data for _, address, data in read_alloc_progbits(blob)}
        return cls(segments)

    def load_segment(self, address: int, data: bytes) -> None:
        if address < 0:
            raise ValueError("negative segment address")
        if not data:
            return
        self._mapped_spans.append((address, address + len(data)))
        for page_id, page_off, pos, chunk in _page_chunks(address, len(data)):
            page = self._pages.setdefault(page_id, bytearray(PAGE_BYTES))
            page[page_off : page_off + chunk] = data[pos : pos + chunk]

    def _is_writable(self, address: int, size: int) -> bool:
        end = address + size
        return any(lo <= address and end <= hi for lo, hi in WRITABLE_RANGES)

    def _is_readable(self, address: int, size: int) -> bool:
        if self._is_writable(address, size):
            return True
        end = address + size
        return any(lo <= address and end <= hi for lo, hi in self._mapped_spans)

    def read_bytes(self, address: int, size: int) -> bytes:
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
        out = bytearray(size)
        for page_id, page_off, pos, chunk in _page_chunks(address, size):
            page = self._pages.get(page_id)
            if page is not None:
                out[pos : pos + chunk] = page[page_off : page_off + chunk]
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
        for page_id, page_off, pos, chunk in _page_chunks(address, size):
            page = self._pages.setdefault(page_id, bytearray(PAGE_BYTES))
            page[page_off : page_off + chunk] = payload[pos : pos + chunk]

    def read_u8(self, address: int) -> int:
        return self.read_bytes(address, 1)[0]

    def read_u16(self, address: int) -> int:
        return int.from_bytes(self.read_bytes(address, 2), "little")

    def read_u32(self, address: int) -> int:
        return int.from_bytes(self.read_bytes(address, 4), "little")

    def write_u8(self, address: int, value: int) -> None:
        self.write_bytes(address, bytes((value & 0xFF,)))

    def write_u16(self, address: int, value: int) -> None:
        self.write_bytes(address, int(value & 0xFFFF).to_bytes(2, "little"))

    def write_u32(self, address: int, value: int) -> None:
        self.write_bytes(address, int(value & MASK32).to_bytes(4, "little"))

    def render_hash(self, address: int, length: int) -> str:
        """SHA-256 digest of a render output buffer in emulated RAM."""
        return hashlib.sha256(self.read_bytes(address, length)).hexdigest()


@dataclass(frozen=True)
class FrameExecutionResult:
    """Per-frame ordered byte-run trace, control-flow counters and render digest.

    `return_value` is r0, or None when the engine does not record it.
    """

    frame: int
    window: lr.FrameTraceWindow
    branch_counts: dict[str, int]
    block_counts: dict[str, int]
    return_value: int | None = None
    step_count: int | None = None
    render_hash: str | None = None


@dataclass(frozen=True)
class EmulatedWorkloadCapture:
    """Complete workload capture produced by `Armv7mEmulator`."""

    trace: lr.TraceRecord
    frames: tuple[FrameExecutionResult, ...]
    branch_counts: dict[str, int]
    block_counts: dict[str, int]
    frame_step_counts: dict[int, int]
    render_hashes: dict[int, str]


def _instruction_spans(windows: Iterable[lr.FrameTraceWindow]) -> tuple[lr.InstructionSpan, ...]:
    """Return the distinct byte ranges of `windows` in selector order."""
    addresses: dict[tuple[str, int, int], int] = {}
    for window in windows:
        for run in window.runs:
            assert run.diagnostic_address is not None
            addresses.setdefault((run.selector, run.offset, run.length), run.diagnostic_address)
    return tuple(
        lr.InstructionSpan(selector=sel, offset=off, size=length, diagnostic_address=diag_addr)
        for (sel, off, length), diag_addr in sorted(addresses.items())
    )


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
    if trace_source not in lr.DEBUG_MONITOR_TRACE_SOURCES:
        raise ValueError(f"unsupported debug monitor trace_source: {trace_source!r}")
    if not frames:
        raise ValueError("frames must not be empty")

    memory = (
        elf_or_memory
        if isinstance(elf_or_memory, MemoryHarness)
        else MemoryHarness.from_elf(elf_or_memory)
    )
    selector_map = SelectorAddressMap.from_manifest(manifest, itcm_ranges=itcm_ranges)
    selector_map.verify_memory_digests(memory.read_bytes)

    windows: list[lr.FrameTraceWindow] = []

    for frame_entry in frames:
        lr.check_keys(frame_entry, {"frame", "pcs", "anchor_us", "phase"}, "debug monitor frame keys")
        frame_num = lr.require_int(frame_entry["frame"], "frame")
        pcs = frame_entry["pcs"]
        if not isinstance(pcs, Iterable) or isinstance(pcs, (str, bytes)):
            raise ValueError(f"frame {frame_num}: pcs must be a sequence of addresses")
        events: list[tuple[str, int, int, int]] = []
        for raw_pc in pcs:
            addr = lr.require_int(raw_pc, "pcs") & ~1
            hw1 = memory.read_u16(addr)
            insn_size = lr.thumb_instruction_size(hw1)
            if insn_size == 4:
                memory.read_u16(addr + 2)
            selector, rel_off = selector_map.resolve(addr, insn_size)
            events.append((selector, rel_off, insn_size, addr))

        if not events:
            raise TraceCaptureError(f"frame {frame_num} contains zero stepped instructions")
        windows.append(
            lr.FrameTraceWindow(
                frame=frame_num,
                runs=lr.compress_executed_pc_runs(events),
                anchor_us=frame_entry.get("anchor_us"),
                phase=frame_entry.get("phase"),
            )
        )

    return lr.TraceRecord(
        diagnostic_image_sha256=diagnostic_image_sha256,
        workload_id=workload_id,
        evidence_level="ordered",
        sampling_method=trace_source,
        rate_hz=None,
        lost_events=lost_events or lr.LostEvents(),
        symbols=symbols,
        spans=_instruction_spans(windows),
        device_validated=False,
        has_device_observation=False,
        simulator_self_check_only=False,
        control_flow_matched=True,
        render_output_matched=True,
        unknowns=(lr.HYPOTHETICAL_STREAM_UNKNOWN,),
        windows=tuple(windows),
        trace_source=trace_source,
    )


@dataclass(frozen=True)
class DeviceFrameObservation:
    """Measured on-device control-flow counts, render digest and anchor timing for one frame."""

    anchor_us: float | None
    branch_counts: Mapping[str, int] | None
    block_counts: Mapping[str, int] | None
    step_count: int | None
    render_hash: str | None

    @property
    def has_check(self) -> bool:
        """Whether the frame holds a control-flow count or render hash, not only a timing."""
        return bool(
            self.branch_counts or self.block_counts or self.render_hash or self.step_count is not None
        )


@dataclass(frozen=True)
class DeviceWorkloadObservation:
    """On-device validation observations for one protected workload."""

    source: str
    frames: Mapping[int, DeviceFrameObservation]
    branch_counts: Mapping[str, int] | None
    block_counts: Mapping[str, int] | None
    frame_step_counts: Mapping[int, int] | None
    render_hash: str | None

    @property
    def has_check(self) -> bool:
        """Whether the workload holds counts or a render hash that apply to all of its frames."""
        return bool(self.branch_counts or self.block_counts or self.render_hash)

    def checks_any(self, frames: Iterable[int]) -> bool:
        """Whether board counts or render hashes cover one of `frames`."""
        if self.source.strip().lower() in NON_DEVICE_OBSERVATION_SOURCES:
            return False
        checked = {number for number, frame in self.frames.items() if frame.has_check}
        return self.has_check or not checked.union(self.frame_step_counts or ()).isdisjoint(frames)


@dataclass(frozen=True)
class TraceValidationResult:
    """Outcome of comparing a shipping ordered trace against device observations."""

    trace: lr.TraceRecord
    status: str
    reasons: tuple[str, ...]


# Capture metadata is accepted but never compared.
_OBSERVATION_KEYS = {field.name for field in fields(DeviceWorkloadObservation)} | {
    "predecessor", "setup_us", "complete",
}
_FRAME_OBSERVATION_KEYS = {field.name for field in fields(DeviceFrameObservation)} | {"frame"}


def _parse_frame_obs(frame_num: int, raw: Mapping[str, Any]) -> DeviceFrameObservation:
    lr.check_keys(raw, _FRAME_OBSERVATION_KEYS, f"frame {frame_num} observation keys")
    if int(raw.get("frame", frame_num)) != frame_num:
        raise ValueError(f"frame {frame_num}: observation names frame {raw['frame']!r}")
    return DeviceFrameObservation(
        anchor_us=raw.get("anchor_us"),
        branch_counts=raw.get("branch_counts"),
        block_counts=raw.get("block_counts"),
        step_count=None if raw.get("step_count") is None else lr.require_int(raw["step_count"], "step_count"),
        render_hash=raw.get("render_hash"),
    )


def read_device_observation(raw: Mapping[str, Any]) -> DeviceWorkloadObservation:
    """Parse a JSON device observation, rejecting unknown keys."""
    lr.check_keys(raw, _OBSERVATION_KEYS, "device observation keys")
    steps = raw.get("frame_step_counts")
    return DeviceWorkloadObservation(
        source=str(raw.get("source", lr.DEVICE_OBSERVATION_SOURCE)),
        frames={int(k): _parse_frame_obs(int(k), v) for k, v in raw.get("frames", {}).items()},
        branch_counts=raw.get("branch_counts"),
        block_counts=raw.get("block_counts"),
        frame_step_counts=None if steps is None else {
            int(k): lr.require_int(v, "frame_step_counts") for k, v in steps.items()
        },
        render_hash=raw.get("render_hash"),
    )


def _workload_counts_for_frame(
    trace: lr.TraceRecord,
    frame: int,
    name: str,
    workload_counts: Mapping[str, int],
) -> Mapping[str, int]:
    """Return workload totals as `frame`'s recorded counts.

    Raises ValueError when the trace has several windows.
    """
    if len(trace.windows) > 1:
        raise ValueError(
            f"frame {frame}: the trace has no per-frame {name}; "
            f"give them in the workload-level {name} observation"
        )
    return workload_counts


@dataclass(frozen=True)
class _RecordedTrace:
    """Capture data with external counts and render digests applied."""

    trace: lr.TraceRecord
    frames: Mapping[int, FrameExecutionResult]
    branch_counts: Mapping[str, int] | None
    block_counts: Mapping[str, int]
    frame_step_counts: Mapping[int, int]
    render_hashes: Mapping[int, str]
    render_hash: str | None
    unicorn: bool


@dataclass(frozen=True)
class _WindowComparison:
    """Frame-level evidence independent of the workload totals."""

    control_flow_matched: bool
    render_output_matched: bool
    anchor_us: float | None
    reasons: tuple[str, ...]
    checked: bool


def _compare_window(
    win: lr.FrameTraceWindow,
    obs: DeviceWorkloadObservation,
    recorded: _RecordedTrace,
) -> _WindowComparison:
    """Compare one window with its frame-specific device checks."""
    reasons: list[str] = []
    f_num = win.frame
    cf_ok = True
    render_ok = True
    anchor_us = win.anchor_us
    has_frame_check = False

    if obs.frame_step_counts is not None and f_num in obs.frame_step_counts:
        has_frame_check = True
        if recorded.frame_step_counts.get(f_num) != obs.frame_step_counts[f_num]:
            cf_ok = False
            reasons.append(f"frame {f_num}: step count diverged from device")

    if f_num in obs.frames:
        f_obs = obs.frames[f_num]
        if f_obs.anchor_us is not None:
            anchor_us = float(f_obs.anchor_us)
        has_frame_check = has_frame_check or f_obs.has_check
        f_rec = recorded.frames.get(f_num)
        if f_obs.branch_counts:
            if recorded.branch_counts is None:
                raise ValueError(f"frame {f_num}: Unicorn does not record branch_counts")
            cmp_branches = (
                f_rec.branch_counts
                if f_rec is not None and not recorded.unicorn
                else _workload_counts_for_frame(recorded.trace, f_num, "branch_counts", recorded.branch_counts)
            )
            if dict(f_obs.branch_counts) != dict(cmp_branches):
                cf_ok = False
                reasons.append(f"frame {f_num}: branch_counts diverged from device")
        if f_obs.block_counts:
            cmp_blocks = (
                f_rec.block_counts
                if f_rec is not None
                else _workload_counts_for_frame(recorded.trace, f_num, "block_counts", recorded.block_counts)
            )
            if dict(f_obs.block_counts) != dict(cmp_blocks):
                cf_ok = False
                reasons.append(f"frame {f_num}: block_counts diverged from device")
        if f_obs.step_count is not None:
            if recorded.unicorn and f_num not in recorded.frame_step_counts:
                raise ValueError(f"frame {f_num}: Unicorn does not record step_count")
            cmp_steps = (
                f_rec.step_count
                if f_rec is not None and not recorded.unicorn
                else recorded.frame_step_counts.get(f_num)
            )
            if cmp_steps != f_obs.step_count:
                cf_ok = False
                reasons.append(f"frame {f_num}: step_count diverged from device")
        if f_obs.render_hash is not None:
            cmp_hash = (
                f_rec.render_hash
                if (f_rec is not None and f_rec.render_hash is not None)
                else recorded.render_hashes.get(f_num, recorded.render_hash)
            )
            if cmp_hash != f_obs.render_hash:
                render_ok = False
                reasons.append(f"frame {f_num}: render_hash diverged from device")

    return _WindowComparison(cf_ok, render_ok, anchor_us, tuple(reasons), has_frame_check)


def validate_ordered_trace_against_device(
    capture_or_trace: EmulatedWorkloadCapture | UnicornTraceCapture | lr.TraceRecord,
    device_observation: DeviceWorkloadObservation | Mapping[str, Any] | None,
    *,
    recorded_branch_counts: Mapping[str, int] | None = None,
    recorded_block_counts: Mapping[str, int] | None = None,
    recorded_frame_step_counts: Mapping[int, int] | None = None,
    recorded_render_hashes: Mapping[int, str] | str | None = None,
    strict: bool = False,
) -> TraceValidationResult:
    """Validate ordered trace windows against real device control-flow and render outputs.

    With `strict`, raises TraceValidationError unless the device observation checks and
    matches every window.
    """
    unicorn = isinstance(capture_or_trace, UnicornTraceCapture)
    frame_by_num: dict[int, FrameExecutionResult] = {}
    cap_branches: Mapping[str, int] | None = {}
    cap_blocks: Mapping[str, int] = {}
    cap_steps: Mapping[int, int] = {}
    cap_renders: Mapping[int, str] = {}
    if isinstance(capture_or_trace, UnicornTraceCapture):
        trace = capture_or_trace.trace
        frame_by_num = {item.frame: item for item in capture_or_trace.frame_records}
        cap_branches = None
        block_totals: Counter[str] = Counter()
        for item in capture_or_trace.frame_records:
            block_totals.update(item.block_counts)
        cap_blocks = block_totals
        cap_renders = {
            item.frame: item.render_hash
            for item in capture_or_trace.frame_records
            if item.render_hash is not None
        }
    elif isinstance(capture_or_trace, EmulatedWorkloadCapture):
        trace = capture_or_trace.trace
        frame_by_num = {item.frame: item for item in capture_or_trace.frames}
        cap_branches = capture_or_trace.branch_counts
        cap_blocks = capture_or_trace.block_counts
        cap_steps = capture_or_trace.frame_step_counts
        cap_renders = capture_or_trace.render_hashes
    else:
        trace = capture_or_trace
    branches = cap_branches if recorded_branch_counts is None else recorded_branch_counts
    steps = cap_steps if recorded_frame_step_counts is None else recorded_frame_step_counts
    recorded = _RecordedTrace(
        trace=trace,
        frames=frame_by_num,
        branch_counts=None if branches is None else dict(branches),
        block_counts=dict(cap_blocks if recorded_block_counts is None else recorded_block_counts),
        frame_step_counts={int(k): lr.require_int(v, "recorded_frame_step_counts") for k, v in steps.items()},
        render_hashes=(
            {int(k): str(v) for k, v in recorded_render_hashes.items()}
            if isinstance(recorded_render_hashes, Mapping)
            else dict(cap_renders)
        ),
        render_hash=recorded_render_hashes if isinstance(recorded_render_hashes, str) else None,
        unicorn=unicorn,
    )

    # Non-shipping traces offered as ordered are already downgraded to sampled by TraceRecord.
    if trace.evidence_level != "ordered" or trace.trace_source not in lr.SHIPPING_ORDERED_SOURCES:
        if strict:
            raise TraceValidationError(lr.DOWNGRADED_TRACE_UNKNOWN)
        downgraded = replace(
            trace,
            device_validated=False,
            has_device_observation=device_observation is not None,
            simulator_self_check_only=False,
        )
        return TraceValidationResult(
            trace=downgraded,
            status="downgraded_to_sampled",
            reasons=(lr.DOWNGRADED_TRACE_UNKNOWN,),
        )

    if device_observation is None:
        if strict:
            raise TraceValidationError("missing_device_observation")
        base_unknowns = tuple(dict.fromkeys((*trace.unknowns, lr.HYPOTHETICAL_STREAM_UNKNOWN)))
        hypo = replace(
            trace,
            device_validated=False,
            has_device_observation=False,
            simulator_self_check_only=False,
            control_flow_matched=True,
            render_output_matched=True,
            unknowns=base_unknowns,
        )
        return TraceValidationResult(
            trace=hypo,
            status="hypothetical",
            reasons=("missing_device_observation",),
        )

    if isinstance(device_observation, Mapping):
        obs = read_device_observation(device_observation)
    else:
        obs = device_observation

    observation_source = obs.source.strip().lower()
    if observation_source != lr.DEVICE_OBSERVATION_SOURCE and observation_source not in NON_DEVICE_OBSERVATION_SOURCES:
        raise ValueError(f"unknown device observation source {obs.source!r}; "
                         f"board captures use {lr.DEVICE_OBSERVATION_SOURCE!r}")
    # Simulator agreement with its own input never counts as device validation.
    if observation_source in NON_DEVICE_OBSERVATION_SOURCES:
        if strict:
            raise TraceValidationError("simulator_self_check_rejected")
        base_unknowns = tuple(
            dict.fromkeys((*trace.unknowns, lr.HYPOTHETICAL_STREAM_UNKNOWN, "simulator_self_check_only"))
        )
        self_checked = replace(
            trace,
            device_validated=False,
            has_device_observation=False,
            simulator_self_check_only=True,
            control_flow_matched=True,
            render_output_matched=True,
            unknowns=base_unknowns,
        )
        return TraceValidationResult(
            trace=self_checked,
            status="hypothetical",
            reasons=("simulator_self_check_rejected",),
        )

    if not trace.windows:
        if strict:
            raise TraceValidationError("trace has no windows")
        empty = replace(
            trace,
            device_validated=False,
            has_device_observation=True,
            simulator_self_check_only=False,
            control_flow_matched=False,
            render_output_matched=False,
            unknowns=tuple(dict.fromkeys((*trace.unknowns, "divergent_stream"))),
        )
        return TraceValidationResult(
            trace=empty,
            status="divergent",
            reasons=("trace has no windows",),
        )

    reasons: list[str] = []
    divergent_frames: set[int] = set()
    cf_ok_global = True
    render_ok_global = True
    has_workload_check = obs.has_check
    unchecked: set[int] = set()

    if unicorn:
        if obs.branch_counts and recorded.branch_counts is None:
            raise ValueError("Unicorn does not record branch_counts")
        if obs.frame_step_counts and not obs.frame_step_counts.keys() <= recorded.frame_step_counts.keys():
            raise ValueError("Unicorn does not record frame_step_counts")

    # An empty count map means the device did not observe those counts.
    if obs.branch_counts:
        if dict(obs.branch_counts) != recorded.branch_counts:
            cf_ok_global = False
            reasons.append("workload branch_counts diverged from device")
    if obs.block_counts:
        if dict(obs.block_counts) != recorded.block_counts:
            cf_ok_global = False
            reasons.append("workload block_counts diverged from device")
    if obs.render_hash is not None:
        candidate_hash = recorded.render_hash
        if candidate_hash is None and len(trace.windows) == 1:
            candidate_hash = recorded.render_hashes.get(trace.windows[0].frame)
        if candidate_hash != obs.render_hash:
            render_ok_global = False
            reasons.append("workload render_hash diverged from device")

    kept: list[lr.FrameTraceWindow] = []
    workload_matched = cf_ok_global and render_ok_global
    cf_ok_all = cf_ok_global
    render_ok_all = render_ok_global
    for win in trace.windows:
        comparison = _compare_window(win, obs, recorded)
        cf_ok_all &= comparison.control_flow_matched
        render_ok_all &= comparison.render_output_matched
        reasons.extend(comparison.reasons)
        if not (has_workload_check or comparison.checked):
            unchecked.add(win.frame)
        if workload_matched and comparison.control_flow_matched and comparison.render_output_matched:
            kept.append(replace(win, anchor_us=comparison.anchor_us))
        else:
            divergent_frames.add(win.frame)

    has_device_check = has_workload_check or any(win.frame not in unchecked for win in trace.windows)
    if has_device_check and unchecked:
        cf_ok_all = render_ok_all = False
        divergent_frames.update(unchecked)
        reasons.extend(f"frame {frame}: no device check" for frame in sorted(unchecked))
        kept = [win for win in kept if win.frame not in unchecked]
    if has_device_check and trace.lost_events.any_lost:
        cf_ok_global = cf_ok_all = False
        divergent_frames.update(win.frame for win in trace.windows)
        reasons.append("trace lost samples or was truncated")
        kept = []

    divergent_sorted = tuple(sorted(divergent_frames))
    if strict and (divergent_sorted or not cf_ok_global or not render_ok_global):
        raise TraceValidationError("; ".join(reasons))

    # Timing-only observations (anchor_us without control-flow or render checks)
    # remain hypothetical even after attaching anchors.
    if not has_device_check:
        if strict:
            raise TraceValidationError(
                "device observation has no control-flow counts or render_hash for a traced frame"
            )
        timing_unknowns = tuple(
            dict.fromkeys((*trace.unknowns, lr.HYPOTHETICAL_STREAM_UNKNOWN, "missing_control_flow_or_render_check"))
        )
        anchored_hypo = replace(
            trace,
            device_validated=False,
            has_device_observation=True,
            simulator_self_check_only=False,
            control_flow_matched=False,
            render_output_matched=False,
            unknowns=timing_unknowns,
            windows=tuple(kept),
        )
        return TraceValidationResult(
            trace=anchored_hypo,
            status="hypothetical",
            reasons=("missing_control_flow_or_render_check",),
        )

    cleaned_unknowns = [
        u for u in trace.unknowns
        if u not in (lr.HYPOTHETICAL_STREAM_UNKNOWN, "missing_control_flow_or_render_check", "simulator_self_check_only")
    ]
    for f_num in divergent_sorted:
        cleaned_unknowns.append(f"discarded_divergent_window:{f_num}")

    if not kept or not cf_ok_global or not render_ok_global:
        failed_trace = replace(
            trace,
            device_validated=False,
            has_device_observation=True,
            simulator_self_check_only=False,
            control_flow_matched=cf_ok_all,
            render_output_matched=render_ok_all,
            unknowns=tuple(dict.fromkeys((*cleaned_unknowns, "divergent_stream"))),
            windows=tuple(kept),
        )
        return TraceValidationResult(
            trace=failed_trace,
            status="divergent",
            reasons=tuple(reasons),
        )

    validated_trace = replace(
        trace,
        device_validated=True,
        has_device_observation=True,
        simulator_self_check_only=False,
        control_flow_matched=True,
        render_output_matched=True,
        unknowns=tuple(dict.fromkeys(cleaned_unknowns)),
        windows=tuple(kept),
    )
    return TraceValidationResult(
        trace=validated_trace,
        status="validated",
        reasons=tuple(reasons),
    )


SHF_ALLOC = 0x2
_UNICORN_STOP_ADDR = 0x0007FFF0
_ITCM_BASE, _ITCM_END = REGION_BOUNDS["ITCM"]
_ITCM_SIZE = _ITCM_END - _ITCM_BASE
_DTCM_BASE, _DTCM_END = REGION_BOUNDS["DTCM"]
_DTCM_SIZE = _DTCM_END - _DTCM_BASE
_RAM2_BASE, _RAM2_END = REGION_BOUNDS["OCRAM"]
_RAM2_SIZE = _RAM2_END - _RAM2_BASE
_FLASH_BASE, _FLASH_END = REGION_BOUNDS["FLASH"]
_SCS_BASE = 0xE0000000
_SCS_SIZE = 0x00100000
_CPACR_ADDR = 0xE000ED88
_MMIO_BASE = 0x40000000
_MMIO_END = 0x40500000
_DEFAULT_CALL_TIMEOUT_S = 120.0
DEFAULT_TRACE_FRAMES: tuple[int, ...] = (2, 16, 48)


def write_trace_json(path: Path, payload: Mapping[str, Any]) -> None:
    """Write a trace JSON atomically, using compact gzip when suffix is `.gz`."""
    raw = (json.dumps(payload, sort_keys=True, separators=(",", ":")) + "\n").encode("utf-8")
    if path.suffix.lower() == ".gz":
        buffer = io.BytesIO()
        with gzip.GzipFile(filename="", mode="wb", fileobj=buffer, compresslevel=5, mtime=0) as stream:
            stream.write(raw)
        raw = buffer.getvalue()
    write_bytes_atomic(path, raw)


read_trace_json = read_json_object


def read_trace_record(path: Path) -> lr.TraceRecord:
    """Read the trace record stored in a `.json` or `.json.gz` file."""
    return lr.TraceRecord.from_dict(read_trace_json(path))


def trace_image(path: Path) -> str:
    """Read the standard trace header without decoding millions of spans."""
    opener = gzip.open if path.suffix.lower() == ".gz" else open
    with opener(path, "rb") as file:
        header = file.read(256)
    match = re.match(rb'^\{[^{}]*?"diagnostic_image_sha256":"([a-f0-9]{64})"', header)
    if match:
        return match[1].decode()
    image = read_trace_json(path).get("diagnostic_image_sha256")
    if not lr.is_sha256(image):
        raise ValueError(f"{path}: invalid trace image digest")
    return image


UNICORN_MISSING = "unicorn is not installed; install unicorn>=2.1 to trace shipping ARMv7E-M ELFs"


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
        raise TraceCaptureError(UNICORN_MISSING) from exc
    for owner, name in (
        (arm_const, "UC_CPU_ARM_CORTEX_M7"),
        (unicorn.Uc, "ctl_set_cpu_model"),
        (unicorn.Uc, "ctl_remove_cache"),
    ):
        if not hasattr(owner, name):
            raise TraceCaptureError(f"Unicorn lacks {name}; install unicorn>=2.1 to trace shipping ARMv7E-M ELFs")
    return unicorn, arm_const


def read_elf_symbols(elf_bytes: bytes) -> dict[str, tuple[int, int]]:
    """Read defined ELF32 symbol table entries as `{name: (address, size)}`."""
    symbols: dict[str, tuple[int, int]] = {}
    for name, value, size, index, _ in read_symbols(elf_bytes):
        if not index or not name:
            continue
        if name not in symbols or size > symbols[name][1]:
            symbols[name] = (value, size)
    return symbols


def read_alloc_progbits(elf_bytes: bytes) -> list[tuple[str, int, bytes]]:
    """Return `(name, vma, payload)` for every `SHF_ALLOC | SHT_PROGBITS` section."""
    out: list[tuple[str, int, bytes]] = []
    for section in read_sections(elf_bytes):
        if section.kind != SHT_PROGBITS or not section.flags & SHF_ALLOC or not section.size:
            continue
        end = section.offset + section.size
        if end > len(elf_bytes):
            raise TraceCaptureError(f"truncated ELF section at offset 0x{section.offset:x}")
        out.append((section.name, section.address, elf_bytes[section.offset:end]))
    return out


def _find_symbol(
    symbols: Mapping[str, tuple[int, int]],
    *,
    exact: Sequence[str] = (),
    contains: Sequence[str] = (),
) -> tuple[str, int, int] | None:
    for name in exact:
        if name in symbols:
            addr, size = symbols[name]
            return name, addr, size
    if not contains:
        return None
    for name, (addr, size) in symbols.items():
        if "_veneer" in name:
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
        if lr.thumb_instruction_size(hw1) == 4:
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

    trace: lr.TraceRecord
    frame_records: tuple[FrameExecutionResult, ...]
    traced_frames: tuple[int, ...]
    wall_seconds: float


class UnicornPhantasmTracer:
    """Execute shipping Phantasm ARMv7E-M ELF bytes via Unicorn Cortex-M7 JIT.

    Boots `.text.itcm`, `.data`, `.bss`, `.bss.dma`, and FLASH once, runs
    `__init_array`, sets `segment_id`, then calls `configure_segment()` and
    `init_geometry_luts()`. Each effect restores the resulting DTCM/RAM2
    snapshot before its trace.
    """

    def __init__(
        self,
        elf_path: Path | str,
        manifest: Mapping[str, Any],
        *,
        segment: int = 0,
        rpm: int = lr.SHIPPING_RPM,
        verify_manifest_digests: bool = True,
    ) -> None:
        self.segment = lr.require_int(segment, "segment", minimum=0)
        self.rpm = lr.require_int(rpm, "rpm", minimum=1)
        self._frame_us = lr.frame_period_us(self.rpm)
        unicorn, arm_const = _import_unicorn()
        self._unicorn = unicorn
        self._arm = arm_const
        self.elf_path = Path(elf_path)

        elf_bytes = self.elf_path.read_bytes()
        self.elf_sha256 = hashlib.sha256(elf_bytes).hexdigest()
        self.address_map = SelectorAddressMap.from_manifest(manifest)
        alloc_sections = read_alloc_progbits(elf_bytes)
        self.symbols = read_elf_symbols(elf_bytes)
        self.playlist = self._resolve_playlist(manifest)

        self._uc = unicorn.Uc(unicorn.UC_ARCH_ARM, unicorn.UC_MODE_THUMB)
        self._uc.ctl_set_cpu_model(arm_const.UC_CPU_ARM_CORTEX_M7)

        flash_end = _FLASH_END
        for _name, addr, payload in alloc_sections:
            if addr >= _FLASH_BASE:
                end = align_page(addr + len(payload) + PAGE_BYTES - 1)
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
            self.address_map.verify_memory_digests(
                lambda addr, size: bytes(self._uc.mem_read(addr, size))
            )

        # Enable Cortex-M7 VFPv5-D16 (CP10 + CP11 full access).
        self._write_u32(_CPACR_ADDR, 0x00F00000)
        self._uc.reg_write(arm_const.UC_ARM_REG_C1_C0_2, 0x00F00000)
        self._uc.reg_write(arm_const.UC_ARM_REG_FPEXC, 0x40000000)

        self._resolve_required_symbols()
        self._sym_segment_id = self._resolve_segment_id()
        self._prev_off, self._next_off = _decode_buffer_free_offsets(
            self._uc, self._sym_buffer_free
        )

        self._sim_us = 0
        self._call_timeout_s = _DEFAULT_CALL_TIMEOUT_S
        self._fatal_error: str | None = None
        self._install_runtime_hooks()
        self._boot_and_snapshot()

    @staticmethod
    def _resolve_playlist(manifest: Mapping[str, Any]) -> tuple[str, ...]:
        raw = manifest.get("playlist")
        if isinstance(raw, Sequence) and not isinstance(raw, (str, bytes)) and raw:
            return tuple(str(x) for x in raw)
        return ()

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

    def _resolve_segment_id(self) -> int:
        """Check the trace settings against POVSegmented<S, N, RPM> and return the segment ID address."""
        hit = _find_symbol(self.symbols, contains=("POVSegmented", "segment_id"))
        if hit is None:
            raise TraceCaptureError("shipping ELF is missing required symbol for segment_id")
        name, address, _ = hit
        match = re.search(r"POVSegmentedILi\d+ELi(\d+)ELi(\d+)E", name)
        if match is None:
            raise TraceCaptureError(f"cannot decode segment count and RPM from {name}")
        count, rpm = map(int, match.groups())
        if self.segment >= count:
            raise TraceCaptureError(f"segment {self.segment} outside shipping ELF range 0..{count - 1}")
        if self.rpm != rpm:
            raise TraceCaptureError(f"rpm {self.rpm} does not match shipping ELF RPM {rpm}")
        return address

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
        self._sym_handoff, handoff_size = self._must_find(
            "handoff", contains=("POVSegmented", "handoff")
        )
        if handoff_size != 28:
            raise TraceCaptureError(f"unexpected POVSegmented handoff size: {handoff_size} bytes")
        self._sym_factories, factories_size = self._must_find(
            "EFFECT_FACTORIES", contains=("EFFECT_FACTORIES",)
        )
        if factories_size < 4:
            raise TraceCaptureError(f"unexpected EFFECT_FACTORIES size: {factories_size} bytes")
        self.roster_count = factories_size // 4
        self._sym_seeds, _ = self._must_find(
            "HS_PHANTASM_EFFECT_SEEDS", contains=("HS_PHANTASM_EFFECT_SEEDS",)
        )
        self._sym_build_show_effect, _ = self._must_find(
            "build_show_effect", contains=("POVSegmented", "build_show_effect")
        )
        self._sym_buffer_a, self._canvas_bytes = self._must_find(
            "Effect::buffer_a", exact=("_ZN6Effect8buffer_aE",)
        )
        if not self._canvas_bytes:
            raise TraceCaptureError("unexpected Effect::buffer_a size: 0 bytes")
        self._sym_buffer_b, _ = self._must_find(
            "Effect::buffer_b", exact=("_ZN6Effect8buffer_bE",)
        )
        self._sym_buffer_free, _ = self._must_find(
            "Effect::buffer_free", exact=("_ZNK6Effect11buffer_freeEv",)
        )
        systick_hit = _find_symbol(self.symbols, exact=("systick_millis_count",))
        self._sym_systick_millis = systick_hit[1] if systick_hit is not None else None

    def _read_u32(self, addr: int) -> int:
        return struct.unpack("<I", bytes(self._uc.mem_read(addr, 4)))[0]

    def _write_u32(self, addr: int, val: int) -> None:
        self._uc.mem_write(addr, struct.pack("<I", val & MASK32))

    def _read_cstr(self, addr: int) -> str:
        if addr == 0:
            return "<null>"
        try:
            raw = bytes(self._uc.mem_read(addr, 160))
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

        # Map peripheral pages in 0x40000000..0x40500000 on demand as zero-filled memory.
        def _on_unmapped(u: Any, access: int, address: int, size: int, value: int, _ud: Any) -> bool:
            if _MMIO_BASE <= address < _MMIO_END:
                u.mem_map(align_page(address), PAGE_BYTES)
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
                site = self._read_cstr(u.reg_read(arm.UC_ARM_REG_R0))
                fmt = self._read_cstr(u.reg_read(arm.UC_ARM_REG_R1))
                self._fatal_error = f"HS_CHECK failed at {site}: {fmt!r}"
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

        # Return simulated frame time from micros().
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
        self._write_u32(DWT_CYCCNT_ADDR, (self._sim_us * CPU_CYCLES_PER_US) & MASK32)

    def _call(self, fn_addr: int, *, r0: int = 0, r1: int = 0, r2: int = 0) -> int:
        uc = self._uc
        arm = self._arm
        self._fatal_error = None
        self._sync_sim_clocks()
        uc.reg_write(arm.UC_ARM_REG_R0, r0 & MASK32)
        uc.reg_write(arm.UC_ARM_REG_R1, r1 & MASK32)
        uc.reg_write(arm.UC_ARM_REG_R2, r2 & MASK32)
        uc.reg_write(arm.UC_ARM_REG_R3, 0)
        uc.reg_write(arm.UC_ARM_REG_LR, (_UNICORN_STOP_ADDR | 1) & MASK32)
        try:
            # A nonzero `count` hooks every instruction; `timeout` is in microseconds.
            uc.emu_start(
                fn_addr | 1, _UNICORN_STOP_ADDR, timeout=round(self._call_timeout_s * 1_000_000)
            )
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
                f"Unicorn call exceeded its {self._call_timeout_s:g} s time limit at pc=0x{end_pc:08x}"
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
        for reg in (
            arm.UC_ARM_REG_R0, arm.UC_ARM_REG_R1, arm.UC_ARM_REG_R2, arm.UC_ARM_REG_R3,
            arm.UC_ARM_REG_R4, arm.UC_ARM_REG_R5, arm.UC_ARM_REG_R6, arm.UC_ARM_REG_R7,
            arm.UC_ARM_REG_R8, arm.UC_ARM_REG_R9, arm.UC_ARM_REG_R10, arm.UC_ARM_REG_R11,
            arm.UC_ARM_REG_R12, arm.UC_ARM_REG_FPSCR,
            arm.UC_ARM_REG_D0, arm.UC_ARM_REG_D1, arm.UC_ARM_REG_D2, arm.UC_ARM_REG_D3,
            arm.UC_ARM_REG_D4, arm.UC_ARM_REG_D5, arm.UC_ARM_REG_D6, arm.UC_ARM_REG_D7,
            arm.UC_ARM_REG_D8, arm.UC_ARM_REG_D9, arm.UC_ARM_REG_D10, arm.UC_ARM_REG_D11,
            arm.UC_ARM_REG_D12, arm.UC_ARM_REG_D13, arm.UC_ARM_REG_D14, arm.UC_ARM_REG_D15,
        ):
            self._uc.reg_write(reg, 0)
        # Clear NZCV flags while preserving Thumb mode bit (T=0x20).
        self._uc.reg_write(arm.UC_ARM_REG_CPSR, 0x30)
        self._uc.reg_write(arm.UC_ARM_REG_SP, self._estack & ~7)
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
            runs=lr.collapse_repeated_runs(runs),
            phase="live",
        )
        record = FrameExecutionResult(
            frame=frame_num,
            window=window,
            branch_counts={},
            block_counts=dict(block_counts),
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
        frames: Sequence[int],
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

        flash_lo = _FLASH_BASE
        flash_hi = self._flash_end
        windows: list[lr.FrameTraceWindow] = []
        frame_records: list[FrameExecutionResult] = []

        def _run_traced_call(fn_addr: int, arg0: int, frame_num: int) -> None:
            blocks: list[tuple[int, int]] = []

            def _on_block(_u: Any, addr: int, size: int, _ud: Any) -> None:
                blocks.append((addr, size))

            # Flush cached FLASH translation blocks so hooks fire even for
            # blocks already JIT-compiled during unhooked warmup frames.
            self._uc.ctl_remove_cache(flash_lo, flash_hi)
            hook_id = self._uc.hook_add(
                self._unicorn.UC_HOOK_BLOCK,
                _on_block,
                begin=flash_lo,
                end=flash_hi - 1,
            )
            try:
                self._call(fn_addr, r0=arg0)
            finally:
                self._uc.hook_del(hook_id)
                self._uc.ctl_remove_cache(flash_lo, flash_hi)
            win, rec = self._compress_blocks_to_window(frame_num, blocks)
            windows.append(win)
            frame_records.append(rec)

        cur_ptr = self._call(
            self._sym_build_show_effect, r0=slot_idx, r1=self._sym_factories, r2=self._sym_seeds
        )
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
                frame_records[-1] = replace(frame_records[-1], render_hash=rhash)
            else:
                self._call(draw_frame_fn, r0=cur_ptr)

        wl_id = workload_id or lr.workload_id(effect_name, self.segment)
        seen_selectors = tuple(
            dict.fromkeys(run.selector for win in windows for run in win.runs)
        )
        trace = lr.TraceRecord(
            diagnostic_image_sha256=self.elf_sha256,
            workload_id=wl_id,
            evidence_level="ordered",
            sampling_method=lr.UNICORN_SAMPLING_METHOD,
            rate_hz=CPU_HZ,
            lost_events=lr.LostEvents(),
            symbols=seen_selectors,
            spans=(),
            device_validated=False,
            has_device_observation=False,
            simulator_self_check_only=False,
            control_flow_matched=False,
            render_output_matched=False,
            unknowns=(lr.HYPOTHETICAL_STREAM_UNKNOWN,),
            windows=tuple(windows),
            trace_source=lr.EMULATOR_TRACE_SOURCE,
        )
        return UnicornTraceCapture(
            trace=trace,
            frame_records=tuple(frame_records),
            traced_frames=target_frames,
            wall_seconds=time.perf_counter() - t0,
        )
