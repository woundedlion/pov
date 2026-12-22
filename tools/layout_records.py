# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Immutable records and trace transfer for Phantasm flash layout."""

from __future__ import annotations

from collections import deque
from collections.abc import Iterable, Mapping, Sequence
import copy
from dataclasses import dataclass, field
import hashlib
import json
import math
import re
from typing import Any

SCHEMA_VERSION = 1
CACHE_LINE_BYTES = 32
ITCM_REGION = ".text.itcm"
EVIDENCE_LEVELS = ("static", "sampled", "ordered")
SHIPPING_ORDERED_SOURCES = ("armv7em_emulator", "debug_monitor", "debug_monitor_step")
REPLACEMENT_POLICIES = ("lru", "round_robin", "plru", "unmeasured")
DOWNGRADED_TRACE_UNKNOWN = "non_shipping_trace_downgraded_to_sampled"


def _require_schema(schema: object) -> int:
    if isinstance(schema, bool) or not isinstance(schema, int) or schema != SCHEMA_VERSION:
        raise ValueError(f"unsupported record schema: {schema!r}")
    return schema


def _require_str(value: object, field_name: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{field_name} must be a non-empty string")
    return value


def _require_int(value: object, field_name: str, *, minimum: int | None = None) -> int:
    if isinstance(value, bool) or not isinstance(value, int):
        raise ValueError(f"{field_name} must be an integer")
    if minimum is not None and value < minimum:
        raise ValueError(f"{field_name} must be >= {minimum}")
    return value


def _require_bool(value: object, field_name: str) -> bool:
    if not isinstance(value, bool):
        raise ValueError(f"{field_name} must be a bool")
    return value


def _str_tuple(values: object, field_name: str, *, allow_empty: bool = True,
               require_non_empty_items: bool = True) -> tuple[str, ...]:
    if isinstance(values, (str, bytes)) or not isinstance(values, Iterable):
        raise ValueError(f"{field_name} must be a sequence of strings")
    items = tuple(values)
    if not allow_empty and not items:
        raise ValueError(f"{field_name} must not be empty")
    for item in items:
        if not isinstance(item, str) or (require_non_empty_items and not item.strip()):
            raise ValueError(f"{field_name} entries must be non-empty strings")
    return items


def _normalize_cost_interval(interval: object, field_name: str) -> tuple[float, float]:
    if isinstance(interval, (str, bytes)) or not isinstance(interval, Sequence) or len(interval) != 2:
        raise ValueError(f"{field_name} must be a (low_us, high_us) pair")
    raw_low, raw_high = interval[0], interval[1]
    if (isinstance(raw_low, bool) or not isinstance(raw_low, (int, float))
            or isinstance(raw_high, bool) or not isinstance(raw_high, (int, float))):
        raise ValueError(f"{field_name} bounds must be numeric")
    low, high = float(raw_low), float(raw_high)
    if not (math.isfinite(low) and math.isfinite(high)) or low < 0.0 or high < low:
        raise ValueError(f"{field_name} requires finite bounds with 0 <= low_us <= high_us")
    return (low, high)


def json_digest(value: object) -> str:
    """Canonical JSON SHA-256 of a serializable value."""
    canonical = json.dumps(value, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(canonical).hexdigest()


def is_sha256(value: object) -> bool:
    """Check canonical SHA-256 spelling."""
    return isinstance(value, str) and bool(re.fullmatch("[0-9a-f]{64}", value))


def record_digest(record_or_dict: object) -> str:
    """Canonical JSON SHA-256 of a record or serialized mapping."""
    if hasattr(record_or_dict, "to_dict"):
        payload = record_or_dict.to_dict()
    elif isinstance(record_or_dict, Mapping):
        payload = dict(record_or_dict)
    else:
        raise TypeError("record_digest expects a record with to_dict() or a mapping")
    return json_digest(payload)


@dataclass(frozen=True)
class ImageRecord:
    """Identity of a built Phantasm image and its applied recipe."""

    source_tree: str
    source_commit: str
    toolchain: str
    flags: tuple[str, ...]
    object_digests: dict[str, str]
    playlist: tuple[str, ...]
    recipe: dict[str, Any]
    recipe_status: str
    elf_sha256: str
    map_sha256: str
    hex_sha256: str
    manifest_sha256: str
    schema: int = SCHEMA_VERSION

    def __post_init__(self) -> None:
        _require_schema(self.schema)
        for name in ("source_tree", "source_commit", "toolchain", "recipe_status",
                     "elf_sha256", "map_sha256", "hex_sha256", "manifest_sha256"):
            _require_str(getattr(self, name), name)
        object.__setattr__(self, "flags",
                           _str_tuple(self.flags, "flags", require_non_empty_items=False))
        object.__setattr__(self, "playlist",
                           _str_tuple(self.playlist, "playlist", allow_empty=False))
        if not isinstance(self.object_digests, Mapping):
            raise ValueError("object_digests must be a mapping")
        digests: dict[str, str] = {}
        for key, digest in self.object_digests.items():
            digests[_require_str(key, "object_digests key")] = _require_str(
                digest, f"object_digests[{key!r}]")
        object.__setattr__(self, "object_digests", digests)
        if not isinstance(self.recipe, Mapping):
            raise ValueError("recipe must be a mapping")
        object.__setattr__(self, "recipe", copy.deepcopy(dict(self.recipe)))

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema": self.schema,
            "source_tree": self.source_tree,
            "source_commit": self.source_commit,
            "toolchain": self.toolchain,
            "flags": list(self.flags),
            "object_digests": dict(self.object_digests),
            "playlist": list(self.playlist),
            "recipe": copy.deepcopy(self.recipe),
            "recipe_status": self.recipe_status,
            "elf_sha256": self.elf_sha256,
            "map_sha256": self.map_sha256,
            "hex_sha256": self.hex_sha256,
            "manifest_sha256": self.manifest_sha256,
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> ImageRecord:
        return cls(
            source_tree=data["source_tree"],
            source_commit=data["source_commit"],
            toolchain=data["toolchain"],
            flags=tuple(data["flags"]),
            object_digests=dict(data["object_digests"]),
            playlist=tuple(data["playlist"]),
            recipe=dict(data["recipe"]),
            recipe_status=data["recipe_status"],
            elf_sha256=data["elf_sha256"],
            map_sha256=data["map_sha256"],
            hex_sha256=data["hex_sha256"],
            manifest_sha256=data["manifest_sha256"],
            schema=data.get("schema", SCHEMA_VERSION),
        )


def thumb_instruction_size(first_halfword: int) -> int:
    """Return byte width (2 or 4) of a Thumb/Thumb-2 instruction from its first halfword."""
    hw = _require_int(first_halfword, "first_halfword", minimum=0)
    if hw > 0xFFFF:
        raise ValueError(f"first_halfword out of 16-bit range: {first_halfword:#x}")
    return 4 if (hw & 0xF800) in (0xE800, 0xF000, 0xF800) else 2


def flash_lines_for_span(address: int, size: int) -> tuple[int, ...]:
    """Return 32-byte physical cache-line indices touched by `[address, address + size)`."""
    addr = _require_int(address, "address", minimum=0)
    width = _require_int(size, "size", minimum=1)
    return tuple(range(addr // CACHE_LINE_BYTES, (addr + width - 1) // CACHE_LINE_BYTES + 1))


@dataclass(frozen=True)
class InstructionSpan:
    """Input-relative instruction range executed or sampled in a diagnostic image."""

    selector: str
    offset: int
    size: int
    diagnostic_address: int
    call_targets: tuple[str, ...] = ()
    indirect_targets: tuple[str, ...] = ()
    unresolved_call: bool = False

    def __post_init__(self) -> None:
        _require_str(self.selector, "selector")
        _require_int(self.offset, "offset", minimum=0)
        _require_int(self.size, "size", minimum=1)
        _require_int(self.diagnostic_address, "diagnostic_address", minimum=0)
        object.__setattr__(self, "call_targets", _str_tuple(self.call_targets, "call_targets"))
        object.__setattr__(self, "indirect_targets",
                           _str_tuple(self.indirect_targets, "indirect_targets"))
        _require_bool(self.unresolved_call, "unresolved_call")

    def to_dict(self) -> dict[str, Any]:
        return {
            "selector": self.selector,
            "offset": self.offset,
            "size": self.size,
            "diagnostic_address": self.diagnostic_address,
            "call_targets": list(self.call_targets),
            "indirect_targets": list(self.indirect_targets),
            "unresolved_call": self.unresolved_call,
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> InstructionSpan:
        return cls(
            selector=data["selector"],
            offset=data["offset"],
            size=data["size"],
            diagnostic_address=data["diagnostic_address"],
            call_targets=tuple(data.get("call_targets", ())),
            indirect_targets=tuple(data.get("indirect_targets", ())),
            unresolved_call=data.get("unresolved_call", False),
        )


@dataclass(frozen=True)
class SampledPath:
    """Weighted candidate execution path inferred from PC samples and phase markers."""

    name: str
    weight: float
    provenance: str
    spans: tuple[InstructionSpan, ...]

    def __post_init__(self) -> None:
        _require_str(self.name, "name")
        if isinstance(self.weight, bool) or not isinstance(self.weight, (int, float)):
            raise ValueError("weight must be numeric")
        weight_f = float(self.weight)
        if not math.isfinite(weight_f) or weight_f < 0.0:
            raise ValueError("weight must be finite and >= 0")
        object.__setattr__(self, "weight", weight_f)
        _require_str(self.provenance, "provenance")
        object.__setattr__(self, "spans", tuple(self.spans))

    def to_dict(self) -> dict[str, Any]:
        return {
            "name": self.name,
            "weight": self.weight,
            "provenance": self.provenance,
            "spans": [span.to_dict() for span in self.spans],
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> SampledPath:
        return cls(
            name=data["name"],
            weight=data["weight"],
            provenance=data["provenance"],
            spans=tuple(InstructionSpan.from_dict(item) for item in data["spans"]),
        )


@dataclass(frozen=True)
class ByteRun:
    """Contiguous executed instruction bytes within one input section."""

    selector: str
    offset: int
    length: int
    repeat: int = 1
    diagnostic_address: int | None = None
    call_targets: tuple[str, ...] = ()
    indirect_targets: tuple[str, ...] = ()
    unresolved_call: bool = False

    def __post_init__(self) -> None:
        _require_str(self.selector, "selector")
        _require_int(self.offset, "offset", minimum=0)
        _require_int(self.length, "length", minimum=1)
        _require_int(self.repeat, "repeat", minimum=1)
        if self.diagnostic_address is not None:
            _require_int(self.diagnostic_address, "diagnostic_address", minimum=0)
        object.__setattr__(self, "call_targets", _str_tuple(self.call_targets, "call_targets"))
        object.__setattr__(self, "indirect_targets",
                           _str_tuple(self.indirect_targets, "indirect_targets"))
        _require_bool(self.unresolved_call, "unresolved_call")

    def placed_flash_lines(self, base_address: int) -> tuple[int, ...]:
        base = _require_int(base_address, "base_address", minimum=0)
        if self.selector.startswith("itcm:"):
            return ()
        return flash_lines_for_span(base + self.offset, self.length)

    def to_dict(self) -> dict[str, Any]:
        return {
            "selector": self.selector,
            "offset": self.offset,
            "length": self.length,
            "repeat": self.repeat,
            "diagnostic_address": self.diagnostic_address,
            "call_targets": list(self.call_targets),
            "indirect_targets": list(self.indirect_targets),
            "unresolved_call": self.unresolved_call,
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> ByteRun:
        return cls(
            selector=data["selector"],
            offset=data["offset"],
            length=data["length"],
            repeat=data.get("repeat", 1),
            diagnostic_address=data.get("diagnostic_address"),
            call_targets=tuple(data.get("call_targets", ())),
            indirect_targets=tuple(data.get("indirect_targets", ())),
            unresolved_call=data.get("unresolved_call", False),
        )


def compress_executed_pc_runs(
    events: Sequence[tuple[str, int, int, int]],
) -> tuple[ByteRun, ...]:
    """Merge contiguous `(selector, offset, insn_size, diagnostic_address)` events into ByteRuns."""
    contiguous: list[ByteRun] = []
    for selector, offset, insn_size, diag_addr in events:
        sel = _require_str(selector, "selector")
        off = _require_int(offset, "offset", minimum=0)
        width = _require_int(insn_size, "insn_size", minimum=1)
        addr = _require_int(diag_addr, "diagnostic_address", minimum=0)
        if contiguous:
            prev = contiguous[-1]
            assert prev.diagnostic_address is not None
            if (prev.selector == sel
                    and off == prev.offset + prev.length
                    and addr == prev.diagnostic_address + prev.length):
                contiguous[-1] = ByteRun(
                    selector=prev.selector,
                    offset=prev.offset,
                    length=prev.length + width,
                    repeat=1,
                    diagnostic_address=prev.diagnostic_address,
                )
                continue
        contiguous.append(ByteRun(
            selector=sel,
            offset=off,
            length=width,
            repeat=1,
            diagnostic_address=addr,
        ))

    collapsed: list[ByteRun] = []
    for run in contiguous:
        if collapsed:
            prev = collapsed[-1]
            if (prev.selector == run.selector
                    and prev.offset == run.offset
                    and prev.length == run.length
                    and prev.diagnostic_address == run.diagnostic_address):
                collapsed[-1] = ByteRun(
                    selector=prev.selector,
                    offset=prev.offset,
                    length=prev.length,
                    repeat=prev.repeat + run.repeat,
                    diagnostic_address=prev.diagnostic_address,
                )
                continue
        collapsed.append(run)
    return tuple(collapsed)


@dataclass(frozen=True)
class FrameTraceWindow:
    """Ordered executed byte runs for one live frame window."""

    frame: int
    runs: tuple[ByteRun, ...]
    anchor_us: float | None = None
    phase: str | None = None

    def __post_init__(self) -> None:
        _require_int(self.frame, "frame", minimum=2)
        runs = tuple(self.runs)
        if any(not isinstance(item, ByteRun) for item in runs):
            raise ValueError("runs entries must be ByteRun instances")
        object.__setattr__(self, "runs", runs)
        if self.anchor_us is not None:
            if isinstance(self.anchor_us, bool) or not isinstance(self.anchor_us, (int, float)):
                raise ValueError("anchor_us must be numeric")
            anchor = float(self.anchor_us)
            if not math.isfinite(anchor) or anchor < 0.0:
                raise ValueError("anchor_us must be finite and >= 0")
            object.__setattr__(self, "anchor_us", anchor)
        if self.phase is not None:
            _require_str(self.phase, "phase")

    def to_dict(self) -> dict[str, Any]:
        return {
            "frame": self.frame,
            "runs": [run.to_dict() for run in self.runs],
            "anchor_us": self.anchor_us,
            "phase": self.phase,
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> FrameTraceWindow:
        return cls(
            frame=data["frame"],
            runs=tuple(ByteRun.from_dict(item) for item in data["runs"]),
            anchor_us=data.get("anchor_us"),
            phase=data.get("phase"),
        )


def downgrade_trace_evidence(trace_source: str, offered_level: str) -> tuple[str, bool]:
    """Return `(effective_evidence_level, was_downgraded)` for `trace_source`."""
    source = _require_str(trace_source, "trace_source")
    if offered_level not in EVIDENCE_LEVELS:
        raise ValueError(f"unsupported evidence_level: {offered_level!r}")
    if offered_level == "ordered" and source not in SHIPPING_ORDERED_SOURCES:
        return ("sampled", True)
    return (offered_level, False)


@dataclass(frozen=True)
class LostEvents:
    """Deferred, missed or truncated sample accounting for a trace capture."""

    deferred: int = 0
    missed: int = 0
    dropped: int = 0
    truncated: bool = False

    def __post_init__(self) -> None:
        _require_int(self.deferred, "deferred", minimum=0)
        _require_int(self.missed, "missed", minimum=0)
        _require_int(self.dropped, "dropped", minimum=0)
        _require_bool(self.truncated, "truncated")

    @property
    def lost_ticks(self) -> int:
        return self.deferred + self.missed + self.dropped

    def to_dict(self) -> dict[str, Any]:
        return {
            "deferred": self.deferred,
            "missed": self.missed,
            "dropped": self.dropped,
            "truncated": self.truncated,
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> LostEvents:
        return cls(
            deferred=data.get("deferred", 0),
            missed=data.get("missed", 0),
            dropped=data.get("dropped", 0),
            truncated=data.get("truncated", False),
        )


@dataclass(frozen=True)
class TraceRecord:
    """Diagnostic instruction evidence for one workload."""

    diagnostic_image_sha256: str
    workload_id: str
    evidence_level: str
    sampling_method: str
    rate_hz: int | None
    lost_events: LostEvents
    symbols: tuple[str, ...]
    spans: tuple[InstructionSpan, ...]
    sampled_paths: tuple[SampledPath, ...] = ()
    device_validated: bool = False
    has_device_observation: bool = False
    simulator_self_check_only: bool = False
    control_flow_matched: bool = True
    render_output_matched: bool = True
    unknowns: tuple[str, ...] = ()
    windows: tuple[FrameTraceWindow, ...] = ()
    trace_source: str = "armv7em_emulator"
    offered_evidence_level: str | None = None
    schema: int = SCHEMA_VERSION

    def __post_init__(self) -> None:
        _require_schema(self.schema)
        _require_str(self.diagnostic_image_sha256, "diagnostic_image_sha256")
        _require_str(self.workload_id, "workload_id")
        if self.evidence_level not in EVIDENCE_LEVELS:
            raise ValueError(f"unsupported evidence_level: {self.evidence_level!r}")
        _require_str(self.trace_source, "trace_source")
        if (self.offered_evidence_level is not None
                and self.offered_evidence_level not in EVIDENCE_LEVELS):
            raise ValueError(
                f"unsupported offered_evidence_level: {self.offered_evidence_level!r}"
            )
        _require_str(self.sampling_method, "sampling_method")
        if self.rate_hz is not None:
            _require_int(self.rate_hz, "rate_hz", minimum=1)
        if not isinstance(self.lost_events, LostEvents):
            raise ValueError("lost_events must be a LostEvents instance")
        object.__setattr__(self, "symbols", _str_tuple(self.symbols, "symbols"))
        object.__setattr__(self, "spans", tuple(self.spans))
        object.__setattr__(self, "sampled_paths", tuple(self.sampled_paths))
        windows = tuple(self.windows)
        if any(not isinstance(win, FrameTraceWindow) for win in windows):
            raise ValueError("windows entries must be FrameTraceWindow instances")
        object.__setattr__(self, "windows", windows)
        for flag in ("device_validated", "has_device_observation", "simulator_self_check_only",
                     "control_flow_matched", "render_output_matched"):
            _require_bool(getattr(self, flag), flag)

        unknowns = list(_str_tuple(self.unknowns, "unknowns"))
        effective_level, downgraded = downgrade_trace_evidence(
            self.trace_source, self.evidence_level
        )
        if downgraded:
            object.__setattr__(self, "offered_evidence_level", "ordered")
            object.__setattr__(self, "evidence_level", effective_level)
            object.__setattr__(self, "device_validated", False)
            unknowns.append(DOWNGRADED_TRACE_UNKNOWN)
        elif (self.offered_evidence_level == "ordered"
                and self.evidence_level == "sampled"
                and self.trace_source not in SHIPPING_ORDERED_SOURCES):
            object.__setattr__(self, "device_validated", False)
            unknowns.append(DOWNGRADED_TRACE_UNKNOWN)

        if self.device_validated and not (
            self.has_device_observation
            and not self.simulator_self_check_only
            and self.control_flow_matched
            and self.render_output_matched
        ):
            raise ValueError(
                "device_validated requires a real device observation with matching "
                "control flow and render output"
            )
        object.__setattr__(self, "unknowns", tuple(dict.fromkeys(unknowns)))

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema": self.schema,
            "diagnostic_image_sha256": self.diagnostic_image_sha256,
            "workload_id": self.workload_id,
            "trace_source": self.trace_source,
            "evidence_level": self.evidence_level,
            "offered_evidence_level": self.offered_evidence_level,
            "sampling_method": self.sampling_method,
            "rate_hz": self.rate_hz,
            "lost_events": self.lost_events.to_dict(),
            "symbols": list(self.symbols),
            "spans": [span.to_dict() for span in self.spans],
            "sampled_paths": [path.to_dict() for path in self.sampled_paths],
            "windows": [window.to_dict() for window in self.windows],
            "device_validated": self.device_validated,
            "has_device_observation": self.has_device_observation,
            "simulator_self_check_only": self.simulator_self_check_only,
            "control_flow_matched": self.control_flow_matched,
            "render_output_matched": self.render_output_matched,
            "unknowns": list(self.unknowns),
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> TraceRecord:
        return cls(
            diagnostic_image_sha256=data["diagnostic_image_sha256"],
            workload_id=data["workload_id"],
            evidence_level=data["evidence_level"],
            sampling_method=data["sampling_method"],
            rate_hz=data.get("rate_hz"),
            lost_events=LostEvents.from_dict(data["lost_events"]),
            symbols=tuple(data["symbols"]),
            spans=tuple(InstructionSpan.from_dict(item) for item in data["spans"]),
            sampled_paths=tuple(
                SampledPath.from_dict(item) for item in data.get("sampled_paths", ())),
            device_validated=data.get("device_validated", False),
            has_device_observation=data.get("has_device_observation", False),
            simulator_self_check_only=data.get("simulator_self_check_only", False),
            control_flow_matched=data.get("control_flow_matched", True),
            render_output_matched=data.get("render_output_matched", True),
            unknowns=tuple(data.get("unknowns", ())),
            windows=tuple(
                FrameTraceWindow.from_dict(item) for item in data.get("windows", ())),
            trace_source=data.get("trace_source", "armv7em_emulator"),
            offered_evidence_level=data.get("offered_evidence_level"),
            schema=data.get("schema", SCHEMA_VERSION),
        )


def effective_ordered_validation(trace: TraceRecord) -> str:
    """Classify an ordered trace as `'validated'`, `'hypothetical'` or `'divergent'`."""
    if not trace.control_flow_matched or not trace.render_output_matched:
        return "divergent"
    if (
        trace.evidence_level == "ordered"
        and trace.trace_source in SHIPPING_ORDERED_SOURCES
        and trace.device_validated
        and trace.has_device_observation
        and not trace.simulator_self_check_only
    ):
        return "validated"
    return "hypothetical"


class TraceTransferError(ValueError):
    """Raised when a diagnostic trace cannot be mapped safely to a target layout."""


@dataclass(frozen=True)
class TransferredTrace:
    """Trace mapped to target shipping addresses with diagnostic addresses preserved."""

    diagnostic_image_sha256: str
    target_image_sha256: str
    workload_id: str
    evidence_level: str
    recipe_status: str
    shipping_addresses: dict[tuple[str, int], int]
    diagnostic_addresses: dict[tuple[str, int], int]
    unknowns: tuple[str, ...]
    schema: int = SCHEMA_VERSION

    def __post_init__(self) -> None:
        _require_schema(self.schema)
        _require_str(self.diagnostic_image_sha256, "diagnostic_image_sha256")
        _require_str(self.workload_id, "workload_id")
        if self.evidence_level not in EVIDENCE_LEVELS:
            raise ValueError(f"unsupported evidence_level: {self.evidence_level!r}")
        _require_str(self.recipe_status, "recipe_status")
        object.__setattr__(self, "shipping_addresses", dict(self.shipping_addresses))
        object.__setattr__(self, "diagnostic_addresses", dict(self.diagnostic_addresses))
        object.__setattr__(self, "unknowns", _str_tuple(self.unknowns, "unknowns"))

    def shipping_lines(self, span: InstructionSpan) -> tuple[int, ...]:
        if span.selector.startswith("itcm:"):
            return ()
        address = self.shipping_addresses[(span.selector, span.offset)]
        return flash_lines_for_span(address, span.size)

    def shipping_run_lines(self, run: ByteRun) -> tuple[int, ...]:
        if run.selector.startswith("itcm:"):
            return ()
        address = self.shipping_addresses[(run.selector, run.offset)]
        return run.placed_flash_lines(address - run.offset)

    def distinct_flash_lines(self, spans: Iterable[InstructionSpan]) -> tuple[int, ...]:
        lines: set[int] = set()
        for span in spans:
            lines.update(self.shipping_lines(span))
        return tuple(sorted(lines))

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema": self.schema,
            "diagnostic_image_sha256": self.diagnostic_image_sha256,
            "target_image_sha256": self.target_image_sha256,
            "workload_id": self.workload_id,
            "evidence_level": self.evidence_level,
            "recipe_status": self.recipe_status,
            "shipping_addresses": [
                [sel, off, addr] for (sel, off), addr in sorted(self.shipping_addresses.items())
            ],
            "diagnostic_addresses": [
                [sel, off, addr] for (sel, off), addr in sorted(self.diagnostic_addresses.items())
            ],
            "unknowns": list(self.unknowns),
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> TransferredTrace:
        return cls(
            diagnostic_image_sha256=data["diagnostic_image_sha256"],
            target_image_sha256=data.get("target_image_sha256", ""),
            workload_id=data["workload_id"],
            evidence_level=data["evidence_level"],
            recipe_status=data["recipe_status"],
            shipping_addresses={(sel, int(off)): int(addr)
                                for sel, off, addr in data["shipping_addresses"]},
            diagnostic_addresses={(sel, int(off)): int(addr)
                                  for sel, off, addr in data["diagnostic_addresses"]},
            unknowns=tuple(data.get("unknowns", ())),
            schema=data.get("schema", SCHEMA_VERSION),
        )


def _resolve_manifest_selector(
    selector: str,
    manifest: Mapping[str, Any],
    label: str,
) -> tuple[str, str, Mapping[str, Any] | None]:
    if selector.startswith("itcm:"):
        name = selector.partition(":")[2]
        if not name.strip():
            raise TraceTransferError(f"empty ITCM selector in {label}")
        return ("itcm", name, None)
    veneers = manifest.get("veneers", {})
    inputs = manifest.get("inputs", {})
    if selector.startswith("veneer:"):
        name = selector.partition(":")[2]
        if not name or name not in veneers:
            raise TraceTransferError(f"missing veneer selector {selector!r} in {label}")
        return ("veneer", name, veneers[name])
    in_inputs = selector in inputs
    in_veneers = selector in veneers
    if in_inputs and in_veneers:
        raise TraceTransferError(f"ambiguous selector {selector!r} in {label}")
    if in_inputs:
        return ("input", selector, inputs[selector])
    if in_veneers:
        return ("veneer", selector, veneers[selector])
    raise TraceTransferError(f"missing selector {selector!r} in {label}")


def is_applied_recipe_status(recipe_status: str) -> bool:
    """Return True for applied shipping recipes, including separate departure placement."""
    return recipe_status == "applied" or recipe_status.startswith("applied ")


def transfer_trace(
    trace: TraceRecord,
    diagnostic_manifest: dict,
    target_manifest: dict,
    *,
    diagnostic_alignments: dict[str, int] | None = None,
    target_alignments: dict[str, int] | None = None,
    diagnostic_callees: dict[str, tuple[str, ...]] | None = None,
    target_callees: dict[str, tuple[str, ...]] | None = None,
    recipe_status: str = "applied",
    target_image_sha256: str = "",
    relinked_finalist: bool = False,
) -> TransferredTrace:
    """Transfer `trace` from `diagnostic_manifest` to `target_manifest`, rejecting drift."""
    _require_bool(relinked_finalist, "relinked_finalist")
    if not is_applied_recipe_status(recipe_status):
        raise TraceTransferError(f"inactive or unapplied recipe: {recipe_status}")
    if diagnostic_manifest.get("schema") != SCHEMA_VERSION or target_manifest.get("schema") != SCHEMA_VERSION:
        raise TraceTransferError("unsupported layout manifest schema")
    if trace.evidence_level == "ordered" and not (
        trace.control_flow_matched and trace.render_output_matched
    ):
        raise TraceTransferError("divergent ordered window")
    if (diagnostic_alignments is None) != (target_alignments is None):
        raise TraceTransferError("both diagnostic_alignments and target_alignments must be supplied together")
    if (diagnostic_callees is None) != (target_callees is None):
        raise TraceTransferError("both diagnostic_callees and target_callees must be supplied together")

    all_spans: list[InstructionSpan] = list(trace.spans)
    for path in trace.sampled_paths:
        all_spans.extend(path.spans)
    all_runs: list[ByteRun] = [run for window in trace.windows for run in window.runs]

    diag_regions = diagnostic_manifest.get("regions", {})
    targ_regions = target_manifest.get("regions", {})

    checked_selectors: dict[str, tuple[str, Mapping[str, Any] | None, Mapping[str, Any] | None]] = {}
    selector_order: list[str] = []

    def verify_selector(selector: str) -> tuple[str, Mapping[str, Any] | None, Mapping[str, Any] | None]:
        cached = checked_selectors.get(selector)
        if cached is not None:
            return cached
        diag_kind, diag_key, diag_entry = _resolve_manifest_selector(
            selector, diagnostic_manifest, "diagnostic manifest")
        targ_kind, targ_key, targ_entry = _resolve_manifest_selector(
            selector, target_manifest, "target manifest")
        if diag_kind != targ_kind or diag_key != targ_key:
            raise TraceTransferError(f"selector kind changed for {selector!r}")
        if diag_kind == "itcm":
            before = diag_regions.get(ITCM_REGION)
            after = targ_regions.get(ITCM_REGION)
            # A flash relink can update address literals in ITCM.
            if before != after and not (
                relinked_finalist and before and after and len(before) == len(after) == 3
                and before[:2] == after[:2] and before[2] and after[2]
            ):
                raise TraceTransferError("ITCM region changed between diagnostic and target images")
        elif diag_kind == "veneer" and relinked_finalist:
            assert diag_entry is not None and targ_entry is not None
            targ_size = targ_entry.get("size")
            if isinstance(targ_size, bool) or not isinstance(targ_size, int) or targ_size <= 0:
                raise TraceTransferError(f"invalid relinked veneer size for {selector!r}")
            if not targ_entry.get("sha256"):
                raise TraceTransferError(f"missing relinked veneer sha256 for {selector!r}")
        else:
            assert diag_entry is not None and targ_entry is not None
            if diag_entry.get("size") != targ_entry.get("size"):
                raise TraceTransferError(f"size changed for {selector!r}")
            if not diag_entry.get("sha256") or diag_entry.get("sha256") != targ_entry.get("sha256"):
                raise TraceTransferError(f"instruction sha256 changed for {selector!r}")
            if diagnostic_alignments is not None and target_alignments is not None:
                diag_align = diagnostic_alignments.get(selector, diagnostic_alignments.get(diag_key))
                targ_align = target_alignments.get(selector, target_alignments.get(targ_key))
                if diag_align != targ_align:
                    raise TraceTransferError(
                        f"alignment changed for {selector!r}: {diag_align} != {targ_align}"
                    )
        result = (diag_kind, diag_entry, targ_entry)
        checked_selectors[selector] = result
        selector_order.append(selector)
        return result

    queue: deque[str] = deque()

    def enqueue(selector: str) -> None:
        if selector not in checked_selectors:
            verify_selector(selector)
            queue.append(selector)

    shipping_addresses: dict[tuple[str, int], int] = {}
    diagnostic_addresses: dict[tuple[str, int], int] = {}

    def map_range(
        selector: str,
        offset: int,
        width: int,
        diag_address: int | None,
        call_targets: tuple[str, ...],
        indirect_targets: tuple[str, ...],
    ) -> None:
        kind, diag_entry, targ_entry = verify_selector(selector)
        queue.append(selector)
        if kind == "itcm":
            if ITCM_REGION in targ_regions:
                itcm_addr, itcm_size, _ = targ_regions[ITCM_REGION]
                if offset < 0 or width > itcm_size:
                    raise TraceTransferError(f"ITCM range out of bounds for {selector!r}")
                if diag_address is not None and not (
                    itcm_addr <= diag_address and diag_address + width <= itcm_addr + itcm_size
                ):
                    raise TraceTransferError(f"ITCM diagnostic_address outside {ITCM_REGION}")
            effective_diag = diag_address
            shipping_addr = diag_address
        else:
            assert diag_entry is not None and targ_entry is not None
            bound = min(int(diag_entry["size"]), int(targ_entry["size"]))
            if offset < 0 or offset + width > bound:
                raise TraceTransferError(
                    f"range [{offset}, {offset + width}) exceeds size {bound} for {selector!r}"
                )
            shipping_addr = int(targ_entry["address"]) + offset
            effective_diag = (
                diag_address
                if diag_address is not None
                else int(diag_entry["address"]) + offset
            )

        range_key = (selector, offset)
        if effective_diag is not None:
            prev_diag = diagnostic_addresses.get(range_key)
            if prev_diag is not None and prev_diag != effective_diag:
                raise TraceTransferError(f"conflicting diagnostic_address for {range_key!r}")
            diagnostic_addresses[range_key] = effective_diag
        if shipping_addr is not None:
            shipping_addresses[range_key] = shipping_addr

        for callee in call_targets:
            enqueue(callee)
        for callee in indirect_targets:
            enqueue(callee)

    for span in all_spans:
        map_range(
            span.selector,
            span.offset,
            span.size,
            span.diagnostic_address,
            span.call_targets,
            span.indirect_targets,
        )

    for run in all_runs:
        map_range(
            run.selector,
            run.offset,
            run.length,
            run.diagnostic_address,
            run.call_targets,
            run.indirect_targets,
        )

    def lookup_callees(table: Mapping[str, Sequence[str]], selector: str) -> tuple[str, ...]:
        if selector in table:
            return tuple(table[selector])
        if selector.startswith("veneer:"):
            raw_name = selector.partition(":")[2]
            if raw_name in table:
                return tuple(table[raw_name])
        return ()

    visited_callees: set[str] = set()
    while queue:
        current = queue.popleft()
        if current in visited_callees:
            continue
        visited_callees.add(current)
        if diagnostic_callees is not None and target_callees is not None:
            diag_list = lookup_callees(diagnostic_callees, current)
            targ_list = lookup_callees(target_callees, current)
            if diag_list != targ_list:
                raise TraceTransferError(
                    f"resolved callees changed for {current!r}: {diag_list} != {targ_list}"
                )
            for callee in diag_list:
                enqueue(callee)

    unknowns: list[str] = list(trace.unknowns)
    if trace.lost_events.lost_ticks > 0:
        unknowns.append("lost_ticks")
    if trace.lost_events.truncated:
        unknowns.append("truncated_tail")
    for selector in selector_order:
        kind, _, targ_entry = checked_selectors[selector]
        if kind != "itcm" and targ_entry is not None and not targ_entry.get("owners"):
            unknowns.append(f"absent_owners:{selector}")
    for span in all_spans:
        if span.unresolved_call:
            unknowns.append(f"unresolved_call:{span.selector}+{span.offset}")
    for run in all_runs:
        if run.unresolved_call:
            unknowns.append(f"unresolved_call:{run.selector}+{run.offset}")
    if trace.evidence_level == "ordered" and not trace.device_validated:
        unknowns.append("hypothetical_stream")

    return TransferredTrace(
        diagnostic_image_sha256=trace.diagnostic_image_sha256,
        target_image_sha256=target_image_sha256,
        workload_id=trace.workload_id,
        evidence_level=trace.evidence_level,
        recipe_status=recipe_status,
        shipping_addresses=shipping_addresses,
        diagnostic_addresses=diagnostic_addresses,
        unknowns=tuple(dict.fromkeys(unknowns)),
    )


def refill_cost_bounds(
    low: float, high: float, *, calibrated: bool
) -> tuple[float, float]:
    """Expand provisional point costs into removal and addition rates in microseconds."""
    if not calibrated and low == high:
        return 0.75 * low, 1.25 * high
    return low, high


@dataclass(frozen=True)
class ModelRecord:
    """Cache replacement policy and flash refill cost model parameters."""

    replacement_policy: str = "unmeasured"
    policy_measured: bool = False
    sequential_refill_cost_us: tuple[float, float] = (0.0, 0.0)
    nonsequential_refill_cost_us: tuple[float, float] = (0.0, 0.0)
    refill_cost_measured: bool = False
    calibration_report: dict[str, Any] | None = None
    schema: int = SCHEMA_VERSION

    def __post_init__(self) -> None:
        _require_schema(self.schema)
        if self.replacement_policy not in REPLACEMENT_POLICIES:
            raise ValueError(f"unsupported replacement_policy: {self.replacement_policy!r}")
        _require_bool(self.policy_measured, "policy_measured")
        if self.policy_measured and self.replacement_policy == "unmeasured":
            raise ValueError("measured replacement_policy cannot be 'unmeasured'")
        seq = _normalize_cost_interval(
            self.sequential_refill_cost_us, "sequential_refill_cost_us"
        )
        nonseq = _normalize_cost_interval(
            self.nonsequential_refill_cost_us, "nonsequential_refill_cost_us"
        )
        _require_bool(self.refill_cost_measured, "refill_cost_measured")
        if self.refill_cost_measured and (seq[0] != seq[1] or nonseq[0] != nonseq[1]):
            raise ValueError("measured refill costs require equal low and high bounds")
        object.__setattr__(self, "sequential_refill_cost_us", seq)
        object.__setattr__(self, "nonsequential_refill_cost_us", nonseq)
        if self.calibration_report is not None:
            if not isinstance(self.calibration_report, Mapping):
                raise ValueError("calibration_report must be a mapping or None")
            object.__setattr__(
                self, "calibration_report", copy.deepcopy(dict(self.calibration_report))
            )

    @property
    def active_policy(self) -> str:
        """Replay with LRU until the replacement policy is measured."""
        return self.replacement_policy if self.policy_measured else "lru"

    @property
    def calibrated(self) -> bool:
        """Whether the measured costs apply to whole-image predictions."""
        if not self.refill_cost_measured or (self.calibration_report or {}).get("decision") != "pass":
            return False
        from layout_calibration import validation_passed

        return validation_passed(self)

    def cost_for_delta(self, delta_refills: int, *, sequential: bool) -> float:
        delta = _require_int(delta_refills, "delta_refills")
        _require_bool(sequential, "sequential")
        costs = self.sequential_refill_cost_us if sequential else self.nonsequential_refill_cost_us
        low_us, high_us = refill_cost_bounds(*costs, calibrated=self.calibrated)
        if delta > 0:
            return high_us * delta
        if delta < 0:
            return low_us * delta
        return 0.0

    def upper_refill_cost_us(self) -> float:
        return max(
            self.cost_for_delta(1, sequential=True),
            self.cost_for_delta(1, sequential=False),
        )

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema": self.schema,
            "replacement_policy": self.replacement_policy,
            "policy_measured": self.policy_measured,
            "sequential_refill_cost_us": list(self.sequential_refill_cost_us),
            "nonsequential_refill_cost_us": list(self.nonsequential_refill_cost_us),
            "refill_cost_measured": self.refill_cost_measured,
            "calibration_report": copy.deepcopy(self.calibration_report),
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> ModelRecord:
        return cls(
            replacement_policy=data.get("replacement_policy", "unmeasured"),
            policy_measured=data.get("policy_measured", False),
            sequential_refill_cost_us=tuple(data.get("sequential_refill_cost_us", (0.0, 0.0))),
            nonsequential_refill_cost_us=tuple(
                data.get("nonsequential_refill_cost_us", (0.0, 0.0))
            ),
            refill_cost_measured=data.get("refill_cost_measured", False),
            calibration_report=data.get("calibration_report"),
            schema=data.get("schema", SCHEMA_VERSION),
        )


@dataclass(frozen=True)
class TrialRecord:
    """Bounded search trial audit record."""

    policy_version: str
    seeds: tuple[int, ...]
    budgets: dict[str, int | float]
    parent_layout_sha256: str
    proposed_intervals: tuple[dict[str, Any], ...]
    search_order: tuple[str, ...]
    solver_version: str
    solver_status: str
    static_checks: dict[str, object]
    workload_scores: dict[str, object]
    unknowns: tuple[str, ...]
    timings: dict[str, object]
    evidence_refs: tuple[str, ...]
    decision: str
    model: ModelRecord = field(default_factory=ModelRecord)
    workload_floors: dict[str, Any] = field(default_factory=dict)
    schema: int = SCHEMA_VERSION
    candidate_log: str | None = None
    coverage_revision: str = ""

    def __post_init__(self) -> None:
        _require_schema(self.schema)
        for name in ("policy_version", "parent_layout_sha256", "solver_version",
                     "solver_status", "decision"):
            _require_str(getattr(self, name), name)
        if isinstance(self.model, Mapping):
            object.__setattr__(self, "model", ModelRecord.from_dict(self.model))
        elif not isinstance(self.model, ModelRecord):
            raise ValueError("model must be a ModelRecord or mapping")
        if isinstance(self.seeds, (str, bytes)) or not isinstance(self.seeds, Iterable):
            raise ValueError("seeds must be a sequence of integers")
        object.__setattr__(self, "seeds",
                           tuple(_require_int(seed, "seed") for seed in self.seeds))
        if not isinstance(self.budgets, Mapping):
            raise ValueError("budgets must be a mapping")
        budgets: dict[str, int | float] = {}
        for key, limit in self.budgets.items():
            name = _require_str(key, "budgets key")
            if isinstance(limit, bool) or not isinstance(limit, (int, float)):
                raise ValueError(f"budgets[{name!r}] must be numeric")
            if not math.isfinite(float(limit)) or limit < 0:
                raise ValueError(f"budgets[{name!r}] must be finite and >= 0")
            budgets[name] = limit
        object.__setattr__(self, "budgets", budgets)
        if isinstance(self.proposed_intervals, (str, bytes)) or not isinstance(
            self.proposed_intervals, Iterable
        ):
            raise ValueError("proposed_intervals must be a sequence of mappings")
        intervals: list[dict[str, Any]] = []
        for interval in self.proposed_intervals:
            if not isinstance(interval, Mapping):
                raise ValueError("proposed_intervals entries must be mappings")
            intervals.append(copy.deepcopy(dict(interval)))
        object.__setattr__(self, "proposed_intervals", tuple(intervals))
        object.__setattr__(self, "search_order", _str_tuple(self.search_order, "search_order"))
        for mapping_field in ("static_checks", "workload_scores", "workload_floors", "timings"):
            raw = getattr(self, mapping_field)
            if not isinstance(raw, Mapping):
                raise ValueError(f"{mapping_field} must be a mapping")
            object.__setattr__(self, mapping_field, copy.deepcopy(dict(raw)))
        object.__setattr__(self, "unknowns", _str_tuple(self.unknowns, "unknowns"))
        object.__setattr__(self, "evidence_refs", _str_tuple(self.evidence_refs, "evidence_refs"))

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema": self.schema,
            "policy_version": self.policy_version,
            "model": self.model.to_dict(),
            "seeds": list(self.seeds),
            "budgets": dict(self.budgets),
            "parent_layout_sha256": self.parent_layout_sha256,
            "proposed_intervals": [copy.deepcopy(item) for item in self.proposed_intervals],
            "search_order": list(self.search_order),
            "solver_version": self.solver_version,
            "solver_status": self.solver_status,
            "candidate_log": self.candidate_log,
            "coverage_revision": self.coverage_revision,
            "static_checks": copy.deepcopy(self.static_checks),
            "workload_scores": copy.deepcopy(self.workload_scores),
            "workload_floors": copy.deepcopy(self.workload_floors),
            "unknowns": list(self.unknowns),
            "timings": copy.deepcopy(self.timings),
            "evidence_refs": list(self.evidence_refs),
            "decision": self.decision,
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> TrialRecord:
        raw_model = data.get("model")
        model = ModelRecord.from_dict(raw_model) if raw_model is not None else ModelRecord()
        return cls(
            policy_version=data["policy_version"],
            seeds=tuple(data["seeds"]),
            budgets=dict(data["budgets"]),
            parent_layout_sha256=data["parent_layout_sha256"],
            proposed_intervals=tuple(dict(item) for item in data["proposed_intervals"]),
            search_order=tuple(data["search_order"]),
            solver_version=data["solver_version"],
            solver_status=data["solver_status"],
            candidate_log=data.get("candidate_log"),
            coverage_revision=data.get("coverage_revision", ""),
            static_checks=dict(data["static_checks"]),
            workload_scores=dict(data["workload_scores"]),
            unknowns=tuple(data.get("unknowns", ())),
            timings=dict(data["timings"]),
            evidence_refs=tuple(data.get("evidence_refs", ())),
            decision=data["decision"],
            model=model,
            workload_floors=dict(data.get("workload_floors", {})),
            schema=data.get("schema", SCHEMA_VERSION),
        )
