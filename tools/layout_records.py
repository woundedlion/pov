# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Immutable records and trace transfer for Phantasm flash layout."""

from __future__ import annotations

from collections.abc import Collection, Iterable, Iterator, Mapping, Sequence
import copy
from dataclasses import dataclass, field, fields, replace
import hashlib
from itertools import groupby
import json
import math
import re
from typing import TYPE_CHECKING, Any

from teensy_memory import ITCM_REGION

if TYPE_CHECKING:
    from layout_compact import CompactTraceMeta

SCHEMA_VERSION = 1
LIVE_PEAK_LIMIT_US = 60_000
SHIPPING_RPM = 480

#: Frame number of a slot's first live draw; frame 1 is its setup draw.
FIRST_LIVE_FRAME = 2
#: Frame range of a whole slot; a null last frame is unbounded.
ALL_LIVE_FRAMES: tuple[int, int | None] = (FIRST_LIVE_FRAME, None)
ITCM_PREFIX = "itcm:"
VENEER_PREFIX = "veneer:"
EVIDENCE_LEVELS = ("static", "sampled", "ordered")
EMULATOR_TRACE_SOURCE = "armv7em_emulator"
SHIPPING_ORDERED_SOURCES = (EMULATOR_TRACE_SOURCE, "debug_monitor", "debug_monitor_step")
#: `source` of an observation captured on the board.
DEVICE_OBSERVATION_SOURCE = "teensy40_hardware"
UNICORN_SAMPLING_METHOD = "unicorn_cortex_m7_block"
MEASURABLE_POLICIES = ("lru", "round_robin", "plru")
REPLACEMENT_POLICIES = (*MEASURABLE_POLICIES, "unmeasured")
DOWNGRADED_TRACE_UNKNOWN = "non_shipping_trace_downgraded_to_sampled"
#: `unknowns` marker of a trace that no device observation has validated.
HYPOTHETICAL_STREAM_UNKNOWN = "hypothetical_stream"


def frame_period_us(rpm: int) -> int:
    """Return the display time of one frame, which spans half a revolution."""
    return 30_000_000 // rpm


def check_keys(raw: Iterable[object], allowed: Collection[str], what: str) -> None:
    """Reject input keys that `what` does not read."""
    unknown = set(raw).difference(allowed)
    if unknown:
        raise ValueError(f"unsupported {what}: {', '.join(sorted(map(str, unknown)))}")


def _require_schema(schema: object) -> None:
    if isinstance(schema, bool) or not isinstance(schema, int) or schema != SCHEMA_VERSION:
        raise ValueError(f"unsupported record schema: {schema!r}")


def _require_str(value: object, field_name: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{field_name} must be a non-empty string")
    return value


def require_int(value: object, field_name: str, *, minimum: int | None = None) -> int:
    """Return an integer, rejecting other types and values below `minimum`."""
    if isinstance(value, bool) or not isinstance(value, int):
        raise ValueError(f"{field_name} must be an integer")
    if minimum is not None and value < minimum:
        raise ValueError(f"{field_name} must be >= {minimum}")
    return value


def require_bool(value: object, field_name: str) -> None:
    """Reject a value that is not a bool."""
    if not isinstance(value, bool):
        raise ValueError(f"{field_name} must be a bool")


def require_nonnegative(value: float, field_name: str) -> None:
    """Reject a number that is infinite, NaN or negative."""
    if not math.isfinite(value) or value < 0:
        raise ValueError(f"{field_name} must be finite and non-negative, got {value!r}")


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


def require_cost_interval(low: float, high: float, field_name: str) -> None:
    """Reject refill cost bounds that are infinite, negative or out of order."""
    if not (math.isfinite(low) and math.isfinite(high)) or low < 0.0 or high < low:
        raise ValueError(f"{field_name} requires finite bounds with 0 <= low_us <= high_us, got ({low!r}, {high!r})")


def _normalize_cost_interval(interval: object, field_name: str) -> tuple[float, float]:
    if isinstance(interval, (str, bytes)) or not isinstance(interval, Sequence) or len(interval) != 2:
        raise ValueError(f"{field_name} must be a (low_us, high_us) pair")
    raw_low, raw_high = interval[0], interval[1]
    if (isinstance(raw_low, bool) or not isinstance(raw_low, (int, float))
            or isinstance(raw_high, bool) or not isinstance(raw_high, (int, float))):
        raise ValueError(f"{field_name} bounds must be numeric")
    low, high = float(raw_low), float(raw_high)
    require_cost_interval(low, high, field_name)
    return (low, high)


def json_digest(value: object) -> str:
    """Canonical JSON SHA-256 of a serializable value."""
    canonical = json.dumps(value, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(canonical).hexdigest()


def peak_frames(frames: Mapping[int, float], within_us: float = 0) -> set[int]:
    """Frames within the inclusive band below the measured peak."""
    peak = max(frames.values())
    return {frame for frame, us in frames.items() if us >= peak - within_us}


def is_sha256(value: object) -> bool:
    """Check canonical SHA-256 spelling."""
    return isinstance(value, str) and bool(re.fullmatch("[0-9a-f]{64}", value))


def is_commit(value: object) -> bool:
    """Check canonical Git commit hash spelling."""
    return isinstance(value, str) and bool(re.fullmatch("[0-9a-f]{40}", value))


def workload_id(effect: str, segment: int = 0) -> str:
    """Name of the workload that renders `effect` on one display segment."""
    return f"{effect}:s{segment}"


def workload_effect(workload: str) -> str:
    """Effect named by a workload id."""
    return workload.partition(":")[0]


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
    hw = require_int(first_halfword, "first_halfword", minimum=0)
    if hw > 0xFFFF:
        raise ValueError(f"first_halfword out of 16-bit range: {first_halfword:#x}")
    return 4 if (hw & 0xF800) in (0xE800, 0xF000, 0xF800) else 2


@dataclass(frozen=True)
class InstructionSpan:
    """Input-relative instruction range executed or sampled in a diagnostic image."""

    selector: str
    offset: int
    size: int
    diagnostic_address: int
    call_targets: tuple[str, ...] = ()
    indirect_targets: tuple[str, ...] = ()

    def __post_init__(self) -> None:
        _require_str(self.selector, "selector")
        require_int(self.offset, "offset", minimum=0)
        require_int(self.size, "size", minimum=1)
        require_int(self.diagnostic_address, "diagnostic_address", minimum=0)
        object.__setattr__(self, "call_targets", _str_tuple(self.call_targets, "call_targets"))
        object.__setattr__(self, "indirect_targets",
                           _str_tuple(self.indirect_targets, "indirect_targets"))

    def to_dict(self) -> dict[str, Any]:
        return {
            "selector": self.selector,
            "offset": self.offset,
            "size": self.size,
            "diagnostic_address": self.diagnostic_address,
            "call_targets": list(self.call_targets),
            "indirect_targets": list(self.indirect_targets),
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
        require_nonnegative(weight_f, "weight")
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

    def __post_init__(self) -> None:
        _require_str(self.selector, "selector")
        require_int(self.offset, "offset", minimum=0)
        require_int(self.length, "length", minimum=1)
        require_int(self.repeat, "repeat", minimum=1)
        if self.diagnostic_address is not None:
            require_int(self.diagnostic_address, "diagnostic_address", minimum=0)
        object.__setattr__(self, "call_targets", _str_tuple(self.call_targets, "call_targets"))
        object.__setattr__(self, "indirect_targets",
                           _str_tuple(self.indirect_targets, "indirect_targets"))

    def to_dict(self) -> dict[str, Any]:
        return {
            "selector": self.selector,
            "offset": self.offset,
            "length": self.length,
            "repeat": self.repeat,
            "diagnostic_address": self.diagnostic_address,
            "call_targets": list(self.call_targets),
            "indirect_targets": list(self.indirect_targets),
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
        )


def collapse_repeated_runs(runs: Iterable[ByteRun]) -> tuple[ByteRun, ...]:
    """Combine adjacent runs that differ only in `repeat`, preserving the access order."""
    collapsed: list[ByteRun] = []
    for _, group in groupby(runs, key=lambda r: (
        r.selector, r.offset, r.length, r.diagnostic_address, r.call_targets, r.indirect_targets,
    )):
        first, *rest = group
        collapsed.append(replace(first, repeat=first.repeat + sum(r.repeat for r in rest)) if rest else first)
    return tuple(collapsed)


def compress_executed_pc_runs(
    events: Sequence[tuple[str, int, int, int]],
) -> tuple[ByteRun, ...]:
    """Merge contiguous `(selector, offset, insn_size, diagnostic_address)` events into ByteRuns."""
    contiguous: list[ByteRun] = []
    for selector, offset, insn_size, diag_addr in events:
        sel = _require_str(selector, "selector")
        off = require_int(offset, "offset", minimum=0)
        width = require_int(insn_size, "insn_size", minimum=1)
        addr = require_int(diag_addr, "diagnostic_address", minimum=0)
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

    return collapse_repeated_runs(contiguous)


@dataclass(frozen=True)
class FrameTraceWindow:
    """Ordered executed byte runs for one live frame window."""

    frame: int
    runs: tuple[ByteRun, ...]
    anchor_us: float | None = None
    phase: str | None = None

    def __post_init__(self) -> None:
        require_int(self.frame, "frame", minimum=FIRST_LIVE_FRAME)
        runs = tuple(self.runs)
        if any(not isinstance(item, ByteRun) for item in runs):
            raise ValueError("runs entries must be ByteRun instances")
        object.__setattr__(self, "runs", runs)
        if self.anchor_us is not None:
            if isinstance(self.anchor_us, bool) or not isinstance(self.anchor_us, (int, float)):
                raise ValueError("anchor_us must be numeric")
            anchor = float(self.anchor_us)
            require_nonnegative(anchor, "anchor_us")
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
    """Deferred, missed, dropped and truncated sample accounting for a trace capture."""

    deferred: int = 0
    missed: int = 0
    dropped: int = 0
    truncated: bool = False

    def __post_init__(self) -> None:
        require_int(self.deferred, "deferred", minimum=0)
        require_int(self.missed, "missed", minimum=0)
        require_int(self.dropped, "dropped", minimum=0)
        require_bool(self.truncated, "truncated")

    @property
    def lost_ticks(self) -> int:
        return self.deferred + self.missed + self.dropped

    @property
    def any_lost(self) -> bool:
        return self.lost_ticks > 0 or self.truncated

    def to_dict(self) -> dict[str, Any]:
        return {
            "deferred": self.deferred,
            "missed": self.missed,
            "dropped": self.dropped,
            "truncated": self.truncated,
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> LostEvents:
        check_keys(data, {item.name for item in fields(cls)}, "lost event keys")
        return cls(
            deferred=data.get("deferred", 0),
            missed=data.get("missed", 0),
            dropped=data.get("dropped", 0),
            truncated=data.get("truncated", False),
        )


def trace_device_validated(trace: TraceRecord | CompactTraceMeta) -> bool:
    """Report whether the trace has matching device control flow and render output."""
    return (
        trace.device_validated
        and trace.has_device_observation
        and not trace.simulator_self_check_only
        and trace.control_flow_matched
        and trace.render_output_matched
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
    trace_source: str = EMULATOR_TRACE_SOURCE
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
            require_int(self.rate_hz, "rate_hz", minimum=1)
        if not isinstance(self.lost_events, LostEvents):
            raise ValueError("lost_events must be a LostEvents instance")
        object.__setattr__(self, "symbols", _str_tuple(self.symbols, "symbols"))
        object.__setattr__(self, "spans", tuple(self.spans))
        object.__setattr__(self, "sampled_paths", tuple(self.sampled_paths))
        windows = tuple(self.windows)
        if any(not isinstance(win, FrameTraceWindow) for win in windows):
            raise ValueError("windows entries must be FrameTraceWindow instances")
        if len({win.frame for win in windows}) != len(windows):
            raise ValueError("windows must have distinct frame numbers")
        object.__setattr__(self, "windows", windows)
        for flag in ("device_validated", "has_device_observation", "simulator_self_check_only",
                     "control_flow_matched", "render_output_matched"):
            require_bool(getattr(self, flag), flag)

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

        if self.device_validated and not trace_device_validated(self):
            raise ValueError(
                "device_validated requires a real device observation with matching "
                "control flow and render output"
            )
        if self.device_validated and self.lost_events.any_lost:
            raise ValueError("device_validated requires a trace without lost or truncated samples")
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
    def header_from_dict(cls, data: Mapping[str, Any]) -> TraceRecord:
        """Parse every field except `spans`, `sampled_paths` and `windows`, which stay empty."""
        return cls(
            diagnostic_image_sha256=data["diagnostic_image_sha256"],
            workload_id=data["workload_id"],
            evidence_level=data["evidence_level"],
            sampling_method=data["sampling_method"],
            rate_hz=data.get("rate_hz"),
            lost_events=LostEvents.from_dict(data["lost_events"]),
            symbols=tuple(data["symbols"]),
            spans=(),
            device_validated=data.get("device_validated", False),
            has_device_observation=data.get("has_device_observation", False),
            simulator_self_check_only=data.get("simulator_self_check_only", False),
            control_flow_matched=data.get("control_flow_matched", False),
            render_output_matched=data.get("render_output_matched", False),
            unknowns=tuple(data.get("unknowns", ())),
            trace_source=data["trace_source"],
            offered_evidence_level=data.get("offered_evidence_level"),
            schema=data.get("schema", SCHEMA_VERSION),
        )

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> TraceRecord:
        return replace(
            cls.header_from_dict(data),
            spans=tuple(InstructionSpan.from_dict(item) for item in data["spans"]),
            sampled_paths=tuple(
                SampledPath.from_dict(item) for item in data.get("sampled_paths", ())),
            windows=tuple(
                FrameTraceWindow.from_dict(item) for item in data.get("windows", ())),
        )


def is_itcm(selector: str) -> bool:
    """Whether a selector names code in ITCM."""
    return selector.startswith(ITCM_PREFIX)


def veneer_selector(name: str) -> str:
    """Return the placement selector of a manifest veneer."""
    return name if name.startswith(VENEER_PREFIX) else f"{VENEER_PREFIX}{name}"


def veneer_symbol(selector: str) -> str:
    """Return the function that a veneer selector targets, without its linker island label."""
    return selector.removeprefix(VENEER_PREFIX).rsplit("|", 1)[-1]


def require_manifest_schema(manifest: Mapping[str, Any]) -> None:
    """Refuse an audit manifest that does not declare the supported schema."""
    if manifest.get("schema") != SCHEMA_VERSION:
        raise ValueError(f"unsupported layout manifest schema {manifest.get('schema')!r}")


def manifest_spans(manifest: Mapping[str, Any]) -> Iterator[tuple[str, int, int, str | None]]:
    """Yield `(selector, address, size, sha256)` for each input, then each veneer, of an audit manifest."""
    require_manifest_schema(manifest)
    seen: set[str] = set()
    for kind, group in (("input", "inputs"), ("veneer", "veneers")):
        for name, entry in manifest.get(group, {}).items():
            size = int(entry["size"])
            if size <= 0:
                raise ValueError(f"manifest {kind} {name!r} has non-positive size {size}")
            selector = veneer_selector(str(name)) if kind == "veneer" else str(name)
            if selector in seen:
                raise ValueError(f"duplicate manifest selector {selector!r}")
            seen.add(selector)
            yield selector, int(entry["address"]), size, entry.get("sha256")


class TraceTransferError(ValueError):
    """Raised when a diagnostic trace cannot be mapped safely to a target layout."""


def _resolve_manifest_selector(
    selector: str,
    manifest: Mapping[str, Any],
    label: str,
) -> tuple[str, str, Mapping[str, Any] | None]:
    if is_itcm(selector):
        name = selector.partition(":")[2]
        if not name.strip():
            raise TraceTransferError(f"empty ITCM selector in {label}")
        return ("itcm", name, None)
    veneers = manifest.get("veneers", {})
    inputs = manifest.get("inputs", {})
    if selector.startswith(VENEER_PREFIX):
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


def verify_selector_transfer(
    selector: str,
    diagnostic_manifest: Mapping[str, Any],
    target_manifest: Mapping[str, Any],
    *,
    relinked_finalist: bool = False,
) -> tuple[str, Mapping[str, Any] | None, Mapping[str, Any] | None]:
    """Return the selector's kind and entries in both manifests, or raise TraceTransferError on drift."""
    diag_kind, diag_key, diag_entry = _resolve_manifest_selector(
        selector, diagnostic_manifest, "diagnostic manifest")
    targ_kind, targ_key, targ_entry = _resolve_manifest_selector(
        selector, target_manifest, "target manifest")
    if diag_kind != targ_kind or diag_key != targ_key:
        raise TraceTransferError(f"selector kind changed for {selector!r}")
    if diag_kind == "itcm":
        before = diagnostic_manifest.get("regions", {}).get(ITCM_REGION)
        after = target_manifest.get("regions", {}).get(ITCM_REGION)
        if before is None or after is None:
            raise TraceTransferError(f"{selector!r} needs {ITCM_REGION} in both manifests")
        # A flash relink can update address literals in ITCM.
        if before != after and not (
            relinked_finalist and len(before) == len(after) == 3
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
        before, after = diag_entry.get("sha256"), targ_entry.get("sha256")
        # Relinking rewrites branch displacements and address literals in unchanged objects.
        if not before or not after or (before != after and not relinked_finalist):
            raise TraceTransferError(f"instruction sha256 changed for {selector!r}")
    return diag_kind, diag_entry, targ_entry


def transfer_trace(
    trace: TraceRecord,
    diagnostic_manifest: dict,
    target_manifest: dict,
    *,
    recipe_status: str = "applied",
    relinked_finalist: bool = False,
) -> None:
    """Raise TraceTransferError unless `trace` applies unchanged to `target_manifest`."""
    require_bool(relinked_finalist, "relinked_finalist")
    if not is_applied_recipe_status(recipe_status):
        raise TraceTransferError(f"inactive or unapplied recipe: {recipe_status}")
    require_manifest_schema(diagnostic_manifest)
    require_manifest_schema(target_manifest)
    if trace.evidence_level == "ordered" and not (
        trace.control_flow_matched and trace.render_output_matched
    ):
        raise TraceTransferError("divergent ordered window")

    checked_selectors: dict[str, tuple[str, Mapping[str, Any] | None, Mapping[str, Any] | None]] = {}

    def verify_selector(selector: str) -> tuple[str, Mapping[str, Any] | None, Mapping[str, Any] | None]:
        cached = checked_selectors.get(selector)
        if cached is None:
            cached = checked_selectors[selector] = verify_selector_transfer(
                selector, diagnostic_manifest, target_manifest, relinked_finalist=relinked_finalist)
        return cached

    diagnostic_addresses: dict[tuple[str, int], int] = {}

    def verify_range(item: InstructionSpan | ByteRun, width: int) -> None:
        selector, offset, diag_address = item.selector, item.offset, item.diagnostic_address
        kind, diag_entry, targ_entry = verify_selector(selector)
        if kind == "itcm":
            itcm_addr, itcm_size, _ = target_manifest["regions"][ITCM_REGION]
            if offset + width > itcm_size:
                raise TraceTransferError(f"ITCM range out of bounds for {selector!r}")
            if diag_address is not None and not (
                itcm_addr <= diag_address and diag_address + width <= itcm_addr + itcm_size
            ):
                raise TraceTransferError(f"ITCM diagnostic_address outside {ITCM_REGION}")
        else:
            assert diag_entry is not None and targ_entry is not None
            bound = min(int(diag_entry["size"]), int(targ_entry["size"]))
            if offset + width > bound:
                raise TraceTransferError(
                    f"range [{offset}, {offset + width}) exceeds size {bound} for {selector!r}"
                )
            if diag_address is None:
                diag_address = int(diag_entry["address"]) + offset

        if diag_address is not None and diagnostic_addresses.setdefault((selector, offset), diag_address) != diag_address:
            raise TraceTransferError(f"conflicting diagnostic_address for {(selector, offset)!r}")
        for callee in (*item.call_targets, *item.indirect_targets):
            verify_selector(callee)

    for spans in (trace.spans, *(path.spans for path in trace.sampled_paths)):
        for span in spans:
            verify_range(span, span.size)
    for window in trace.windows:
        for run in window.runs:
            verify_range(run, run.length)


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
        require_bool(self.policy_measured, "policy_measured")
        if self.policy_measured and self.replacement_policy == "unmeasured":
            raise ValueError("measured replacement_policy cannot be 'unmeasured'")
        seq = _normalize_cost_interval(
            self.sequential_refill_cost_us, "sequential_refill_cost_us"
        )
        nonseq = _normalize_cost_interval(
            self.nonsequential_refill_cost_us, "nonsequential_refill_cost_us"
        )
        require_bool(self.refill_cost_measured, "refill_cost_measured")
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

    @property
    def quarantined_workloads(self) -> tuple[str, ...]:
        """Workloads that the calibration excludes from ranking."""
        return tuple((self.calibration_report or {}).get("quarantined_workloads", ()))

    def cost_for_delta(self, delta_refills: int, *, sequential: bool) -> float:
        delta = require_int(delta_refills, "delta_refills")
        require_bool(sequential, "sequential")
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
        check_keys(data, {item.name for item in fields(cls)}, "model keys")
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
class SearchDefaults:
    """Budgets and thresholds that each search front end uses for omitted options."""

    objective: str = "headroom_value"
    min_gain_us: float = 250.0
    shortlist_size: int = 4
    max_added_padding_bytes: int = 65_536
    cpsat_time_limit_s: float = 120.0
    max_episodes_per_window: int = 50_000
    exploration: float = 0.25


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
                           tuple(require_int(seed, "seed") for seed in self.seeds))
        if not isinstance(self.budgets, Mapping):
            raise ValueError("budgets must be a mapping")
        budgets: dict[str, int | float] = {}
        for key, limit in self.budgets.items():
            name = _require_str(key, "budgets key")
            if isinstance(limit, bool) or not isinstance(limit, (int, float)):
                raise ValueError(f"budgets[{name!r}] must be numeric")
            require_nonnegative(limit, f"budgets[{name!r}]")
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
            decision=data["decision"],
            model=model,
            workload_floors=dict(data.get("workload_floors", {})),
            schema=data.get("schema", SCHEMA_VERSION),
        )
