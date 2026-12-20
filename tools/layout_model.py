# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Temporal instruction-cache replay, unrestricted floor, and headroom ranker."""

from __future__ import annotations

from collections import Counter, OrderedDict
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field, replace
import heapq
import math
from typing import Any, NamedTuple

from hot_layout import CACHE_LINE_BYTES, CACHE_SETS, CACHE_WAY_BYTES, CACHE_WAYS
from layout_records import refill_cost_bounds
from teensy_memory import MEMORY_MAP, region_for_address

FULL_CACHE_LINES = CACHE_SETS * CACHE_WAYS
QUALIFICATION_LIMIT_US = 60_000.0
OBJECTIVES = ("max_min", "headroom_value")
EVIDENCE_LEVELS = ("ordered", "sampled", "static", "missing")
CACHE_POLICIES = ("lru", "round_robin", "fifo", "plru", "optimal")
PER_SET_POLICIES = ("lru", "round_robin", "fifo", "plru")
INITIAL_CACHE_STATES = ("cold", "warmup", "adversarial")
SHIPPING_ORDERED_TRACE_SOURCES = ("armv7em_emulator", "debug_monitor", "debug_monitor_step")
DOWNGRADED_SAMPLED_TRACE_SOURCES = (
    "host",
    "host_build",
    "instrumented",
    "instrumented_build",
)
FALSIFICATION_STRATEGIES = ("temporal", "planner", "locality", "static_occupancy")

_ITCM_WINDOW_BYTES = next(hi - lo for name, lo, hi in MEMORY_MAP if name == "ITCM")
_MAX_INTRA_RUN_LINES = 1 << 16

Placement = dict[str, tuple[int, int]]

__all__ = [
    "AssumptionHoldReport",
    "ByteRunSpan",
    "CACHE_LINE_BYTES",
    "CACHE_POLICIES",
    "CACHE_SETS",
    "CACHE_WAYS",
    "CACHE_WAY_BYTES",
    "CacheReplayComparison",
    "CandidateLayout",
    "DOWNGRADED_SAMPLED_TRACE_SOURCES",
    "DataAccessSummary",
    "EVIDENCE_LEVELS",
    "ExploratoryCandidate",
    "FALSIFICATION_STRATEGIES",
    "FULL_CACHE_LINES",
    "FalsificationCase",
    "FalsificationLayout",
    "FalsificationReport",
    "FrameRefillDelta",
    "FrameTraceWindow",
    "HyperedgeSummary",
    "INITIAL_CACHE_STATES",
    "InstructionSpan",
    "LostSampleEvents",
    "OBJECTIVES",
    "OrderedScore",
    "PER_SET_POLICIES",
    "Placement",
    "ProvisionalRefillCosts",
    "QUALIFICATION_LIMIT_US",
    "RankedCandidate",
    "RankingReport",
    "SHIPPING_ORDERED_TRACE_SOURCES",
    "SampleWindow",
    "SampleWindowSequence",
    "SampledPath",
    "SampledPathReport",
    "SampledRefillCheck",
    "SampledScore",
    "ScenarioStaticReport",
    "StaticScenario",
    "StaticScore",
    "StrategyFalsificationSummary",
    "TwoWayReplayState",
    "WorkloadAssumptionSpec",
    "WorkloadEvaluation",
    "WorkloadFloor",
    "WorkloadHeadroomPrediction",
    "calibrate_refill_costs_from_experiment",
    "candidate_holds_across_assumptions",
    "check_assumption_predictions",
    "classify_trace_evidence",
    "compare_sampled_refill_rise",
    "compute_headroom_value",
    "compute_workload_floor",
    "default_allowance_us",
    "evaluate_falsification",
    "extract_reuse_hyperedges",
    "fit_provisional_refill_costs",
    "full_replay_two_way",
    "identify_replacement_policy_abac",
    "incremental_replay_two_way",
    "instruction_flash_lines",
    "line_of",
    "peak_indices",
    "placement_from_manifest",
    "predict_workload_headroom",
    "quarantine_falsified_workloads",
    "rank_candidates",
    "residual_weight",
    "replay_cache",
    "resolve_run_lines",
    "resolve_span_lines",
    "score_ordered_workload",
    "score_sampled_workload",
    "score_static_workload",
    "set_of_line",
    "split_pc_windows",
    "update_veneer_placement",
]


@dataclass(frozen=True)
class InstructionSpan:
    """Selector-relative byte span of an executed instruction or basic block."""

    selector: str
    offset: int
    size: int
    weight: int | float = 1


@dataclass(frozen=True)
class ByteRunSpan:
    """Contiguous executed byte run keyed by input selector, offset, and repeat."""

    selector: str
    offset: int
    length: int
    repeat: int = 1

    def __post_init__(self) -> None:
        if self.offset < 0:
            raise ValueError(f"negative run offset {self.offset}")
        if self.length <= 0:
            raise ValueError(f"run length must be positive, got {self.length}")
        if self.repeat <= 0:
            raise ValueError(f"run repeat must be positive, got {self.repeat}")

    @property
    def size(self) -> int:
        """Byte length alias for span interoperability."""
        return self.length


@dataclass(frozen=True)
class FrameTraceWindow:
    """Ordered byte-run recording and measured anchor time for one frame."""

    frame: int
    runs: tuple[object, ...]
    anchor_us: float | None = None

    def __post_init__(self) -> None:
        if self.anchor_us is not None and (
            not math.isfinite(self.anchor_us) or self.anchor_us < 0
        ):
            raise ValueError("anchor_us must be finite and non-negative")


@dataclass(frozen=True)
class DataAccessSummary:
    """Non-instruction data and DMA activity kept separate from I-cache demand."""

    dtcm_bytes: int = 0
    ocram_bytes: int = 0
    flash_rodata_bytes: int = 0
    dma_stall_events: int = 0

    def __post_init__(self) -> None:
        if (
            self.dtcm_bytes < 0
            or self.ocram_bytes < 0
            or self.flash_rodata_bytes < 0
            or self.dma_stall_events < 0
        ):
            raise ValueError("data access and DMA counts must be non-negative")


def line_of(address: int) -> int:
    """Physical 32-byte cache line index containing `address`."""
    if address < 0:
        raise ValueError(f"negative address {address}")
    return address // CACHE_LINE_BYTES


def set_of_line(line: int) -> int:
    """Cache set index (0..511) for physical cache `line`."""
    if line < 0:
        raise ValueError(f"negative cache line {line}")
    return line % CACHE_SETS


def instruction_flash_lines(address: int, size: int) -> tuple[int, ...]:
    """Physical flash cache lines touched by `[address, address + size)`."""
    if size <= 0:
        raise ValueError(f"instruction size must be positive, got {size}")
    if address < 0:
        raise ValueError(f"negative address {address}")
    end_byte = address + size - 1
    start_region = region_for_address(address)
    end_region = region_for_address(end_byte)
    if start_region == "ITCM":
        if end_region != "ITCM":
            raise ValueError(
                f"instruction span [0x{address:x}, 0x{address + size:x}) leaves ITCM"
            )
        return ()
    if start_region != "FLASH" or end_region != "FLASH":
        raise ValueError(
            f"instruction span [0x{address:x}, 0x{address + size:x}) outside FLASH/ITCM "
            f"({start_region}..{end_region})"
        )
    return tuple(range(address // CACHE_LINE_BYTES, end_byte // CACHE_LINE_BYTES + 1))


def placement_from_manifest(
    manifest: Mapping[str, Any],
    itcm_selectors: Iterable[str] = (),
) -> Placement:
    """Build `selector -> (address, size)` from a layout audit manifest."""
    if "schema" in manifest and manifest["schema"] != 1:
        raise ValueError(f"unsupported layout manifest schema {manifest['schema']!r}")
    placement: Placement = {}
    for selector, entry in manifest.get("inputs", {}).items():
        address = int(entry["address"])
        size = int(entry["size"])
        if size <= 0:
            raise ValueError(f"manifest input {selector!r} has non-positive size {size}")
        placement[str(selector)] = (address, size)
    for name, entry in manifest.get("veneers", {}).items():
        address = int(entry["address"])
        size = int(entry["size"])
        if size <= 0:
            raise ValueError(f"manifest veneer {name!r} has non-positive size {size}")
        key = str(name) if str(name).startswith("veneer:") else f"veneer:{name}"
        if key in placement:
            raise ValueError(f"duplicate manifest selector {key!r}")
        placement[key] = (address, size)
    for selector in itcm_selectors:
        key = str(selector)
        if key in placement and region_for_address(placement[key][0]) != "ITCM":
            raise ValueError(f"ITCM selector {key!r} collides with flash manifest entry")
        placement.setdefault(key, (0, _ITCM_WINDOW_BYTES))
    return placement


def update_veneer_placement(
    placement: Mapping[str, tuple[int, int]],
    finalist_manifest: Mapping[str, Any],
) -> Placement:
    """Replace `"veneer:..."` entries in `placement` with a relinked finalist's stubs."""
    if "schema" in finalist_manifest and finalist_manifest["schema"] != 1:
        raise ValueError(
            f"unsupported layout manifest schema {finalist_manifest['schema']!r}"
        )
    updated: Placement = {
        key: value for key, value in placement.items() if not key.startswith("veneer:")
    }
    for name, entry in finalist_manifest.get("veneers", {}).items():
        address = int(entry["address"])
        size = int(entry["size"])
        if size <= 0:
            raise ValueError(f"manifest veneer {name!r} has non-positive size {size}")
        key = str(name) if str(name).startswith("veneer:") else f"veneer:{name}"
        updated[key] = (address, size)
    return updated


def _iter_span_items(spans: object) -> Iterable[object]:
    if hasattr(spans, "runs") and not hasattr(spans, "selector"):
        return _iter_run_items(spans.runs)
    if hasattr(spans, "spans") and not hasattr(spans, "selector"):
        return spans.spans
    return spans  # type: ignore[return-value]


def _iter_run_items(runs: object) -> Iterable[object]:
    if hasattr(runs, "runs") and not hasattr(runs, "selector"):
        source = runs.runs
    elif hasattr(runs, "spans") and not hasattr(runs, "selector"):
        source = runs.spans
    else:
        source = runs
    out: list[object] = []
    for item in source:  # type: ignore[union-attr]
        if hasattr(item, "runs") and not hasattr(item, "selector"):
            out.extend(_iter_run_items(item.runs))
        elif hasattr(item, "spans") and not hasattr(item, "selector"):
            out.extend(_iter_run_items(item.spans))
        else:
            out.append(item)
    return out


def _unpack_span(span: object) -> tuple[str, int, int, int | float]:
    if isinstance(span, tuple):
        if len(span) == 3:
            selector, offset, size = span
            return str(selector), int(offset), int(size), 1
        if len(span) == 4:
            selector, offset, size, weight = span
            return str(selector), int(offset), int(size), weight
        raise ValueError(f"expected 3- or 4-tuple span, got length {len(span)}")
    selector = str(getattr(span, "selector"))
    offset = int(getattr(span, "offset"))
    raw_len = getattr(span, "length", None)
    size = int(raw_len if raw_len is not None else getattr(span, "size"))
    weight = getattr(span, "weight", 1)
    return selector, offset, size, weight


def _unpack_run(item: object) -> tuple[str, int, int, int]:
    if isinstance(item, tuple):
        if len(item) == 3:
            selector, offset, length = item
            return str(selector), int(offset), int(length), 1
        if len(item) == 4:
            selector, offset, length, repeat = item
            return str(selector), int(offset), int(length), int(repeat)
        raise ValueError(f"expected 3- or 4-tuple byte run, got length {len(item)}")
    selector = str(getattr(item, "selector"))
    offset = int(getattr(item, "offset"))
    raw_len = getattr(item, "length", None)
    length = int(raw_len if raw_len is not None else getattr(item, "size"))
    repeat = int(getattr(item, "repeat", 1))
    return selector, offset, length, repeat


def _resolve_single_span(
    selector: str,
    offset: int,
    size: int,
    placement: Mapping[str, tuple[int, int]],
) -> tuple[int, tuple[int, ...]] | None:
    """Return `(flash_address, flash_lines)` or `None` when the span resides in ITCM."""
    if offset < 0:
        raise ValueError(f"negative span offset {offset} for {selector!r}")
    if size <= 0:
        raise ValueError(f"span size must be positive, got {size} for {selector!r}")
    if selector.startswith("itcm:") and selector not in placement:
        if offset + size > _ITCM_WINDOW_BYTES:
            raise ValueError(f"ITCM span [{offset}, {offset + size}) exceeds ITCM window")
        return None
    base_addr, sec_size = placement[selector]
    if offset + size > sec_size:
        raise ValueError(
            f"span [{offset}, {offset + size}) exceeds {selector!r} size {sec_size}"
        )
    address = base_addr + offset
    if selector.startswith("itcm:") and region_for_address(address) != "ITCM":
        raise ValueError(f"ITCM selector {selector!r} placed outside ITCM at 0x{address:x}")
    lines = instruction_flash_lines(address, size)
    if not lines:
        return None
    return address, lines


def resolve_run_lines(
    runs: object,
    placement: Mapping[str, tuple[int, int]],
) -> list[int]:
    """Derive physical flash lines in execution order from contiguous byte `runs`."""
    resolved: list[int] = []
    for item in _iter_run_items(runs):
        selector, offset, length, repeat = _unpack_run(item)
        if repeat <= 0:
            raise ValueError(f"run repeat must be positive, got {repeat} for {selector!r}")
        mapped = _resolve_single_span(selector, offset, length, placement)
        if mapped is None:
            continue
        _, run_lines = mapped
        if repeat == 1:
            resolved.extend(run_lines)
        else:
            resolved.extend(run_lines * repeat)
    return resolved


def resolve_span_lines(
    spans: Iterable[object],
    placement: Mapping[str, tuple[int, int]],
) -> list[int]:
    """Expand selector-relative `spans` or byte runs into physical flash lines."""
    return resolve_run_lines(spans, placement)


# ---------------------------------------------------------------------------
# Level 1: Static evidence
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class StaticScenario:
    """One mutually exclusive static reachability or setup scenario."""

    name: str
    selectors: tuple[str, ...]
    edges: tuple[tuple[str, int, str, int, int], ...] = ()
    sequential_spans: tuple[object, ...] = ()
    is_setup: bool = False


@dataclass(frozen=True)
class ScenarioStaticReport:
    """Occupancy and locality summary for a single `StaticScenario`."""

    name: str
    is_setup: bool
    distinct_lines: int
    sets_over_two: int
    excess_lines: int
    line_crossings: int
    jump_distance: int


@dataclass(frozen=True)
class StaticScore:
    """Worst live static occupancy, separate setup inventory, and flash locality."""

    distinct_lines: int
    sets_over_two: int
    excess_lines: int
    setup_distinct_lines: int
    line_crossings: int
    jump_distance: int
    worst_live_scenario: str | None = None
    scenarios: tuple[ScenarioStaticReport, ...] = ()


def _occupancy_metrics(distinct_lines: set[int]) -> tuple[int, int, int]:
    per_set = Counter(set_of_line(line) for line in distinct_lines)
    sets_over_two = sum(1 for count in per_set.values() if count > CACHE_WAYS)
    excess_lines = sum(max(0, count - CACHE_WAYS) for count in per_set.values())
    return len(distinct_lines), sets_over_two, excess_lines


def _resolve_endpoint(
    selector: str,
    offset: int,
    placement: Mapping[str, tuple[int, int]],
) -> int | None:
    if offset < 0:
        raise ValueError(f"negative edge offset {offset} for {selector!r}")
    if selector.startswith("itcm:") and selector not in placement:
        if offset >= _ITCM_WINDOW_BYTES:
            raise ValueError(f"ITCM offset {offset} exceeds ITCM window")
        return None
    base_addr, sec_size = placement[selector]
    if offset >= sec_size:
        raise ValueError(f"edge offset {offset} outside {selector!r} size {sec_size}")
    address = base_addr + offset
    region = region_for_address(address)
    if region == "ITCM":
        return None
    if selector.startswith("itcm:"):
        raise ValueError(f"ITCM selector {selector!r} placed outside ITCM at 0x{address:x}")
    if region != "FLASH":
        raise ValueError(f"edge endpoint 0x{address:x} for {selector!r} outside FLASH/ITCM")
    return address


def score_static_workload(
    scenarios: Sequence[StaticScenario],
    placement: Mapping[str, tuple[int, int]],
) -> StaticScore:
    """Score mutually exclusive live and setup scenarios without merging them."""
    reports: list[ScenarioStaticReport] = []
    setup_lines: set[int] = set()
    worst_live: ScenarioStaticReport | None = None
    live_crossings = 0
    live_jumps = 0

    for scenario in scenarios:
        touched: set[int] = set()
        for selector in scenario.selectors:
            if selector.startswith("itcm:") and selector not in placement:
                continue
            base_addr, sec_size = placement[selector]
            if selector.startswith("itcm:") and region_for_address(base_addr) != "ITCM":
                raise ValueError(
                    f"ITCM selector {selector!r} placed outside ITCM at 0x{base_addr:x}"
                )
            touched.update(instruction_flash_lines(base_addr, sec_size))

        crossings = 0
        prev_end_line: int | None = None
        prev_weight: int | float = 1
        for item in _iter_span_items(scenario.sequential_spans):
            selector, offset, size, weight = _unpack_span(item)
            if weight < 0 or not math.isfinite(weight):
                raise ValueError(f"invalid span weight {weight!r}")
            mapped = _resolve_single_span(selector, offset, size, placement)
            if mapped is None:
                prev_end_line = None
                continue
            _, lines = mapped
            touched.update(lines)
            if len(lines) > 1:
                crossings += (len(lines) - 1) * weight
            if prev_end_line is not None and prev_end_line != lines[0]:
                crossings += min(prev_weight, weight)
            prev_end_line = lines[-1]
            prev_weight = weight

        jumps = 0
        for src_sel, src_off, dst_sel, dst_off, weight in scenario.edges:
            if weight < 0 or not math.isfinite(weight):
                raise ValueError(f"invalid edge weight {weight!r}")
            src_addr = _resolve_endpoint(src_sel, src_off, placement)
            dst_addr = _resolve_endpoint(dst_sel, dst_off, placement)
            if src_addr is not None and dst_addr is not None:
                jumps += weight * abs(dst_addr - src_addr)

        distinct_count, sets_over_two, excess_lines = _occupancy_metrics(touched)
        report = ScenarioStaticReport(
            name=scenario.name,
            is_setup=scenario.is_setup,
            distinct_lines=distinct_count,
            sets_over_two=sets_over_two,
            excess_lines=excess_lines,
            line_crossings=crossings,
            jump_distance=jumps,
        )
        reports.append(report)
        if scenario.is_setup:
            setup_lines.update(touched)
        else:
            live_crossings += crossings
            live_jumps += jumps
            if worst_live is None or (
                report.excess_lines,
                report.sets_over_two,
                report.distinct_lines,
            ) > (
                worst_live.excess_lines,
                worst_live.sets_over_two,
                worst_live.distinct_lines,
            ):
                worst_live = report

    if worst_live is None:
        return StaticScore(
            distinct_lines=0,
            sets_over_two=0,
            excess_lines=0,
            setup_distinct_lines=len(setup_lines),
            line_crossings=0,
            jump_distance=0,
            worst_live_scenario=None,
            scenarios=tuple(reports),
        )
    return StaticScore(
        distinct_lines=worst_live.distinct_lines,
        sets_over_two=worst_live.sets_over_two,
        excess_lines=worst_live.excess_lines,
        setup_distinct_lines=len(setup_lines),
        line_crossings=live_crossings,
        jump_distance=live_jumps,
        worst_live_scenario=worst_live.name,
        scenarios=tuple(reports),
    )


# ---------------------------------------------------------------------------
# Level 2: Sampled windowing and replay diagnostics (never used for ranking)
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class LostSampleEvents:
    """Deferred, missed, dropped, and truncation telemetry for one PC capture."""

    deferred: int = 0
    missed: int = 0
    dropped: int = 0
    truncated: bool = False

    def __post_init__(self) -> None:
        if self.deferred < 0 or self.missed < 0 or self.dropped < 0:
            raise ValueError("lost sample counts must be non-negative")

    @property
    def total_lost(self) -> int:
        """Total deferred, missed, and dropped ticks."""
        return self.deferred + self.missed + self.dropped


@dataclass(frozen=True)
class SampleWindow:
    """Contiguous PC sample slice with no intervening lost ticks."""

    samples: tuple[Any, ...]
    start_index: int
    preceded_by_loss: bool = False
    followed_by_loss: bool = False
    truncated: bool = False


class SampleWindowSequence(tuple[SampleWindow, ...]):
    """Tuple of `SampleWindow` slices preserving capture-level truncation state."""

    truncated: bool
    lost_tick_indices: tuple[int, ...]

    def __new__(
        cls,
        windows: Iterable[SampleWindow],
        *,
        truncated: bool = False,
        lost_tick_indices: Iterable[int] = (),
    ) -> SampleWindowSequence:
        instance = super().__new__(cls, windows)
        instance.truncated = bool(truncated)
        instance.lost_tick_indices = tuple(lost_tick_indices)
        return instance


@dataclass(frozen=True)
class SampledPath:
    """Inferred candidate path weighted by staggered PC sampling for window selection."""

    name: str
    weight: float
    provenance: str
    spans: tuple[object, ...]


@dataclass(frozen=True)
class SampledPathReport:
    """Per-path diagnostic occupancy and locality report under a placement."""

    name: str
    weight: float
    provenance: str
    distinct_lines: int
    sets_over_two: int
    set_excess: int
    line_crossings: int
    jump_distance: int


@dataclass(frozen=True)
class SampledScore:
    """Diagnostic sampled summary and explicit unknowns; never ranks candidates."""

    weighted_set_excess: float
    line_crossings: int | float
    jump_distance: int | float
    path_reports: tuple[SampledPathReport, ...]
    unsampled_selectors: tuple[str, ...]
    truncated_tail: bool
    unknowns: tuple[str, ...]


@dataclass(frozen=True)
class SampledRefillCheck:
    """Comparison of rising PC samples at unchanged work against replayed refills."""

    rising_sample_functions: tuple[str, ...]
    matched_refill_rises: tuple[str, ...]
    unexplained_sample_rises: tuple[str, ...]
    contradicted_functions: tuple[str, ...]
    consistent: bool


def split_pc_windows(
    samples: Sequence[Any],
    lost_tick_indices: Iterable[int] = (),
    *,
    truncated: bool = False,
) -> SampleWindowSequence:
    """Split `samples` at deferred, missed, or dropped tick indices."""
    total = len(samples)
    raw_indices = tuple(int(idx) for idx in lost_tick_indices)
    for idx in raw_indices:
        if idx < 0 or idx > total:
            raise ValueError(f"lost tick index {idx} outside [0, {total}]")
    cuts = sorted(set(raw_indices))
    if total == 0:
        return SampleWindowSequence((), truncated=truncated, lost_tick_indices=tuple(cuts))

    cut_set = set(cuts)
    boundaries = sorted({0, total, *cuts})
    raw_slices: list[tuple[int, int]] = []
    for start, end in zip(boundaries, boundaries[1:]):
        if start < end:
            raw_slices.append((start, end))

    windows: list[SampleWindow] = []
    for pos, (start, end) in enumerate(raw_slices):
        is_last = pos == len(raw_slices) - 1
        windows.append(
            SampleWindow(
                samples=tuple(samples[start:end]),
                start_index=start,
                preceded_by_loss=start in cut_set,
                followed_by_loss=end in cut_set,
                truncated=bool(truncated and is_last),
            )
        )
    return SampleWindowSequence(windows, truncated=truncated, lost_tick_indices=tuple(cuts))


def _lost_events_flags(lost_events: object) -> tuple[bool, bool]:
    if lost_events is None:
        return False, False
    if isinstance(lost_events, Mapping):
        truncated = bool(lost_events.get("truncated", False))
        lost = any(
            int(lost_events.get(key, 0)) > 0
            for key in ("deferred", "missed", "dropped", "lost_ticks")
        )
        return truncated, lost
    truncated = bool(getattr(lost_events, "truncated", False))
    if isinstance(lost_events, SampleWindowSequence):
        return truncated, bool(lost_events.lost_tick_indices)
    total_lost = getattr(lost_events, "total_lost", None)
    if total_lost is not None:
        return truncated, int(total_lost) > 0
    lost = any(
        int(getattr(lost_events, key, 0)) > 0
        for key in ("deferred", "missed", "dropped", "lost_ticks")
    )
    if not lost and hasattr(lost_events, "lost_tick_indices"):
        lost = bool(getattr(lost_events, "lost_tick_indices"))
    return truncated, lost


def score_sampled_workload(
    paths: Sequence[object],
    placement: Mapping[str, tuple[int, int]],
    *,
    reachable_selectors: Iterable[str] = (),
    sampled_selectors: Iterable[str] = (),
    lost_events: object = None,
) -> SampledScore:
    """Compute diagnostic sampled set excess and unknowns for target prioritization."""
    unsampled = tuple(
        sorted(set(str(s) for s in reachable_selectors) - set(str(s) for s in sampled_selectors))
    )
    truncated_tail, had_lost_ticks = _lost_events_flags(lost_events)

    weighted_excess = 0.0
    total_crossings: int | float = 0
    total_jumps: int | float = 0
    reports: list[SampledPathReport] = []

    for path in paths:
        name = str(getattr(path, "name"))
        weight = getattr(path, "weight")
        if weight < 0 or not math.isfinite(weight):
            raise ValueError(f"sampled path {name!r} has invalid weight {weight!r}")
        provenance = str(getattr(path, "provenance"))
        path_spans = getattr(path, "spans")

        distinct: set[int] = set()
        crossings = 0
        jumps = 0
        prev_end_addr: int | None = None
        prev_end_line: int | None = None

        for item in _iter_span_items(path_spans):
            selector, offset, size, _ = _unpack_span(item)
            mapped = _resolve_single_span(selector, offset, size, placement)
            if mapped is None:
                prev_end_addr = None
                prev_end_line = None
                continue
            address, lines = mapped
            distinct.update(lines)
            if len(lines) > 1:
                crossings += len(lines) - 1
            if prev_end_line is not None and prev_end_line != lines[0]:
                crossings += 1
            if prev_end_addr is not None and address != prev_end_addr:
                jumps += abs(address - prev_end_addr)
            prev_end_addr = address + size
            prev_end_line = lines[-1]

        distinct_count, sets_over_two, set_excess = _occupancy_metrics(distinct)
        weighted_excess += float(weight) * set_excess
        total_crossings += weight * crossings
        total_jumps += weight * jumps
        reports.append(
            SampledPathReport(
                name=name,
                weight=weight,
                provenance=provenance,
                distinct_lines=distinct_count,
                sets_over_two=sets_over_two,
                set_excess=set_excess,
                line_crossings=crossings,
                jump_distance=jumps,
            )
        )

    unknowns: list[str] = [f"unsampled:{sel}" for sel in unsampled]
    if had_lost_ticks:
        unknowns.append("lost_ticks")
    if truncated_tail:
        unknowns.append("truncated_tail")
    if not reports:
        unknowns.append("no_sampled_paths")

    return SampledScore(
        weighted_set_excess=weighted_excess,
        line_crossings=total_crossings,
        jump_distance=total_jumps,
        path_reports=tuple(reports),
        unsampled_selectors=unsampled,
        truncated_tail=truncated_tail,
        unknowns=tuple(unknowns),
    )


def compare_sampled_refill_rise(
    unchanged_function_sample_deltas: Mapping[str, float | int],
    replayed_refill_deltas: Mapping[str, int],
    *,
    min_sample_rise: float = 1.0,
) -> SampledRefillCheck:
    """Check rising PC sample counts at unchanged work against replayed refill deltas."""
    if not math.isfinite(min_sample_rise) or min_sample_rise <= 0:
        raise ValueError("min_sample_rise must be finite and positive")
    rising: list[str] = []
    matched: list[str] = []
    unexplained: list[str] = []
    contradicted: list[str] = []

    for fn in sorted(unchanged_function_sample_deltas):
        sample_delta = float(unchanged_function_sample_deltas[fn])
        if not math.isfinite(sample_delta):
            raise ValueError(f"non-finite sample delta for {fn!r}")
        if sample_delta < min_sample_rise:
            continue
        rising.append(fn)
        refill_delta = int(replayed_refill_deltas.get(fn, 0))
        if refill_delta > 0:
            matched.append(fn)
        else:
            unexplained.append(fn)
            if refill_delta < 0:
                contradicted.append(fn)

    return SampledRefillCheck(
        rising_sample_functions=tuple(rising),
        matched_refill_rises=tuple(matched),
        unexplained_sample_rises=tuple(unexplained),
        contradicted_functions=tuple(contradicted),
        consistent=not unexplained,
    )


# ---------------------------------------------------------------------------
# Level 3: Ordered replay, incremental per-set rescoring, and floors
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class HyperedgeSummary:
    """Reuse-interval conflict breakdown across an ordered physical line stream."""

    first_touches: int
    total_reuses: int
    same_line_reuses: int
    single_competitor_reuses: int
    conflicting_reuses: int


@dataclass(frozen=True)
class OrderedScore:
    """LRU reuse refills, first touches, locality, and separate data/DMA counts."""

    total_accesses: int
    first_touches: int
    total_reuses: int
    recurrent_conflicts: int
    line_crossings: int
    jump_distance: int
    hyperedges: HyperedgeSummary
    data_accesses: DataAccessSummary = field(default_factory=DataAccessSummary)
    dma_stall_events: int = 0

    @property
    def lru_refills(self) -> int:
        """Total cold-start 2-way LRU refills (`first_touches + recurrent_conflicts`)."""
        return self.first_touches + self.recurrent_conflicts


@dataclass(frozen=True)
class TwoWayReplayState:
    """512-set two-way cache replay state supporting exact incremental rescoring."""

    policy: str
    initial_state: str
    accesses: int
    first_touches: int
    refills: int
    sequential_refills: int
    nonsequential_refills: int
    first_touches_by_set: tuple[int, ...]
    refills_by_set: tuple[int, ...]
    refill_events_by_set: tuple[tuple[tuple[int, int], ...], ...]
    replayed_sets: frozenset[int]
    reused_set_count: int
    placement: Mapping[str, tuple[int, int]] | None = None
    warmup_lines: tuple[int, ...] = ()


@dataclass(frozen=True)
class CacheReplayComparison:
    """Per-access comparison of 2-way set-associative and 1,024-line FA replay."""

    policy: str
    accesses: int
    warmed_lines: int
    two_way_misses: int
    fully_associative_misses: int
    both_miss: int
    both_hit: int
    two_way_miss_fa_hit: int
    two_way_hit_fa_miss: int


@dataclass(frozen=True)
class WorkloadFloor:
    """Equal-capacity unrestricted Belady-optimal floor and FA-LRU reference target."""

    capacity_lines: int
    accesses: int
    distinct_lines: int
    two_way_refills: int
    optimal_refills: int
    fa_lru_refills: int
    beats_fa_lru: bool
    refills_above_floor: int
    recoverable_us: float
    vs_optimal: CacheReplayComparison
    vs_fa_lru: CacheReplayComparison

    def skip_below_min_gain(self, min_gain_us: float) -> bool:
        """True when `recoverable_us` above the optimal floor is below `min_gain_us`."""
        if not math.isfinite(min_gain_us) or min_gain_us < 0:
            raise ValueError("min_gain_us must be finite and non-negative")
        return self.recoverable_us < min_gain_us


def extract_reuse_hyperedges(
    lines: Sequence[int],
) -> Counter[tuple[int, frozenset[int]]]:
    """Count `(reused_line, frozenset(intervening_other_lines))` with multiplicity."""
    hyperedges: Counter[tuple[int, frozenset[int]]] = Counter()
    last_pos: dict[int, int] = {}
    for index, line in enumerate(lines):
        if line < 0:
            raise ValueError(f"negative cache line {line}")
        prev = last_pos.get(line)
        if prev is not None:
            intervening = frozenset(lines[prev + 1 : index])
            hyperedges[(line, intervening)] += 1
        last_pos[line] = index
    return hyperedges


def score_ordered_workload(
    spans: object,
    placement: Mapping[str, tuple[int, int]],
    *,
    data_accesses: DataAccessSummary | None = None,
    dma_stall_events: int | None = None,
) -> OrderedScore:
    """Recompute physical flash lines after `placement` and score 2-way LRU conflicts."""
    if dma_stall_events is not None and dma_stall_events < 0:
        raise ValueError("dma_stall_events must be non-negative")
    if data_accesses is None:
        summary = DataAccessSummary(dma_stall_events=dma_stall_events or 0)
    elif dma_stall_events is not None and dma_stall_events != data_accesses.dma_stall_events:
        summary = DataAccessSummary(
            dtcm_bytes=data_accesses.dtcm_bytes,
            ocram_bytes=data_accesses.ocram_bytes,
            flash_rodata_bytes=data_accesses.flash_rodata_bytes,
            dma_stall_events=dma_stall_events,
        )
    else:
        summary = data_accesses

    lines: list[int] = []
    crossings = 0
    jumps = 0
    prev_end_addr: int | None = None
    prev_end_line: int | None = None

    for item in _iter_run_items(spans):
        selector, offset, size, repeat = _unpack_run(item)
        if repeat <= 0:
            raise ValueError(f"run repeat must be positive, got {repeat} for {selector!r}")
        mapped = _resolve_single_span(selector, offset, size, placement)
        if mapped is None:
            prev_end_addr = None
            prev_end_line = None
            continue
        address, span_lines = mapped
        for _ in range(repeat):
            lines.extend(span_lines)
            if len(span_lines) > 1:
                crossings += len(span_lines) - 1
            if prev_end_line is not None and prev_end_line != span_lines[0]:
                crossings += 1
            if prev_end_addr is not None and address != prev_end_addr:
                jumps += abs(address - prev_end_addr)
            prev_end_addr = address + size
            prev_end_line = span_lines[-1]

    # In each set, a previously seen line has >= 2 distinct intervening same-set
    # competitors iff it is neither of that set's two most recently touched lines.
    seen: set[int] = set()
    mru0 = [-1] * CACHE_SETS
    mru1 = [-1] * CACHE_SETS
    first_touches = 0
    same_line_reuses = 0
    single_competitor_reuses = 0
    recurrent_conflicts = 0

    for line in lines:
        cache_set = line % CACHE_SETS
        if line not in seen:
            seen.add(line)
            first_touches += 1
            mru1[cache_set] = mru0[cache_set]
            mru0[cache_set] = line
            continue
        if line == mru0[cache_set]:
            same_line_reuses += 1
            continue
        if line == mru1[cache_set]:
            single_competitor_reuses += 1
        else:
            recurrent_conflicts += 1
        mru1[cache_set] = mru0[cache_set]
        mru0[cache_set] = line

    total_reuses = len(lines) - first_touches
    hyperedge_summary = HyperedgeSummary(
        first_touches=first_touches,
        total_reuses=total_reuses,
        same_line_reuses=same_line_reuses,
        single_competitor_reuses=single_competitor_reuses,
        conflicting_reuses=recurrent_conflicts,
    )
    return OrderedScore(
        total_accesses=len(lines),
        first_touches=first_touches,
        total_reuses=total_reuses,
        recurrent_conflicts=recurrent_conflicts,
        line_crossings=crossings,
        jump_distance=jumps,
        hyperedges=hyperedge_summary,
        data_accesses=summary,
        dma_stall_events=summary.dma_stall_events,
    )


class _OrderSetBucket:
    """Single associative set using `OrderedDict` for exact LRU or round-robin."""

    def __init__(self, num_ways: int, *, update_on_hit: bool) -> None:
        self.num_ways = num_ways
        self.update_on_hit = update_on_hit
        self.entries: OrderedDict[int, None] = OrderedDict()

    def access(self, line: int) -> bool:
        if line in self.entries:
            if self.update_on_hit:
                self.entries.move_to_end(line)
            return True
        if len(self.entries) == self.num_ways:
            self.entries.popitem(last=False)
        self.entries[line] = None
        return False


class _OrderSetCache:
    """Set-associative cache using `OrderedDict` for exact LRU or round-robin."""

    def __init__(self, num_sets: int, num_ways: int, *, update_on_hit: bool) -> None:
        self.num_sets = num_sets
        self.sets = [
            _OrderSetBucket(num_ways, update_on_hit=update_on_hit) for _ in range(num_sets)
        ]

    def access(self, line: int) -> bool:
        return self.sets[line % self.num_sets].access(line)


class _TreePlruSet:
    """Power-of-two associative set with binary-tree pseudo-LRU replacement."""

    def __init__(self, num_ways: int) -> None:
        if num_ways < 2 or (num_ways & (num_ways - 1)) != 0:
            raise ValueError(f"tree-PLRU requires power-of-two ways >= 2, got {num_ways}")
        self.num_ways = num_ways
        self.depth = num_ways.bit_length() - 1
        self.ways: list[int | None] = [None] * num_ways
        self.index_of: dict[int, int] = {}
        self.next_free = 0
        self.tree = [0] * num_ways

    def _point_away(self, way: int) -> None:
        node = 1
        for shift in range(self.depth - 1, -1, -1):
            direction = (way >> shift) & 1
            self.tree[node] = 1 - direction
            node = (node << 1) | direction

    def _victim_way(self) -> int:
        node = 1
        way = 0
        for _ in range(self.depth):
            direction = self.tree[node]
            way = (way << 1) | direction
            node = (node << 1) | direction
        return way

    def access(self, line: int) -> bool:
        way = self.index_of.get(line)
        if way is not None:
            self._point_away(way)
            return True
        if self.next_free < self.num_ways:
            way = self.next_free
            self.next_free += 1
        else:
            way = self._victim_way()
            evicted = self.ways[way]
            assert evicted is not None
            del self.index_of[evicted]
        self.ways[way] = line
        self.index_of[line] = way
        self._point_away(way)
        return False


class _TreePlruCache:
    """Set-associative cache composed of `_TreePlruSet` instances."""

    def __init__(self, num_sets: int, num_ways: int) -> None:
        self.num_sets = num_sets
        self.sets = [_TreePlruSet(num_ways) for _ in range(num_sets)]

    def access(self, line: int) -> bool:
        return self.sets[line % self.num_sets].access(line)


def _make_set_bucket(num_ways: int, policy: str) -> _OrderSetBucket | _TreePlruSet:
    if policy == "lru":
        return _OrderSetBucket(num_ways, update_on_hit=True)
    if policy in ("round_robin", "fifo"):
        return _OrderSetBucket(num_ways, update_on_hit=False)
    if policy == "plru":
        return _TreePlruSet(num_ways)
    raise ValueError(
        f"unsupported per-set cache policy {policy!r}; expected one of {PER_SET_POLICIES}"
    )


def _make_cache(num_sets: int, num_ways: int, policy: str) -> _OrderSetCache | _TreePlruCache:
    if policy == "lru":
        return _OrderSetCache(num_sets, num_ways, update_on_hit=True)
    if policy in ("round_robin", "fifo"):
        return _OrderSetCache(num_sets, num_ways, update_on_hit=False)
    if policy == "plru":
        return _TreePlruCache(num_sets, num_ways)
    raise ValueError(
        f"unsupported online cache policy {policy!r}; expected one of {PER_SET_POLICIES}"
    )


def _replay_belady_single_set(
    num_ways: int,
    warmup_lines: Sequence[int],
    measured_lines: Sequence[int],
) -> list[bool]:
    """Belady optimal hit vector on `measured_lines` after `warmup_lines`."""
    combined = [*warmup_lines, *measured_lines]
    total = len(combined)
    if not measured_lines:
        return []
    inf_base = total + 1
    next_use = [0] * total
    future: dict[int, int] = {}
    for idx in range(total - 1, -1, -1):
        line = combined[idx]
        nxt = future.get(line)
        next_use[idx] = nxt if nxt is not None else inf_base + (total - idx)
        future[line] = idx

    resident: set[int] = set()
    current_next: dict[int, int] = {}
    max_heap: list[tuple[int, int]] = []
    warmup_count = len(warmup_lines)
    hits: list[bool] = []

    for idx, line in enumerate(combined):
        nu = next_use[idx]
        if line in resident:
            current_next[line] = nu
            heapq.heappush(max_heap, (-nu, line))
            if idx >= warmup_count:
                hits.append(True)
            continue
        if idx >= warmup_count:
            hits.append(False)
        if num_ways <= 0:
            continue
        if len(resident) >= num_ways:
            while True:
                neg_nu, victim = heapq.heappop(max_heap)
                if victim in resident and current_next[victim] == -neg_nu:
                    resident.remove(victim)
                    del current_next[victim]
                    break
        resident.add(line)
        current_next[line] = nu
        heapq.heappush(max_heap, (-nu, line))

    return hits


def _replay_belady_cache(
    num_sets: int,
    num_ways: int,
    warmup_lines: Sequence[int],
    measured_lines: Sequence[int],
) -> list[bool]:
    if num_sets == 1:
        return _replay_belady_single_set(num_ways, warmup_lines, measured_lines)
    warm_by_set: list[list[int]] = [[] for _ in range(num_sets)]
    for line in warmup_lines:
        warm_by_set[line % num_sets].append(line)
    meas_by_set: list[list[int]] = [[] for _ in range(num_sets)]
    pos_by_set: list[list[int]] = [[] for _ in range(num_sets)]
    for pos, line in enumerate(measured_lines):
        s = line % num_sets
        meas_by_set[s].append(line)
        pos_by_set[s].append(pos)
    hits = [False] * len(measured_lines)
    for s in range(num_sets):
        if not meas_by_set[s]:
            continue
        set_hits = _replay_belady_single_set(num_ways, warm_by_set[s], meas_by_set[s])
        for pos, hit in zip(pos_by_set[s], set_hits):
            hits[pos] = hit
    return hits


def _replay_online_stream(
    num_sets: int,
    num_ways: int,
    policy: str,
    warmup_lines: Sequence[int],
    measured_lines: Sequence[int],
) -> list[bool]:
    if policy == "optimal":
        return _replay_belady_cache(num_sets, num_ways, warmup_lines, measured_lines)
    cache = _make_cache(num_sets, num_ways, policy)
    for line in warmup_lines:
        cache.access(line)
    return [cache.access(line) for line in measured_lines]


def _compare_hit_vectors(
    policy: str,
    warmed_lines: int,
    two_way_hits: Sequence[bool],
    fa_hits: Sequence[bool],
) -> CacheReplayComparison:
    two_way_misses = 0
    fa_misses = 0
    both_miss = 0
    both_hit = 0
    two_way_miss_fa_hit = 0
    two_way_hit_fa_miss = 0

    for hit_two, hit_fa in zip(two_way_hits, fa_hits):
        if not hit_two:
            two_way_misses += 1
        if not hit_fa:
            fa_misses += 1
        if hit_two and hit_fa:
            both_hit += 1
        elif not hit_two and not hit_fa:
            both_miss += 1
        elif not hit_two and hit_fa:
            two_way_miss_fa_hit += 1
        else:
            two_way_hit_fa_miss += 1

    return CacheReplayComparison(
        policy=policy,
        accesses=len(two_way_hits),
        warmed_lines=warmed_lines,
        two_way_misses=two_way_misses,
        fully_associative_misses=fa_misses,
        both_miss=both_miss,
        both_hit=both_hit,
        two_way_miss_fa_hit=two_way_miss_fa_hit,
        two_way_hit_fa_miss=two_way_hit_fa_miss,
    )


def replay_cache(
    lines: Sequence[int],
    policy: str = "lru",
    warmup_lines: Sequence[int] = (),
) -> CacheReplayComparison:
    """Replay `lines` through 2-way (512x2) and equal-capacity 1,024-way caches."""
    if policy not in CACHE_POLICIES:
        raise ValueError(f"unsupported cache policy {policy!r}; expected one of {CACHE_POLICIES}")
    for line in warmup_lines:
        if line < 0:
            raise ValueError(f"negative warmup cache line {line}")
    for line in lines:
        if line < 0:
            raise ValueError(f"negative cache line {line}")

    two_way_hits = _replay_online_stream(CACHE_SETS, CACHE_WAYS, policy, warmup_lines, lines)
    fa_hits = _replay_online_stream(1, FULL_CACHE_LINES, policy, warmup_lines, lines)
    return _compare_hit_vectors(policy, len(warmup_lines), two_way_hits, fa_hits)


def _classify_merged_refills(
    refill_events_by_set: Sequence[Sequence[tuple[int, int]]],
) -> tuple[int, int]:
    """Classify time-ordered refills into `(sequential_refills, nonsequential_refills)`."""
    non_empty = [events for events in refill_events_by_set if events]
    if not non_empty:
        return 0, 0
    sequential = 0
    nonsequential = 0
    prev_line: int | None = None
    for _, line in heapq.merge(*non_empty, key=lambda pair: pair[0]):
        if prev_line is not None and line == prev_line + 1:
            sequential += 1
        else:
            nonsequential += 1
        prev_line = line
    return sequential, nonsequential


def _replay_single_two_way_set(
    events: Sequence[tuple[int, int]],
    *,
    policy: str,
    initial_state: str,
    set_warmup: Sequence[int],
) -> tuple[int, int, tuple[tuple[int, int], ...]]:
    """Return `(first_touches, refills, refill_events)` for one 2-way cache set."""
    if not events:
        return 0, 0, ()
    bucket = _make_set_bucket(CACHE_WAYS, policy)
    if initial_state == "warmup":
        for line in set_warmup:
            bucket.access(line)
    elif initial_state == "adversarial":
        # Seed the first measured line in the oldest victim slot beside a foreign line.
        bucket.access(events[0][1])
        bucket.access(-1)
    elif initial_state != "cold":
        raise ValueError(
            f"unsupported initial_state {initial_state!r}; expected one of {INITIAL_CACHE_STATES}"
        )

    distinct: set[int] = set()
    refill_events: list[tuple[int, int]] = []
    for step_key, line in events:
        distinct.add(line)
        if not bucket.access(line):
            refill_events.append((step_key, line))
    return len(distinct), len(refill_events), tuple(refill_events)


def _bucket_events_from_runs(
    runs: object,
    placement: Mapping[str, tuple[int, int]],
    *,
    target_sets: frozenset[int] | None = None,
) -> tuple[int, dict[int, list[tuple[int, int]]]]:
    """Bucket `(invariant_step_key, line)` per set, filtering to `target_sets` when set."""
    buckets: dict[int, list[tuple[int, int]]] = (
        {s: [] for s in target_sets}
        if target_sets is not None
        else {s: [] for s in range(CACHE_SETS)}
    )
    total_accesses = 0
    base_rep = 0

    for item in _iter_run_items(runs):
        selector, offset, length, repeat = _unpack_run(item)
        if repeat <= 0:
            raise ValueError(f"run repeat must be positive, got {repeat} for {selector!r}")
        mapped = _resolve_single_span(selector, offset, length, placement)
        if mapped is None:
            base_rep += repeat
            continue
        _, run_lines = mapped
        line_count = len(run_lines)
        if line_count >= _MAX_INTRA_RUN_LINES:
            raise ValueError(f"run touches {line_count} lines, exceeding step key capacity")
        total_accesses += line_count * repeat

        if target_sets is not None:
            filtered = [
                (sub_idx, line, line % CACHE_SETS)
                for sub_idx, line in enumerate(run_lines)
                if (line % CACHE_SETS) in target_sets
            ]
            if not filtered:
                base_rep += repeat
                continue
            for r in range(repeat):
                rep_prefix = (base_rep + r) << 16
                for sub_idx, line, cache_set in filtered:
                    buckets[cache_set].append((rep_prefix + sub_idx, line))
        else:
            indexed = [(sub_idx, line, line % CACHE_SETS) for sub_idx, line in enumerate(run_lines)]
            for r in range(repeat):
                rep_prefix = (base_rep + r) << 16
                for sub_idx, line, cache_set in indexed:
                    buckets[cache_set].append((rep_prefix + sub_idx, line))
        base_rep += repeat

    return total_accesses, buckets


def _normalize_initial_state(
    initial_state: str | None,
    warmup_lines: Sequence[int],
) -> str:
    if initial_state is None:
        return "warmup" if warmup_lines else "cold"
    if initial_state not in INITIAL_CACHE_STATES:
        raise ValueError(
            f"unsupported initial_state {initial_state!r}; expected one of {INITIAL_CACHE_STATES}"
        )
    return initial_state


def full_replay_two_way(
    runs_or_lines: object,
    placement: Mapping[str, tuple[int, int]] | None = None,
    *,
    policy: str = "lru",
    warmup_lines: Sequence[int] = (),
    initial_state: str | None = None,
) -> TwoWayReplayState:
    """Replay a 512-set two-way cache from scratch and classify merged refills."""
    if policy not in PER_SET_POLICIES:
        raise ValueError(
            f"unsupported per-set cache policy {policy!r}; expected one of {PER_SET_POLICIES}"
        )
    warm_tuple = tuple(int(line) for line in warmup_lines)
    for line in warm_tuple:
        if line < 0:
            raise ValueError(f"negative warmup cache line {line}")
    effective_state = _normalize_initial_state(initial_state, warm_tuple)

    warm_by_set: list[list[int]] = [[] for _ in range(CACHE_SETS)]
    for line in warm_tuple:
        warm_by_set[line % CACHE_SETS].append(line)

    if placement is not None:
        total_accesses, buckets = _bucket_events_from_runs(runs_or_lines, placement)
        saved_placement: Placement | None = dict(placement)
    else:
        buckets = {s: [] for s in range(CACHE_SETS)}
        raw_lines = [int(x) for x in runs_or_lines]  # type: ignore[attr-defined]
        for idx, line in enumerate(raw_lines):
            if line < 0:
                raise ValueError(f"negative cache line {line}")
            buckets[line % CACHE_SETS].append((idx << 16, line))
        total_accesses = len(raw_lines)
        saved_placement = None

    first_touches_list = [0] * CACHE_SETS
    refills_list = [0] * CACHE_SETS
    events_list: list[tuple[tuple[int, int], ...]] = [()] * CACHE_SETS

    for s in range(CACHE_SETS):
        ft, rf, evs = _replay_single_two_way_set(
            buckets[s],
            policy=policy,
            initial_state=effective_state,
            set_warmup=warm_by_set[s],
        )
        first_touches_list[s] = ft
        refills_list[s] = rf
        events_list[s] = evs

    seq_refills, nonseq_refills = _classify_merged_refills(events_list)
    return TwoWayReplayState(
        policy=policy,
        initial_state=effective_state,
        accesses=total_accesses,
        first_touches=sum(first_touches_list),
        refills=sum(refills_list),
        sequential_refills=seq_refills,
        nonsequential_refills=nonseq_refills,
        first_touches_by_set=tuple(first_touches_list),
        refills_by_set=tuple(refills_list),
        refill_events_by_set=tuple(events_list),
        replayed_sets=frozenset(range(CACHE_SETS)),
        reused_set_count=0,
        placement=saved_placement,
        warmup_lines=warm_tuple,
    )


def _selector_sets(
    selector: str,
    placement: Mapping[str, tuple[int, int]] | None,
) -> set[int]:
    if placement is None or selector not in placement:
        return set()
    addr, size = placement[selector]
    if selector.startswith("itcm:") and region_for_address(addr) == "ITCM":
        return set()
    lines = instruction_flash_lines(addr, size)
    return {line % CACHE_SETS for line in lines}


def incremental_replay_two_way(
    previous_state: TwoWayReplayState,
    runs: object,
    new_placement: Mapping[str, tuple[int, int]],
    *,
    changed_selectors: Iterable[str] | None = None,
) -> TwoWayReplayState:
    """Rescore only sets touched by old or new lines of moved inputs, then re-merge."""
    old_placement = previous_state.placement
    if old_placement is None:
        raise ValueError("incremental_replay_two_way requires a placement-backed previous_state")

    dirty_selectors = {
        sel
        for sel in (set(old_placement) | set(new_placement))
        if old_placement.get(sel) != new_placement.get(sel)
    }
    if changed_selectors is not None:
        dirty_selectors.update(str(sel) for sel in changed_selectors)

    dirty_sets_mut: set[int] = set()
    for sel in dirty_selectors:
        dirty_sets_mut.update(_selector_sets(sel, old_placement))
        dirty_sets_mut.update(_selector_sets(sel, new_placement))
    dirty_sets = frozenset(dirty_sets_mut)

    if not dirty_sets:
        return TwoWayReplayState(
            policy=previous_state.policy,
            initial_state=previous_state.initial_state,
            accesses=previous_state.accesses,
            first_touches=previous_state.first_touches,
            refills=previous_state.refills,
            sequential_refills=previous_state.sequential_refills,
            nonsequential_refills=previous_state.nonsequential_refills,
            first_touches_by_set=previous_state.first_touches_by_set,
            refills_by_set=previous_state.refills_by_set,
            refill_events_by_set=previous_state.refill_events_by_set,
            replayed_sets=frozenset(),
            reused_set_count=CACHE_SETS,
            placement=dict(new_placement),
            warmup_lines=previous_state.warmup_lines,
        )

    total_accesses, dirty_buckets = _bucket_events_from_runs(
        runs,
        new_placement,
        target_sets=dirty_sets,
    )
    warm_by_set: dict[int, list[int]] = {s: [] for s in dirty_sets}
    for line in previous_state.warmup_lines:
        s = line % CACHE_SETS
        if s in warm_by_set:
            warm_by_set[s].append(line)

    first_touches_list = list(previous_state.first_touches_by_set)
    refills_list = list(previous_state.refills_by_set)
    events_list = list(previous_state.refill_events_by_set)

    for s in dirty_sets:
        ft, rf, evs = _replay_single_two_way_set(
            dirty_buckets[s],
            policy=previous_state.policy,
            initial_state=previous_state.initial_state,
            set_warmup=warm_by_set[s],
        )
        first_touches_list[s] = ft
        refills_list[s] = rf
        events_list[s] = evs

    seq_refills, nonseq_refills = _classify_merged_refills(events_list)
    return TwoWayReplayState(
        policy=previous_state.policy,
        initial_state=previous_state.initial_state,
        accesses=total_accesses,
        first_touches=sum(first_touches_list),
        refills=sum(refills_list),
        sequential_refills=seq_refills,
        nonsequential_refills=nonseq_refills,
        first_touches_by_set=tuple(first_touches_list),
        refills_by_set=tuple(refills_list),
        refill_events_by_set=tuple(events_list),
        replayed_sets=dirty_sets,
        reused_set_count=CACHE_SETS - len(dirty_sets),
        placement=dict(new_placement),
        warmup_lines=previous_state.warmup_lines,
    )


def compute_workload_floor(
    lines: Sequence[int],
    *,
    two_way_policy: str = "lru",
    two_way_replay: TwoWayReplayState | None = None,
    capacity_lines: int = FULL_CACHE_LINES,
    warmup_lines: Sequence[int] = (),
    upper_refill_cost_us: float = 0.0,
) -> WorkloadFloor:
    """Compute unrestricted Belady-optimal floor, FA-LRU target, and recoverable µs."""
    if capacity_lines <= 0:
        raise ValueError(f"capacity_lines must be positive, got {capacity_lines}")
    if not math.isfinite(upper_refill_cost_us) or upper_refill_cost_us < 0:
        raise ValueError("upper_refill_cost_us must be finite and non-negative")
    for line in warmup_lines:
        if line < 0:
            raise ValueError(f"negative warmup cache line {line}")
    for line in lines:
        if line < 0:
            raise ValueError(f"negative cache line {line}")

    two_way_hits = _replay_online_stream(
        CACHE_SETS,
        CACHE_WAYS,
        two_way_policy,
        warmup_lines,
        lines,
    )
    import layout_native

    optimal_hits = (
        layout_native.belady_hits(lines, warmup_lines, capacity_lines)
        if layout_native.enabled()
        else _replay_belady_single_set(capacity_lines, warmup_lines, lines)
    )
    fa_lru_hits = _replay_online_stream(1, capacity_lines, "lru", warmup_lines, lines)

    vs_optimal = _compare_hit_vectors("optimal", len(warmup_lines), two_way_hits, optimal_hits)
    vs_fa_lru = _compare_hit_vectors("lru", len(warmup_lines), two_way_hits, fa_lru_hits)

    two_way_refills = (
        two_way_replay.refills if two_way_replay is not None else vs_optimal.two_way_misses
    )
    optimal_refills = vs_optimal.fully_associative_misses
    fa_lru_refills = vs_fa_lru.fully_associative_misses

    if not warmup_lines and capacity_lines >= FULL_CACHE_LINES and two_way_replay is None:
        assert two_way_refills >= optimal_refills

    above_floor = max(0, two_way_refills - optimal_refills)
    return WorkloadFloor(
        capacity_lines=capacity_lines,
        accesses=len(lines),
        distinct_lines=len(set(lines)),
        two_way_refills=two_way_refills,
        optimal_refills=optimal_refills,
        fa_lru_refills=fa_lru_refills,
        beats_fa_lru=two_way_refills < fa_lru_refills,
        refills_above_floor=above_floor,
        recoverable_us=above_floor * upper_refill_cost_us,
        vs_optimal=vs_optimal,
        vs_fa_lru=vs_fa_lru,
    )


# ---------------------------------------------------------------------------
# Model parameter experiments and multi-assumption validation
# ---------------------------------------------------------------------------
class ProvisionalRefillCosts(NamedTuple):
    """Conservative `(low_us, high_us)` provisional µs-per-refill interval."""

    low_us: float
    high_us: float


def identify_replacement_policy_abac(
    refills_per_period: float,
    *,
    tolerance: float = 0.05,
) -> str:
    """Identify cache replacement policy from steady-state `A-B-A-C` refills/period."""
    if not math.isfinite(refills_per_period) or refills_per_period < 0:
        raise ValueError("refills_per_period must be finite and non-negative")
    if not math.isfinite(tolerance) or tolerance < 0:
        raise ValueError("tolerance must be finite and non-negative")
    if abs(refills_per_period - 2.0) <= tolerance:
        return "lru"
    if abs(refills_per_period - 3.0) <= tolerance:
        return "round_robin"
    return "other"


def calibrate_refill_costs_from_experiment(
    next_line_us_per_refill: float,
    elsewhere_us_per_refill: float,
    *,
    split_threshold_us: float = 1e-4,
) -> tuple[float, float, bool]:
    """Return `(seq_cost_us, nonseq_cost_us, two_costs_needed)` from device timings."""
    if not math.isfinite(next_line_us_per_refill) or next_line_us_per_refill < 0:
        raise ValueError("next_line_us_per_refill must be finite and non-negative")
    if not math.isfinite(elsewhere_us_per_refill) or elsewhere_us_per_refill < 0:
        raise ValueError("elsewhere_us_per_refill must be finite and non-negative")
    if not math.isfinite(split_threshold_us) or split_threshold_us < 0:
        raise ValueError("split_threshold_us must be finite and non-negative")
    if abs(elsewhere_us_per_refill - next_line_us_per_refill) > split_threshold_us:
        return float(next_line_us_per_refill), float(elsewhere_us_per_refill), True
    shared = (float(next_line_us_per_refill) + float(elsewhere_us_per_refill)) / 2.0
    return shared, shared, False


def fit_provisional_refill_costs(
    development_observations: Iterable[object],
) -> ProvisionalRefillCosts:
    """Fit conservative `(low_us, high_us)` refill costs across development pairs."""
    rates: list[float] = []
    for obs in development_observations:
        if isinstance(obs, (int, float)):
            rate = float(obs)
        elif isinstance(obs, tuple) and len(obs) == 2:
            delta_refills, delta_us = int(obs[0]), float(obs[1])
            if delta_refills == 0:
                raise ValueError("development observation has zero refill delta")
            rate = delta_us / delta_refills
        elif isinstance(obs, Mapping):
            if "us_per_refill" in obs:
                rate = float(obs["us_per_refill"])
            else:
                delta_refills = int(
                    obs.get(
                        "delta_refills",
                        int(obs.get("delta_seq_refills", 0))
                        + int(obs.get("delta_nonseq_refills", 0)),
                    )
                )
                if delta_refills == 0:
                    raise ValueError("development observation has zero refill delta")
                rate = float(obs["delta_us"]) / delta_refills
        else:
            if hasattr(obs, "us_per_refill"):
                rate = float(getattr(obs, "us_per_refill"))
            else:
                delta_refills = int(
                    getattr(
                        obs,
                        "delta_refills",
                        int(getattr(obs, "delta_seq_refills", 0))
                        + int(getattr(obs, "delta_nonseq_refills", 0)),
                    )
                )
                if delta_refills == 0:
                    raise ValueError("development observation has zero refill delta")
                rate = float(getattr(obs, "delta_us")) / delta_refills

        if not math.isfinite(rate) or rate <= 0:
            raise ValueError(
                f"provisional refill cost observation must yield positive µs/refill, got {rate!r}"
            )
        rates.append(rate)

    if not rates:
        raise ValueError("at least one development observation is required")
    return ProvisionalRefillCosts(low_us=min(rates), high_us=max(rates))


# ---------------------------------------------------------------------------
# Predicted headroom and multi-assumption hold
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class FrameRefillDelta:
    """Measured anchor time and replayed refill counts for one traced frame."""

    frame: int
    anchor_us: float
    anchor_seq_refills: int
    anchor_nonseq_refills: int
    candidate_seq_refills: int
    candidate_nonseq_refills: int


@dataclass(frozen=True)
class WorkloadHeadroomPrediction:
    """Predicted peak `U`, headroom below 60,000 µs, and provisional status."""

    anchor_peak_us: float
    predicted_peak_u_us: float
    predicted_headroom_us: float
    predicted_delta_vs_anchor_us: float
    frame_predictions_us: tuple[float, ...]
    provisional: bool
    untraced_frames_unverified: bool
    target_indices: tuple[int, ...] = ()

    def targeted_frames(self) -> WorkloadHeadroomPrediction:
        """Score the original peak frames, retaining the measured peak for control checks."""
        if not self.target_indices:
            return self
        peak = max(self.frame_predictions_us[i] for i in self.target_indices)
        if peak == self.predicted_peak_u_us:
            return self
        return replace(
            self,
            predicted_peak_u_us=peak,
            predicted_headroom_us=QUALIFICATION_LIMIT_US - peak,
            predicted_delta_vs_anchor_us=peak - self.anchor_peak_us,
        )


def peak_indices(anchors: Sequence[float]) -> tuple[int, ...]:
    """Return all windows tied for the highest measured frame time."""
    peak = max(anchors, default=None)
    return tuple(i for i, anchor in enumerate(anchors) if anchor == peak)


def _normalize_cost_bounds(
    cost_us: float | tuple[float, float],
    *,
    calibrated: bool,
) -> tuple[float, float]:
    if isinstance(cost_us, tuple):
        if len(cost_us) != 2:
            raise ValueError(f"expected 2-tuple cost interval, got length {len(cost_us)}")
        low, high = float(cost_us[0]), float(cost_us[1])
    else:
        low = high = float(cost_us)
    if not math.isfinite(low) or not math.isfinite(high) or low < 0 or high < low:
        raise ValueError(f"invalid refill cost bounds ({low!r}, {high!r})")
    if calibrated and low != high:
        raise ValueError("calibrated refill cost must be a single point value")
    return refill_cost_bounds(low, high, calibrated=calibrated)


def _unpack_frame_delta(item: object) -> tuple[float, int, int, int, int]:
    if isinstance(item, tuple):
        if len(item) == 5:
            anchor_us, a_seq, a_nonseq, c_seq, c_nonseq = item
            return float(anchor_us), int(a_seq), int(a_nonseq), int(c_seq), int(c_nonseq)
        if len(item) == 6:
            _, anchor_us, a_seq, a_nonseq, c_seq, c_nonseq = item
            return float(anchor_us), int(a_seq), int(a_nonseq), int(c_seq), int(c_nonseq)
        raise ValueError(f"expected 5- or 6-tuple frame refill delta, got length {len(item)}")
    anchor_us = float(getattr(item, "anchor_us"))
    a_seq = int(getattr(item, "anchor_seq_refills"))
    a_nonseq = int(getattr(item, "anchor_nonseq_refills"))
    raw_c_seq = getattr(item, "candidate_seq_refills", None)
    c_seq = int(raw_c_seq if raw_c_seq is not None else getattr(item, "cand_seq_refills"))
    raw_c_nonseq = getattr(item, "candidate_nonseq_refills", None)
    c_nonseq = int(
        raw_c_nonseq if raw_c_nonseq is not None else getattr(item, "cand_nonseq_refills")
    )
    return anchor_us, a_seq, a_nonseq, c_seq, c_nonseq


def predict_workload_headroom(
    traced_frames: Sequence[object],
    *,
    calibrated: bool,
    seq_cost_us: float | tuple[float, float],
    nonseq_cost_us: float | tuple[float, float],
    untraced_anchor_peak_us: float | None = None,
    targeted: bool = False,
) -> WorkloadHeadroomPrediction:
    """Predict headroom in µs, retaining the untraced bound unless scoring targeted frames."""
    seq_low, seq_high = _normalize_cost_bounds(seq_cost_us, calibrated=calibrated)
    nonseq_low, nonseq_high = _normalize_cost_bounds(nonseq_cost_us, calibrated=calibrated)
    if untraced_anchor_peak_us is not None and (
        not math.isfinite(untraced_anchor_peak_us) or untraced_anchor_peak_us < 0
    ):
        raise ValueError("untraced_anchor_peak_us must be finite and non-negative")

    frame_anchors: list[float] = []
    frame_preds: list[float] = []
    for item in traced_frames:
        anchor_us, a_seq, a_nonseq, c_seq, c_nonseq = _unpack_frame_delta(item)
        if not math.isfinite(anchor_us) or anchor_us < 0:
            raise ValueError(f"invalid frame anchor_us {anchor_us!r}")
        if min(a_seq, a_nonseq, c_seq, c_nonseq) < 0:
            raise ValueError("refill counts must be non-negative")
        d_seq = c_seq - a_seq
        d_nonseq = c_nonseq - a_nonseq
        if calibrated:
            seq_term = d_seq * seq_high
            nonseq_term = d_nonseq * nonseq_high
        else:
            seq_term = d_seq * (seq_high if d_seq > 0 else seq_low)
            nonseq_term = d_nonseq * (nonseq_high if d_nonseq > 0 else nonseq_low)
        frame_anchors.append(anchor_us)
        frame_preds.append(anchor_us + seq_term + nonseq_term)

    if not frame_preds and untraced_anchor_peak_us is None:
        raise ValueError("at least one traced frame or untraced_anchor_peak_us is required")

    anchor_candidates = [*frame_anchors]
    pred_candidates = [*frame_preds]
    if untraced_anchor_peak_us is not None:
        anchor_candidates.append(untraced_anchor_peak_us)
        pred_candidates.append(untraced_anchor_peak_us)

    anchor_peak = max(anchor_candidates)
    peak_u = max(pred_candidates)
    prediction = WorkloadHeadroomPrediction(
        anchor_peak_us=anchor_peak,
        predicted_peak_u_us=peak_u,
        predicted_headroom_us=QUALIFICATION_LIMIT_US - peak_u,
        predicted_delta_vs_anchor_us=peak_u - anchor_peak,
        frame_predictions_us=tuple(frame_preds),
        provisional=not calibrated,
        untraced_frames_unverified=untraced_anchor_peak_us is not None,
        target_indices=peak_indices(frame_anchors),
    )
    return prediction.targeted_frames() if targeted else prediction


@dataclass(frozen=True)
class WorkloadAssumptionSpec:
    """Trace runs, anchor peak, allowance, and optional warmup for assumption checks."""

    runs: object = ()
    anchor_us: float | None = None
    allowance_us: Mapping[str, float] | float | None = None
    warmup_lines: tuple[int, ...] = ()
    untraced_anchor_peak_us: float | None = None
    windows: tuple[tuple[object, float], ...] = ()
    control_peaks_us: Mapping[str, float] = field(default_factory=dict)


@dataclass(frozen=True)
class AssumptionHoldReport:
    """Multi-policy and initial-state hold evaluation for an uncalibrated model."""

    holds: bool
    checked_assumptions: tuple[tuple[str, str], ...]
    failing_assumptions: tuple[str, ...]
    min_headroom_by_assumption: Mapping[tuple[str, str], float]

    def __bool__(self) -> bool:
        return self.holds


def default_allowance_us(peak_us: float | None, *, objective: str = "headroom_value") -> int:
    """Default maximum regression relative to one control peak in microseconds."""
    if objective not in OBJECTIVES:
        raise ValueError(f"unsupported objective {objective!r}")
    if peak_us is None or peak_us >= 55_000:
        return 150
    margin = 55_000 - peak_us
    if objective == "max_min":
        return max(150, min(5000, round(0.25 * margin)))
    return max(150, round(margin))


def check_assumption_predictions(
    predictions: Mapping[tuple[str, str], Mapping[str, WorkloadHeadroomPrediction]],
    workloads: Mapping[str, Any],
    *,
    objective: str,
) -> AssumptionHoldReport:
    """Check each policy/state's full set of peak predictions against controls and the objective."""
    if objective not in OBJECTIVES:
        raise ValueError(f"unsupported objective {objective!r}")
    if not predictions or not workloads:
        raise ValueError("assumptions and workloads must be non-empty")
    failures: list[str] = []
    min_headrooms: dict[tuple[str, str], float] = {}
    score = compute_headroom_value if objective == "headroom_value" else min
    for (policy, state), by_workload in predictions.items():
        if by_workload.keys() != workloads.keys():
            raise ValueError(f"{policy}/{state}: incomplete workload predictions")
        ref_headrooms: list[float] = []
        cand_headrooms: list[float] = []
        for workload_id, pred in by_workload.items():
            spec = workloads[workload_id]
            ev = WorkloadEvaluation.from_prediction(
                pred,
                allowances_us=getattr(spec, "allowances_us", getattr(spec, "allowance_us", None)),
                control_peaks_us=getattr(spec, "control_peaks_us", None),
            )
            for violation in _check_control_allowances(workload_id, ev, pred.anchor_peak_us, objective):
                failures.append(f"{policy}/{state}:{violation}")
            ref_headrooms.append(QUALIFICATION_LIMIT_US - pred.anchor_peak_us)
            cand_headrooms.append(pred.predicted_headroom_us)

        min_headrooms[(policy, state)] = min(cand_headrooms)
        cand_value, ref_value = score(cand_headrooms), score(ref_headrooms)
        if cand_value < ref_value - 1e-9:
            failures.append(
                f"{policy}/{state}: {objective} {cand_value:.6f} < reference {ref_value:.6f}"
            )
    return AssumptionHoldReport(
        holds=not failures,
        checked_assumptions=tuple(predictions),
        failing_assumptions=tuple(failures),
        min_headroom_by_assumption=min_headrooms,
    )


def candidate_holds_across_assumptions(
    workloads: Mapping[str, WorkloadAssumptionSpec | Any],
    reference_placement: Mapping[str, tuple[int, int]],
    candidate_placement: Mapping[str, tuple[int, int]],
    *,
    policy_measured: bool = False,
    measured_policy: str = "lru",
    refill_cost_measured: bool = False,
    seq_cost_us: float | tuple[float, float] = (0.05, 0.25),
    nonseq_cost_us: float | tuple[float, float] = (0.05, 0.25),
    policies: Sequence[str] = ("lru", "round_robin", "plru"),
    initial_states: Sequence[str] = ("cold", "warmup", "adversarial"),
    objective: str = "max_min",
    calibrated: bool | None = None,
) -> AssumptionHoldReport:
    """Replay all workload windows and check controls and the objective under each assumption."""
    calibrated = refill_cost_measured if calibrated is None else calibrated
    active_policies = (measured_policy,) if policy_measured else tuple(policies)
    predictions: dict[tuple[str, str], dict[str, WorkloadHeadroomPrediction]] = {}
    has_warmup = any(getattr(spec, "warmup_lines", ()) for spec in workloads.values())
    for policy in active_policies:
        for state in initial_states:
            if state == "warmup" and not has_warmup and (policy, "cold") in predictions:
                predictions[(policy, state)] = predictions[(policy, "cold")]
                continue
            by_workload: dict[str, WorkloadHeadroomPrediction] = {}
            for workload_id, spec in workloads.items():
                windows = getattr(spec, "windows", ())
                if not windows:
                    if spec.anchor_us is None:
                        raise ValueError(f"{workload_id}: missing anchor for assumption checks")
                    windows = ((spec.runs, spec.anchor_us),)
                deltas: list[FrameRefillDelta] = []
                for frame, (runs, anchor_us) in enumerate(windows):
                    ref = full_replay_two_way(
                        runs,
                        reference_placement,
                        policy=policy,
                        warmup_lines=getattr(spec, "warmup_lines", ()),
                        initial_state=state,
                    )
                    cand = incremental_replay_two_way(ref, runs, candidate_placement)
                    deltas.append(
                        FrameRefillDelta(
                            frame=frame,
                            anchor_us=anchor_us,
                            anchor_seq_refills=ref.sequential_refills,
                            anchor_nonseq_refills=ref.nonsequential_refills,
                            candidate_seq_refills=cand.sequential_refills,
                            candidate_nonseq_refills=cand.nonsequential_refills,
                        )
                    )
                by_workload[workload_id] = predict_workload_headroom(
                    deltas,
                    calibrated=calibrated,
                    seq_cost_us=seq_cost_us,
                    nonseq_cost_us=nonseq_cost_us,
                    untraced_anchor_peak_us=getattr(spec, "untraced_anchor_peak_us", None),
                )
            predictions[(policy, state)] = by_workload
    return check_assumption_predictions(predictions, workloads, objective=objective)


# ---------------------------------------------------------------------------
# Trace classification, development falsification quarantine, and headroom ranking
# ---------------------------------------------------------------------------
def classify_trace_evidence(
    evidence_level: str,
    *,
    trace_source: str = "armv7em_emulator",
    validated: bool = True,
    prediction_falsified: bool = False,
) -> str:
    """Classify effective evidence tier; host or instrumented traces downgrade to sampled."""
    if evidence_level not in EVIDENCE_LEVELS:
        raise ValueError(
            f"invalid evidence_level {evidence_level!r}; expected one of {EVIDENCE_LEVELS}"
        )
    if evidence_level == "missing":
        return "missing"
    if evidence_level == "ordered":
        if (
            trace_source in DOWNGRADED_SAMPLED_TRACE_SOURCES
            or trace_source not in SHIPPING_ORDERED_TRACE_SOURCES
        ):
            return "sampled"
        if prediction_falsified:
            return "falsified_ordered"
        if not validated:
            return "unvalidated_ordered"
        return "ordered"
    if evidence_level == "sampled":
        return "sampled" if validated else "unvalidated_sampled"
    return "static" if validated else "unvalidated_static"


def quarantine_falsified_workloads(
    dev_pair_results: Iterable[object],
    *,
    noise_floor_us: float = 0.0,
) -> frozenset[str]:
    """Return workloads where replay predicted a gain (`< 0`) yet device measured slower (`> 0`)."""
    if not math.isfinite(noise_floor_us) or noise_floor_us < 0:
        raise ValueError("noise_floor_us must be finite and non-negative")
    quarantined: set[str] = set()
    for entry in dev_pair_results:
        if isinstance(entry, tuple) and len(entry) == 3:
            workload_id, predicted_delta_us, measured_delta_us = (
                str(entry[0]),
                float(entry[1]),
                float(entry[2]),
            )
        elif isinstance(entry, Mapping):
            workload_id = str(entry.get("workload_id", entry.get("workload", "")))
            predicted_delta_us = float(entry["predicted_delta_us"])
            measured_delta_us = float(entry["measured_delta_us"])
        else:
            raw_id = getattr(entry, "workload_id", None)
            workload_id = str(
                raw_id if raw_id is not None else getattr(entry, "workload")
            )
            predicted_delta_us = float(getattr(entry, "predicted_delta_us"))
            measured_delta_us = float(getattr(entry, "measured_delta_us"))

        if not workload_id:
            raise ValueError("development pair entry missing workload_id")
        if not math.isfinite(predicted_delta_us) or not math.isfinite(measured_delta_us):
            raise ValueError(f"non-finite delta in development pair for {workload_id!r}")
        if predicted_delta_us < -noise_floor_us and measured_delta_us > noise_floor_us:
            quarantined.add(workload_id)
    return frozenset(quarantined)


@dataclass(frozen=True)
class WorkloadEvaluation:
    """Per-workload trace classification, predicted peak `U`, and control allowances."""

    evidence_level: str
    validated: bool = True
    predicted_peak_u_us: float | None = None
    anchor_peak_us: float | None = None
    allowances_us: Mapping[str, float] | float | None = None
    control_peaks_us: Mapping[str, float] = field(default_factory=dict)
    trace_source: str = "armv7em_emulator"
    prediction_falsified: bool = False
    provisional: bool = False
    affected: bool = False
    touches_shared_line: bool = False
    holds_under_alternatives: bool = True
    untraced_frames_unverified: bool = False
    line_crossings: int | float = 0
    jump_distance: int | float = 0
    unknowns: tuple[str, ...] = ()
    assumption_peaks_us: Mapping[str, float] = field(default_factory=dict)
    window_refill_gaps: tuple[int, ...] = ()
    window_deltas: tuple[FrameRefillDelta, ...] = ()
    frame_predictions_us: tuple[float, ...] = ()

    def __post_init__(self) -> None:
        if any(not math.isfinite(v) or v < 0 for v in self.assumption_peaks_us.values()):
            raise ValueError("assumption peaks must be finite and non-negative")
        if any(not isinstance(g, int) or g < 0 for g in self.window_refill_gaps):
            raise ValueError("window gaps must be non-negative refill counts")
        if self.window_refill_gaps and self.window_deltas and (
            len(self.window_refill_gaps) != len(self.window_deltas)
        ):
            raise ValueError("incomplete per-window gaps")
        if self.evidence_level not in EVIDENCE_LEVELS:
            raise ValueError(
                f"invalid evidence_level {self.evidence_level!r}; expected one of {EVIDENCE_LEVELS}"
            )
        if self.predicted_peak_u_us is not None and (
            not math.isfinite(self.predicted_peak_u_us) or self.predicted_peak_u_us < 0
        ):
            raise ValueError("predicted_peak_u_us must be finite and non-negative")
        if self.anchor_peak_us is not None and (
            not math.isfinite(self.anchor_peak_us) or self.anchor_peak_us < 0
        ):
            raise ValueError("anchor_peak_us must be finite and non-negative")
        if isinstance(self.allowances_us, (int, float)):
            if not math.isfinite(self.allowances_us) or self.allowances_us < 0:
                raise ValueError("allowance in microseconds must be finite and non-negative")
        elif isinstance(self.allowances_us, Mapping):
            for ctrl, val in self.allowances_us.items():
                if not math.isfinite(val) or val < 0:
                    raise ValueError(
                        f"allowance for control {ctrl!r} must be finite and non-negative"
                    )
        for ctrl, peak in self.control_peaks_us.items():
            if not math.isfinite(peak) or peak < 0:
                raise ValueError(f"control peak for {ctrl!r} must be finite and non-negative")
        if not math.isfinite(self.line_crossings) or not math.isfinite(self.jump_distance):
            raise ValueError("locality metrics must be finite")

    @classmethod
    def from_prediction(
        cls,
        prediction: WorkloadHeadroomPrediction,
        *,
        allowances_us: Mapping[str, float] | float | None = None,
        control_peaks_us: Mapping[str, float] | None = None,
        trace_source: str = "armv7em_emulator",
        affected: bool = False,
        touches_shared_line: bool = False,
        holds_under_alternatives: bool = True,
    ) -> WorkloadEvaluation:
        """Build a validated ordered `WorkloadEvaluation` from a `WorkloadHeadroomPrediction`."""
        return cls(
            evidence_level="ordered",
            validated=True,
            predicted_peak_u_us=prediction.predicted_peak_u_us,
            anchor_peak_us=prediction.anchor_peak_us,
            allowances_us=allowances_us,
            control_peaks_us=dict(control_peaks_us or {}),
            trace_source=trace_source,
            provisional=prediction.provisional,
            affected=affected,
            touches_shared_line=touches_shared_line,
            holds_under_alternatives=holds_under_alternatives,
            untraced_frames_unverified=prediction.untraced_frames_unverified,
            frame_predictions_us=prediction.frame_predictions_us,
        )


@dataclass(frozen=True)
class CandidateLayout:
    """Whole-image candidate with per-workload evaluations and tie-break costs."""

    candidate_id: str
    workload_evaluations: Mapping[str, WorkloadEvaluation]
    moved_bytes: int = 0
    padding_bytes: int = 0
    locality_cost: int = 0
    canonical_recipe_key: tuple[Any, ...] = ()
    headroom_value: float = 0.0
    moved_unknown_workloads: tuple[str, ...] = ()

    def __post_init__(self) -> None:
        if not self.candidate_id:
            raise ValueError("candidate_id must be non-empty")
        if self.moved_bytes < 0:
            raise ValueError("moved_bytes must be non-negative")


@dataclass(frozen=True)
class ExploratoryCandidate:
    """Candidate excluded from the main round due to missing or degraded coverage."""

    candidate_id: str
    reasons: tuple[str, ...]


@dataclass(frozen=True)
class RankedCandidate:
    """Comparable candidate ordered by admissibility, hold status, and µs headroom."""

    candidate_id: str
    admissible: bool
    held_for_direct_measurement: bool
    min_headroom_us: float
    bottom_three_mean_headroom_us: float
    max_u_us: float
    workload_u_us: Mapping[str, float]
    workload_headrooms_us: Mapping[str, float]
    provisional_workloads: tuple[str, ...] = ()
    unverified_untraced_workloads: tuple[str, ...] = ()
    required_direct_measurements: tuple[str, ...] = ()
    inadmissible_reasons: tuple[str, ...] = ()
    moved_bytes: int = 0
    padding_bytes: int = 0
    locality_cost: int = 0
    canonical_recipe_key: tuple[Any, ...] = ()
    headroom_value: float = 0.0
    weighted_residual: float | None = None
    worst_margin_us: float | None = None
    limiting_workload: str | None = None
    limiting_assumption: str | None = None
    meets_margin: bool = True

    def objective_pair(self, objective: str) -> tuple[float, float]:
        """Return the two full-precision headroom statistics in descending priority."""
        if objective == "headroom_value":
            return self.headroom_value, self.min_headroom_us
        if objective == "max_min":
            return self.min_headroom_us, self.bottom_three_mean_headroom_us
        raise ValueError(f"unsupported objective {objective!r}")


@dataclass(frozen=True)
class RankingReport:
    """Outcome of a frozen whole-image predicted-headroom ranking round."""

    status: str
    mode: str
    ranked: tuple[RankedCandidate, ...]
    held_candidates: tuple[str, ...]
    inadmissible_candidates: tuple[str, ...]
    exploratory: tuple[str, ...]
    exploratory_reasons: Mapping[str, tuple[str, ...]]
    exploratory_details: tuple[ExploratoryCandidate, ...]
    modeled_workloads: tuple[str, ...]
    provisional_workloads: tuple[str, ...]
    unknown_workloads: tuple[str, ...]
    downgraded_to_sampled_workloads: tuple[str, ...]
    quarantined_workloads: tuple[str, ...]
    scheduled_measurements: tuple[str, ...]


def _unknown_tier_rank(effective_class: str) -> int:
    if effective_class == "ordered":
        return 3
    if effective_class in ("sampled", "falsified_ordered", "unvalidated_ordered"):
        return 2
    if effective_class == "static":
        return 1
    return 0


def _bottom_three_mean(headrooms: Sequence[float]) -> float:
    smallest = sorted(headrooms)[:3]
    return sum(smallest) / len(smallest)


def _headroom_value_term(headroom_us: float) -> float:
    """Concave marginal-value term V(h) = ln(h) for h >= 1 us, linear continuation below."""
    if headroom_us >= 1.0:
        return math.log(headroom_us)
    return headroom_us - 1.0


def compute_headroom_value(headrooms_us: Sequence[float]) -> float:
    """Return total concave headroom value sum_i V(h_i) across modeled workloads."""
    return sum(_headroom_value_term(float(h)) for h in headrooms_us)


def _check_control_allowances(
    workload: str,
    cand_ev: WorkloadEvaluation,
    ref_peak_us: float,
    objective: str,
) -> list[str]:
    """Return any allowance or model-hold violation descriptions for `workload`."""
    assert cand_ev.predicted_peak_u_us is not None
    cand_u = cand_ev.predicted_peak_u_us
    violations: list[str] = []

    if not cand_ev.holds_under_alternatives:
        violations.append(f"{workload}: fails alternative policy or initial-state hold")

    controls = dict(cand_ev.control_peaks_us)
    controls.setdefault(
        "reference", cand_ev.anchor_peak_us if cand_ev.anchor_peak_us is not None else ref_peak_us
    )
    if cand_u >= QUALIFICATION_LIMIT_US and controls["reference"] < QUALIFICATION_LIMIT_US:
        violations.append(
            f"{workload}: predicted peak {cand_u:.2f} us reaches 60000.00 us live limit"
        )

    explicit = cand_ev.allowances_us
    if isinstance(explicit, (int, float)):
        allowances = dict.fromkeys(controls, float(explicit))
    else:
        allowances = {
            name: default_allowance_us(peak, objective=objective)
            for name, peak in controls.items()
        }
        allowances.update(explicit or {})
    for ctrl_name, limit in sorted(allowances.items()):
        if ctrl_name not in controls:
            violations.append(f"{workload}: missing control peak for {ctrl_name!r}")
            continue
        delta = cand_u - controls[ctrl_name]
        if delta > float(limit) + 1e-9:
            violations.append(
                f"{workload}: +{delta:.2f} us vs {ctrl_name} exceeds allowance {float(limit):.2f} us"
            )
    return violations


def residual_weight(incumbent_peak_us: float) -> float:
    """Freeze residual costs at the incumbent's marginal log-headroom value."""
    return 1.0 / max(1.0, QUALIFICATION_LIMIT_US - incumbent_peak_us)


def rank_candidates(
    candidates: Sequence[CandidateLayout],
    *,
    quarantined_workloads: Iterable[str] = (),
    objective: str = "max_min",
    minimum_margin_us: float | None = None,
    required_assumptions: Iterable[str] = (),
) -> RankingReport:
    """Rank comparable candidates by admissibility and predicted headroom objective."""
    if minimum_margin_us is not None and (
        not math.isfinite(minimum_margin_us) or minimum_margin_us < 0
    ):
        raise ValueError("minimum_margin_us must be finite and non-negative")
    required = set(required_assumptions)
    if objective not in OBJECTIVES:
        raise ValueError(f"unsupported objective {objective!r}; expected one of {OBJECTIVES}")
    seen_ids: set[str] = set()
    reference: CandidateLayout | None = None
    for candidate in candidates:
        if candidate.candidate_id in seen_ids:
            raise ValueError(f"duplicate candidate_id {candidate.candidate_id!r}")
        seen_ids.add(candidate.candidate_id)
        if candidate.candidate_id == "reference":
            reference = candidate
    if reference is None:
        raise ValueError("candidate pool must include 'reference'")

    quarantine_set = {str(w) for w in quarantined_workloads}
    benchmark_workloads = sorted(reference.workload_evaluations)

    ref_classes: dict[str, str] = {}
    downgraded_list: list[str] = []
    quarantined_list: list[str] = []
    modeled_list: list[str] = []
    unknown_list: list[str] = []

    for workload in benchmark_workloads:
        ref_ev = reference.workload_evaluations[workload]
        is_falsified = workload in quarantine_set or ref_ev.prediction_falsified
        eff_class = classify_trace_evidence(
            ref_ev.evidence_level,
            trace_source=ref_ev.trace_source,
            validated=ref_ev.validated,
            prediction_falsified=is_falsified,
        )
        ref_classes[workload] = eff_class
        if (
            ref_ev.evidence_level == "ordered"
            and eff_class == "sampled"
        ):
            downgraded_list.append(workload)
        if is_falsified:
            quarantined_list.append(workload)
        if eff_class == "ordered":
            if ref_ev.predicted_peak_u_us is None:
                raise ValueError(
                    f"reference modeled workload {workload!r} requires predicted_peak_u_us"
                )
            modeled_list.append(workload)
        else:
            unknown_list.append(workload)

    modeled_workloads = tuple(modeled_list)
    unknown_workloads = tuple(unknown_list)
    unknown_set = set(unknown_workloads)
    downgraded_workloads = tuple(downgraded_list)
    quarantined_tuple = tuple(quarantined_list)

    comparable: list[CandidateLayout] = []
    exploratory_details: list[ExploratoryCandidate] = []

    for candidate in candidates:
        if candidate.candidate_id == "reference":
            comparable.append(candidate)
            continue

        reasons: list[str] = []
        extra = sorted(set(candidate.workload_evaluations) - set(benchmark_workloads))
        for workload in extra:
            reasons.append(f"{workload}: unmatched workload absent from reference")

        for workload in benchmark_workloads:
            ref_class = ref_classes[workload]
            cand_ev = candidate.workload_evaluations.get(workload)
            if cand_ev is None or cand_ev.evidence_level == "missing":
                if ref_class != "missing":
                    reasons.append(
                        f"{workload}: missing workload coverage (reference={ref_class})"
                    )
                continue

            is_cand_falsified = workload in quarantine_set or cand_ev.prediction_falsified
            cand_class = classify_trace_evidence(
                cand_ev.evidence_level,
                trace_source=cand_ev.trace_source,
                validated=cand_ev.validated,
                prediction_falsified=is_cand_falsified,
            )
            if ref_class == "ordered":
                if cand_class != "ordered":
                    reasons.append(
                        f"{workload}: degraded ordered coverage ({cand_class})"
                    )
                    continue
                if cand_ev.predicted_peak_u_us is None:
                    reasons.append(f"{workload}: missing predicted_peak_u_us")
                    continue
            else:
                if _unknown_tier_rank(cand_class) < _unknown_tier_rank(ref_class):
                    reasons.append(
                        f"{workload}: degraded tier {cand_class} < {ref_class}"
                    )

        if reasons:
            exploratory_details.append(
                ExploratoryCandidate(
                    candidate_id=candidate.candidate_id,
                    reasons=tuple(reasons),
                )
            )
        else:
            comparable.append(candidate)

    scheduled_set: set[str] = set()
    held_ids_prelim: list[str] = []
    required_by_cand: dict[str, tuple[str, ...]] = {}

    for cand in comparable:
        req: set[str] = {w for w in cand.moved_unknown_workloads if w in unknown_set or w not in benchmark_workloads}
        for workload in unknown_workloads:
            ev = cand.workload_evaluations.get(workload)
            if ev is not None and (ev.affected or ev.touches_shared_line):
                req.add(workload)
        req_tuple = tuple(sorted(req))
        required_by_cand[cand.candidate_id] = req_tuple
        scheduled_set.update(req_tuple)
        if req_tuple and cand.candidate_id != "reference":
            held_ids_prelim.append(cand.candidate_id)

    exploratory_ids = tuple(item.candidate_id for item in exploratory_details)
    exploratory_reasons = {item.candidate_id: item.reasons for item in exploratory_details}
    scheduled_measurements = tuple(sorted(scheduled_set))

    if not modeled_workloads:
        return RankingReport(
            status="insufficient_evidence",
            mode="none",
            ranked=(),
            held_candidates=tuple(held_ids_prelim),
            inadmissible_candidates=(),
            exploratory=exploratory_ids,
            exploratory_reasons=exploratory_reasons,
            exploratory_details=tuple(exploratory_details),
            modeled_workloads=modeled_workloads,
            provisional_workloads=(),
            unknown_workloads=unknown_workloads,
            downgraded_to_sampled_workloads=downgraded_workloads,
            quarantined_workloads=quarantined_tuple,
            scheduled_measurements=scheduled_measurements,
        )

    ref_peaks = {
        workload: float(reference.workload_evaluations[workload].predicted_peak_u_us)  # type: ignore[arg-type]
        for workload in modeled_workloads
    }

    all_provisional: set[str] = set()
    ranked_entries: list[tuple[tuple[Any, ...], RankedCandidate]] = []
    weights = {}
    for workload in modeled_workloads:
        anchor = reference.workload_evaluations[workload].anchor_peak_us
        peak = ref_peaks[workload] if anchor is None else anchor
        weights[workload] = residual_weight(peak)

    for cand in comparable:
        u_by_w: dict[str, float] = {}
        headroom_by_w: dict[str, float] = {}
        cand_provisional: list[str] = []
        cand_untraced: list[str] = []
        violations: list[str] = []
        margins = []
        residuals = []
        incomplete = False

        for workload in modeled_workloads:
            ev = cand.workload_evaluations[workload]
            assert ev.predicted_peak_u_us is not None
            u_val = float(ev.predicted_peak_u_us)
            u_by_w[workload] = u_val
            headroom_by_w[workload] = QUALIFICATION_LIMIT_US - u_val
            margins.append((headroom_by_w[workload], workload, "primary"))
            margins.extend(
                (QUALIFICATION_LIMIT_US - peak, workload, name)
                for name, peak in ev.assumption_peaks_us.items()
            )
            missing = required.difference(ev.assumption_peaks_us)
            if missing:
                incomplete = True
                violations.append(f"{workload}: missing assumptions {sorted(missing)}")
            gaps = ev.window_refill_gaps
            if gaps:
                residuals.append(weights[workload] * (sum(gaps) / len(gaps)))
            if ev.provisional:
                cand_provisional.append(workload)
                all_provisional.add(workload)
            if ev.untraced_frames_unverified:
                cand_untraced.append(workload)
            violations.extend(_check_control_allowances(workload, ev, ref_peaks[workload], objective))

        headroom_vals = list(headroom_by_w.values())
        min_headroom = min(headroom_vals)
        bottom3_mean = _bottom_three_mean(headroom_vals)
        h_val = compute_headroom_value(headroom_vals)
        max_u = max(u_by_w.values())
        req_direct = required_by_cand[cand.candidate_id]
        is_held = bool(req_direct) and cand.candidate_id != "reference"
        worst, limiting, assumption = min(margins)
        meets_margin = minimum_margin_us is None or (
            not incomplete and worst >= minimum_margin_us
        )
        if not meets_margin:
            violations.append(f"{limiting}: required minimum margin {minimum_margin_us} us not met")
        residual = math.fsum(residuals) if len(residuals) == len(modeled_workloads) else None
        is_admissible = not violations

        entry = RankedCandidate(
            candidate_id=cand.candidate_id,
            admissible=is_admissible,
            held_for_direct_measurement=is_held,
            min_headroom_us=min_headroom,
            bottom_three_mean_headroom_us=bottom3_mean,
            max_u_us=max_u,
            workload_u_us=u_by_w,
            workload_headrooms_us=headroom_by_w,
            provisional_workloads=tuple(cand_provisional),
            unverified_untraced_workloads=tuple(cand_untraced),
            required_direct_measurements=req_direct,
            inadmissible_reasons=tuple(violations),
            moved_bytes=cand.moved_bytes,
            padding_bytes=cand.padding_bytes,
            locality_cost=cand.locality_cost,
            canonical_recipe_key=cand.canonical_recipe_key,
            headroom_value=h_val,
            weighted_residual=residual,
            worst_margin_us=None if incomplete else worst,
            limiting_workload=None if incomplete else limiting,
            limiting_assumption=None if incomplete else assumption,
            meets_margin=meets_margin,
        )
        first, second = entry.objective_pair(objective)
        tier = (not is_admissible, is_held, -first, -second)
        costs = (
            cand.moved_bytes,
            cand.padding_bytes,
            cand.locality_cost,
            cand.canonical_recipe_key,
            cand.candidate_id != "reference",
            cand.candidate_id,
        )
        ranked_entries.append(((tier, costs), entry))

    incomplete_ties = {tier for (tier, _), entry in ranked_entries if entry.weighted_residual is None}

    def ranking_key(pair):
        (tier, costs), entry = pair
        return tier, 0.0 if tier in incomplete_ties else entry.weighted_residual, costs

    ranked_entries.sort(key=ranking_key)
    ordered_ranked = tuple(pair[1] for pair in ranked_entries)
    held_candidates = tuple(
        item.candidate_id for item in ordered_ranked if item.held_for_direct_measurement
    )
    inadmissible_candidates = tuple(
        item.candidate_id for item in ordered_ranked if not item.admissible
    )

    return RankingReport(
        status="ranked",
        mode="headroom_value" if objective == "headroom_value" else "predicted_headroom_us",
        ranked=ordered_ranked,
        held_candidates=held_candidates,
        inadmissible_candidates=inadmissible_candidates,
        exploratory=exploratory_ids,
        exploratory_reasons=exploratory_reasons,
        exploratory_details=tuple(exploratory_details),
        modeled_workloads=modeled_workloads,
        provisional_workloads=tuple(sorted(all_provisional)),
        unknown_workloads=unknown_workloads,
        downgraded_to_sampled_workloads=downgraded_workloads,
        quarantined_workloads=quarantined_tuple,
        scheduled_measurements=scheduled_measurements,
    )


# ---------------------------------------------------------------------------
# Falsification and baseline comparison
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class FalsificationLayout:
    """One candidate layout in a falsification pool with measured and predicted peaks."""

    layout_id: str
    worst_peak_us: float | None = None
    predicted_peak_us: float | None = None
    predicted_peaks_us: Mapping[str, float] = field(default_factory=dict)
    safe_gain: bool = False
    independently_qualified: bool = False
    allowance_violated: bool = False
    device_minutes: float = 0.0
    strategy_scores: Mapping[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        if not self.layout_id:
            raise ValueError("layout_id must be non-empty")
        if self.worst_peak_us is not None and (
            not math.isfinite(self.worst_peak_us) or self.worst_peak_us < 0
        ):
            raise ValueError("worst_peak_us must be finite and non-negative")
        if self.predicted_peak_us is not None and (
            not math.isfinite(self.predicted_peak_us) or self.predicted_peak_us < 0
        ):
            raise ValueError("predicted_peak_us must be finite and non-negative")
        for strat, pred in self.predicted_peaks_us.items():
            if not math.isfinite(pred) or pred < 0:
                raise ValueError(
                    f"predicted_peaks_us[{strat!r}] must be finite and non-negative"
                )
        if not math.isfinite(self.device_minutes) or self.device_minutes < 0:
            raise ValueError("device_minutes must be finite and non-negative")


@dataclass(frozen=True)
class FalsificationCase:
    """One layout-selection case tagged by layout family for held-out splits."""

    case_id: str
    family: str
    layouts: tuple[FalsificationLayout, ...]
    strategy_rankings: Mapping[str, tuple[str, ...]] = field(default_factory=dict)
    unknown_for: tuple[str, ...] = ()
    held_out: bool = True
    device_minutes_per_shortlisted: float = 0.0

    def __post_init__(self) -> None:
        if not self.case_id or not self.family:
            raise ValueError("case_id and family must be non-empty")
        if (
            not math.isfinite(self.device_minutes_per_shortlisted)
            or self.device_minutes_per_shortlisted < 0
        ):
            raise ValueError("device_minutes_per_shortlisted must be finite and non-negative")


@dataclass(frozen=True)
class StrategyFalsificationSummary:
    """Held-out shortlist performance, prediction error, and safety metrics."""

    strategy: str
    safe_gains_shortlisted: int
    qualified_improvements: int
    harmful_recommendations: int
    worst_headroom_us: float | None
    unknown_cases: int
    missing_measurements: int
    device_minutes: float
    safe_gains_per_device_minute: float
    prediction_error_us: float | None = None


@dataclass(frozen=True)
class FalsificationReport:
    """Held-out comparison of temporal ranking against simpler baselines."""

    verdict: str
    summaries: Mapping[str, StrategyFalsificationSummary]
    best_baseline: str | None
    evaluated_cases: tuple[str, ...]
    held_out_families: tuple[str, ...]


def _ordered_case_layouts(
    case: FalsificationCase,
    strategy: str,
) -> list[FalsificationLayout] | None:
    if strategy in case.unknown_for:
        return None
    by_id = {layout.layout_id: layout for layout in case.layouts}
    if len(by_id) != len(case.layouts):
        raise ValueError(f"case {case.case_id!r} contains duplicate layout_id")
    if strategy in case.strategy_rankings:
        order = case.strategy_rankings[strategy]
        if not order:
            return None
        resolved: list[FalsificationLayout] = []
        for layout_id in order:
            if layout_id not in by_id:
                raise ValueError(
                    f"case {case.case_id!r} ranking for {strategy!r} names unknown {layout_id!r}"
                )
            resolved.append(by_id[layout_id])
        return resolved
    scored = [layout for layout in case.layouts if strategy in layout.strategy_scores]
    if not scored:
        return None
    scored.sort(key=lambda layout: (layout.strategy_scores[strategy], layout.layout_id))
    return scored


def evaluate_falsification(
    cases: Sequence[FalsificationCase],
    *,
    shortlist_size: int = 1,
    device_budget_minutes: float | None = None,
    held_out_families: Iterable[str] | None = None,
    strategies: Sequence[str] = FALSIFICATION_STRATEGIES,
) -> FalsificationReport:
    """Evaluate `"temporal"` against baselines at equal shortlist size and budget."""
    if shortlist_size <= 0:
        raise ValueError(f"shortlist_size must be positive, got {shortlist_size}")
    if device_budget_minutes is not None and (
        not math.isfinite(device_budget_minutes) or device_budget_minutes <= 0
    ):
        raise ValueError("device_budget_minutes must be finite and positive")
    strategy_tuple = tuple(dict.fromkeys(strategies))
    if "temporal" not in strategy_tuple or len(strategy_tuple) < 2:
        raise ValueError("strategies must include 'temporal' and at least one baseline")

    if held_out_families is not None:
        family_filter = set(held_out_families)
        active_cases = [case for case in cases if case.family in family_filter]
    else:
        active_cases = [case for case in cases if case.held_out]

    active_families = tuple(sorted({case.family for case in active_cases}))
    evaluated_ids = tuple(case.case_id for case in active_cases)

    summaries: dict[str, StrategyFalsificationSummary] = {}
    missing_signatures: dict[str, tuple[int, tuple[tuple[str, str], ...]]] = {}

    for strategy in strategy_tuple:
        safe_gains = 0
        qualified = 0
        harmful = 0
        headrooms: list[float] = []
        abs_errors: list[float] = []
        unknown_cases = 0
        missing_items: list[tuple[str, str]] = []
        spent_minutes = 0.0
        budget_exhausted = False

        for case in active_cases:
            ordered = _ordered_case_layouts(case, strategy)
            if ordered is None:
                unknown_cases += 1
                continue
            shortlist = ordered[:shortlist_size]
            for layout in shortlist:
                cost = (
                    layout.device_minutes
                    if layout.device_minutes > 0
                    else case.device_minutes_per_shortlisted
                )
                if (
                    device_budget_minutes is not None
                    and spent_minutes + cost > device_budget_minutes + 1e-12
                ):
                    budget_exhausted = True
                    break
                if layout.worst_peak_us is None:
                    missing_items.append((case.case_id, layout.layout_id))
                    continue
                spent_minutes += cost
                headroom = QUALIFICATION_LIMIT_US - layout.worst_peak_us
                headrooms.append(headroom)
                pred = layout.predicted_peaks_us.get(strategy, layout.predicted_peak_us)
                if pred is not None:
                    abs_errors.append(abs(pred - layout.worst_peak_us))
                is_harmful = (
                    layout.allowance_violated
                    or layout.worst_peak_us >= QUALIFICATION_LIMIT_US
                )
                if is_harmful:
                    harmful += 1
                else:
                    if layout.safe_gain:
                        safe_gains += 1
                    if layout.independently_qualified:
                        qualified += 1
            if budget_exhausted:
                break

        rate = safe_gains / spent_minutes if spent_minutes > 0 else 0.0
        missing_count = len(missing_items)
        missing_signatures[strategy] = (missing_count, tuple(missing_items))
        pred_error = (sum(abs_errors) / len(abs_errors)) if abs_errors else None
        summaries[strategy] = StrategyFalsificationSummary(
            strategy=strategy,
            safe_gains_shortlisted=safe_gains,
            qualified_improvements=qualified,
            harmful_recommendations=harmful,
            worst_headroom_us=min(headrooms) if headrooms else None,
            unknown_cases=unknown_cases,
            missing_measurements=missing_count,
            device_minutes=spent_minutes,
            safe_gains_per_device_minute=rate,
            prediction_error_us=pred_error,
        )

    baselines = [s for s in strategy_tuple if s != "temporal"]
    best_baseline = max(
        baselines,
        key=lambda name: (
            summaries[name].safe_gains_per_device_minute,
            -summaries[name].harmful_recommendations,
            summaries[name].qualified_improvements,
            summaries[name].worst_headroom_us
            if summaries[name].worst_headroom_us is not None
            else -math.inf,
        ),
    )

    if len(set(missing_signatures.values())) > 1:
        verdict = "inconclusive"
    else:
        temporal = summaries["temporal"]
        max_baseline_rate = max(
            summaries[name].safe_gains_per_device_minute for name in baselines
        )
        min_baseline_harmful = min(
            summaries[name].harmful_recommendations for name in baselines
        )
        if (
            temporal.qualified_improvements >= 1
            and temporal.safe_gains_per_device_minute > max_baseline_rate
            and temporal.harmful_recommendations <= min_baseline_harmful
        ):
            verdict = "advance"
        else:
            verdict = "retain_manual"

    return FalsificationReport(
        verdict=verdict,
        summaries=summaries,
        best_baseline=best_baseline,
        evaluated_cases=evaluated_ids,
        held_out_families=active_families,
    )
