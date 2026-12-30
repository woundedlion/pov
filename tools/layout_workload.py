# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Workload timing, limits and predecessor traces for flash layout search."""

from __future__ import annotations

from array import array
from collections.abc import Mapping
from dataclasses import dataclass, field
from pathlib import Path

import hot_layout as hl
import layout_compact as compact
import layout_model as lm
import layout_records as lr


@dataclass(frozen=True)
class SearchWorkload:
    """Protected workload input to offline search and finalist verification."""

    workload_id: str
    effect: str
    trace: lr.TraceRecord | None = None
    anchor_peak_us: float | None = None
    untraced_anchor_peak_us: float | None = None
    allowances_us: Mapping[str, float] | float | None = None
    control_peaks_us: Mapping[str, float] = field(default_factory=dict)
    warmup_lines: tuple[int, ...] = ()
    calibrated: bool | None = None
    predecessor: str = "boot"
    is_transition: bool = False
    trace_path: Path | None = None
    warmup_runs: tuple[lr.ByteRun, ...] = ()
    warmup_path: Path | None = None
    warmup_frame: int | None = None

    @property
    def is_cold(self) -> bool:
        """Whether replay can start with an empty cache and no predecessor."""
        return not (self.warmup_lines or self.warmup_runs or self.warmup_path or self.is_transition)


def workload_anchor_for_window(
    wl: SearchWorkload,
    window: lr.FrameTraceWindow | compact.CompactWindowMeta,
) -> float:
    """Return the measured frame time of `window`, or the workload peak when it has none."""
    if window.anchor_us is not None:
        return float(window.anchor_us)
    if wl.anchor_peak_us is not None:
        return float(wl.anchor_peak_us)
    raise ValueError(f"modeled workload {wl.workload_id!r} missing frame or slot anchor_us")


def peak_limit(wl: SearchWorkload, anchor: float, objective: str) -> float:
    """Strictest control ceiling in microseconds, capped below the live limit when `anchor` is below it."""
    controls = {"reference": anchor, **wl.control_peaks_us}
    limits = [lm.QUALIFICATION_LIMIT_US - 0.1] if anchor < lm.QUALIFICATION_LIMIT_US else []
    for name, peak in controls.items():
        allowance = lm.control_allowance_us(name, peak, wl.allowances_us, objective)
        limits.append(peak + allowance)
    return min(limits)


def warmup_selectors(wl: SearchWorkload, trace_cache_dir: Path | None) -> frozenset[str]:
    """Return the sections that a workload's predecessor executes."""
    selectors = frozenset(run.selector for run in wl.warmup_runs)
    if wl.warmup_path:
        selectors |= frozenset(compact.ensure_compact_trace(wl.warmup_path, trace_cache_dir).selectors)
    return selectors


def compact_lines(
    meta: compact.CompactTraceMeta, window: compact.CompactWindowMeta, placement: lm.Placement,
) -> array:
    """Expand flash byte runs to physical line numbers in execution order. Skip non-flash runs."""
    runs = compact.load_compact_window_runs(meta, window)
    lines = array("I")
    bases = lm.flash_bases(meta.selectors, placement)
    line_shift = hl.CACHE_LINE_SHIFT
    spans = {}
    for sid, offset, length, repeat in lm.RUN.iter_unpack(runs):
        base = bases[sid]
        if base is None:
            continue
        addr = base + offset
        first = addr >> line_shift
        last = (addr + length - 1) >> line_shift
        if first == last and repeat == 1:
            lines.append(first)
        else:
            key = first, last, repeat
            block = spans.get(key)
            if block is None:
                block = array("I", range(first, last + 1)) * repeat
                if len(block) <= 64 and len(spans) < 4096:
                    spans[key] = block
            lines.extend(block)
    return lines


def physical_warmup(
    wl: SearchWorkload, placement: lm.Placement, trace_cache_dir: Path | None = None,
) -> tuple[int, ...]:
    """Resolve predecessor instructions in the same image as the live trace."""
    if wl.warmup_path is not None:
        meta = compact.ensure_compact_trace(wl.warmup_path, trace_cache_dir)
        windows = [w for w in meta.windows if w.frame == wl.warmup_frame]
        if len(windows) != 1 or meta.unknowns or wl.warmup_runs or lm.trace_evidence(meta) != "ordered":
            raise ValueError(f"{wl.workload_id}: invalid predecessor trace")
        lines = tuple(compact_lines(meta, windows[0], placement))
    elif wl.warmup_runs:
        lines = tuple(lm.resolve_run_lines(wl.warmup_runs, placement))
    else:
        return wl.warmup_lines
    if not lines:
        raise ValueError(f"{wl.workload_id}: empty predecessor warmup")
    return lines
