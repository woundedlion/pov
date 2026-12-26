#!/usr/bin/env python3
# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Build the trace and search payloads stored in the stage cache."""

from __future__ import annotations

from collections import Counter
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import TYPE_CHECKING, Any

import armv7m_trace as at
import layout_compact as compact
import layout_model as lm
import layout_records as lr

if TYPE_CHECKING:
    import layout_reference as lref
    import layout_search as ls


def is_valid_ordered_trace(trace: lr.TraceRecord | compact.CompactTraceMeta | None) -> bool:
    return trace is not None and bool(trace.windows) and lm.trace_evidence(trace) == "ordered"


def frame_anchors(trace: lr.TraceRecord) -> dict[str, float | None]:
    """Measured duration of each traced frame, keyed by its decimal number."""
    return {str(w.frame): w.anchor_us for w in trace.windows}


def anchor_peak(anchors: Mapping[str, float | None]) -> float | None:
    """Longest measured duration, or None when no frame was measured."""
    return max((float(us) for us in anchors.values() if us is not None), default=None)


def block_counts_path(trace_file: Path) -> Path:
    """Path of the executed block counts recorded beside `trace_file`."""
    return trace_file.with_name(f"{trace_file.name.split('.')[0]}.blocks.gz")


def write_trace_payload(
    trace: lr.TraceRecord,
    frame_records: Sequence[at.FrameExecutionResult],
    wall_seconds: float,
    slot_idx: int,
    frames: tuple[int, ...],
    trace_file: Path,
    placement: lm.Placement,
    active_policy: str,
    upper_cost: float,
) -> dict[str, Any]:
    """Persist one trace with its block counts and return its checkpoint metadata."""
    at.write_trace_json(trace_file, trace.to_dict())
    block_counts: Counter[str] = Counter()
    for rec in frame_records:
        block_counts.update(rec.block_counts)
    at.write_trace_json(block_counts_path(trace_file), block_counts)
    return {
        "completed": True,
        "slot_index": slot_idx,
        "workload_id": trace.workload_id,
        "trace_path": str(trace_file),
        "traced_frames": list(frames),
        "wall_seconds": round(float(wall_seconds), 3),
        "render_hashes": {
            str(rec.frame): rec.render_hash for rec in frame_records if rec.render_hash is not None
        },
        "validated": is_valid_ordered_trace(trace),
        "frame_anchors_us": frame_anchors(trace),
        "floor": lm.trace_floor(trace, placement, active_policy, upper_cost),
    }


def validated_trace_payload(
    meta: Mapping[str, Any], trace: lr.TraceRecord, floor: Mapping[str, Any],
) -> dict[str, Any]:
    """Update checkpoint metadata for a trace compared with device observations."""
    anchors = frame_anchors(trace)
    peak = anchor_peak(anchors)
    return {
        **meta,
        "validated": is_valid_ordered_trace(trace),
        "frame_anchors_us": anchors,
        "traced_frames": sorted({w.frame for w in trace.windows}),
        "floor": floor,
        "anchor_peak_us": meta.get("anchor_peak_us") if peak is None else peak,
    }


def search_payload(result: ls.SearchResult, ref_state: lref.ReferenceState) -> dict[str, Any]:
    """Describe a search result and its reference selectors."""
    cold = {ref_state.selector_by_key.get(key, str(key)) for key in ref_state.zones.get("cold", ())}
    return {
        "decision": result.decision,
        "extra_placement": ref_state.extra_placement,
        "cold_selectors": sorted(cold | {str(sel) for sel in ref_state.extra_placement}),
        "trial_record": result.trial_record.to_dict(),
        "candidates": [
            {
                "candidate_id": cand.candidate_id,
                "recipe": cand.resolved.recipe,
                "peaks": {
                    wid: max(ev.frame_predictions_us)
                    for wid, ev in cand.layout.workload_evaluations.items()
                    if ev.frame_predictions_us
                },
                "predicted_placement": {
                    sel: [int(span[0]), int(span[1])] for sel, span in cand.resolved.placement.items()
                },
            }
            for cand in result.shortlist
        ],
    }
