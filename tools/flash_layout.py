#!/usr/bin/env python3
# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Offline CLI for Phantasm flash trace capture, cache replay, search and qualification."""

from __future__ import annotations

import argparse
from collections.abc import Mapping, Sequence
from dataclasses import fields
from pathlib import Path
import sys
from typing import Any

import armv7m_trace as at
import hot_layout as hl
import layout_audit
import layout_cache as lc
import layout_falsify as lf
import layout_measured
import layout_model as lm
import layout_moves
import layout_neighborhood
import layout_qualify as lq
import layout_records as lr
from layout_records import check_keys
import layout_reference as lref
import layout_search as ls
from parse_phantasm_profile import sweep_logs

# Trace indexes also carry live_frames and certified_frames.
_WORKLOAD_KEYS = {field.name for field in fields(ls.SearchWorkload)} | {"live_frames", "certified_frames"}
_TRACE_KEYS = {"mode", "device_observation", "strict_validation"}
_STEP_COUNT_KEYS = {"recorded_frame_step_counts", "recorded_frame_draw_counts"}
_RECORDED_KEYS = _STEP_COUNT_KEYS | {"recorded_branch_counts", "recorded_block_counts", "recorded_render_hashes"}
_REPLAY_KEYS = {"model", "reference", "candidates", "workloads", "quarantined_workloads",
                "relinked_finalist", "objective", "minimum_margin_us"}
# trace_acquisition_s and hardware_s record experiment cost and do not affect the search.
_SEARCH_KEYS = {
    "manifest", "workloads", "model", "seeds", "budgets", "min_gain_us", "minimum_margin_us", "incumbent_recipe",
    "quarantined_workloads", "shortlist_size", "policy_version", "coverage_revision", "objective",
    "hex_sha256", "stub_group_bytes", "trace_acquisition_s", "hardware_s",
}
_ZONE_KEYS = {"zones", "sizes", "alignments", "owners", "gated", "gated_by_effect", "start", "cold_offset",
              "extra_placement"}
_SCHEDULE_KEYS = {
    "policy", "audit_diff", "before_manifest", "after_manifest", "roster", "boards", "high_risk_workloads",
    "displaced_effects", "unknown_static_workloads", "stable_controls", "control_name",
}
_GATE_KEYS = {"minimum_margin_us", "eligible_boards", "calibration_digests"}
_SELECT_KEYS = _GATE_KEYS | {
    "policy", "roster", "finalists", "control_logs", "candidate_logs_by_workload", "ledger_out", "objective",
    "device_budget_minutes", "repeatability_us",
}
_COMPARISON_KEYS = {"policy", "candidate_logs", "control_logs"}
_RECOMMEND_KEYS = _GATE_KEYS | {
    "roster", "challenge", "prior_capture_logs", "ledger_file", "regression", "build_meta", "evidence_dir",
    "segment_logs", "current_source_tree", "current_source_commit", "current_baseline_hex_sha256",
    "job_interrupted", "job_reconciled",
}
_FALSIFY_KEYS = {"cases", "shortlist_size", "device_budget_minutes", "held_out_families", "strategies"}
# Search variants with a loop that budgets.max_steps_per_seed bounds.
_STEP_BUDGET_VARIANTS = {"legacy", "population-exact", "population-global-exact"}
PROBE_SEARCH_KEYS = _SEARCH_KEYS | {"elf", "map", "root", "compiler", "effects"}


def _spec_quarantine(spec: Mapping[str, Any], workloads: Sequence[ls.SearchWorkload]) -> set[str]:
    """Read the workloads that the input quarantines, each of which it must also define."""
    quarantined = set(spec.get("quarantined_workloads", ()))
    check_keys(quarantined, {wl.workload_id for wl in workloads}, "quarantined_workloads IDs")
    return quarantined


def require_no_quarantine(spec: Mapping[str, Any], action: str) -> None:
    """Refuse `action` while the input or its model's calibration quarantines a workload."""
    report = spec.get("model", {}).get("calibration_report") or {}
    if spec.get("quarantined_workloads") or report.get("quarantined_workloads"):
        raise ValueError(f"resolve quarantined workloads before {action}")


def require_recipe_stub_group(spec: Mapping[str, Any]) -> None:
    """Refuse a stub group size that differs from the incumbent recipe's."""
    recipe = spec.get("incumbent_recipe") or {}
    if hl.stub_group_bytes(recipe, spec) != hl.stub_group_bytes(recipe):
        raise ValueError("a stub_group_bytes override applies only to --isolate-effect and --measured-private")


def guard_output_path(path: Path) -> Path:
    resolved = path.resolve()
    if resolved == hl.SHIPPING_RECIPE or (
        resolved.name == hl.SHIPPING_RECIPE.name and resolved.parent.name == "tools"
    ):
        raise ValueError(
            f"refusing to overwrite shipping baseline recipe: {resolved}"
        )
    return path


def write_json(path: Path, payload: Mapping[str, Any]) -> None:
    guard_output_path(path)
    lc.write_json_atomic(path, payload)


load_json = lc.read_json_object


def load_manifest(value: str | Mapping[str, Any]) -> dict[str, Any]:
    """Read a spec's manifest, given as a path or an inline object."""
    return load_json(Path(value)) if isinstance(value, str) else dict(value)


def _flag(raw: Mapping[str, Any], name: str, default: bool | None = False) -> bool:
    """Read a boolean input key, rejecting any other type. A None default makes the key required."""
    value = raw.get(name, default)
    lr.require_bool(value, name)
    return value


def _integers(raw: Mapping[str, Any], name: str, default: Sequence[int]) -> list[int]:
    """Read a list of integers, rejecting any other type."""
    return [lr.require_int(value, name) for value in raw.get(name, default)]


def spec_margin(spec: Mapping[str, Any]) -> float | None:
    """Read the optional minimum margin of an input, rejecting any type but a number."""
    margin = spec.get("minimum_margin_us")
    if margin is not None and (isinstance(margin, bool) or not isinstance(margin, (int, float))):
        raise ValueError("minimum_margin_us must be a number")
    return margin


def _frame_range(item: Mapping[str, Any]) -> tuple[int, int | None]:
    """Read a workload's first and last frame. A null last frame is unbounded."""
    first, last = item.get("frame_range", lr.ALL_LIVE_FRAMES)
    return (lr.require_int(first, "frame_range"),
            None if last is None else lr.require_int(last, "frame_range"))


def parse_policy(raw: Mapping[str, Any]) -> lq.EvaluationPolicy:
    check_keys(raw, {field.name for field in fields(lq.EvaluationPolicy)}, "policy keys")
    for item in raw.get("workloads", ()):
        check_keys(item, {field.name for field in fields(lq.ProtectedWorkload)}, "policy workload keys")
    workloads = tuple(
        lq.ProtectedWorkload(
            workload_id=str(item["workload_id"]),
            effect=str(item["effect"]),
            slot_index=lr.require_int(item["slot_index"], "slot_index"),
            required_predecessor=str(item.get("required_predecessor", "boot")),
            segment=lr.require_int(item.get("segment", 0), "segment"),
            rpm=lr.require_int(item.get("rpm", lr.SHIPPING_RPM), "rpm"),
            mode=str(item.get("mode", "standalone")),
            seed=lr.require_int(item["seed"], "seed") if item.get("seed") is not None else None,
            frame_range=_frame_range(item),
        )
        for item in raw.get("workloads", ())
    )
    allowances: dict[tuple[str, str], int] = {}
    raw_allow = raw.get("allowances_us", ())
    if isinstance(raw_allow, Mapping):
        for w_id, sub in raw_allow.items():
            if isinstance(sub, Mapping):
                for ctrl, val in sub.items():
                    allowances[(str(w_id), str(ctrl))] = val
            else:
                allowances[(str(w_id), "*")] = sub
    else:
        for row in raw_allow:
            if len(row) != 3:
                raise ValueError(f"allowances_us row must be [workload, control, allowance], got {row!r}")
            allowances[(str(row[0]), str(row[1]))] = row[2]

    return lq.EvaluationPolicy(
        policy_id=str(raw["policy_id"]),
        workloads=workloads,
        allowances_us=allowances,
        target_min_gains_us=dict(raw.get("target_min_gains_us", {})),
        repeat_count=lr.require_int(raw.get("repeat_count", 1), "repeat_count"),
        require_placement_reference=_flag(raw, "require_placement_reference", True),
    )


def _parse_hardware_runs(
    items: Sequence[Any],
    roster: Sequence[str],
) -> list[lq.HardwareRun]:
    runs: list[lq.HardwareRun] = []
    for idx, entry in enumerate(items):
        if isinstance(entry, str):
            runs.append(lq.parse_hardware_capture(Path(entry), roster, run_order=idx + 1))
        elif isinstance(entry, Mapping):
            check_keys(entry, {"path", "seed", "run_order"}, "capture keys")
            runs.append(
                lq.parse_hardware_capture(
                    Path(entry["path"]),
                    roster,
                    seed=lr.require_int(entry["seed"], "seed") if entry.get("seed") is not None else None,
                    run_order=lr.require_int(entry.get("run_order", idx + 1), "run_order"),
                )
            )
        else:
            raise ValueError(f"unsupported capture descriptor: {entry!r}")
    return runs


def _parse_control_runs(spec: Mapping[str, Any], roster: Sequence[str]) -> dict[str, list[lq.HardwareRun]]:
    """Read the captures of each control in `control_logs`."""
    logs = spec.get("control_logs", {})
    check_keys(logs, lq.REQUIRED_CONTROLS, "control_logs names")
    return {control: _parse_hardware_runs(paths, roster) for control, paths in logs.items()}


def _parse_trace(raw: str | Mapping[str, Any]) -> lr.TraceRecord:
    data = at.read_trace_json(Path(raw)) if isinstance(raw, str) else dict(raw)
    return lr.TraceRecord.from_dict(data)


def _address(value: Any) -> int:
    """Read an address given as an integer or a base-prefixed string."""
    return int(value, 0) if isinstance(value, str) else lr.require_int(value, "address")


def parse_search_workloads(items: Sequence[Mapping[str, Any]]) -> list[ls.SearchWorkload]:
    out: list[ls.SearchWorkload] = []
    for raw in items:
        check_keys(raw, _WORKLOAD_KEYS, "workload keys")
        for names in (("trace", "trace_path"), ("warmup_lines", "warmup_runs", "warmup_path")):
            given = [name for name in names if raw.get(name)]
            if len(given) > 1:
                raise ValueError(f"{raw['workload_id']}: {' and '.join(given)} exclude each other")
        if raw.get("warmup_frame") is not None and not raw.get("warmup_path"):
            raise ValueError(f"{raw['workload_id']}: warmup_frame needs warmup_path")
        out.append(
            ls.SearchWorkload(
                workload_id=str(raw["workload_id"]),
                effect=str(raw.get("effect", lr.workload_effect(str(raw["workload_id"])))),
                trace=_parse_trace(raw["trace"]) if raw.get("trace") is not None else None,
                trace_path=Path(raw["trace_path"]) if raw.get("trace_path") else None,
                anchor_peak_us=(
                    float(raw["anchor_peak_us"])
                    if raw.get("anchor_peak_us") is not None
                    else None
                ),
                untraced_anchor_peak_us=(
                    float(raw["untraced_anchor_peak_us"])
                    if raw.get("untraced_anchor_peak_us") is not None
                    else None
                ),
                allowances_us=raw.get("allowances_us"),
                control_peaks_us={
                    str(k): float(v)
                    for k, v in dict(raw.get("control_peaks_us", {})).items()
                },
                warmup_lines=tuple(_integers(raw, "warmup_lines", ())),
                warmup_runs=tuple(lr.ByteRun.from_dict(run) for run in raw.get("warmup_runs", ())),
                warmup_path=Path(raw["warmup_path"]) if raw.get("warmup_path") else None,
                warmup_frame=(
                    lr.require_int(raw["warmup_frame"], "warmup_frame")
                    if raw.get("warmup_frame") is not None
                    else None
                ),
                calibrated=_flag(raw, "calibrated") if raw.get("calibrated") is not None else None,
                predecessor=str(raw.get("predecessor", "boot")),
                is_transition=_flag(raw, "is_transition"),
            )
        )
    return out


def _serialize_ranking(report: lm.RankingReport) -> dict[str, Any]:
    return {
        "status": report.status,
        "mode": report.mode,
        "modeled_workloads": list(report.modeled_workloads),
        "provisional_workloads": list(report.provisional_workloads),
        "unknown_workloads": list(report.unknown_workloads),
        "downgraded_to_sampled_workloads": list(report.downgraded_to_sampled_workloads),
        "quarantined_workloads": list(report.quarantined_workloads),
        "held_candidates": list(report.held_candidates),
        "inadmissible_candidates": list(report.inadmissible_candidates),
        "exploratory": list(report.exploratory),
        "exploratory_reasons": {cid: list(reasons) for cid, reasons in report.exploratory_reasons.items()},
        "scheduled_measurements": list(report.scheduled_measurements),
        "ranked": [
            {
                "candidate_id": item.candidate_id,
                "admissible": item.admissible,
                "held_for_direct_measurement": item.held_for_direct_measurement,
                "headroom_value": item.headroom_value,
                "min_headroom_us": item.min_headroom_us,
                "worst_margin_us": item.worst_margin_us,
                "limiting_workload": item.limiting_workload,
                "limiting_assumption": item.limiting_assumption,
                "weighted_residual": item.weighted_residual,
                "meets_margin": item.meets_margin,
                "bottom_three_mean_headroom_us": item.bottom_three_mean_headroom_us,
                "max_u_us": item.max_u_us,
                "workload_u_us": dict(item.workload_u_us),
                "workload_headrooms_us": dict(item.workload_headrooms_us),
                "moved_bytes": item.moved_bytes,
                "padding_bytes": item.padding_bytes,
                "locality_cost": item.locality_cost,
                "required_direct_measurements": list(item.required_direct_measurements),
                "inadmissible_reasons": list(item.inadmissible_reasons),
            }
            for item in report.ranked
        ],
    }


def _serialize_measurement(item: lq.ScheduledMeasurement) -> dict[str, Any]:
    return {
        "workload_id": item.workload_id,
        "effect": item.effect,
        "slot_index": item.slot_index,
        "entry_slot_index": item.entry_slot_index,
        "reason": item.reason,
        "repeat_index": item.repeat_index,
        "image_order": list(item.image_order),
        "control_name": item.control_name,
        "board_serial": item.board_serial,
        "segment": item.segment,
        "required_predecessor": item.required_predecessor,
        "frame_range": list(item.frame_range),
        "seed": item.seed,
        "mode": item.mode,
        "rpm": item.rpm,
    }


def _serialize_regression(report: lq.RegressionReport) -> dict[str, Any]:
    return {
        "policy_id": report.policy_id,
        "policy_sha256": report.policy_sha256,
        "candidate_hex_sha256": report.candidate_hex_sha256,
        "passed": report.passed,
        "recommend": report.recommend,
        "absolute_limits_passed": report.absolute_limits_passed,
        "target_gains_met": report.target_gains_met,
        "unverified_workloads": list(report.unverified_workloads),
        "missing_contexts": [
            {
                "workload_id": c.workload_id,
                "effect": c.effect,
                "slot_index": c.slot_index,
                "required_predecessor": c.required_predecessor,
                "observed_predecessors": list(c.observed_predecessors),
                "segment": c.segment,
                "frame_range": list(c.frame_range),
                "reason": c.reason,
            }
            for c in report.missing_contexts
        ],
        "scheduled_followups": [_serialize_measurement(item) for item in report.scheduled_followups],
        "pending_subgroups": list(report.pending_subgroups),
        "incomplete_pairs": [list(p) for p in report.incomplete_pairs],
        "order_violations": [list(p) for p in report.order_violations],
        "unmet_target_gains": [list(p) for p in report.unmet_target_gains],
        "policy_issues": list(report.policy_issues),
        "limit_violations": [
            {
                "run_order": v.run_order,
                "board_serial": v.board_serial,
                "slot_index": v.slot_index,
                "effect": v.effect,
                "reason": v.reason,
            }
            for v in report.limit_violations
        ],
        "allowance_violations": [
            {
                "workload_id": v.workload_id,
                "control_name": v.control_name,
                "max_delta_us": v.max_delta_us,
                "allowance_us": v.allowance_us,
            }
            for v in report.allowance_violations
        ],
        "controls": {
            ctrl_name: {
                w_id: {
                    "allowance_us": wc.allowance_us,
                    "repeat_deltas_us": list(wc.repeat_deltas_us),
                    "max_delta_us": wc.max_delta_us,
                    "order_alternated": wc.order_alternated,
                    "within_allowance": wc.within_allowance,
                }
                for w_id, wc in ctrl.workloads.items()
            }
            for ctrl_name, ctrl in report.controls.items()
        },
    }


def _build_memory_from_spec(spec: Mapping[str, Any]) -> at.MemoryHarness:
    """Load the traced image from exactly one of `elf` and `segments`."""
    if ("elf" in spec) == ("segments" in spec):
        raise ValueError("trace input needs exactly one of elf and segments")
    if "elf" in spec:
        return at.MemoryHarness.from_elf(Path(spec["elf"]))
    segments: dict[int, bytes] = {}
    for addr_str, hex_payload in dict(spec["segments"]).items():
        segments[_address(addr_str)] = bytes.fromhex(str(hex_payload))
    return at.MemoryHarness(segments)


def _parse_itcm_ranges(spec: Mapping[str, Any]) -> dict[str, tuple[int, int]] | None:
    if not spec.get("itcm_ranges"):
        return None
    return {
        str(name): (_address(span[0]), int(span[1]))
        for name, span in dict(spec["itcm_ranges"]).items()
    }


def _cmd_trace(args: argparse.Namespace) -> int:
    guard_output_path(args.output)
    spec = load_json(args.input)
    mode = str(spec.get("mode", "emulator"))
    strict = _flag(spec, "strict_validation")

    if mode == "emulator":
        check_keys(spec, _TRACE_KEYS | {
            "elf", "segments", "manifest", "itcm_ranges", "verify_digests", "frame_numbers", "frame_args",
            "anchor_us_by_frame", "render_buffer", "diagnostic_image_sha256", "workload_id", "entry_pc",
            "symbols", "max_steps_per_frame",
        }, "emulator trace keys")
        memory = _build_memory_from_spec(spec)
        manifest = load_manifest(spec["manifest"])
        sel_map = at.SelectorAddressMap.from_manifest(manifest, itcm_ranges=_parse_itcm_ranges(spec))
        emu = at.Armv7mEmulator(
            memory,
            sel_map,
            verify_digests=_flag(spec, "verify_digests", True),
        )
        frames = _integers(spec, "frame_numbers", [2])
        frame_args = {
            int(k): [_address(a) for a in v]
            for k, v in dict(spec.get("frame_args", {})).items()
        }
        anchors = {
            int(k): float(v)
            for k, v in dict(spec.get("anchor_us_by_frame", {})).items()
        }
        check_keys(frame_args, frames, "frame_args frames")
        check_keys(anchors, frames, "anchor_us_by_frame frames")
        render_buf = (
            (_address(spec["render_buffer"][0]), int(spec["render_buffer"][1]))
            if spec.get("render_buffer")
            else None
        )
        capture = emu.capture_workload_trace(
            diagnostic_image_sha256=str(spec["diagnostic_image_sha256"]),
            workload_id=str(spec["workload_id"]),
            entry_pc=_address(spec["entry_pc"]),
            frame_numbers=frames,
            frame_args=frame_args,
            anchor_us_by_frame=anchors,
            symbols=tuple(spec.get("symbols", ())),
            max_steps_per_frame=lr.require_int(
                spec.get("max_steps_per_frame", at.DEFAULT_MAX_STEPS), "max_steps_per_frame"),
            render_buffer=render_buf,
        )
        validated = at.validate_ordered_trace_against_device(
            capture,
            spec.get("device_observation"),
            strict=strict,
        )
        at.write_trace_json(args.output, validated.trace.to_dict())
        return 0

    if mode == "unicorn":
        check_keys(spec, _TRACE_KEYS | _STEP_COUNT_KEYS | {
            "elf", "manifest", "segment", "rpm", "verify_digests", "frame_numbers", "effect", "workload_id",
            "recorded_branch_counts",
        }, "unicorn trace keys")
        tracer = at.UnicornPhantasmTracer(
            Path(spec["elf"]),
            load_manifest(spec["manifest"]),
            segment=lr.require_int(spec.get("segment", 0), "segment"),
            rpm=lr.require_int(spec.get("rpm", lr.SHIPPING_RPM), "rpm"),
            verify_manifest_digests=_flag(spec, "verify_digests", True),
        )
        frames = _integers(spec, "frame_numbers", at.DEFAULT_TRACE_FRAMES)
        capture = tracer.trace_effect(
            spec["effect"],
            frames=frames,
            workload_id=spec.get("workload_id"),
        )
        validated = at.validate_ordered_trace_against_device(
            capture,
            spec.get("device_observation"),
            recorded_branch_counts=spec.get("recorded_branch_counts"),
            recorded_frame_step_counts=at.read_step_counts(spec, "recorded_"),
            strict=strict,
        )
        at.write_trace_json(args.output, validated.trace.to_dict())
        return 0

    if mode == "debug_monitor":
        check_keys(spec, _TRACE_KEYS | _RECORDED_KEYS | {
            "elf", "segments", "frames", "manifest", "itcm_ranges", "diagnostic_image_sha256", "workload_id",
            "symbols", "trace_source", "lost_events",
        }, "debug monitor trace keys")
        memory = _build_memory_from_spec(spec)
        trace = at.ingest_debug_monitor_trace(
            spec["frames"],
            memory,
            load_manifest(spec["manifest"]),
            diagnostic_image_sha256=str(spec["diagnostic_image_sha256"]),
            workload_id=str(spec["workload_id"]),
            symbols=tuple(spec.get("symbols", ())),
            trace_source=str(spec.get("trace_source", "debug_monitor")),
            lost_events=lr.LostEvents.from_dict(spec.get("lost_events", {})),
            itcm_ranges=_parse_itcm_ranges(spec),
        )
        validated = at.validate_ordered_trace_against_device(
            trace,
            spec.get("device_observation"),
            recorded_branch_counts=spec.get("recorded_branch_counts"),
            recorded_block_counts=spec.get("recorded_block_counts"),
            recorded_frame_step_counts=at.read_step_counts(spec, "recorded_"),
            recorded_render_hashes=spec.get("recorded_render_hashes"),
            strict=strict,
        )
        at.write_trace_json(args.output, validated.trace.to_dict())
        return 0

    if mode == "validate":
        check_keys(spec, _TRACE_KEYS | _RECORDED_KEYS | {"trace"}, "validate trace keys")
        validated = at.validate_ordered_trace_against_device(
            _parse_trace(spec["trace"]),
            spec.get("device_observation"),
            recorded_branch_counts=spec.get("recorded_branch_counts"),
            recorded_block_counts=spec.get("recorded_block_counts"),
            recorded_frame_step_counts=at.read_step_counts(spec, "recorded_"),
            recorded_render_hashes=spec.get("recorded_render_hashes"),
            strict=strict,
        )
        at.write_trace_json(args.output, validated.trace.to_dict())
        return 0

    raise ValueError(f"unsupported trace mode: {mode!r}")


def _extract_placement(manifest_or_placement: Mapping[str, Any]) -> lm.Placement:
    if "inputs" in manifest_or_placement or "veneers" in manifest_or_placement:
        return lm.placement_from_manifest(manifest_or_placement)
    return {
        str(sel): (_address(span[0]), int(span[1]))
        for sel, span in manifest_or_placement.items()
    }


def _cmd_replay(args: argparse.Namespace) -> int:
    guard_output_path(args.output)
    spec = load_json(args.input)
    check_keys(spec, _REPLAY_KEYS, "replay keys")
    model = lr.ModelRecord.from_dict(spec.get("model", {}))
    active_policy = model.active_policy
    upper_cost = model.upper_refill_cost_us()

    relinked_finalist = _flag(spec, "relinked_finalist")

    ref_raw = spec["reference"]
    ref_is_manifest = "inputs" in ref_raw
    ref_placement = _extract_placement(ref_raw)
    workloads = parse_search_workloads(spec.get("workloads", ()))
    for wl in workloads:
        if wl.trace_path is not None or wl.warmup_runs or wl.warmup_path is not None or wl.is_transition:
            raise ValueError(f"{wl.workload_id}: replay does not support trace_path, warmup_runs, warmup_path, or transitions")
    quarantined = _spec_quarantine(spec, workloads)
    quarantined.update((model.calibration_report or {}).get("quarantined_workloads", ()))

    raw_candidates: dict[str, Mapping[str, Any]] = {"reference": ref_raw}
    if "reference" in spec.get("candidates", {}):
        raise ValueError("candidate ID 'reference' is reserved for the baseline")
    for cand_id, cand_payload in dict(spec.get("candidates", {})).items():
        raw_candidates[str(cand_id)] = cand_payload
    if relinked_finalist and (len(raw_candidates) < 2 or not all("inputs" in raw for raw in raw_candidates.values())):
        raise ValueError("relinked_finalist needs manifests for the reference and every candidate")

    ref_replays: dict[tuple[str, int], lm.TwoWayReplayState] = {}
    floors_out: dict[str, dict[str, Any]] = {}
    evidence = {
        wl.workload_id: lm.trace_evidence(wl.trace, prediction_falsified=wl.workload_id in quarantined)
        for wl in workloads if wl.trace is not None
    }
    for wl in workloads:
        if wl.trace is None or not wl.trace.windows or evidence[wl.workload_id] != "ordered":
            continue
        for win in wl.trace.windows:
            ref_replays[(wl.workload_id, win.frame)] = lm.full_replay_two_way(
                win.runs,
                ref_placement,
                policy=active_policy,
                warmup_lines=wl.warmup_lines,
            )
        floor = lm.trace_floor(
            wl.trace, ref_placement, active_policy, upper_cost, warmup_lines=wl.warmup_lines,
        )
        floors_out[wl.workload_id] = {
            key: floor[key] for key in (
                "two_way_refills", "optimal_refills", "fa_lru_refills",
                "beats_fa_lru", "refills_above_floor", "recoverable_us",
            )
        }

    candidate_layouts: list[lm.CandidateLayout] = []
    audit_fields = {"schema", "inputs", "veneers", "gates", "regions", "playlist"}
    for cand_id, cand_raw in raw_candidates.items():
        cand_placement = _extract_placement(cand_raw)
        if ref_is_manifest and "inputs" in cand_raw and cand_id != "reference":
            for wl in workloads:
                if wl.trace is not None:
                    lr.transfer_trace(
                        wl.trace,
                        dict(ref_raw),
                        dict(cand_raw),
                        relinked_finalist=relinked_finalist,
                    )

        evals: dict[str, lm.WorkloadEvaluation] = {}
        changed_sels = lm.changed_selectors(ref_placement, cand_placement)
        moved_bytes = sum(cand_placement[s][1] for s in changed_sels if s in cand_placement)
        affected: set[str] = set()
        if cand_id != "reference":
            if audit_fields.issubset(ref_raw) and audit_fields.issubset(cand_raw):
                for wl in workloads:
                    if wl.effect not in ref_raw["playlist"]:
                        raise ValueError(
                            f"{wl.workload_id}: effect {wl.effect!r} is not in the reference playlist"
                        )
                affected = set(layout_audit.compare(ref_raw, cand_raw)["affected"])
            elif changed_sels:
                affected = {wl.effect for wl in workloads}

        for wl in workloads:
            if wl.trace is None or evidence[wl.workload_id] != "ordered" or not wl.trace.windows:
                evals[wl.workload_id] = lm.WorkloadEvaluation.unranked(
                    wl.trace, falsified=wl.workload_id in quarantined, affected=wl.effect in affected,
                )
                continue

            deltas: list[lm.FrameRefillDelta] = []
            for win in wl.trace.windows:
                ref_st = ref_replays[(wl.workload_id, win.frame)]
                cand_st = (
                    ref_st
                    if cand_id == "reference"
                    else lm.incremental_replay_two_way(ref_st, win.runs, cand_placement)
                )
                deltas.append(
                    lm.FrameRefillDelta(
                        win.frame, ls.workload_anchor_for_window(wl, win),
                        *ref_st.refill_counts, *cand_st.refill_counts,
                    )
                )
            pred = lm.predict_for_workload(deltas, model, wl)
            evals[wl.workload_id] = lm.WorkloadEvaluation.from_prediction(
                pred,
                allowances_us=wl.allowances_us,
                control_peaks_us=wl.control_peaks_us,
                trace_source=wl.trace.trace_source,
            )
        candidate_layouts.append(
            lm.CandidateLayout(cand_id, evals, moved_bytes=moved_bytes)
        )

    ranking = lm.rank_candidates(
        candidate_layouts,
        quarantined_workloads=quarantined,
        objective=spec.get("objective", "headroom_value"),
        minimum_margin_us=ls.effective_margin(model, spec_margin(spec)),
    )
    write_json(
        args.output,
        {
            "floors": floors_out,
            "ranking": _serialize_ranking(ranking),
        },
    )
    return 0


SEEDS_HELP = ("Random seeds. Only the legacy variant accepts more than one. It walks local moves once per seed, "
              "which the default solver does only when no global candidate reaches replay")


def add_solver_options(parser: argparse.ArgumentParser) -> None:
    """Add shared solver and packing budgets to a search command."""
    parser.add_argument("--solver", choices=("cpsat", "local"), default="cpsat",
                        help="Use global coloring (stdlib fallback) or Schema 1 local search")
    parser.add_argument("--max-added-padding-bytes", type=int, default=lr.SearchDefaults.max_added_padding_bytes,
                        help="Padding a packed layout may add "
                             f"(default {lr.SearchDefaults.max_added_padding_bytes}). Not used by --solver local")
    solved = ", ".join(name for name, variant in ls.SEARCH_VARIANTS.items() if variant.cpsat)
    parser.add_argument("--cpsat-time-limit-s", type=float, default=lr.SearchDefaults.cpsat_time_limit_s,
                        help="Time for CP-SAT and its neighborhood searches "
                             f"(default {lr.SearchDefaults.cpsat_time_limit_s:g}). Used by the variants "
                             f"{solved}")
    parser.add_argument("--max-episodes-per-window", type=int, default=lr.SearchDefaults.max_episodes_per_window,
                        help="Most frequent reuse episodes kept per trace window "
                             f"(default {lr.SearchDefaults.max_episodes_per_window}). Not used by --solver local")
    parser.add_argument("--search-variant", choices=ls.SEARCH_VARIANTS, default="legacy",
                        help="population-exact refines packed elites without CP-SAT. "
                             "population-global-exact also replays joint CP-SAT and LNS solutions")
    parser.add_argument("--candidate-log", type=Path,
                        help="Append proposal and replay evidence to this JSONL file")
    parser.add_argument("--elite-recipe", action="append", type=Path, default=[],
                        help="Seed a population with a compatible recipe (repeatable)")
    parser.add_argument("--minimum-margin-us", type=float,
                        help="Require this worst predicted margin across protected assumptions")
    parser.add_argument("--indexed-replay", action="store_true",
                        help="Reuse ordered set indexes across compact replay moves")


def check_variant_seeds(variant: str, seeds: Sequence[int]) -> None:
    """Reject more than one seed for a variant that never walks local moves."""
    if variant != "legacy" and len(seeds) > 1:
        raise ValueError(f"--search-variant {variant} uses a single seed")


def solver_defaults() -> dict[str, Any]:
    """Return the values that `add_solver_options` gives omitted options."""
    parser = argparse.ArgumentParser()
    add_solver_options(parser)
    return vars(parser.parse_args([]))


def flash_bytes(manifest: Mapping[str, Any]) -> int:
    """Return the linked flash image extent including the trailing CSF sector."""
    regions = manifest.get("regions", {})
    if ".text.csf" not in regions:
        return 0
    addr, size, *_ = regions[".text.csf"]
    return int(addr) + int(size) - hl.FLASH_START


def _write_recipe_out(path: Path | None, recipe: Mapping[str, Any] | None) -> None:
    """Write the selected recipe, or remove an earlier run's file when none was selected."""
    if path is None:
        return
    if recipe is None:
        guard_output_path(path).unlink(missing_ok=True)
    else:
        write_json(path, recipe)


def _write_isolated_trials(args, spec, ref, incumbent, trials, diagnostics=None):
    """Emit only candidates whose complete recipe reproduces the isolated move."""
    out = args.output_dir
    recipe = spec["incumbent_recipe"]
    group_bytes = hl.stub_group_bytes(recipe, spec)
    selected = []
    best = None
    minimum = args.min_gain_us if args.min_gain_us is not None else spec.get("min_gain_us", 0)
    for trial in trials:
        if len(selected) >= spec["shortlist_size"]:
            break
        if (not trial["eligible"] or trial["target_gain_us"] < minimum
                or trial["corrected_gain_us"] < minimum):
            continue
        stamped = {**recipe, "stub_group_bytes": group_bytes,
                   "placement_sha256": layout_audit.placement_digest(spec["manifest"], trial["moved"])}
        try:
            candidate, _ = layout_moves.with_intervals(
                ref, stamped, trial["intervals"], {**incumbent, **trial["moved"]})
        except layout_moves.PlacementMismatch:
            trial["eligible"] = False
            continue
        path = out / f"isolated-{len(selected)}.json"
        write_json(path, candidate)
        trial["recipe"] = path.name
        best = best or candidate
        selected.append(path.name)
    _write_recipe_out(args.recipe_out, best)
    write_json(out / lc.SEARCH_REPORT, {
        "effect": args.isolate_effect, "shortlist": selected, "trials": trials,
        "timing_sweep_hex": args.baseline_hex,
        "requires_hardware": True, "stub_group_bytes": group_bytes,
        "feedback": diagnostics,
    })
    return 0 if selected else 1


def _requested_margin(args: argparse.Namespace, spec: Mapping[str, Any]) -> float | None:
    """Return the margin from the command line, falling back to the search input."""
    return args.minimum_margin_us if args.minimum_margin_us is not None else spec_margin(spec)


def _search_private(
    args: argparse.Namespace,
    spec: Mapping[str, Any],
    ref_state: lref.ReferenceState,
    incumbent: lm.Placement | None,
    workloads: Sequence[ls.SearchWorkload],
    model: lr.ModelRecord,
    budgets: ls.SearchBudgets,
    seeds: Sequence[int],
    tools: hl.Toolchain | None,
) -> int:
    """Search one effect's private sections, or select measured private moves."""
    if not incumbent or "zones" in spec or not spec.get("incumbent_recipe"):
        raise ValueError("isolated search needs a probe, measured manifest and incumbent recipe")
    out_dir, manifest = args.output_dir, spec["manifest"]
    if set(manifest["playlist"]) != {w.effect for w in workloads}:
        raise ValueError("isolated search requires full playlist trace coverage")
    if args.isolate_effect and args.isolate_effect not in manifest["playlist"]:
        raise ValueError("isolated effect missing from playlist")
    recipe = spec["incumbent_recipe"]
    margin = ls.effective_margin(model, _requested_margin(args, spec)) or 0.0
    cache = lc.StageCache(out_dir / "cache").compact_traces
    if args.measured_private:
        _, users = layout_neighborhood.private_evidence(workloads, cache)
        selected, report = layout_measured.select(
            ref_state, spec, tools, users, args.measured_private, args.baseline_sweep, args.baseline_hex,
            minimum=args.min_gain_us if args.min_gain_us is not None else spec.get("min_gain_us", 0),
            margin=margin,
        )
        write_json(out_dir / lc.SEARCH_REPORT, report)
        _write_recipe_out(args.recipe_out or out_dir / "measured.json", selected)
        return int(selected is None)
    measured_frames = None
    feedback, diagnostics = [], {}
    evidence = layout_neighborhood.private_evidence(workloads, cache)
    if args.baseline_sweep:
        if spec.get("hex_sha256") and spec["hex_sha256"] != args.baseline_hex:
            raise ValueError("timing sweep does not match incumbent HEX")
        controls = layout_measured.verified_controls(spec, tools, args.baseline_sweep, args.baseline_hex)
        measured_frames = controls[args.isolate_effect].frames_by_number
        if args.feedback_private:
            metas, users = evidence
            targets = [w for w in workloads if w.effect == args.isolate_effect]
            if len(targets) != 1:
                raise ValueError("expected one standalone target workload")
            wl = targets[0]
            feedback, _ = layout_measured.verified_trials(
                ref_state, spec, tools, users, args.feedback_private, controls,
                effect_filter=args.isolate_effect,
                target_frames=layout_neighborhood.private_targets(wl, metas[wl.workload_id]),
                margin=margin,
            )
    steps = args.hill_steps if args.hill_steps is not None else (2 if feedback else 0)
    trials = layout_neighborhood.isolated_search(
        ref_state, workloads, recipe, incumbent, args.isolate_effect, model,
        cache, limit=budgets.max_candidates, evidence=evidence,
        workers=args.workers, seed=seeds[0], measured_frames=measured_frames,
        feedback=feedback, hill_steps=steps, diagnostics=diagnostics,
        exploration=args.exploration if args.exploration is not None else 0.25,
        margin=margin,
    )
    return _write_isolated_trials(args, spec, ref_state, incumbent, trials, diagnostics)


def load_reference(
    spec: Mapping[str, Any], tools: hl.Toolchain, incumbent: lm.Placement | None,
) -> lref.ReferenceState:
    """Build the reference state from the probe link and sources named in `spec`."""
    program, symbols = hl.load_program(tools, str(spec["elf"]), str(spec["map"]))
    column = hl.column_range(symbols)
    if column and column[0] == column[1]:
        raise hl.LayoutError("empty column range, expected probe.elf and probe.map")
    alignments = hl.load_alignments(tools, hl.flash_keys(program), str(spec["root"]))
    return lref.build_reference_state(
        program, symbols, list(spec["effects"]), alignments, incumbent_placement=incumbent
    )


def _check_private_options(args: argparse.Namespace) -> None:
    """Reject options that the selected private mode would not use."""
    unused = {"objective", *solver_defaults()} - {"minimum_margin_us"}
    if args.measured_private:
        unused |= {"workers", "seeds", "max_candidates"}
    given = sorted("--" + name.replace("_", "-") for name in unused if getattr(args, name) is not None)
    if given:
        mode = "--measured-private" if args.measured_private else "--isolate-effect"
        raise ValueError(f"{', '.join(given)} not supported with {mode}")


def _cmd_search(args: argparse.Namespace) -> int:
    private = bool(args.isolate_effect or args.measured_private)
    if not args.isolate_effect and (args.feedback_private or args.hill_steps is not None
                                    or args.exploration is not None):
        raise ValueError("feedback, hill steps and exploration require --isolate-effect")
    if not private and (args.baseline_sweep is not None or args.baseline_hex is not None):
        raise ValueError("--baseline-sweep and --baseline-hex require --isolate-effect or --measured-private")
    if private:
        _check_private_options(args)
    if (args.measured_private or args.feedback_private) and not (args.baseline_sweep and args.baseline_hex):
        raise ValueError("--measured-private and --feedback-private need --baseline-sweep and --baseline-hex")
    if bool(args.baseline_sweep) != bool(args.baseline_hex):
        raise ValueError("--baseline-sweep and --baseline-hex must be given together")
    out_dir: Path = args.output_dir
    guard_output_path(out_dir)
    if args.recipe_out is not None:
        guard_output_path(args.recipe_out)

    spec = load_json(args.input)
    search_keys = _SEARCH_KEYS | _ZONE_KEYS if "zones" in spec else PROBE_SEARCH_KEYS
    raw_budgets = dict(spec.get("budgets", {}))
    if private:
        unused = {"objective", "policy_version", "coverage_revision"}
        if args.measured_private:
            unused |= {"seeds", "shortlist_size"}
        check_keys(spec, search_keys - unused, "private search keys")
        check_keys(raw_budgets, () if args.measured_private else {"max_candidates"}, "private search budgets")
        require_no_quarantine(spec, "isolated search")
        if args.isolate_effect and len(args.seeds or spec.get("seeds", ())) > 1:
            raise ValueError("--isolate-effect uses a single seed")
    check_keys(spec, search_keys, "search keys")
    check_keys(raw_budgets, {field.name for field in fields(ls.SearchBudgets)}, "search budgets")
    for name, value in {**solver_defaults(), "workers": 1}.items():
        if getattr(args, name) is None:
            setattr(args, name, value)
    if not private:
        require_recipe_stub_group(spec)
        check_variant_seeds(args.search_variant, args.seeds or spec.get("seeds", ()))
        if "max_steps_per_seed" in raw_budgets and args.search_variant not in _STEP_BUDGET_VARIANTS:
            raise ValueError(f"--search-variant {args.search_variant} has no max_steps_per_seed budget")
    if spec.get("manifest"):
        spec["manifest"] = load_manifest(spec["manifest"])
    spec["shortlist_size"] = lr.require_int(
        spec.get("shortlist_size", lr.SearchDefaults.shortlist_size), "shortlist_size")
    manifest = spec.get("manifest")
    incumbent = lm.incumbent_placement(manifest) if manifest else None
    tools = None
    if "zones" in spec:
        extra_pl = {
            str(k): (_address(v[0]), int(v[1]))
            for k, v in dict(spec.get("extra_placement", {})).items()
        }
        ref_state = lref.build_reference_zones(
            spec["zones"],
            {str(k): int(v) for k, v in dict(spec["sizes"]).items()},
            {str(k): int(v) for k, v in dict(spec["alignments"]).items()},
            owners={str(k): list(v) for k, v in dict(spec.get("owners", {})).items()},
            gated=list(spec.get("gated", ())),
            gated_by_effect=spec.get("gated_by_effect"),
            start=_address(spec.get("start", lref.DEFAULT_HOT_START)),
            cold_offset=lr.require_int(spec.get("cold_offset", 0), "cold_offset"),
            extra_placement=extra_pl,
        )
    else:
        tools = hl.Toolchain.beside(str(spec.get("compiler", hl.DEFAULT_COMPILER)))
        ref_state = load_reference(spec, tools, incumbent)

    workloads = parse_search_workloads(spec.get("workloads", ()))
    model = lr.ModelRecord.from_dict(spec.get("model", {}))
    if args.max_candidates is not None:
        raw_budgets["max_candidates"] = args.max_candidates
    defaults = ls.SearchBudgets()
    budgets = ls.SearchBudgets(
        max_candidates=lr.require_int(raw_budgets.get("max_candidates", defaults.max_candidates), "max_candidates"),
        max_steps_per_seed=lr.require_int(
            raw_budgets.get("max_steps_per_seed", defaults.max_steps_per_seed), "max_steps_per_seed"),
        time_limit_s=(
            float(raw_budgets["time_limit_s"])
            if raw_budgets.get("time_limit_s") is not None
            else defaults.time_limit_s
        ),
    )
    seeds = tuple(args.seeds or _integers(spec, "seeds", [1]))
    if private:
        return _search_private(args, spec, ref_state, incumbent, workloads, model, budgets, seeds, tools)

    min_gain = (
        float(args.min_gain_us)
        if args.min_gain_us is not None
        else float(spec.get("min_gain_us", lr.SearchDefaults.min_gain_us))
    )

    log_path = args.candidate_log or out_dir / lc.CANDIDATE_LOG
    guard_output_path(log_path)
    cache = lc.StageCache(out_dir / "cache")
    result = ls.run_seeded_local_search(
        ref_state,
        workloads,
        model=model,
        min_gain_us=min_gain,
        seeds=seeds,
        budgets=budgets,
        incumbent_recipe=spec.get("incumbent_recipe"),
        quarantined_workloads=_spec_quarantine(spec, workloads),
        shortlist_size=spec["shortlist_size"],
        policy_version=str(spec.get("policy_version", ls.DEFAULT_POLICY_VERSION)),
        manifest=manifest,
        incumbent_placement=incumbent,
        solver=args.solver,
        search_variant=args.search_variant,
        elite_recipes=tuple(load_json(path) for path in args.elite_recipe),
        candidate_log_path=log_path,
        coverage_revision=str(spec.get("coverage_revision", "")),
        minimum_margin_us=_requested_margin(args, spec),
        indexed_replay=args.indexed_replay,
        max_added_padding_bytes=args.max_added_padding_bytes,
        cpsat_time_limit_s=args.cpsat_time_limit_s,
        max_episodes_per_window=args.max_episodes_per_window,
        objective=args.objective or spec.get("objective", "headroom_value"),
        workers=args.workers,
        cache=cache,
        trace_cache_dir=cache.compact_traces,
        checkpoint_path=out_dir / lc.SEARCH_CHECKPOINT,
        progress_stream=sys.stderr,
        hex_sha256=str(spec.get("hex_sha256", "")),
        manifest_sha256=lr.record_digest(manifest) if manifest else "",
        flash_bytes=flash_bytes(manifest or {}),
    )

    out_dir.mkdir(parents=True, exist_ok=True)
    write_json(out_dir / lc.TRIAL_RECORD, result.trial_record.to_dict())

    shortlist_paths: list[str] = []
    for idx, cand in enumerate(result.shortlist):
        recipe_file = out_dir / f"shortlist_{idx + 1:02d}_{cand.candidate_id}.json"
        write_json(recipe_file, cand.resolved.recipe)
        shortlist_paths.append(recipe_file.name)

    _write_recipe_out(args.recipe_out, next((c.resolved.recipe for c in result.shortlist), None))

    summary = {
        "status": result.status,
        "decision": result.decision,
        "incumbent_status": result.incumbent_check.status if result.incumbent_check else None,
        "preserve_baseline": True,
        "shortlist_ids": [c.candidate_id for c in result.shortlist],
        "shortlist_files": shortlist_paths,
        "held_candidate_ids": [c.candidate_id for c in result.held_candidates],
        "skipped_below_floor_workloads": list(result.skipped_below_floor_workloads),
        "wider_moves_candidates": [
            {
                "workload_id": w.workload_id,
                "optimal_refills": w.optimal_refills,
                "best_schema1_refills": w.best_schema1_refills,
                "remaining_refills_above_floor": w.remaining_refills_above_floor,
                "remaining_recoverable_us": w.remaining_recoverable_us,
            }
            for w in result.wider_moves_candidates
        ],
        "ranking": _serialize_ranking(result.ranking),
        "frontier": result.frontier,
        "candidate_log": result.trial_record.candidate_log,
    }
    write_json(out_dir / lc.SEARCH_REPORT, summary)
    return 0


def _acceptance_gates(spec: Mapping[str, Any]) -> dict[str, Any]:
    """Read the optional margin, board and calibration gates of `select` and `recommend`."""
    gates: dict[str, Any] = {"minimum_margin_us": spec_margin(spec)}
    for key in ("calibration_digests", "eligible_boards"):
        if spec.get(key) is not None:
            if isinstance(spec[key], str):
                raise ValueError(f"{key} must be a list")
            gates[key] = frozenset(str(item) for item in spec[key])
    if gates.get("eligible_boards") == frozenset():
        raise ValueError("eligible_boards names no board")
    return gates


def _cmd_schedule(args: argparse.Namespace) -> int:
    guard_output_path(args.output)
    spec = load_json(args.input)
    check_keys(spec, _SCHEDULE_KEYS, "schedule keys")
    policy = parse_policy(spec["policy"])
    audit_diff = spec.get("audit_diff")
    if ("before_manifest" in spec) != ("after_manifest" in spec):
        raise ValueError("schedule needs both before_manifest and after_manifest")
    if "before_manifest" in spec:
        if audit_diff is not None:
            raise ValueError("schedule takes audit_diff or manifests, not both")
        audit_diff = layout_audit.compare(
            load_manifest(spec["before_manifest"]), load_manifest(spec["after_manifest"]))

    scheduled = lq.plan_measurements(
        policy,
        roster=tuple(spec["roster"]),
        boards=tuple(spec["boards"]),
        high_risk_workloads=tuple(spec.get("high_risk_workloads", ())),
        audit_diff=audit_diff,
        displaced_effects=tuple(spec.get("displaced_effects", ())),
        unknown_static_workloads=tuple(spec.get("unknown_static_workloads", ())),
        stable_controls=tuple(spec.get("stable_controls", ())),
        control_name=str(spec.get("control_name", "reference")),
    )
    write_json(
        args.output,
        {
            "policy_id": policy.policy_id,
            "count": len(scheduled),
            "schedule": [_serialize_measurement(item) for item in scheduled],
        },
    )
    return 0


def _cmd_select(args: argparse.Namespace) -> int:
    guard_output_path(args.output)
    spec = load_json(args.input)
    check_keys(spec, _SELECT_KEYS, "select keys")
    policy = parse_policy(spec["policy"])
    roster = tuple(spec["roster"])
    for raw in spec.get("finalists", ()):
        check_keys(raw, {field.name for field in fields(lq.ShortlistFinalist)}, "finalist keys")
    finalists = [lq.ShortlistFinalist.from_dict(f) for f in spec.get("finalists", ())]
    control_runs = _parse_control_runs(spec, roster)
    finalist_ids = {finalist.candidate_id for finalist in finalists}
    workload_ids = {workload.workload_id for workload in policy.workloads}
    cand_runs_by_wl: dict[tuple[str, str], list[lq.HardwareRun]] = {}
    for raw_key, paths in dict(spec.get("candidate_logs_by_workload", {})).items():
        key_str = str(raw_key)
        if "::" in key_str:
            cand_id, _, wl_id = key_str.partition("::")
        else:
            cand_id, _, wl_id = key_str.partition(":")
        if cand_id not in finalist_ids or wl_id not in workload_ids:
            raise ValueError(f"candidate_logs_by_workload: {key_str!r} names an unknown finalist or workload")
        cand_runs_by_wl[(cand_id, wl_id)] = _parse_hardware_runs(paths, roster)

    ledger_path = guard_output_path(Path(spec["ledger_out"])) if spec.get("ledger_out") else None
    ledger = lq.CaptureLedger.load(ledger_path) if ledger_path is not None else lq.CaptureLedger()

    report = lq.evaluate_device_shortlist(
        policy,
        finalists,
        control_runs=control_runs,
        capture_ledger=ledger,
        candidate_runs_by_workload=cand_runs_by_wl,
        objective=spec.get("objective", "headroom_value"),
        device_budget_minutes=(
            float(spec["device_budget_minutes"])
            if spec.get("device_budget_minutes") is not None
            else None
        ),
        repeatability_us=float(spec.get("repeatability_us", 0.0)),
        **_acceptance_gates(spec),
    )

    if ledger_path is not None:
        ledger.save(ledger_path)

    write_json(args.output, report.to_dict())
    return 0


def _cmd_compare(args: argparse.Namespace) -> int:
    guard_output_path(args.output)
    spec = load_json(args.input)
    check_keys(spec, _COMPARISON_KEYS | {"roster"}, "compare keys")
    policy = parse_policy(spec["policy"])
    roster = tuple(spec["roster"])
    cand_runs = _parse_hardware_runs(spec.get("candidate_logs", ()), roster)
    ctrl_runs = _parse_control_runs(spec, roster)
    report = lq.evaluate_candidate_against_controls(
        policy,
        cand_runs,
        ctrl_runs,
        roster=roster,
    )
    write_json(args.output, _serialize_regression(report))
    return 1 if (args.strict and not report.recommend) else 0


def _require_challenge_evidence(
    challenge: lq.FrozenChallenge,
    evidence_dir: Path,
    candidate_runs: Sequence[lq.HardwareRun],
    control_runs: Mapping[str, Sequence[lq.HardwareRun]],
) -> None:
    """Refuse a regression comparison of other images or another sweep than `challenge` certifies."""
    for name in lq.PLACEMENT_CONTROLS:
        for run in control_runs.get(name, ()):
            if run.hex_sha256 != challenge.baseline_hex_sha256:
                raise ValueError(f"{run.log_path}: {name} capture is not of the challenge baseline HEX")
    compared = {run.log_sha256 for run in candidate_runs}
    for path in sweep_logs(evidence_dir):
        if lc.file_digest(path) not in compared:
            raise ValueError(f"{path}: acceptance sweep is missing from regression.candidate_logs")


def _cmd_recommend(args: argparse.Namespace) -> int:
    guard_output_path(args.output)
    spec = load_json(args.input)
    check_keys(spec, _RECOMMEND_KEYS, "recommend keys")
    roster = tuple(spec["roster"])

    challenge: lq.FrozenChallenge | None = None
    if spec.get("challenge") is not None:
        ch = spec["challenge"]
        check_keys(ch, {field.name for field in fields(lq.FrozenChallenge)}, "challenge keys")
        challenge = lq.FrozenChallenge(
            winner_hex_sha256=str(ch["winner_hex_sha256"]),
            winner_recipe=dict(ch.get("winner_recipe", {})),
            source_tree=str(ch["source_tree"]),
            source_commit=str(ch["source_commit"]),
            baseline_hex_sha256=str(ch["baseline_hex_sha256"]),
            policy_sha256=str(ch["policy_sha256"]),
            required_segments=tuple(_integers(ch, "required_segments", [0])),
        )
        check_keys(spec.get("segment_logs", {}), {str(seg) for seg in challenge.required_segments if seg != 0},
                   "segment_logs segments")

    ledger = lq.CaptureLedger()
    for log_p in spec.get("prior_capture_logs", ()):
        ledger.register_capture(Path(log_p))
    if spec.get("ledger_file"):
        ledger.update_from_dict(load_json(Path(spec["ledger_file"])))

    reg_report: lq.RegressionReport | None = None
    cand_runs: Sequence[lq.HardwareRun] = ()
    if spec.get("regression") is not None:
        reg_spec = spec["regression"]
        check_keys(reg_spec, _COMPARISON_KEYS, "regression keys")
        policy = parse_policy(reg_spec["policy"])
        cand_runs = _parse_hardware_runs(reg_spec.get("candidate_logs", ()), roster)
        ledger.check_fresh_acceptance_logs([run.log_path for run in cand_runs])
        ctrl_runs = _parse_control_runs(reg_spec, roster)
        if challenge is not None:
            _require_challenge_evidence(challenge, Path(spec["evidence_dir"]), cand_runs, ctrl_runs)
        reg_report = lq.evaluate_candidate_against_controls(
            policy,
            cand_runs,
            ctrl_runs,
            roster=roster,
        )

    decision = lq.verify_acceptance_challenge(
        challenge,
        build_meta=dict(spec["build_meta"]),
        evidence_dir=Path(spec["evidence_dir"]),
        roster=roster,
        capture_ledger=ledger,
        regression_report=reg_report,
        segment_captures={
            int(segment): _parse_hardware_runs(paths, roster)
            for segment, paths in dict(spec.get("segment_logs", {})).items()
        },
        current_source_tree=str(spec["current_source_tree"]),
        current_source_commit=str(spec["current_source_commit"]),
        current_baseline_hex_sha256=str(spec["current_baseline_hex_sha256"]),
        job_interrupted=_flag(spec, "job_interrupted"),
        job_reconciled=_flag(spec, "job_reconciled"),
        regression_runs=cand_runs,
        **_acceptance_gates(spec),
    )
    write_json(args.output, decision.to_dict())
    return 1 if (args.strict and not decision.recommend) else 0


def _cmd_falsify(args: argparse.Namespace) -> int:
    guard_output_path(args.output)
    spec = load_json(args.input)
    check_keys(spec, _FALSIFY_KEYS, "falsify keys")
    cases: list[lf.FalsificationCase] = []
    for raw_case in spec.get("cases", ()):
        check_keys(raw_case, {field.name for field in fields(lf.FalsificationCase)}, "falsify case keys")
        for lay in raw_case.get("layouts", ()):
            check_keys(lay, {field.name for field in fields(lf.FalsificationLayout)}, "falsify layout keys")
        layouts = tuple(
            lf.FalsificationLayout(
                layout_id=str(lay["layout_id"]),
                worst_peak_us=(
                    float(lay["worst_peak_us"])
                    if lay.get("worst_peak_us") is not None
                    else None
                ),
                predicted_peak_us=(
                    float(lay["predicted_peak_us"])
                    if lay.get("predicted_peak_us") is not None
                    else None
                ),
                predicted_peaks_us={
                    str(k): float(v)
                    for k, v in dict(lay.get("predicted_peaks_us", {})).items()
                },
                safe_gain=_flag(lay, "safe_gain"),
                independently_qualified=_flag(lay, "independently_qualified"),
                allowance_violated=_flag(lay, "allowance_violated"),
                device_minutes=float(lay.get("device_minutes", 0.0)),
                strategy_scores=dict(lay.get("strategy_scores", {})),
            )
            for lay in raw_case.get("layouts", ())
        )
        cases.append(
            lf.FalsificationCase(
                case_id=str(raw_case["case_id"]),
                family=str(raw_case["family"]),
                layouts=layouts,
                strategy_rankings={
                    str(k): tuple(str(x) for x in v)
                    for k, v in dict(raw_case.get("strategy_rankings", {})).items()
                },
                unknown_for=tuple(str(x) for x in raw_case.get("unknown_for", ())),
                held_out=_flag(raw_case, "held_out", None),
                device_minutes_per_shortlisted=float(
                    raw_case.get("device_minutes_per_shortlisted", 0.0)
                ),
            )
        )

    unknown = set(map(str, spec.get("held_out_families") or ())) - {case.family for case in cases}
    if unknown:
        raise ValueError(f"held_out_families without a case: {', '.join(sorted(unknown))}")
    report = lf.evaluate_falsification(
        cases,
        shortlist_size=lr.require_int(spec.get("shortlist_size", 1), "shortlist_size"),
        device_budget_minutes=(
            float(spec["device_budget_minutes"])
            if spec.get("device_budget_minutes") is not None
            else None
        ),
        held_out_families=(
            [str(f) for f in spec["held_out_families"]]
            if spec.get("held_out_families") is not None
            else None
        ),
        strategies=tuple(spec.get("strategies", lf.FALSIFICATION_STRATEGIES)),
    )
    write_json(
        args.output,
        {
            "verdict": report.verdict,
            "best_baseline": report.best_baseline,
            "evaluated_cases": list(report.evaluated_cases),
            "held_out_families": list(report.held_out_families),
            "summaries": {
                strat: {
                    "safe_gains_shortlisted": s.safe_gains_shortlisted,
                    "qualified_improvements": s.qualified_improvements,
                    "harmful_recommendations": s.harmful_recommendations,
                    "worst_headroom_us": s.worst_headroom_us,
                    "unknown_cases": s.unknown_cases,
                    "missing_measurements": s.missing_measurements,
                    "device_minutes": s.device_minutes,
                    "safe_gains_per_device_minute": s.safe_gains_per_device_minute,
                    "prediction_error_us": s.prediction_error_us,
                }
                for strat, s in report.summaries.items()
            },
        },
    )
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)

    p_trace = sub.add_parser("trace", help="Capture or validate a shipping ordered trace")
    p_trace.add_argument("--input", type=Path, required=True)
    p_trace.add_argument("--output", type=Path, required=True)
    p_trace.set_defaults(handler=_cmd_trace)

    p_replay = sub.add_parser("replay", help="Replay 512x2 cache, floors and headroom ranking")
    p_replay.add_argument("--input", type=Path, required=True)
    p_replay.add_argument("--output", type=Path, required=True)
    p_replay.set_defaults(handler=_cmd_replay)

    p_search = sub.add_parser("search", help="Search for a flash layout")
    add_solver_options(p_search)
    p_search.add_argument("--objective", choices=lm.OBJECTIVES)
    p_search.add_argument("--workers", type=int, help="Parallel replay workers (default 1)")
    p_search.add_argument("--input", type=Path, required=True)
    p_search.add_argument("--output-dir", type=Path, required=True)
    p_search.add_argument("--recipe-out", type=Path, default=None)
    p_search.add_argument("--seeds", type=int, nargs="+", default=None,
                          help=SEEDS_HELP + " (default from the input, or 1)")
    p_search.add_argument("--max-candidates", type=int, default=None)
    p_search.add_argument("--min-gain-us", type=float, default=None)
    private = p_search.add_mutually_exclusive_group()
    private.add_argument("--isolate-effect", help="Permute only private sections of one effect")
    private.add_argument("--measured-private", type=Path, nargs="+", metavar="DIRECTORY",
                         help="Combine private winners from focused profile.log and recipe.json directories")
    p_search.add_argument("--baseline-sweep", type=Path,
                          help="Verified incumbent sweep. With --isolate-effect, update per-frame "
                               "timings while retaining the original trace peak frames as targets")
    p_search.add_argument("--baseline-hex",
                          help="HEX SHA-256 of the --baseline-sweep image, required with that option")
    p_search.add_argument("--feedback-private", type=Path, nargs="+", metavar="DIRECTORY",
                          help="Learn from prior verified focused trials for --isolate-effect")
    p_search.add_argument("--hill-steps", type=int,
                          help="Additional private search rounds within --max-candidates (two with feedback)")
    p_search.add_argument("--exploration", type=float,
                          help="Uncertainty weight for private hardware shortlists (default 0.25)")
    # None marks an omitted option so that private searches can reject explicit ones.
    p_search.set_defaults(handler=_cmd_search, **dict.fromkeys(solver_defaults()))

    p_sched = sub.add_parser("schedule", help="Plan prioritized AB/BA board measurements")
    p_sched.add_argument("--input", type=Path, required=True)
    p_sched.add_argument("--output", type=Path, required=True)
    p_sched.set_defaults(handler=_cmd_schedule)

    p_select = sub.add_parser("select", help="Evaluate shortlist finalists on affected workloads")
    p_select.add_argument("--input", type=Path, required=True)
    p_select.add_argument("--output", type=Path, required=True)
    p_select.set_defaults(handler=_cmd_select)

    p_cmp = sub.add_parser("compare", help="Enforce three-control interval allowances")
    p_cmp.add_argument("--input", type=Path, required=True)
    p_cmp.add_argument("--output", type=Path, required=True)
    p_cmp.add_argument("--strict", action="store_true")
    p_cmp.set_defaults(handler=_cmd_compare)

    p_rec = sub.add_parser("recommend", help="Verify frozen acceptance challenge without mutating baseline")
    p_rec.add_argument("--input", type=Path, required=True)
    p_rec.add_argument("--output", type=Path, required=True)
    p_rec.add_argument("--strict", action="store_true")
    p_rec.set_defaults(handler=_cmd_recommend)

    p_fals = sub.add_parser("falsify", help="Evaluate temporal ranking against held-out layout families")
    p_fals.add_argument("--input", type=Path, required=True)
    p_fals.add_argument("--output", type=Path, required=True)
    p_fals.set_defaults(handler=_cmd_falsify)

    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        return int(args.handler(args))
    except (
        OSError,
        LookupError,
        ValueError,
        TypeError,
        hl.LayoutError,
        at.TraceCaptureError,
        at.TraceValidationError,
        lr.TraceTransferError,
    ) as exc:
        print(f"flash_layout {args.command} failed: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
