# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Checkpoint and expand adaptive trace coverage between layout searches."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import replace
from pathlib import Path
import sys
from typing import Any

import armv7m_trace as at
import flash_layout as fl
from flash_layout import load_json
import layout_cache as lc
import layout_capture as lcap
import layout_coverage as cov
import layout_model as lm
import layout_payloads as payloads
import layout_pipeline_shared as shared
from layout_pipeline_shared import BuildAuditResult, FLOORS_FILE, PipelineConfig, PipelineHooks
import layout_qualify as lq
import layout_records as lr
import layout_search as ls
import qualify_phantasm as qp

COVERAGE_CODE = ("layout_coverage.py", "layout_coverage_stage.py", "layout_pipeline_shared.py")


def coverage_slot(slot: lcap.SlotCapture) -> dict[str, Any]:
    """Live frame timings and predecessor of a captured playlist slot."""
    return {
        "slot": slot.slot_index, "predecessor": slot.observed_predecessor,
        "timings": {str(f): t for f, t in slot.frames_by_number.items() if f >= lr.FIRST_LIVE_FRAME},
        "observed": True, "setup_us": slot.setup_us, "incomplete": not slot.has_contiguous_live_frames(),
    }


def external_slot(obs: Mapping[str, Any], slot_index: int, predecessor: str) -> dict[str, Any]:
    """Coverage context of a supplied observation, defaulting to `predecessor` when it names none."""
    return {
        "slot": slot_index, "predecessor": obs.get("predecessor", predecessor),
        "timings": {
            str(f): float(data["anchor_us"]) for f, data in obs.get("frames", {}).items()
            if int(f) >= lr.FIRST_LIVE_FRAME and data.get("anchor_us") is not None
        },
        "observed": bool(obs.get("predecessor")), "setup_us": obs.get("setup_us"),
        "incomplete": not obs.get("complete", False),
    }


def _store_coverage_trace(
    state_dir: Path, trace: lr.TraceRecord, identity: str, workload_id: str, rounds: int,
) -> dict[str, str]:
    """Write the trace of one coverage round and return its context fields."""
    folder = state_dir / "coverage"
    folder.mkdir(exist_ok=True)
    target = folder / f"{lc.digest([identity, workload_id, rounds])}.json.gz"
    at.write_trace_json(target, trace.to_dict())
    return {"path": str(target), "digest": lc.file_digest(target)}


def start(
    config: PipelineConfig,
    st3: dict[str, Any],
    policy: lq.EvaluationPolicy,
    workloads: Sequence[ls.SearchWorkload],
    build: BuildAuditResult,
    model: lr.ModelRecord,
    state_dir: Path,
    *,
    trace_cache_dir: Path | None = None,
) -> tuple[dict[str, Any], list[ls.SearchWorkload]]:
    """Freeze live timing context and reopen the last committed expansion."""
    key = lc.digest({
        "stage": st3["key"], "policy": policy.policy_digest(), "image": shared.image_digest(build),
        "dry_run": config.dry_run,
        "workloads": shared.workloads_material(workloads), "roster": st3.get("slots", {}),
        "error": config.coverage_error_us, "frames": config.coverage_frames,
        "phases": shared.path_digest(config.coverage_phases), "bins": config.coverage_bins,
        "failures": shared.path_digest(config.coverage_failures),
        "code": lc.code_digest(COVERAGE_CODE),
        "search": shared.search_options(config),
    })
    path = state_dir / lc.COVERAGE_FILE
    state = load_json(path) if path.is_file() else {}
    if state.get("identity") != key:
        state = {"schema": 1, "identity": key, "rounds": 0, "status": "new",
                 "contexts": {}, "requests": [], "revision": key}
        protected = {w.workload_id: w for w in policy.workloads}
        obs = load_json(config.device_observations_path) if config.device_observations_path else {}
        shared.check_observation_keys(obs, build.image_record.playlist, {w.workload_id for w in workloads})
        baseline_hex = build.image_record.hex_sha256
        phases = cov.read_phases(config.coverage_phases, baseline_hex) if config.coverage_phases else {}
        failures = cov.read_failures(config.coverage_failures, baseline_hex) if config.coverage_failures else {}
        roster = build.image_record.playlist
        if set(failures) - set(roster):
            raise ValueError("coverage failures reference unknown effects")
        saved_slots = {}
        if not st3.get("slots") and config.profile_path:
            runs, rejected = shared.profile_runs(config.profile_path, baseline_hex, roster)
            if not runs:
                reason = "; ".join(rejected) or "no sweep logs"
                print(
                    f"warning: --profile {config.profile_path} cannot supply coverage timings ({reason})",
                    file=sys.stderr,
                )
            for run in runs:
                for slot in run.slots:
                    if slot.effect in saved_slots:
                        raise ValueError(f"{slot.effect}: ambiguous coverage sweep")
                    saved_slots[slot.effect] = slot
        if set(protected) != {w.workload_id for w in workloads}:
            raise ValueError("adaptive coverage requires all protected workloads")
        for wl in workloads:
            wid = wl.workload_id
            spec = protected[wid]
            context = dict(st3.get("slots", {}).get(wid, {}))
            saved = saved_slots.get(wl.effect)
            if saved and not spec.is_subgroup and saved.conditions == spec.conditions:
                context = coverage_slot(saved)
            external = shared.observation(obs, wid, wl.effect)
            if not context and external:
                context = external_slot(external, roster.index(wl.effect), wl.predecessor)
            trace = cov.read_trace(wl)
            timings = context.get("timings", {})
            if not timings:
                timings = {str(w.frame): w.anchor_us for w in trace.windows if w.anchor_us is not None}
                context["incomplete"] = True
            active = sorted(w.frame for w in trace.windows)
            if (
                not payloads.is_valid_ordered_trace(trace)
                or trace.lost_events.lost_ticks or trace.lost_events.truncated
                or len(set(active)) != len(active)
                or any(not w.runs for w in trace.windows)
                or trace.workload_id != wid
                or any(str(f) not in timings for f in active)
                or not spec.matches_predecessor(wl.predecessor)
                or context.get("slot", spec.slot_index) != spec.slot_index
                or context.get("predecessor", wl.predecessor) != wl.predecessor
                or (wl.anchor_peak_us is not None and max(timings.values(), default=None) != wl.anchor_peak_us)
            ):
                context["incomplete"] = True
            if wl.is_transition or spec.required_predecessor not in ("boot", "any"):
                pred = next((item for item in policy.workloads
                             if item.slot_index == (spec.slot_index - 1) % len(roster)
                             and item.effect == wl.predecessor), None)
                if pred is None or not context.get("observed"):
                    context["incomplete"] = True
                else:
                    context["warm_predecessor_id"] = pred.workload_id
            if not context.get("incomplete"):
                if phases and wl.effect not in phases:
                    raise ValueError(f"{wl.effect}: missing coverage phase schedule")
                context["required_frames"] = cov.required_frames(
                    timings, phases.get(wl.effect, ()), config.coverage_bins, failures.get(wl.effect, ()),
                )
            context.update({"timings": timings, "certified": active,
                            "slot": spec.slot_index, "predecessor": wl.predecessor})
            if not context.get("incomplete") and any(
                w.anchor_us != timings[str(w.frame)] for w in trace.windows
            ):
                aligned = replace(trace, windows=tuple(
                    replace(w, anchor_us=timings[str(w.frame)]) for w in trace.windows
                ))
                context.update(_store_coverage_trace(state_dir, aligned, key, wid, 0))
                del aligned
            state["contexts"][wid] = context
            del trace
        fl.write_json(path, state)

    updated = []
    if "base_floors" not in st3:
        st3["base_floors"] = load_json(state_dir / FLOORS_FILE)["floors"]
    floors = dict(st3["base_floors"])
    for wl in workloads:
        ctx = state["contexts"][wl.workload_id]
        if "path" in ctx:
            trace_path = Path(ctx["path"])
            if lc.file_digest(trace_path) != ctx["digest"]:
                raise ValueError("expanded trace digest mismatch")
            wl = replace(wl, trace=None, trace_path=trace_path)
            if "floor" in ctx:
                floors[wl.workload_id] = ctx["floor"]
        if not ctx.get("incomplete"):
            wl = replace(wl, untraced_anchor_peak_us=cov.untraced_peak(ctx["timings"], ctx["certified"]))
        updated.append(wl)
    if any(ctx.get("warm_predecessor_id") for ctx in state["contexts"].values()):
        by_id = {wl.workload_id: wl for wl in updated}
        for index, wl in enumerate(updated):
            prior = state["contexts"][wl.workload_id].get("warm_predecessor_id")
            if not prior:
                continue
            source = by_id[prior]
            terminal = max(map(int, state["contexts"][prior]["timings"]))
            if terminal not in state["contexts"][prior]["certified"]:
                continue
            if source.trace_path:
                updated[index] = replace(
                    wl, is_transition=True, warmup_path=source.trace_path, warmup_frame=terminal,
                )
            else:
                runs = next(win.runs for win in cov.read_trace(source).windows if win.frame == terminal)
                updated[index] = replace(wl, is_transition=True, warmup_runs=runs, warmup_frame=terminal)
            context = state["contexts"][wl.workload_id]
            if context.get("warm_revision") != state["revision"]:
                placement = lm.incumbent_placement(build.manifest)
                context["warm_floor"] = lm.trace_floor(
                    cov.read_trace(wl), placement,
                    model.active_policy, model.upper_refill_cost_us(),
                    warmup_lines=ls.physical_warmup(updated[index], placement, trace_cache_dir),
                )
                context["warm_revision"] = state["revision"]
            floors[wl.workload_id] = context["warm_floor"]
        fl.write_json(path, state)
    st3["coverage_revision"] = state["revision"]
    st3["coverage_elites"] = state.get("elites", [])
    st3["skipped_below_floor_workloads"] = shared.write_floors(
        state_dir, floors, config.min_gain_us, state["revision"]
    )
    return state, updated


def expand(
    config: PipelineConfig, hooks: PipelineHooks, state_dir: Path, build: BuildAuditResult,
    workloads: Sequence[ls.SearchWorkload], model: lr.ModelRecord, state: dict[str, Any], out: Any,
    *, trace_cache_dir: Path | None = None,
) -> None:
    """Certify and commit pending requests per workload before the next search."""
    path = state_dir / lc.COVERAGE_FILE
    by_id = {w.workload_id: w for w in workloads}
    pending: dict[str, list[dict[str, Any]]] = {}
    for request in state["requests"]:
        if request["status"] == "pending":
            pending.setdefault(request["workload_id"], []).append(request)
    observations = load_json(config.device_observations_path) if config.device_observations_path else {}
    probe = []
    for wid, batch in pending.items():
        ctx = state["contexts"][wid]
        if not config.dry_run and config.device_observations_path is None and (
            hooks.render_hash_fn is not None or hooks.trace_effect_fn is None
        ):
            probe.append((ctx["slot"], by_id[wid].effect, tuple(r["frame"] for r in batch)))
    if probe:
        observations = shared.probe_render_hashes(config, hooks, build, state_dir, probe, out)
    tracer = None
    for wid, batch in pending.items():
        wl = by_id[wid]
        frames = tuple(sorted(r["frame"] for r in batch))
        ctx = state["contexts"][wid]
        if hooks.trace_effect_fn:
            capture = hooks.trace_effect_fn(wl.effect, ctx["slot"], build, frames)
        else:
            if tracer is None:
                tracer = at.UnicornPhantasmTracer(qp.artifact_path(build.image_dir, "elf"), build.manifest)
            capture = tracer.trace_effect(wl.effect, frames=frames, workload_id=wid)
        trace = capture.trace if isinstance(capture, at.UnicornTraceCapture) else capture
        if not payloads.is_valid_ordered_trace(trace):
            observed = shared.observation(observations, wid, wl.effect)
            if observed:
                raw = {wid: {"frames": {str(f): {"anchor_us": ctx["timings"][str(f)]} for f in frames}}}
                observed = shared.merge_device_observations(raw, {wid: observed})[wid]
                trace = at.validate_ordered_trace_against_device(capture, observed).trace
        try:
            merged = cov.merge_certified(cov.read_trace(wl), trace, frames, ctx["timings"])
        except ValueError as exc:
            for row in batch:
                row.update(status="rejected", reason=str(exc))
            fl.write_json(path, state)
            continue
        stored = _store_coverage_trace(state_dir, merged, state["identity"], wid, state["rounds"])
        placement = lm.incumbent_placement(build.manifest)
        floor = lm.trace_floor(
            merged, placement, model.active_policy, model.upper_refill_cost_us(),
            warmup_lines=ls.physical_warmup(wl, placement, trace_cache_dir),
        )
        ctx.update(stored, floor=floor, certified=sorted(w.frame for w in merged.windows))
        state["revision"] = lc.digest([state["revision"], wid, lr.record_digest(merged)])
        for row in batch:
            row["status"] = "certified"
        fl.write_json(path, state)
        del merged
    state["status"] = "new"
    fl.write_json(path, state)


def advance(
    config: PipelineConfig, hooks: PipelineHooks, state_dir: Path, build: BuildAuditResult,
    workloads: Sequence[ls.SearchWorkload], model: lr.ModelRecord, state: dict[str, Any],
    entries: Sequence[Mapping[str, Any]], out: Any,
    *, trace_cache_dir: Path | None = None,
) -> str:
    """Check all finalists, scheduling only previously uncaptured live windows."""
    path = state_dir / lc.COVERAGE_FILE
    contexts = state["contexts"]
    evidence = lc.digest([state["revision"], entries, [
        (wl.workload_id, wl.control_peaks_us, wl.allowances_us) for wl in workloads
    ]])
    if state["status"] in ("converged", "incomplete") and state.get("evidence") == evidence:
        return state["status"]
    state["evidence"] = evidence

    peaks = {e["candidate_id"]: e["peaks"] for e in entries}
    recipes = [load_json(Path(e["recipe_path"])) for e in entries]
    base = {wl.workload_id: float(wl.anchor_peak_us or 0) for wl in workloads}
    rejected = {(r["workload_id"], r["frame"]) for r in state["requests"] if r["status"] == "rejected"}

    def plan(trial_peaks: Mapping[str, Mapping[str, float]]) -> tuple[dict[str, dict[int, str]], list[str]]:
        """Plan the frames that have not failed certification."""
        planned, missing = cov.plan(
            contexts, workloads, trial_peaks, config.coverage_error_us, config.objective,
        )
        requests = {}
        for wid, wanted in planned.items():
            kept = {frame: reason for frame, reason in wanted.items() if (wid, frame) not in rejected}
            if kept:
                requests[wid] = kept
        # Tracing is deterministic, so a rejected frame would fail again.
        if planned and not requests:
            missing = sorted({*missing, *planned})
        return requests, missing

    requests, missing = plan(peaks)
    if not requests and not missing:
        placements = {"reference": lm.incumbent_placement(build.manifest)}
        for entry in entries:
            placements[entry["candidate_id"]] = lm.placement_from_json(entry["predicted_placement"])
        verified = cov.replay_peaks(workloads, contexts, placements, model)
        requests, missing = plan({**peaks, **{f"replay:{k}": v for k, v in verified.items()}})
        violations = []
        for key, measured in verified.items():
            if key == "reference":
                continue
            for wl in workloads:
                wid = wl.workload_id
                ev = lm.WorkloadEvaluation(
                    "ordered", predicted_peak_u_us=measured[wid], anchor_peak_us=base[wid],
                    allowances_us=wl.allowances_us, control_peaks_us=wl.control_peaks_us,
                )
                violations.extend(lm.check_control_allowances(wid, ev, base[wid], config.objective))
                reference = wl.control_peaks_us.get("reference", base[wid])
                if base[wid] < lm.QUALIFICATION_LIMIT_US <= min(reference, measured[wid]):
                    violations.append(f"{wid}: live limit")
        if not requests and violations:
            missing.extend(violations)
        state["replay_peaks"] = verified
    state["status"] = cov.resolve_round(state, requests, missing, config.coverage_rounds)
    state["round_limit"] = config.coverage_rounds
    if state["status"] == "expand":
        state["elites"] = recipes
        for wid, wanted in requests.items():
            contexts[wid]["deferred"] = list(wanted)[config.coverage_frames:]
            for frame, reason in list(wanted.items())[:config.coverage_frames]:
                state["requests"].append({
                    "image": build.image_record.hex_sha256, "workload_id": wid,
                    "predecessor": contexts[wid]["predecessor"], "frame": frame,
                    "trigger": reason, "round": state["rounds"], "status": "pending",
                })
        fl.write_json(path, state)
        expand(
            config, hooks, state_dir, build, workloads, model, state, out, trace_cache_dir=trace_cache_dir,
        )
        return "expanding"
    fl.write_json(path, state)
    return state["status"]
