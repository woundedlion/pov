# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Verify relinked flash layout finalists against predicted placements and measured gates."""

from __future__ import annotations

from collections import Counter, defaultdict
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Any

import hot_layout as hl
import layout_audit
import layout_compact
import layout_model as lm
import layout_qualify as lq
import layout_records as lr
import layout_replay
import layout_search as ls
from teensy_memory import region_for_address


@dataclass(frozen=True)
class FinalistRelinkVerification:
    """Verification of a relinked finalist image against predicted boundaries and gates."""

    passed: bool
    candidate_id: str
    reasons: tuple[str, ...]
    audit_diff: dict[str, Any]
    transferred_traces: Mapping[str, lr.TransferredTrace]
    recomputed_floors: Mapping[str, lm.WorkloadFloor]
    recomputed_ranking: lm.RankingReport | None
    shortlist_finalist: lq.ShortlistFinalist | None


def relink_qualification(
    relinked: Mapping[str, Mapping[str, Any]],
    manifest: Mapping[str, Any],
    workloads: Sequence[ls.SearchWorkload],
    *,
    expected_finalists: int = 4,
) -> dict[str, Any]:
    """Grade the full-roster replay benchmark separately from static relinking."""
    roster_reasons = []
    gates = set(manifest.get("gates", ()))
    effects = set(manifest.get("playlist", ()))
    ids = {wl.workload_id for wl in workloads}
    expected_gates = effects | ({"Knotwork.columns"} if "Knotwork" in effects else set())
    if not effects or gates != expected_gates:
        roster_reasons.append("expected an incumbent gate for every playlist effect and Knotwork column path")
    if not ids or len(ids) != len(workloads) or {wl.effect for wl in workloads} != effects:
        roster_reasons.append("incomplete or ambiguous protected workload roster")
    if any(wl.is_transition and not wl.warmup_runs and wl.warmup_path is None for wl in workloads):
        roster_reasons.append("missing predecessor warmup for a protected transition")
    reasons = list(roster_reasons)
    verified_ids = []
    images = set()
    failed = False
    for candidate_id, rec in relinked.items():
        floors = rec.get("recomputed_floors", {})
        finalist = rec.get("shortlist_finalist") or {}
        if not rec.get("completed"):
            reasons.append(f"{candidate_id}: incomplete relink")
        elif not rec.get("passed"):
            failed = True
            reasons.append(f"{candidate_id}: relink verification failed")
        elif (not ids or set(floors) != ids or any(
            not floor or not 0 <= floor.get("optimal_refills", -1) <= floor.get("two_way_refills", -1)
            or floor.get("accesses", 0) <= 0 for floor in floors.values()
        )):
            reasons.append(f"{candidate_id}: missing certified replay or floors")
        elif (finalist.get("candidate_id") != candidate_id or not rec.get("finalist_hex_sha256")
              or finalist.get("hex_sha256") != rec["finalist_hex_sha256"]):
            reasons.append(f"{candidate_id}: missing finalist identity")
        elif rec["finalist_hex_sha256"] in images:
            reasons.append(f"{candidate_id}: duplicate finalist image")
        else:
            images.add(rec["finalist_hex_sha256"])
            verified_ids.append(candidate_id)
    if not expected_finalists or len(relinked) != expected_finalists or len(images) != expected_finalists:
        reasons.append(f"expected {expected_finalists or 'at least one'} distinct verified finalists")
    return {
        "schema": 1, "gates": len(gates), "workloads": len(ids), "checked": len(verified_ids),
        "status": "fail" if failed else "unverified" if reasons else "pass",
        "reasons": reasons, "roster_reasons": roster_reasons, "verified_finalist_ids": verified_ids,
    }


def _relink_manifest_issues(manifest: Mapping[str, Any], placement: lm.Placement) -> list[str]:
    """Check actual gate occupancy and the identity of each relocated stub."""
    issues = []
    for gate, selectors in manifest.get("gates", {}).items():
        if not set(selectors).issubset(manifest["inputs"]):
            issues.append(f"{gate}: missing gated input")
            continue
        lines = {line for sel in selectors for line in hl.lines_of(*placement[sel])}
        counts = Counter(line % hl.CACHE_SETS for line in lines)
        if any(count > hl.MAX_LINES_PER_SET for count in counts.values()):
            issues.append(f"{gate}: relink exceeded gated set limit")
    for name, entry in manifest.get("veneers", {}).items():
        selector = name if name.startswith("veneer:") else f"veneer:{name}"
        address, size = placement[selector]
        if (not entry.get("sha256")
                or address % 2 or region_for_address(address) != "FLASH"
                or region_for_address(address + size - 1) != "FLASH"):
            issues.append(f"invalid relinked veneer {selector!r}")
    return issues


def _relink_fidelity(
    *,
    reference_image: lr.ImageRecord,
    reference_manifest: Mapping[str, Any],
    ref_placement: lm.Placement,
    finalist_image: lr.ImageRecord,
    finalist_manifest: Mapping[str, Any],
    fin_placement: lm.Placement,
    proposed_recipe: Mapping[str, Any],
    predicted_placement: Mapping[str, tuple[int, int]],
    workloads: Sequence[ls.SearchWorkload],
    cold_selectors: Iterable[str],
    schema2_extra_placement: lm.Placement | None,
    diagnostic_alignments: dict[str, int] | None,
    target_alignments: dict[str, int] | None,
    diagnostic_callees: dict[str, tuple[str, ...]] | None,
    target_callees: dict[str, tuple[str, ...]] | None,
    hot_layout_passed: bool,
    memory_gates_passed: bool,
    trace_cache_dir: Path | None,
) -> tuple[list[str], dict[str, layout_compact.CompactTraceMeta], dict[str, lr.TransferredTrace]]:
    """Check objects, recipe, gates, placement and trace transfer.

    Return the failure reasons, the compact traces and the transferred traces.
    """
    reasons: list[str] = []
    if (
        finalist_image.source_tree != reference_image.source_tree
        or finalist_image.source_commit != reference_image.source_commit
        or finalist_image.toolchain != reference_image.toolchain
        or finalist_image.flags != reference_image.flags
        or finalist_image.object_digests != reference_image.object_digests
        or finalist_image.playlist != reference_image.playlist
    ):
        reasons.append("finalist was not relinked from identical objects, flags and playlist")

    if not lr.is_applied_recipe_status(finalist_image.recipe_status):
        reasons.append(f"finalist recipe did not apply cleanly: {finalist_image.recipe_status}")

    if dict(finalist_image.recipe) != dict(proposed_recipe):
        reasons.append("finalist image recipe differs from proposed recipe")

    if not hot_layout_passed:
        reasons.append("finalist failed hot-layout gate")
    if not memory_gates_passed:
        reasons.append("finalist failed memory or size gate")

    if finalist_manifest.get("gates") != reference_manifest.get("gates"):
        reasons.append("finalist gate memberships drifted from same-source reference")

    ref_inputs = reference_manifest.get("inputs", {})
    fin_inputs = finalist_manifest.get("inputs", {})
    if set(ref_inputs) != set(fin_inputs):
        reasons.append("finalist flash input set differs from reference manifest")

    global_recipe = proposed_recipe.get("schema") == 2
    cold_set = set() if global_recipe else set(cold_selectors)
    reasons.extend(_relink_manifest_issues(finalist_manifest, fin_placement))
    if global_recipe:
        extras = schema2_extra_placement or {}
        for sel in sorted(set(fin_placement) | set(predicted_placement) | set(extras)):
            if sel.startswith("itcm:"):
                continue
            actual = fin_placement.get(sel)
            if actual is None or predicted_placement.get(sel) != actual:
                reasons.append(f"Schema 2 input {sel!r} drifted from predicted placement")
            if actual is not None and sel in extras and region_for_address(extras[sel][0]) == "FLASH":
                if (actual[0] - extras[sel][0]) % hl.CACHE_WAY_BYTES:
                    reasons.append(f"fixed flash input {sel!r} changed cache phase")

    for sel in sorted(set(ref_inputs) & set(fin_inputs)):
        r_ent = ref_inputs[sel]
        f_ent = fin_inputs[sel]
        if r_ent.get("size") != f_ent.get("size"):
            reasons.append(f"input {sel!r} changed size on relink")
        elif not global_recipe and sel in predicted_placement and sel not in cold_set:
            pred_addr, pred_size = predicted_placement[sel]
            if int(f_ent["address"]) != pred_addr or int(f_ent["size"]) != pred_size:
                reasons.append(
                    f"non-cold input {sel!r} drifted from predicted address "
                    f"0x{pred_addr:08x} to 0x{int(f_ent['address']):08x}"
                )

    for name, before, after in (
        ("alignment", diagnostic_alignments, target_alignments),
        ("resolved callees", diagnostic_callees, target_callees),
    ):
        if before != after:
            reasons.append(f"finalist {name} changed or could not be verified")

    compact: dict[str, layout_compact.CompactTraceMeta] = {}
    transferred: dict[str, lr.TransferredTrace] = {}
    for wl in workloads:
        if wl.workload_id in compact or wl.workload_id in transferred:
            reasons.append(f"{wl.workload_id}: duplicate trace identity")
            continue
        if wl.is_transition and not wl.warmup_runs and wl.warmup_path is None:
            reasons.append(f"{wl.workload_id}: missing predecessor-specific warmup")
        for run in wl.warmup_runs:
            if run.selector.startswith("itcm:"):
                continue
            if any(run.selector not in pl or run.offset + run.length > pl[run.selector][1]
                   for pl in (ref_placement, fin_placement)):
                reasons.append(f"{wl.workload_id}: invalid warmup selector {run.selector!r}")
                break
        if wl.trace is None:
            if wl.trace_path is not None and wl.trace_path.is_file():
                cdir = trace_cache_dir or wl.trace_path.parent / ".compact_traces"
                meta = layout_compact.ensure_compact_trace(wl.trace_path, cdir)
                compact[wl.workload_id] = meta
                for sel in meta.selectors:
                    if sel.startswith("itcm:"):
                        continue
                    if sel not in ref_placement or sel not in fin_placement:
                        reasons.append(f"{wl.workload_id}: missing trace selector {sel!r}")
                    elif ref_placement[sel][1] != fin_placement[sel][1]:
                        reasons.append(f"{wl.workload_id}: trace selector {sel!r} changed size")
            continue
        try:
            transferred[wl.workload_id] = lr.transfer_trace(
                wl.trace,
                dict(reference_manifest),
                dict(finalist_manifest),
                diagnostic_alignments=diagnostic_alignments,
                target_alignments=target_alignments,
                diagnostic_callees=diagnostic_callees,
                target_callees=target_callees,
                recipe_status=finalist_image.recipe_status,
                target_image_sha256=finalist_image.elf_sha256,
                relinked_finalist=True,
            )
        except lr.TraceTransferError as exc:
            reasons.append(f"{wl.workload_id}: trace transfer failed ({exc})")

    return reasons, compact, transferred


def verify_relinked_finalist(
    *,
    candidate_id: str,
    reference_image: lr.ImageRecord,
    reference_manifest: Mapping[str, Any],
    finalist_image: lr.ImageRecord,
    finalist_manifest: Mapping[str, Any],
    proposed_recipe: Mapping[str, Any],
    predicted_placement: Mapping[str, tuple[int, int]],
    workloads: Sequence[ls.SearchWorkload],
    model: lr.ModelRecord,
    cold_selectors: Iterable[str] = (),
    schema2_extra_placement: lm.Placement | None = None,
    diagnostic_alignments: dict[str, int] | None = None,
    target_alignments: dict[str, int] | None = None,
    diagnostic_callees: dict[str, tuple[str, ...]] | None = None,
    target_callees: dict[str, tuple[str, ...]] | None = None,
    hot_layout_passed: bool = True,
    memory_gates_passed: bool = True,
    quarantined_workloads: Iterable[str] = (),
    trace_cache_dir: Path | None = None,
    objective: str = "max_min",
    minimum_margin_us: float | None = None,
) -> FinalistRelinkVerification:
    """Verify a relinked finalist built from identical objects and recompute scores and floors."""
    audit_diff = layout_audit.compare(dict(reference_manifest), dict(finalist_manifest))
    ref_inputs = reference_manifest.get("inputs", {})
    fin_inputs = finalist_manifest.get("inputs", {})
    ref_placement = lm.placement_from_manifest(reference_manifest)
    fin_placement = lm.placement_from_manifest(finalist_manifest)
    reasons, compact, transferred = _relink_fidelity(
        reference_image=reference_image,
        reference_manifest=reference_manifest,
        ref_placement=ref_placement,
        finalist_image=finalist_image,
        finalist_manifest=finalist_manifest,
        fin_placement=fin_placement,
        proposed_recipe=proposed_recipe,
        predicted_placement=predicted_placement,
        workloads=workloads,
        cold_selectors=cold_selectors,
        schema2_extra_placement=schema2_extra_placement,
        diagnostic_alignments=diagnostic_alignments,
        target_alignments=target_alignments,
        diagnostic_callees=diagnostic_callees,
        target_callees=target_callees,
        hot_layout_passed=hot_layout_passed,
        memory_gates_passed=memory_gates_passed,
        trace_cache_dir=trace_cache_dir,
    )
    if reasons:
        return FinalistRelinkVerification(
            passed=False,
            candidate_id=candidate_id,
            reasons=tuple(reasons),
            audit_diff=audit_diff,
            transferred_traces=transferred,
            recomputed_floors={},
            recomputed_ranking=None,
            shortlist_finalist=None,
        )

    active_policy = model.active_policy
    upper_cost = model.upper_refill_cost_us()
    quarantine_set = {str(w) for w in quarantined_workloads}

    quarantine_set.update((model.calibration_report or {}).get("quarantined_workloads", ()))
    minimum_margin_us = ls.effective_margin(model, minimum_margin_us)
    ref_evals: dict[str, lm.WorkloadEvaluation] = {}
    fin_evals: dict[str, lm.WorkloadEvaluation] = {}
    qualification_headrooms: dict[str, float] = {}
    alternative_predictions = defaultdict(dict)
    protected = {}
    reference_jobs = {}
    recomputed_floors: dict[str, lm.WorkloadFloor] = {}
    affected_effects = set(audit_diff.get("affected", ()))
    full_roster_required = lq.audit_requires_full_roster(audit_diff)

    affected_wl_ids: list[str] = []
    unknown_required_ids: list[str] = []

    def record_unranked(wid: str, affected: bool, **evidence: Any) -> None:
        ref_evals[wid] = lm.WorkloadEvaluation(**evidence)
        fin_evals[wid] = lm.WorkloadEvaluation(**evidence, affected=affected)
        if affected:
            unknown_required_ids.append(wid)

    def evaluate(
        wl: ls.SearchWorkload, deltas: Sequence[lm.FrameRefillDelta], trace_source: str, *, affected: bool,
    ) -> tuple[lm.WorkloadHeadroomPrediction, lm.WorkloadEvaluation]:
        pred = lm.predict_workload_headroom(
            deltas,
            calibrated=model.calibrated and wl.calibrated is not False,
            seq_cost_us=model.sequential_refill_cost_us,
            nonseq_cost_us=model.nonsequential_refill_cost_us,
            untraced_anchor_peak_us=wl.untraced_anchor_peak_us,
        )
        evaluation = lm.WorkloadEvaluation.from_prediction(
            pred.targeted_frames(),
            allowances_us=wl.allowances_us,
            control_peaks_us=wl.control_peaks_us,
            trace_source=trace_source,
            affected=affected,
        )
        return pred, replace(evaluation, window_deltas=tuple(deltas))

    for wl in workloads:
        wl_affected = full_roster_required or (wl.effect in affected_effects)
        if wl_affected:
            affected_wl_ids.append(wl.workload_id)

        cmeta = compact.get(wl.workload_id)
        if wl.trace is None and cmeta is None:
            record_unranked(wl.workload_id, wl_affected, evidence_level="missing", validated=False)
            continue

        if wl.trace is not None:
            is_valid = lm.trace_device_validated(wl.trace)
            ev_level = wl.trace.evidence_level
            tr_src = wl.trace.trace_source
            has_wins = bool(wl.trace.windows)
        else:
            assert cmeta is not None
            is_valid = lm.trace_device_validated(cmeta)
            ev_level = cmeta.evidence_level
            tr_src = cmeta.trace_source
            has_wins = bool(cmeta.windows)

        eff_class = lm.classify_trace_evidence(
            ev_level,
            trace_source=tr_src,
            validated=is_valid,
            prediction_falsified=(wl.workload_id in quarantine_set),
        )
        if eff_class != "ordered" or not has_wins:
            record_unranked(
                wl.workload_id,
                wl_affected,
                evidence_level=ev_level,
                validated=is_valid and has_wins,
                trace_source=tr_src,
                prediction_falsified=(wl.workload_id in quarantine_set),
            )
            continue

        ref_deltas: list[lm.FrameRefillDelta] = []
        fin_deltas: list[lm.FrameRefillDelta] = []
        window_floors = []
        distinct = set()
        try:
            ref_warmup = ls._physical_warmup(wl, ref_placement, trace_cache_dir)
            fin_warmup = ls._physical_warmup(wl, fin_placement, trace_cache_dir)
        except (OSError, KeyError, ValueError) as exc:
            return FinalistRelinkVerification(
                False, candidate_id, (f"{wl.workload_id}: invalid predecessor ({exc})",),
                audit_diff, transferred, recomputed_floors, None, None,
            )
        for win in (cmeta or wl.trace).windows:
            if cmeta:
                runs = layout_compact.load_compact_window_runs(cmeta, win)
                r_st, f_st = (
                    layout_replay.replay(runs, cmeta.selectors, pl, compute_locality=False,
                                         policy=active_policy, warmup_lines=warmup)[0]
                    for pl, warmup in ((ref_placement, ref_warmup), (fin_placement, fin_warmup))
                )
                del runs
                lines = ls._compact_lines(cmeta, win, fin_placement)
            else:
                r_st = lm.full_replay_two_way(win.runs, ref_placement, policy=active_policy, warmup_lines=ref_warmup)
                f_st = lm.full_replay_two_way(win.runs, fin_placement, policy=active_policy, warmup_lines=fin_warmup)
                lines = lm.resolve_run_lines(win.runs, fin_placement)
            distinct.update(lines)
            window_floors.append(lm.compute_workload_floor(
                lines, two_way_policy=active_policy, warmup_lines=fin_warmup,
                upper_refill_cost_us=upper_cost,
            ))
            del lines
            for deltas, state in ((ref_deltas, r_st), (fin_deltas, f_st)):
                deltas.append(lm.FrameRefillDelta(
                    frame=win.frame, anchor_us=ls._workload_anchor_for_window(wl, win),
                    anchor_seq_refills=r_st.sequential_refills,
                    anchor_nonseq_refills=r_st.nonsequential_refills,
                    candidate_seq_refills=state.sequential_refills,
                    candidate_nonseq_refills=state.nonsequential_refills,
                ))
        recomputed_floors[wl.workload_id] = lm.combine_floors(window_floors, len(distinct))

        r_pred, ref_eval = evaluate(wl, ref_deltas, tr_src, affected=False)
        f_pred, fin_eval = evaluate(wl, fin_deltas, tr_src, affected=wl_affected)
        qualification_headrooms[wl.workload_id] = f_pred.predicted_headroom_us
        protected[wl.workload_id] = wl
        reference_jobs[wl.workload_id] = (wl, cmeta, ref_placement, trace_cache_dir)
        alternatives, _ = ls._assumption_worker((
            wl, cmeta, ref_placement, fin_placement, model, f_pred, {}, {}, trace_cache_dir,
        ))
        for key, pred in alternatives.items():
            alternative_predictions[key][wl.workload_id] = pred
        ref_evals[wl.workload_id] = replace(
            ref_eval,
            assumption_peaks_us=dict.fromkeys(ls._required_assumptions(model), r_pred.anchor_peak_us),
        )
        fin_evals[wl.workload_id] = replace(
            fin_eval,
            window_refill_gaps=tuple(fl.refills_above_floor for fl in window_floors),
            assumption_peaks_us={
                f"{p}/{state}": pred.predicted_peak_u_us
                for (p, state), pred in alternatives.items()
            },
        )

    if alternative_predictions:
        report = lm.check_assumption_predictions(alternative_predictions, protected, objective=objective)
        reasons.extend(report.failing_assumptions)
        if not report.holds:
            for wid in protected:
                fin_evals[wid] = replace(fin_evals[wid], holds_under_alternatives=False)

    moved_bytes = sum(
        int(fin_inputs[sel]["size"])
        for sel in fin_inputs
        if fin_inputs[sel].get("address") != ref_inputs[sel].get("address")
    )
    def relink_ranking() -> lm.RankingReport:
        return lm.rank_candidates(
            [
                lm.CandidateLayout("reference", ref_evals),
                lm.CandidateLayout(
                    candidate_id,
                    fin_evals,
                    moved_bytes=moved_bytes,
                    moved_unknown_workloads=tuple(sorted(unknown_required_ids)),
                ),
            ],
            quarantined_workloads=quarantine_set,
            objective=objective,
            minimum_margin_us=minimum_margin_us,
            required_assumptions=ls._required_assumptions(model),
        )

    ranking = relink_ranking()
    if (len(ranking.ranked) == 2
            and all(r.admissible and not r.held_for_direct_measurement for r in ranking.ranked)
            and len({r.objective_pair(objective) for r in ranking.ranked}) == 1):
        for wid, job in reference_jobs.items():
            counts = ls._optimal_counts(job)
            ev = ref_evals[wid]
            ref_evals[wid] = replace(ev, window_refill_gaps=tuple(
                max(0, d.anchor_seq_refills + d.anchor_nonseq_refills - counts[d.frame])
                for d in ev.window_deltas
            ))
        ranking = relink_ranking()

    fin_ranked = next(
        (item for item in ranking.ranked if item.candidate_id == candidate_id),
        None,
    )
    if fin_ranked is not None and not fin_ranked.admissible:
        reasons.extend(fin_ranked.inadmissible_reasons)

    if reasons:
        return FinalistRelinkVerification(
            passed=False,
            candidate_id=candidate_id,
            reasons=tuple(reasons),
            audit_diff=audit_diff,
            transferred_traces=transferred,
            recomputed_floors=recomputed_floors,
            recomputed_ranking=ranking,
            shortlist_finalist=None,
        )

    headrooms_map: dict[str, float | None] = (
        {wid: qualification_headrooms[wid] for wid in fin_ranked.workload_headrooms_us}
        if fin_ranked is not None else {}
    )
    for u_id in unknown_required_ids:
        headrooms_map[u_id] = None

    shortlist_finalist = lq.ShortlistFinalist(
        candidate_id=candidate_id,
        hex_sha256=finalist_image.hex_sha256,
        affected_workloads=tuple(affected_wl_ids),
        predicted_headroom_us=headrooms_map,
        required_unknown_workloads=tuple(unknown_required_ids),
        recipe=proposed_recipe,
    )
    return FinalistRelinkVerification(
        passed=True,
        candidate_id=candidate_id,
        reasons=(),
        audit_diff=audit_diff,
        transferred_traces=transferred,
        recomputed_floors=recomputed_floors,
        recomputed_ranking=ranking,
        shortlist_finalist=shortlist_finalist,
    )
