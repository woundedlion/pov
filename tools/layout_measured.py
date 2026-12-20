# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Select measured private permutations and certify their combined placement."""

from __future__ import annotations

import json
import math

import hot_layout as hl
import layout_audit
import layout_model as lm
import layout_qualify as lq
import layout_search as ls
import qualify_phantasm as qp
from qualify_phantasm import require


def _measurement(before, after, minimum, margin):
    """Credit matched peak frames in full and independently guard the observed slot."""
    require(before.effect == after.effect and before.slot_index == after.slot_index,
            "focused profile does not match the control slot")
    require((before.segment, before.mode, before.rpm) == (after.segment, after.mode, after.rpm),
            "different profile conditions")
    a, b = before.frames_by_number, after.frames_by_number
    peak = max(a.values())
    targets = [f for f in a if a[f] == peak]
    require(all(f in b for f in targets), f"{before.effect}: missing target frame")
    target = max(b[f] for f in targets)
    observed = max(b.values())
    gain = peak - target
    reasons = []
    if gain <= 0 or gain < minimum:
        reasons.append("insufficient target gain")
    if observed > peak:
        reasons.append("slot peak regressed")
    if (observed >= lm.QUALIFICATION_LIMIT_US or lm.QUALIFICATION_LIMIT_US - observed < margin
            or after.spills or after.dma_overruns or after.margin_us <= 0):
        reasons.append("hardware limit")
    return dict(effect=before.effect, target_frames=targets, baseline_us=peak,
                target_us=target, target_gain_us=gain, peak_us=observed, peak_gain_us=peak - observed,
                missing_frames=sorted(a.keys() - b.keys()), extra_frames=sorted(b.keys() - a.keys()),
                eligible=not reasons, reasons=reasons)


def _linked_manifest(directory, tools, effects, playlist):
    """Rebuild placement evidence from the archived ELF and link map."""
    image = {}

    def collect(*args):
        image.update(layout_audit.manifest(*args))

    _, ok = hl.check(tools, str(directory / "firmware.elf"), str(directory / "firmware.map"),
                     effects, playlist, "phantasm", audit=collect)
    require(ok and image, f"{directory}: static gates failed")
    return image


def _verify_move(ref, base, candidate, effect, expected, actual, users):
    """Reject collateral shifts, shared inputs and any remapped veneers."""
    fixed = base["departure"].get("intervals", [])
    blocks = candidate["departure"]["intervals"]
    require(blocks[:len(fixed)] == fixed and len(blocks) > len(fixed), "wrong departure prefix")
    added = blocks[len(fixed):]
    require(all(block["effect"] == effect for block in added), "wrong interval owner")

    def without_pins(document):
        return {k: v for k, v in document.items() if k not in ("stub_group_bytes", "placement_sha256")}

    expected_recipe = {**base, "departure": {**base["departure"], "intervals": blocks}}
    require(without_pins(expected_recipe) == without_pins(candidate), "unrelated recipe changes")
    require(expected.keys() == actual.keys(), "linked input or veneer set changed")
    moved = {s: span for s, span in actual.items() if expected[s] != span}
    require(moved and any(effect in users.get(s, ()) for s in moved), "no measured code moved")
    for name, (_, size) in moved.items():
        key = ref.key_by_selector.get(name)
        require(key is not None and ref.owners.get(key) == {effect}
                and expected[name][1] == size and users.get(name, set()) <= {effect},
                f"{effect}: non-private movement of {name}")
    return moved, added


def _choose(rows):
    """Rank each image by its worst target gain, breaking ties by worst observed peak."""
    groups = {}
    for row in rows:
        groups.setdefault((row["effect"], row["hex"]), []).append(row)
    winners = {}
    for (effect, digest), samples in groups.items():
        if not all(r["eligible"] for r in samples):
            continue
        rank = (-min(r["target_gain_us"] for r in samples), max(r["peak_us"] for r in samples), digest)
        if effect not in winners or rank < winners[effect][0]:
            winners[effect] = rank, samples[0]
    return [winners[e][1] for e in sorted(winners)]


def _combine(ref, recipe, manifest, winners, group):
    """Resolve once more and check that every component retained its measured addresses."""
    moved = {}
    intervals = list(recipe["departure"].get("intervals", []))
    for row in winners:
        require(moved.keys().isdisjoint(row["moved"]), "overlapping private changes")
        moved.update(row["moved"])
        intervals.extend(row["intervals"])
    result = {**recipe, "stub_group_bytes": group,
              "placement_sha256": layout_audit.placement_digest(manifest, moved),
              "departure": {**recipe["departure"], "intervals": intervals}}
    plan = ls.check_incumbent_recipe(ref, result).resolved
    expected = lm.placement_from_manifest(manifest) | moved
    require(plan and all(plan.placement[s] == expected[s] for s in ref.key_by_selector),
            "combined recipe does not reproduce measured inputs")
    return result


def verified_controls(spec, tools, baseline, baseline_hex):
    """Bind board timings to the incumbent ELF, map and playlist."""
    manifest = spec["manifest"]
    cert, controls = lq.verified_sweep(baseline, manifest["playlist"], baseline_hex)
    require(cert["passed"], "control sweep failed")
    first = min(p for p in baseline.glob("full-sweep-*.log") if not p.name.endswith(".run.log"))
    folder = first.with_name(first.stem + "_image")
    linked = _linked_manifest(folder, tools, spec["effects"], manifest["playlist"])
    require(linked == manifest, "baseline manifest mismatch")
    return controls


def verified_trials(ref, spec, tools, users, directories, controls, *, minimum=0, margin=0,
                    effect_filter=None, target_frames=None):
    """Bind focused measurements to private moves and optionally to the replay targets."""
    require(all(math.isfinite(x) and x >= 0 for x in (minimum, margin)), "invalid gain or margin")
    manifest, recipe = spec["manifest"], spec["incumbent_recipe"]
    require(recipe.get("schema") == 1 and recipe.get("departure"), "expected a departure recipe")
    playlist = manifest["playlist"]
    group = spec.get("stub_group_bytes", recipe.get("stub_group_bytes", 2_031_616))
    require(type(group) is int and 1 <= group <= 2_031_616, "invalid stub setting")
    expected = lm.placement_from_manifest(manifest)
    rows = []
    for directory in directories:
        log = directory / "profile.log"
        run = lq.parse_hardware_capture(log, playlist)
        proof = qp.inspect_log(log, playlist, run.hex_sha256)
        require(len(run.slots) == 1 and len(proof["slots"]) == 1 and run.complete
                and run.log_sha256 == proof["log_sha256"] and run.receipt_sha256 == proof["receipt_sha256"],
                f"{log}: inconsistent focused capture")
        slot = run.slots[0]
        effect = slot.effect
        require(effect_filter is None or effect_filter == effect, f"{log}: unexpected effect {effect}")
        row = _measurement(controls[effect], slot, minimum, margin)
        if target_frames is not None:
            row["replay_frames"] = sorted(target_frames)
            row["replay_target_gain_us"] = _matched_gain(controls[effect], slot, target_frames)
        if run.dma_overruns:
            row["eligible"] = False
            row["reasons"].append("DMA overrun")
        actual = _linked_manifest(directory / "profile_image", tools, spec["effects"], playlist)
        trial = json.loads((directory / "recipe.json").read_text(encoding="utf-8"))
        require(trial.get("stub_group_bytes") == group, "different linker stub setting")
        moved, added = _verify_move(ref, recipe, trial, effect, expected,
                                    lm.placement_from_manifest(actual), users)
        row.update(hex=run.hex_sha256, serial=proof["serial"], log_sha256=run.log_sha256,
                   receipt_sha256=run.receipt_sha256, intervals=added, moved=moved)
        reproduced = _combine(ref, recipe, manifest, [row], group)
        require(reproduced["placement_sha256"] == layout_audit.placement_digest(actual)
                == trial.get("placement_sha256", reproduced["placement_sha256"]),
                "focused placement digest mismatch")
        rows.append(row)
    return rows, group


def _matched_gain(before, after, frames):
    require(frames and all(f in slot.frames_by_number for slot in (before, after) for f in frames),
            f"{before.effect}: missing replay target frame")
    return (max(before.frames_by_number[f] for f in frames)
            - max(after.frames_by_number[f] for f in frames))


def select(ref, spec, tools, users, directories, baseline, baseline_hex, *, minimum=0, margin=0):
    """Read only verified captures. A composed result always needs its own full sweep."""
    controls = verified_controls(spec, tools, baseline, baseline_hex)
    rows, group = verified_trials(ref, spec, tools, users, directories, controls,
                                  minimum=minimum, margin=margin)
    manifest, recipe = spec["manifest"], spec["incumbent_recipe"]
    winners = _choose(rows)
    result = _combine(ref, recipe, manifest, winners, group) if winners else None
    return result, dict(baseline_hex=baseline_hex, requires_full_sweep=True, trials=rows,
                        selected={r["effect"]: r["hex"] for r in winners})
