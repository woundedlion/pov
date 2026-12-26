# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Select physically distinct, replay-screened challengers for hardware measurement."""

from collections import defaultdict
import random

import layout_rank as rank
from layout_records import json_digest


def predictions(windows, predictor, ranker):
    """Tied targets all need to improve. Ordinal utility has no time units."""
    xs = list(windows)
    demand = min(x["replay_gain_us"] for x in xs)
    mixed = min(map(rank.mixed_gain, xs))
    residual = min(x["replay_gain_us"] + predictor.predict(x)[0] for x in xs)
    estimates = [demand, mixed, residual]
    flash = {}
    if all("flash_stall_us_saved" in x for x in xs):
        flash["flash"] = min(x["flash_stall_us_saved"] for x in xs)
        estimates.append(flash["flash"])
    return dict(demand=demand, mixed=mixed, residual=residual, pairwise=min(map(ranker.score, xs)),
                disagreement=max(estimates) - min(estimates), **flash)


def select(candidates, count, seed, *, screened=True):
    """Rotate among model predictions, disagreement and a seeded exploration slot."""
    groups = defaultdict(dict)
    for trial in candidates:
        if screened and (not trial["eligible"] or trial["missing"]):
            continue
        groups[trial["effect"]].setdefault(trial["placement"], trial)
    picks = []
    for effect, group in sorted(groups.items()):
        rng = random.Random(f"{seed}/{effect}")
        pool = [group[k] for k in sorted(group)]
        rng.shuffle(pool)
        policies = ("demand", "mixed", "residual", "disagreement", "explore",
                    "pairwise", "mixed", "residual", "disagreement", "explore")
        if all("flash" in trial["predictions"] for trial in pool):
            policies = ("flash", *policies)
        for i in range(min(count, len(pool))):
            policy = policies[i % len(policies)]
            if policy == "explore":
                trial = rng.choice(pool)
            else:
                trial = max(pool, key=lambda p: p["predictions"][policy])
            pool.remove(trial)
            picks.append(dict(trial, policy=policy))
    return picks


#: Target labels and effects the measured cohort should reach.
PLACEMENT_GOAL = 200
EFFECT_GOAL = 20


def coverage(rows, captures, incumbent):
    """Count target labels once per effect projection within the 5% local-move cohort."""
    local = {}
    for slot in captures:
        if slot["hex"] not in local:
            spans = slot["placement"]
            local[slot["hex"]] = (spans.keys() == incumbent.keys() and
                                  20 * sum(incumbent[k] != v for k, v in spans.items()) <= len(spans))
    measured = defaultdict(set)
    for row in rows:
        if row["target"] and local[row["hex"]]:
            measured[row["effect"]].add(row["placement"])
    counts = {name: len(group) for name, group in sorted(measured.items())}
    total = sum(counts.values())
    return dict(target_placements=total, effects=len(counts), by_effect=counts,
                placement_goal=PLACEMENT_GOAL, effect_goal=EFFECT_GOAL,
                remaining_placements=max(0, PLACEMENT_GOAL - total),
                remaining_effects=max(0, EFFECT_GOAL - len(counts)))


def plan(result, controls, seed):
    """Freeze one focused draw sequence per placement before hardware measurement."""
    jobs = defaultdict(list)
    seen = set()
    for trial in result["experiments"]:
        effect = trial["effect"]
        key = effect, trial["placement"]
        if key in seen or not trial["eligible"] or trial["missing"]:
            raise ValueError("duplicate or unscreened hardware experiment")
        seen.add(key)
        control = controls[effect]
        if (control["hex"] != result["baseline_hex"] or control["mode"] != "standalone"
                or control["segment"] != 0 or not control["serial"]):
            raise ValueError("expected a standalone segment 0 control on a known board")
        jobs[control["serial"]].append(dict(
            effect=effect, port=control["port"], serial=control["serial"], slot=control["slot_index"],
            segment=0, rpm=control["rpm"], kind="focused", predecessor="boot",
            recipe=trial["path"], placement=trial["placement"], moves_sha256=json_digest(trial["moved"]),
            policy=trial["policy"], predictions=trial["predictions"], targets=trial["target"]["frames"],
            other_effects=sorted(set(trial["effects"]) - {effect})))
    for serial, batch in jobs.items():
        random.Random(f"{seed}/{serial}").shuffle(batch)
    return dict(baseline_hex=result["baseline_hex"], seed=seed, requires_qualification=True,
                count=len(seen), jobs=dict(jobs), schedule_sha256=json_digest(jobs))
