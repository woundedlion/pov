# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Bounded multi-start search over legal cache-ring assignments."""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
import random
import time

from hot_layout import CACHE_LINE_BYTES, CACHE_SETS
import layout_polish as lp


@dataclass(frozen=True)
class Variant:
    """Phases of a ring coloring search.

    Polishing applies to finalists. Population variants improve several
    trajectories instead, by evolution or, when exact, by exact neighbors.
    """

    cpsat: bool = False
    lns: bool = False
    polish: bool = False
    population: bool = False
    exact: bool = False

    @property
    def joint_starts(self) -> bool:
        """Whether an exact search also starts from distinct CP-SAT solutions."""
        return self.exact and self.cpsat


VARIANTS = {
    "seed": Variant(),
    "lahc": Variant(polish=True),
    "global": Variant(cpsat=True),
    "global-lahc": Variant(cpsat=True, polish=True),
    "lns-lahc": Variant(cpsat=True, lns=True, polish=True),
    "legacy": Variant(cpsat=True, lns=True, polish=True),
    "population": Variant(population=True),
    "population-global": Variant(cpsat=True, lns=True, population=True),
    "population-exact": Variant(population=True, exact=True),
    "population-global-exact": Variant(cpsat=True, lns=True, population=True, exact=True),
}
OPERATORS = ("conflict", "shared", "workload", "correlated", "random", "recombine")
#: Proposals scheduled for exact replay before the rest become reserves.
SCHEDULE_QUOTA = 8


def _rng(state):
    """Restore a random stream from a JSON checkpoint."""
    version, words, gaussian = state
    rng = random.Random()
    rng.setstate((version, tuple(words), gaussian))
    return rng


def _perturb(ref, seed, rng, names, donor=None):
    """Preserve alignment and depth while resampling or crossing active colors."""
    colors = seed.copy()
    capacity = lp.Capacity(ref, colors)
    for name in rng.sample(sorted(names), len(names)):
        if donor:
            target = donor[name]
        else:
            target = rng.randrange(0, CACHE_SETS, capacity.stride[name])
        if capacity.try_move(colors, {name: target}):
            colors[name] = target
        elif not donor:
            peer = rng.choice(capacity.peers[name])
            swap = {name: colors[peer], peer: colors[name]}
            if capacity.try_move(colors, swap):
                colors.update(swap)
    return colors


def starts(ref, seed, sources, random_seed, *, prioritize_solver=False):
    """Construct independent feasible trajectories with a bounded retry count."""
    rng = random.Random(random_seed)
    result = []
    pending = [item for item in sources if item[0] == "elite"][:4]
    pending.append(("seed", seed))
    pending.extend(item for item in sources if item[0] != "elite")
    if prioritize_solver:
        # Reserve room before the six-start cap, including when four elites were supplied.
        solved = [s for s in pending if s[0] == "cpsat"]
        others = [s for s in pending if s[0] != "cpsat"]
        pending = solved[:2] + others + solved[2:]
    for _ in range(32):
        if pending:
            origin, colors = pending.pop(0)
        elif len(result) >= 4:
            break
        else:
            origin = "random"
            colors = _perturb(ref, seed, rng, seed)
        if colors.keys() != seed.keys() or any(t["colors"] == colors for t in result):
            continue
        colors = colors.copy()
        if not lp.Capacity(ref, colors).repair(colors, rng):
            continue
        if not any(t["colors"] == colors for t in result):
            result.append(dict(origin=origin, colors=colors, parent="reference",
                               rng=random.Random(rng.getrandbits(64)).getstate()))
        if len(result) == 6:
            break
    return result


def _focus(ref, windows, colors, worst, operator, rng):
    """Sample selectors by dynamic use, shared use or overlap with costly sets."""
    names = sorted(colors)
    if operator in ("random", "recombine"):
        return rng.sample(names, max(1, len(names) // 3))
    if operator == "conflict":
        return [name for name, color in colors.items()
                if any((s - color) % CACHE_SETS * CACHE_LINE_BYTES
                       < ref.program.by_key[ref.key_by_selector[name]].size for s in worst)]
    groups = {}
    for window in windows:
        groups.setdefault(window.workload_id, set()).update(
            owner for owner, _ in window.lines if isinstance(owner, str))
    if operator == "shared":
        counts = Counter(name for group in groups.values() for name in group)
        return sorted(name for name in counts if counts[name] > 1)
    target = rng.choice(sorted(groups))
    focus = groups[target]
    if operator == "correlated" and len(groups) > 1:
        neighbors = (g for key, g in groups.items() if key != target)
        focus = focus | max(neighbors, key=lambda g: len(g & focus) / max(1, len(g | focus)))
    return sorted(focus)


def schedule(proposals, rng):
    """Protect each start and draw independent audit, limit and diversity slots."""
    pool = sorted(proposals, key=lambda item: item["estimate"]["rank"], reverse=True)
    chosen = []

    def take(item, kind):
        pool.remove(item)
        item["sampling"] = kind
        chosen.append(item)

    for item in list(pool):
        if item.get("elite"):
            take(item, "start")
    rejected = [item for item in pool if not item["estimate"]["admissible"]]
    if rejected:
        take(rejected[0], "rejected")
    for start_id in sorted({item["start"] for item in pool}):
        if any(item["start"] == start_id for item in chosen):
            continue
        leader = next(item for item in pool if item["start"] == start_id)
        take(leader, "start")
    if pool and len(chosen) < SCHEDULE_QUOTA:
        take(rng.choice(pool), "random")
    if pool and len(chosen) < SCHEDULE_QUOTA:
        take(min(pool, key=lambda item: min(map(abs, item["estimate"]["slack"].values()))),
             "near-limit")
    if pool and len(chosen) < SCHEDULE_QUOTA:
        take(max(pool, key=lambda item: min(
            lp.color_distance(item["colors"], other["colors"]) for other in chosen)), "diverse")
    while pool and len(chosen) < SCHEDULE_QUOTA:
        take(pool[0], "leader")
    for item in pool:
        item["sampling"] = "reserve"
    return chosen + pool


def _draw_operator(state, rng):
    """Reserve one of each ten neighborhood draws for uniform exploration."""
    state["draws"] += 1
    if state["draws"] % 10 == 1:
        return rng.choice(OPERATORS)
    weights = [state["operators"][op]["reward"] for op in OPERATORS]
    return rng.choices(OPERATORS, weights)[0] if any(weights) else rng.choice(OPERATORS)


def make_state(trajectories, random_seed, archive):
    """Create the serializable population and independent sampler stream."""
    return dict(schema=1, trajectories=trajectories, archive=archive, batch=0, stale=0,
                draws=0, operators={name: dict(count=0, accepted=0, reward=0.0) for name in OPERATORS},
                rng=random.Random(random_seed).getstate(), pending=[], observations=[],
                revision=0, repairs=[], anchor=None, elapsed_s=0.0, attempt=0)


def propose(state, ref, windows, seed, anchors, limits, untraced, options, journal):
    """Polish each trajectory with its own neighborhood and late-acceptance history."""
    state["batch"] += 1
    sampler = _rng(state["rng"])
    candidates = []
    distinct = set()
    names = sorted(seed)
    for start_id, trajectory in enumerate(state["trajectories"]):
        begin = time.monotonic()
        rng = _rng(trajectory["rng"])
        colors = trajectory["colors"]
        operator = _draw_operator(state, sampler)
        stats = state["operators"][operator]
        stats["count"] += 1
        worst = []
        if operator == "conflict":
            worst = lp.worst_sets(windows, seed, colors, anchors, untraced, cost=options["cost"],
                                  calibrated=options["calibrated"], count=rng.choice((8, 16, 24, 32)),
                                  target_frames=options.get("target_frames"))
        focus = _focus(ref, windows, colors, worst, operator, rng)
        if operator in ("recombine", "random") and state["batch"] > 1:
            donor = None
            if operator == "recombine":
                elites = [t["colors"] for t in state["trajectories"]
                          if t["parent"] in state["archive"] and t["colors"] != colors]
                if elites:
                    donor = rng.choice(elites)
            colors = _perturb(ref, colors, rng, focus, donor)
        proposals = lp.polish(ref, windows, seed, anchors, limits, untraced, [colors],
                              random_seed=rng.getrandbits(31), moves=2000,
                              telemetry=journal, focus=focus, **options)
        trajectory["rng"] = rng.getstate()
        elite = state["batch"] == 1 and trajectory["origin"] == "elite"
        if elite:
            proposals.insert(0, colors)
        duration = time.monotonic() - begin
        journal.event("operator", operator=operator, start_id=start_id, batch=state["batch"],
                      focus=len(focus), sets=len(worst), duration_s=duration, **stats)
        for proposal in proposals[:5]:
            estimate_started = time.monotonic()
            key = tuple(proposal[name] for name in names)
            if key in distinct:
                continue
            distinct.add(key)
            estimate = lp.estimate(windows, seed, proposal, anchors, limits, untraced, **options)
            candidates.append(dict(colors=proposal, estimate=estimate, start=start_id,
                                   operator=operator, parent=trajectory["parent"],
                                   elite=bool(elite and proposal == colors),
                                   duration_s=time.monotonic() - estimate_started
                                   + duration / min(5, len(proposals))))
    state["pending"] = schedule(candidates, sampler)
    state["rng"] = sampler.getstate()


def reserve_alternative(state, failed):
    """Keep a slot for an unrepresented start if its first proposal cannot be packed."""
    pending = state["pending"]
    if not any(o["start"] == failed["start"] for o in state["observations"]):
        for i, item in enumerate(pending):
            if item["start"] == failed["start"]:
                pending.insert(0, pending.pop(i))
                return
    if failed["sampling"] in ("random", "near-limit", "rejected"):
        reserves = [p for p in pending if p["sampling"] == "reserve"]
        if failed["sampling"] == "rejected":
            reserves = [p for p in reserves if not p["estimate"]["admissible"]]
        if reserves:
            rng = _rng(state["rng"])
            replacement = rng.choice(reserves) if failed["sampling"] == "random" else min(
                reserves, key=lambda p: min(map(abs, p["estimate"]["slack"].values())))
            state["rng"] = rng.getstate()
            replacement["sampling"] = failed["sampling"]
            pending.remove(replacement)
            pending.insert(0, replacement)


def result_values(ranking, objective):
    """Keep the exact admissible archive ordered by the selected objective."""
    return {row.candidate_id: row.objective_pair(objective)[0]
            for row in ranking.ranked if row.selectable}


def decay_reward(stats, rate=0.0):
    """Smooth an operator's reward toward the gain per second of its latest proposal."""
    stats["reward"] = 0.75 * stats["reward"] + 0.25 * rate


def update(state, ranking, objective, journal):
    """Credit completed operators, re-anchor and retain every exact admissible layout."""
    archive = result_values(ranking, objective)
    prior = state["archive"]
    previous = max(prior.values(), default=float("-inf"))
    current = max(archive.values(), default=float("-inf"))
    state["stale"] = 0 if current > previous else state["stale"] + 1
    state["archive"] = archive
    observations = state["observations"]
    for observation in observations:
        stats = state["operators"][observation["operator"]]
        cid = observation["id"]
        parent = observation["parent"]
        accepted = cid in archive
        delta = archive[cid] - archive[parent] if accepted and parent in archive else 0
        cost = observation["duration_s"] + stats.pop("failed_s", 0.0)
        rate = max(0, delta) / max(1e-9, cost)
        decay_reward(stats, rate)
        stats["accepted"] += int(accepted)
        journal.event("reward", candidate_id=cid, operator=observation["operator"],
                      improvement=delta, duration_s=cost, **stats)
    for start_id, trajectory in enumerate(state["trajectories"]):
        choices = [o for o in observations if o["start"] == start_id]
        if choices:
            selected = max(choices, key=lambda o: (o["id"] in archive, archive.get(o["id"], 0),
                                                     o["estimate"]["rank"]))
            trajectory.update(colors=selected["colors"], parent=selected["id"])
    measured = [o for o in observations if o["observed"]]
    if measured:
        best = max(measured, key=lambda o: (o["id"] in archive, not o["estimate"]["admissible"],
                                            archive.get(o["id"], 0)))
        state["anchor"] = dict(colors=best["colors"], windows=best["observed"], id=best["id"])
        state["revision"] += 1
        residuals = sorted(
            (abs(o["estimate"]["windows"][wid][frame] - value), wid, int(frame))
            for o in measured for wid, frames in o["observed"].items()
            for frame, value in frames.items())
        raw_error = sum(abs(o["raw"][wid][frame] - value)
                        for o in measured for wid, frames in o["observed"].items()
                        for frame, value in frames.items())
        corrected_error = sum(error for error, _, _ in residuals)
        if corrected_error > raw_error:
            state["repairs"] = []
        journal.event("feedback", anchor=best["id"], revision=state["revision"],
                      batch=state["batch"], worst_error_us=residuals[-1][0],
                      raw_mae_us=raw_error / len(residuals),
                      corrected_mae_us=corrected_error / len(residuals),
                      false_rejections=sum(o["id"] in archive and not o["estimate"]["admissible"]
                                           for o in measured))
        for error, wid, frame in reversed(residuals):
            if error > 10 and [wid, frame] not in state["repairs"]:
                state["repairs"].append([wid, frame])
                break
    state["observations"] = []
    state["pending"] = []
