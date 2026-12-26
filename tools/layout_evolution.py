# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Bounded evolution of sibling relocations with full replay between generations."""

import random

import layout_features as features
import layout_moves as moves


#: Most children per generation and combinations kept between generations.
WIDTH = 8


def _changes(trial):
    return frozenset((name, tuple(span)) for name, span in trial["moved"].items())


def _survivors(scores):
    """Keep the best, a feasible non-improvement and distinct combinations of moves."""
    ranked = sorted(scores, key=lambda genes: scores[genes]["utility"], reverse=True)
    chosen = ranked[:1]
    for genes in ranked[1:]:
        if scores[genes].get("score", scores[genes]["utility"]) <= 0:
            chosen.append(genes)
            break
    covered = set().union(*chosen)
    for genes in ranked:
        if len(chosen) == WIDTH:
            break
        if not covered.issuperset(genes):
            chosen.append(genes)
            covered.update(genes)
    return (chosen + [genes for genes in ranked if genes not in chosen])[:WIDTH]


def _offspring(rng, population, count, limit, operator):
    if operator == "restart":
        return rng.sample(range(count), rng.randint(min(3, limit), limit))
    left = list(rng.choice(population))
    if operator == "crossover":
        right = rng.choice(population)
        merged = sorted(set(left).union(right))
        return rng.sample(merged, limit) if len(merged) > limit else merged
    if len(left) == limit or (len(left) > 1 and rng.random() < 0.5):
        left.pop(rng.randrange(len(left)))
        if len(left) >= 2 and rng.random() < 0.5:
            return left
    left.append(rng.randrange(count))
    return left


def _seed_population(measured, finalists, joint, max_members):
    seeds = {}
    for trial in measured:
        seeds.setdefault(_changes(trial), trial)
    measured_count = len(seeds)
    for trial in finalists:
        if trial["eligible"] and not trial["missing"]:
            seeds.setdefault(_changes(trial), trial)
    atoms = list(seeds.values())
    deltas = list(seeds)
    limit = min(max_members, len(atoms))
    scores = {(i,): p for i, p in enumerate(atoms)}
    for trial in joint:
        if not trial["eligible"] or trial["missing"]:
            continue
        remaining = _changes(trial)
        genes = []
        for i, changes in enumerate(seeds):
            if changes <= remaining:
                genes.append(i)
                remaining -= changes
        if not remaining and 2 <= len(genes) <= limit:
            scores[tuple(genes)] = trial

    return atoms, deltas, scores, measured_count, limit


def _measured_seed(atoms, measured_count, limit):
    if not measured_count:
        return []
    first = []
    touched = set()
    for i, trial in enumerate(atoms):
        if len(first) == limit or (i >= measured_count and len(first) >= 2):
            break
        if touched.isdisjoint(trial["moved"]):
            first.append(i)
            touched.update(trial["moved"])
    return first


def _proposals(slot, rng, population, count, limit, first):
    if slot == 0 and first:
        yield "measured", first
    for attempt in range(32):
        operator = ("mutation", "crossover")[(slot + attempt) % 2]
        if slot % 5 == 4 and attempt < 16:
            operator = "restart"
        yield operator, _offspring(rng, population, count, limit, operator)


def evolve(ref, recipe, resolved, incumbent, metas, finalists, joint, screen, *,
           budget, seed, measured=(), max_members=8):
    """Return up to budget distinct new trials, including rejected screens for audit.

    Finalists and joints have full replay scores. Measured seeds come from
    layout_portfolio._measured_choices. The callback screens a batch in place.
    """
    if budget < 0 or max_members < 2:
        raise ValueError("evolution requires a nonnegative budget and a member limit >= 2")
    if not budget:
        return []
    rng = random.Random(seed)
    seen = {_changes(p) for p in [*finalists, *joint]}
    atoms, deltas, scores, measured_count, limit = _seed_population(measured, finalists, joint, max_members)
    if limit < 2:
        return []
    first = _measured_seed(atoms, measured_count, limit)
    evaluated = []
    batch_size = min(WIDTH, (budget + 2) // 3)
    generation = 0
    while len(evaluated) < budget:
        generation += 1
        population = _survivors(scores)
        children = {}
        for slot in range(len(evaluated), min(budget, len(evaluated) + batch_size)):
            for operator, indices in _proposals(slot, rng, population, len(atoms), limit, first):
                genes = tuple(sorted(set(indices)))
                if len(genes) < 2:
                    continue
                members = [atoms[i] for i in genes]
                changes = frozenset().union(*(deltas[i] for i in genes))
                if changes in seen or len({s for s, _ in changes}) != sum(len(p["moved"]) for p in members):
                    continue
                seen.add(changes)
                try:
                    child = moves.compose(ref, recipe, members, resolved=resolved)
                except ValueError:
                    continue
                effect = members[0]["effect"]
                placement = features.projected(metas[effect].selectors, incumbent | child["moved"])
                child.update(effect=effect, placement=placement, operator="evolution",
                             generation=generation, variation=operator, members=len(genes),
                             sources=sorted({p["source"] for p in members if "source" in p}))
                children[genes] = child
                break
        if not children:
            break
        batch = list(children.values())
        screen(batch)
        evaluated.extend(batch)
        for genes, child in children.items():
            if child["eligible"] and not child["missing"]:
                scores[genes] = child
    return evaluated
