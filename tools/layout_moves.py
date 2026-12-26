# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Fixed-extent, address-free moves for the measured departure layout."""

from collections import defaultdict
from dataclasses import dataclass
from itertools import chain
import random

import hot_layout as hl
import layout_reference as lref


@dataclass(frozen=True)
class _Slot:
    zone: str
    before: tuple
    start: int
    end: int

    def fit(self, ref, entries):
        spare = self.end - hl.planned_end(ref.program, entries, ref.alignments, self.start)
        if spare >= 0:
            return entries + ((spare,) if spare else ())
        return None


def _slots(ref, zones):
    """Yield each hot or warm run of up to six entries that starts at a section, with its span."""
    at = ref.start
    for zone in ("hot", "warm"):
        order = zones[zone]
        for i, key in enumerate(order):
            if not isinstance(key, int):
                end = at
                for j in range(i, min(len(order), i + 6)):
                    end = hl.planned_end(ref.program, order[j:j + 1], ref.alignments, end)
                    yield _Slot(zone, tuple(order[i:j + 1]), at, end)
            at = hl.planned_end(ref.program, [key], ref.alignments, at)


def _edits(ref, zones, targets):
    by_size = defaultdict(list)
    local = defaultdict(list)
    for slot in _slots(ref, zones):
        if len(slot.before) <= 3:
            by_size[slot.end - slot.start].append(slot)
        for key in slot.before:
            if key in targets:
                local[key].append(slot)
    for key in targets:
        for slot in local[key]:
            entries = slot.before
            if len(entries) == 1:
                for other in by_size[slot.end - slot.start]:
                    if key in other.before:
                        continue
                    if slot.zone != other.zone and (key in ref.gated or not ref.gated.isdisjoint(other.before)):
                        continue
                    a = slot.fit(ref, other.before)
                    b = other.fit(ref, entries)
                    if a and b:
                        yield ((slot, a), (other, b))
                continue
            # Redistribute existing slack. No growth or downstream shift.
            clean = tuple(k for k in entries if not isinstance(k, int))
            fit = slot.fit(ref, clean)
            if fit and isinstance(fit[-1], int):
                slack = fit[-1]
                for pad in {min(hl.CACHE_LINE_BYTES, slack), slack}:
                    after = slot.fit(ref, (pad,) + clean)
                    if after:
                        yield ((slot, after),)
            for shift in (1, -1) if len(clean) > 2 else (1,):
                after = slot.fit(ref, clean[shift:] + clean[:shift])
                if after:
                    yield ((slot, after),)


def _adjacent(ref, zones, reads):
    """Move a frequent successor into a compatible slot following the source."""
    slots = defaultdict(list)
    for slot in _slots(ref, zones):
        slots[slot.before[0]].append(slot)
    following = {a: b for zone in ("hot", "warm")
                 for a, b in zip(zones[zone], zones[zone][1:])}
    for (source, dest), cost in reads.pairs.most_common(64):
        if not cost or source not in ref.key_by_selector or dest not in ref.key_by_selector:
            continue
        key = ref.key_by_selector[dest]
        first = following.get(ref.key_by_selector[source])
        if first is None or first == key:
            continue
        for left in slots[first]:
            for right in slots[key]:
                if not (left.end <= right.start or right.end <= left.start):
                    continue
                if ref.key_by_selector[source] in right.before:
                    continue
                if left.zone != right.zone and not ref.gated.isdisjoint(left.before + right.before):
                    continue
                new_left = left.fit(ref, right.before)
                new_right = right.fit(ref, left.before)
                if new_left and new_right:
                    yield ((left, new_left), (right, new_right))


def moved_spans(ref, placement, addresses):
    """Return the new span of each section whose address in `addresses` differs from `placement`."""
    return {name: (at, ref.program.by_key[key].size) for key, at in addresses
            if placement[name := ref.selector_by_key[key]][0] != at}


def _changes(ref, placement, edits):
    return moved_spans(ref, placement, chain.from_iterable(
        hl.placed(ref.program, after, ref.alignments, slot.start) for slot, after in edits))


def affected_effects(users, moved):
    """Return the sorted effects that execute any of the `moved` sections."""
    return sorted(set().union(*(users.get(s, ()) for s in moved)))


def _record(ref, edits):
    def labels(entries):
        return [e if isinstance(e, int) else ref.label_by_key[e] for e in entries]

    keys = {ref.label_by_key[k]: k for slot, _ in edits for k in slot.before if not isinstance(k, int)}
    return dict(
        inputs={label: ref.input_record(k) for label, k in keys.items()},
        gates={label: sorted(n for n, group in ref.gated_by_effect.items() if k in group)
               for label, k in keys.items()},
        slots=[dict(zone=slot.zone, before=labels(slot.before), after=labels(after))
               for slot, after in edits],
    )


class PlacementMismatch(ValueError):
    """A recipe that does not resolve to the expected section addresses."""


def require_departure(recipe):
    """Raise unless `recipe` is a Schema 1 departure recipe."""
    if recipe.get("schema") != 1 or not recipe.get("departure"):
        raise ValueError("expected a Schema 1 departure recipe")


def with_intervals(ref, recipe, intervals, expected):
    """Append departure `intervals` and return the new recipe with its resolved plan.

    Raises `PlacementMismatch` unless every section of `ref` lands on its `expected` span.
    """
    phase = recipe["departure"]
    candidate = {**recipe, "departure": {
        **phase, "intervals": [*phase.get("intervals", ()), *intervals]}}
    plan = lref.check_incumbent_recipe(ref, candidate).resolved
    if plan is None or not ref.reproduces(plan, expected):
        raise PlacementMismatch("recipe does not reproduce the expected placement")
    return candidate, plan


def _base(ref, recipe, resolved):
    require_departure(recipe)
    if resolved is None:
        resolved = lref.check_incumbent_recipe(ref, recipe).resolved
    if resolved is None or resolved.recipe != recipe:
        raise ValueError("incompatible departure recipe")
    return resolved


def unpinned(recipe):
    # A placement stamp is only valid for its exact linked addresses.
    return {k: v for k, v in recipe.items() if k != "placement_sha256"}


def propose(ref, recipe, placement, users, effect, limit, seed, *, resolved=None, max_effects=None, reads=None):
    """Yield distinct traced changes, balancing private and multi-effect moves."""
    if type(limit) is not int or limit <= 0:
        raise ValueError("positive relocation budget required")
    if max_effects is not None and (type(max_effects) is not int or max_effects <= 0):
        raise ValueError("positive effect limit required")
    base = _base(ref, recipe, resolved)
    if not ref.reproduces(base, placement):
        raise ValueError("recipe does not reproduce the measured inputs")
    rng = random.Random(seed)
    targets = [k for k, s in ref.selector_by_key.items() if effect in users.get(s, ())]
    rng.shuffle(targets)
    targets.sort(key=lambda k: len(users[ref.selector_by_key[k]]))
    buckets = defaultdict(list)
    seen = set()
    choices = _edits(ref, base.zones, dict.fromkeys(targets))
    if reads is not None:
        choices = chain(_adjacent(ref, base.zones, reads), choices)
    for edits in choices:
        moved = _changes(ref, placement, edits)
        active = [s for s in moved if effect in users.get(s, ())]
        signature = frozenset((s, moved[s][0]) for s in active)
        if not signature or signature in seen:
            continue
        if reads is None and not any((at - placement[s][0]) % hl.CACHE_WAY_BYTES for s, at in signature):
            continue
        effects = affected_effects(users, moved)
        if max_effects is not None and len(effects) > max_effects:
            continue
        saving = 0
        if reads is not None:
            saving = reads.saved(moved)
            if saving <= 0:
                continue
            operator = "prefetch"
        elif len({slot.zone for slot, _ in edits}) > 1:
            operator = "cross-zone"
        elif any(isinstance(e, int) for slot, after in edits for e in slot.before + after):
            operator = "padding"
        elif len(effects) == 1:
            operator = "private"
        elif any(len(users[s]) > 1 for s in active):
            operator = "shared"
        else:
            operator = "joint"
        seen.add(signature)
        buckets[operator].append((edits, moved, effects, saving))
    for bucket in buckets.values():
        rng.shuffle(bucket)
        if reads is not None:
            bucket.sort(key=lambda row: (row[3], -len(row[2])))
        else:
            bucket.sort(key=lambda row: len(row[2]), reverse=True)
    phase = recipe["departure"]
    while any(buckets.values()):
        for operator in ("prefetch", "private", "cross-zone", "padding", "shared", "joint"):
            while buckets[operator]:
                edits, moved, effects, saving = buckets[operator].pop()
                keys = {ref.key_by_selector[s] for s in moved}
                gates = {n: g for n, g in ref.gated_by_effect.items() if not g.isdisjoint(keys)}
                if not lref.gates_hold(ref, gates, placement, moved):
                    continue
                moves = [*phase.get("relocations", ()), _record(ref, edits)]
                candidate = dict(unpinned(recipe), departure=dict(phase, relocations=moves))
                trial = dict(recipe=candidate, moved=moved, effects=effects, operator=operator)
                if reads is not None:
                    trial["prefetch_priority_cycles"] = saving
                yield trial
                limit -= 1
                if not limit:
                    return
                break


def compose(ref, recipe, proposals, resolved=None):
    """Combine disjoint siblings and reject interactions that change the predicted map."""
    base = _base(ref, recipe, resolved)
    phase = recipe["departure"]
    intervals, moves, moved, effects = [], [], {}, set()
    for row in proposals:
        delta = row["moved"]
        if not delta or moved.keys() & delta.keys():
            raise ValueError("empty or overlapping relocation")
        moved.update({s: tuple(span) for s, span in delta.items()})
        effects.update(row["effects"] if "effects" in row else [row["effect"]])
        if not isinstance(row.get("recipe"), dict):
            if not row.get("intervals"):
                raise ValueError("a relocation recipe or private intervals are required")
            intervals.extend(row["intervals"])
            continue
        child = row["recipe"]
        departure = child["departure"]
        if dict(unpinned(child), departure=phase) != unpinned(recipe):
            raise ValueError("different relocation parent")
        policy = dict(departure)
        for key, added in (("intervals", intervals), ("relocations", moves)):
            prefix = phase.get(key, [])
            entries = policy.get(key, [])
            if entries[:len(prefix)] != prefix:
                raise ValueError("different relocation prefix")
            added.extend(entries[len(prefix):])
            if key in phase:
                policy[key] = prefix
            else:
                policy.pop(key, None)
        if policy != phase:
            raise ValueError("different departure parent")
    if not moved:
        raise ValueError("no relocations to combine")
    combined = dict(phase)
    if intervals:
        combined["intervals"] = [*phase.get("intervals", ()), *intervals]
    if moves:
        combined["relocations"] = [*phase.get("relocations", ()), *moves]
    candidate = dict(unpinned(recipe), departure=combined)
    try:
        if intervals:
            # Legacy intervals execute before steady block expansion. Only
            # full planning can reproduce their interaction with later slots.
            plan = lref.check_incumbent_recipe(ref, candidate).resolved
            if plan is None:
                raise ValueError("incompatible render intervals")
            placement = plan.placement
        else:
            hot, warm = hl.phase_relocations(
                ref.program, ref.owners, ref.gated_by_effect, base.zones["hot"],
                base.zones["warm"], ref.alignments, ref.start, moves, indexed=ref.relocation_index)
            placement, _ = lref.compute_zones_placement(
                ref.program, dict(hot=hot, warm=warm), ref.alignments, ref.start,
                selector_by_key=ref.selector_by_key)
    except (hl.RecipeDrift, hl.LayoutError) as exc:
        raise ValueError(f"incompatible relocations: {exc}") from exc
    changes = {s: span for s, span in placement.items() if span != base.placement[s]}
    if changes != moved:
        raise ValueError("composed placement differs from proposed changes")
    return dict(recipe=candidate, moved=moved, effects=sorted(effects), operator="joint")
