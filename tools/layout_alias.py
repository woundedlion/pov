# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Look for hot flash addresses that alternate at the same low 15 bits.

This is an empirical placement signal. A tag switch is neither an observed
cache miss nor a fixed number of stalled cycles. Keep it separate from the
two-way demand replay and the hardware qualification limits.
"""

from collections import Counter, defaultdict
from dataclasses import dataclass

import hot_layout as hl
import layout_compact as compact
import layout_model as lm
import layout_native
import layout_records as lr
import layout_reference as lref
import layout_replay as replay
from layout_workload import workload_anchor_for_window

# Bound the added search work to recurring conflicts on the busiest paths.
MIN_SWITCHES = lm.MIN_ALIAS_SWITCHES


@dataclass(frozen=True)
class Exchange:
    """One hot section and a contiguous, equally sized block absent from the traces."""

    source: int
    zone: str
    start: int
    count: int
    address: int

    def apply(self, recipe):
        zones = {zone: entries.copy() for zone, entries in recipe["zones"].items()}
        hot = zones["hot"]
        dest = zones[self.zone]
        section = hot[self.source]
        block = dest[self.start:self.start + self.count]
        dest[self.start:self.start + self.count] = [section]
        index = self.source
        if dest is hot and self.start < index:
            index -= self.count - 1
        hot[index:index + 1] = block
        return {**recipe, "zones": zones}


def exchanges(ref, plan, source, protected):
    """Preserve all other addresses, including padding and intermediate membership."""
    target = plan.zones["hot"][source]
    addr, size = plan.placement[ref.selector_by_key[target]]
    for zone, entries in plan.zones.items():
        if zone == "cold" and (target in ref.probe_inter or not target[1].startswith(".text.unlikely")):
            continue
        for start, key in enumerate(entries):
            if isinstance(key, int) or key in protected:
                continue
            base = plan.placement[ref.selector_by_key[key]][0]
            if base % ref.alignments[target]:
                continue
            end = 0
            for count, item in enumerate(entries[start:start + 16], 1):
                if isinstance(item, int) or item in protected or (zone == "cold" and item in ref.probe_inter):
                    break
                current, length = plan.placement[ref.selector_by_key[item]]
                if current != base + end or (addr + end) % ref.alignments[item]:
                    break
                end += length
                if end == size:
                    yield Exchange(source, zone, start, count, base)
                if end >= size:
                    break


def _hot_lines(runs, selectors):
    """Reuse run frequencies when screening multiple displacements of one section."""
    spans = Counter()
    for sid, offset, length, repeat in lm.RUN.iter_unpack(runs):
        spans[selectors[sid], offset, length] += repeat
    for (name, offset, length), visits in spans.items():
        if not lr.is_itcm(name):
            yield name, offset, length, visits


def _overlap(spans, address, traffic):
    """Estimate how far `spans` placed from `address` contend with the visits in each alias slot."""
    hits = Counter()
    for offset, length, visits in spans:
        for line in hl.lines_of(address + offset, length):
            hits[line] += visits
    return sum(min(count, traffic[line % lm.ALIAS_LINES]) for line, count in hits.items())


def _split_traffic(spans, layout, owners):
    """Group the accesses of `owners` by section and count the other visits in each alias slot."""
    local = defaultdict(list)
    traffic = Counter()
    for owner, offset, length, visits in spans:
        if owner in owners:
            local[owner].append((offset, length, visits))
        else:
            for line in hl.lines_of(layout[owner][0] + offset, length):
                traffic[line % lm.ALIAS_LINES] += visits
    return local, traffic


def _destinations(ref, plan, name, protected, spans, layout, runs, names, policy, *, other_runs=()):
    """Rank exchanges by peak demand, breaking ties by the worst refill increase in other frames."""
    key = ref.key_by_selector[name]
    source = plan.zones["hot"].index(key)
    local, traffic = _split_traffic(spans, layout, (name,))

    def rank(move):
        return (move.count != 1 or move.zone == "cold", _overlap(local[name], move.address, traffic),
                move.count, move.zone == "cold")

    moves = sorted(exchanges(ref, plan, source, protected), key=rank)
    if len(moves) < 2:
        return moves
    moves = moves[:64 if layout_native.enabled() else 4]
    placements = [layout | {name: (move.address, layout[name][1])} for move in moves]
    counts = replay.fetch_footprint_counts(runs, names, placements, policy=policy, extra_bytes=0)
    peak = [sum(c) for c in counts]
    kept = sorted(range(len(moves)), key=lambda i: peak[i])[:4]
    if len({peak[i] for i in kept}) == len(kept):
        return [moves[i] for i in kept]

    layouts = [layout, *(placements[i] for i in kept)]
    worst = dict.fromkeys(kept, 0)
    for other in other_runs:
        baseline, *trials = replay.fetch_footprint_counts(other, names, layouts, policy=policy, extra_bytes=0)
        for i, trial in zip(kept, trials, strict=True):
            worst[i] = max(worst[i], sum(trial) - sum(baseline))
    return [moves[i] for i in sorted(kept, key=lambda i: (peak[i], worst[i]))]


def _other_runs(meta, peak, expired):
    """Stream the remaining windows of the same trace while the budget permits."""
    for window in meta.windows:
        if expired():
            return
        if window != peak:
            yield compact.load_compact_window_runs(meta, window)


def _sources(ref, plan, pairs, shared, workload):
    """Return the movable sections of the dominant pair.

    When both are pinned, consider the busiest movable contributor for a workload
    at or above the qualification limit.
    """
    pair, count = max(pairs.items(), key=lambda item: item[1])
    if count < MIN_SWITCHES:
        return []

    def private(name):
        key = ref.key_by_selector.get(name)
        if (name not in shared and key in plan.zones["hot"] and key not in ref.gated
                and ref.owners.get(key) == {workload.effect}):
            return key
        return None

    direct = [key for name in pair if (key := private(name)) is not None]
    if direct or workload.anchor_peak_us < lm.QUALIFICATION_LIMIT_US:
        return sorted(direct, key=lambda key: -ref.program.by_key[key].size)
    totals = Counter()
    for names, switches in pairs.items():
        for name in names:
            key = private(name)
            if key is not None:
                totals[key] += switches
    return [key for key, _ in totals.most_common(1)]


def _pivot_orders(ref, plan, pivot, effect, shared):
    """Partition a private hot run around a gated input, preserving order on each side."""
    hot = plan.zones["hot"]
    at = hot.index(pivot)

    def private(key):
        return ref.owners.get(key) == {effect} and ref.selector_by_key[key] not in shared

    if not private(pivot):
        return
    left, end = at, at + 1
    while end - left < 10:
        if left and private(hot[left - 1]):
            left -= 1
        elif end < len(hot) and private(hot[end]):
            end += 1
        else:
            break
    keys = hot[left:end]
    base = plan.placement[ref.selector_by_key[keys[0]]][0]
    limit = sum(plan.placement[ref.selector_by_key[keys[-1]]])
    others = [k for k in keys if k != pivot]
    for mask in range(1 << len(others)):
        before, after = [], []
        for i, key in enumerate(others):
            (before if mask & (1 << i) else after).append(key)
        order = before + [pivot] + after
        if order == keys:
            continue
        positions = {ref.selector_by_key[key]: (address, ref.program.by_key[key].size)
                     for key, address in hl.placed(ref.program, order, ref.alignments, base)}
        if sum(positions[ref.selector_by_key[order[-1]]]) == limit:
            yield left, order, positions


def _gated_moves(ref, plan, pivot, wl, shared, runs, names, layout, spans, policy, expired):
    """Screen private orders by overlap, then stress demand and two trailing fetch lengths."""
    local = {}
    costs = {}
    options = []
    for left, order, positions in _pivot_orders(ref, plan, pivot, wl.effect, shared):
        if expired():
            return
        if not local:
            local, traffic = _split_traffic(spans, layout, positions)
        risk = 0
        for owner, accesses in local.items():
            addr = positions[owner][0]
            if (owner, addr) not in costs:
                costs[owner, addr] = _overlap(accesses, addr, traffic)
            risk += costs[owner, addr]
        options.append((risk, left, order, positions))

    options.sort(key=lambda item: item[0])
    options = options[:32 if layout_native.enabled() else 2]
    if not options:
        return
    layouts = [layout] + [layout | pos for _, _, _, pos in options]
    for extra in (0, *lm.FETCH_EXTENSIONS):
        if expired():
            return
        counts = replay.fetch_footprint_counts(runs, names, layouts, policy=policy, extra_bytes=extra)
        keep = [i for i in range(1, len(counts)) if sum(counts[i]) <= sum(counts[0])]
        if not keep:
            return
        options = [options[i - 1] for i in keep]
        layouts = [layout] + [layouts[i] for i in keep]

    candidates = []
    for _, left, order, positions in options:
        if expired():
            return
        zones = dict(plan.recipe["zones"])
        hot = zones["hot"].copy()
        original = plan.zones["hot"][left:left + len(order)]
        labels = dict(zip(original, hot[left:left + len(order)], strict=True))
        hot[left:left + len(order)] = [labels[key] for key in order]
        try:
            candidate = lref.resolve_recipe_against_reference(
                ref, {**plan.recipe, "zones": {**zones, "hot": hot}},
            )
        except (hl.LayoutError, hl.RecipeDrift):
            continue
        if any(candidate.placement.get(s) != positions.get(s, span) for s, span in plan.placement.items()):
            continue
        updated = lm.alias_switches(runs, names, replay.trace_placement(names, candidate.placement))
        candidates.append((sum(updated.values()), candidate))
    yield from sorted(candidates, key=lambda item: item[0])[:2]


def repair(ref, incumbent, traces, workloads, executed, expired, evaluate, *,
           policy="round_robin", allow_gated=False):
    """Repair the measured image in place without rounding every active address.

    Workloads whose anchor peak is unknown or below `lm.TARGET_PEAK_US` are skipped.
    Private ungated sections trade places with untraced filler. allow_gated
    also permits reordering private gated sections of a workload whose anchor
    peak is at or above the qualification limit.
    Each proposal must still survive the full replay and all control checks.
    """
    protected = ref.gated | {ref.key_by_selector[s] for s in executed if s in ref.key_by_selector}
    tracked = executed & ref.key_by_selector.keys()
    plan = incumbent
    for wid in sorted(traces, key=lambda w: (-(workloads[w].anchor_peak_us or 0), w)):
        wl = workloads[wid]
        if expired():
            return
        if (wl.anchor_peak_us or 0) < lm.TARGET_PEAK_US:
            continue
        shared = {s for other, trace in traces.items() if workloads[other].effect != wl.effect
                  for s in trace.selectors}
        meta = traces[wid]
        for window in meta.windows:
            if workload_anchor_for_window(wl, window) != wl.anchor_peak_us:
                continue
            runs = compact.load_compact_window_runs(meta, window)
            names = meta.selectors
            layout = replay.trace_placement(names, plan.placement)
            pairs = lm.alias_switches(runs, names, layout)
            spans = list(_hot_lines(runs, names))
            # Recompute after each accepted move. Prioritize the dominant pair.
            for _ in range(2):
                if not pairs:
                    break
                if expired():
                    return
                for key in _sources(ref, plan, pairs, shared, wl):
                    name = ref.selector_by_key[key]
                    moves = _destinations(ref, plan, name, protected, spans, layout, runs, names, policy,
                                          other_runs=_other_runs(meta, window, expired))
                    best = None
                    before = sum(pairs.values())
                    for move in moves:
                        if expired():
                            return
                        try:
                            alternative = lref.resolve_recipe_against_reference(ref, move.apply(plan.recipe))
                        except (hl.RecipeDrift, hl.LayoutError):
                            continue
                        if alternative.placement[name][0] != move.address:
                            continue
                        if any(plan.placement[s] != alternative.placement[s]
                               for s in tracked if s != name):
                            continue
                        changed = layout | {name: alternative.placement[name]}
                        updated = lm.alias_switches(runs, names, changed)
                        after = sum(updated.values())
                        if after >= before:
                            continue
                        if evaluate(alternative, parent_plan=plan, workload=wid, frame=window.frame, selector=name,
                                    switches_before=before, switches_after=after):
                            if best is None or after < best[0]:
                                best = after, alternative, updated, changed
                    if best is not None:
                        _, plan, pairs, layout = best
                        break
                else:
                    break
            if (not allow_gated or wl.anchor_peak_us < lm.QUALIFICATION_LIMIT_US
                    or not pairs or max(pairs.values()) < MIN_SWITCHES):
                continue
            pair = max(pairs, key=pairs.get)
            before = sum(pairs.values())
            accepted = False
            for name in pair:
                key = ref.key_by_selector.get(name)
                if key not in ref.gated or key not in plan.zones["hot"]:
                    continue
                for after, candidate in _gated_moves(
                    ref, plan, key, wl, shared, runs, names, layout, spans, policy, expired,
                ):
                    if expired():
                        return
                    if after >= before:
                        break
                    if evaluate(candidate, parent_plan=plan, workload=wid, frame=window.frame, selector=name,
                                switches_before=before, switches_after=after, gated=True):
                        plan = candidate
                        accepted = True
                        break
                if accepted:
                    break
