# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Schema 1 interval recipes and the neighbor moves between them."""

from __future__ import annotations

from collections.abc import Iterator, Mapping, Sequence
from dataclasses import dataclass
import random
from typing import TYPE_CHECKING, Any

import hot_layout as hl

if TYPE_CHECKING:
    from layout_search import ReferenceState

ZONE_NAMES = ("hot", "warm", "cold")
ZONE_RANK = {"hot": 0, "warm": 1, "cold": 2}
SectionKey = tuple[hl.Origin, str]
ZoneEntry = SectionKey | int


@dataclass(frozen=True)
class MovableSpan:
    """Contiguous non-gated span within one reference zone."""

    zone: str
    start_index: int
    end_index: int
    keys: tuple[SectionKey, ...]


def cache_directed_chain_order(
    items: Sequence[Any],
    sizes: Mapping[Any, int],
    edge_weights: Mapping[tuple[Any, Any], float],
    *,
    forward_distance_scale: float = 1024.0,
) -> list[Any]:
    """Greedy ExtTSP chain-merging order maximizing short forward call/fallthrough density."""
    unique_items = list(items)
    if len(unique_items) <= 1 or not edge_weights:
        return unique_items
    item_set = set(unique_items)
    relevant_edges = [
        (src, dst, float(w))
        for (src, dst), w in edge_weights.items()
        if src in item_set and dst in item_set and src != dst and float(w) > 0
    ]
    if not relevant_edges:
        return unique_items

    chains: list[list[Any]] = [[item] for item in unique_items]

    def chain_score(seq: Sequence[Any]) -> float:
        offsets: dict[Any, int] = {}
        cursor = 0
        for item in seq:
            offsets[item] = cursor
            cursor += max(1, int(sizes[item]))
        total = 0.0
        for src, dst, weight in relevant_edges:
            if src not in offsets or dst not in offsets:
                continue
            src_end = offsets[src] + max(1, int(sizes[src]))
            dst_start = offsets[dst]
            if dst_start >= src_end:
                dist = dst_start - src_end
                total += weight * max(0.0, 1.0 - dist / forward_distance_scale)
            else:
                dist = src_end - dst_start
                total += 0.5 * weight * max(0.0, 1.0 - dist / forward_distance_scale)
        return total

    while len(chains) > 1:
        best_gain = 0.0
        best_pair: tuple[int, int] | None = None
        base_scores = [chain_score(c) for c in chains]
        for i in range(len(chains)):
            for j in range(len(chains)):
                if i == j:
                    continue
                gain = chain_score(chains[i] + chains[j]) - (base_scores[i] + base_scores[j])
                if gain > best_gain + 1e-12:
                    best_gain = gain
                    best_pair = (i, j)
        if best_pair is None:
            break
        i, j = best_pair
        merged = chains[i] + chains[j]
        next_chains = [c for idx, c in enumerate(chains) if idx not in (i, j)]
        next_chains.append(merged)
        chains = next_chains

    result: list[Any] = []
    for chain in chains:
        result.extend(chain)
    return result


def _zone_cursor_at(ref_state: ReferenceState, zone: str, index: int) -> int:
    if zone == "cold":
        return 0
    base = ref_state.start
    if zone == "warm":
        base = hl.planned_end(ref_state.program, ref_state.zones["hot"], ref_state.alignments, base)
    return hl.planned_end(
        ref_state.program,
        ref_state.zones[zone][:index],
        ref_state.alignments,
        base,
    )


def _interval_fits(
    ref_state: ReferenceState,
    zone: str,
    start_index: int,
    old_keys: Sequence[SectionKey],
    new_keys: Sequence[SectionKey],
    anchor: str,
    *,
    allow_gated: bool = False,
) -> bool:
    def end_at(entries: Sequence[ZoneEntry], at: int) -> int:
        return hl.planned_end(ref_state.program, list(entries), ref_state.alignments, at)

    if not old_keys or not new_keys:
        return False
    if not allow_gated and (
        any(k in ref_state.gated for k in old_keys) or any(k in ref_state.gated for k in new_keys)
    ):
        return False
    if zone == "cold":
        if anchor != "previous_end":
            return False
        period = max(ref_state.alignments[k] for k in (*old_keys, *new_keys))
        return all(end_at(old_keys, at) == end_at(new_keys, at) for at in range(period))

    at = _zone_cursor_at(ref_state, zone, start_index)
    trial: list[ZoneEntry] = list(new_keys)
    if anchor == "first_input":
        gap = hl.align_up(at, ref_state.alignments[old_keys[0]]) - at
        if gap:
            trial.insert(0, gap)
    elif anchor != "previous_end":
        return False
    return end_at(old_keys, at) == end_at(trial, at)


def find_valid_anchor(
    ref_state: ReferenceState,
    zone: str,
    start_index: int,
    old_keys: Sequence[SectionKey],
    new_keys: Sequence[SectionKey],
    *,
    allow_gated: bool = False,
) -> str | None:
    """Return `'previous_end'` or `'first_input'` when `new_keys` preserves the interval end."""
    anchors = ("previous_end",) if zone == "cold" else ("previous_end", "first_input")
    for anchor in anchors:
        if _interval_fits(
            ref_state, zone, start_index, old_keys, new_keys, anchor, allow_gated=allow_gated
        ):
            return anchor
    return None


def find_aligned_hole_fill(
    pool_keys: Sequence[SectionKey],
    sizes: Mapping[SectionKey, int],
    alignments: Mapping[SectionKey, int],
    start_cursor: int,
    target_end: int,
    *,
    require_all: bool = False,
    complement_check: tuple[int, int] | None = None,
    max_states: int = 4096,
) -> tuple[SectionKey, ...] | None:
    """Find an ordered subset (or full permutation) of `pool_keys` ending at `target_end`."""
    keys = list(pool_keys)
    n = len(keys)
    if n == 0 or target_end <= start_cursor:
        return None

    def sim_end(seq: Sequence[SectionKey], at: int) -> int:
        cur = at
        for k in seq:
            cur = hl.align_up(cur, alignments[k]) + sizes[k]
        return cur

    if require_all:
        total_raw = sum(sizes[k] for k in keys)
        if start_cursor + total_raw > target_end:
            return None
        for candidate_order in (
            keys,
            sorted(keys, key=lambda k: (-alignments[k], -sizes[k])),
            list(reversed(keys)),
        ):
            if sim_end(candidate_order, start_cursor) == target_end:
                return tuple(candidate_order)
        if n > 10:
            return None

    full_mask = (1 << n) - 1
    raw_sizes = [sizes[k] for k in keys]
    raw_aligns = [alignments[k] for k in keys]
    total_all = sum(raw_sizes)
    visited: set[tuple[int, int]] = set()
    states = 0

    def dfs(used_mask: int, cursor: int, rem_sum: int) -> list[int] | None:
        nonlocal states
        if cursor == target_end and (not require_all or used_mask == full_mask):
            if used_mask == 0:
                return None
            if complement_check is not None:
                comp_start, comp_end = complement_check
                comp_keys = [keys[idx] for idx in range(n) if not ((used_mask >> idx) & 1)]
                if not comp_keys:
                    return None
                comp_fit = find_aligned_hole_fill(
                    comp_keys,
                    sizes,
                    alignments,
                    comp_start,
                    comp_end,
                    require_all=True,
                    max_states=max_states // 2,
                )
                if comp_fit is None:
                    return None
            return []

        if cursor >= target_end or states >= max_states:
            return None
        if require_all and cursor + rem_sum > target_end:
            return None
        state_key = (used_mask, cursor)
        if state_key in visited:
            return None
        visited.add(state_key)
        states += 1

        for idx in range(n):
            if (used_mask >> idx) & 1:
                continue
            nxt = hl.align_up(cursor, raw_aligns[idx]) + raw_sizes[idx]
            if nxt > target_end:
                continue
            tail = dfs(used_mask | (1 << idx), nxt, rem_sum - raw_sizes[idx])
            if tail is not None:
                return [idx, *tail]
        return None

    chosen = dfs(0, start_cursor, total_all)
    if chosen is None:
        return None
    return tuple(keys[idx] for idx in chosen)


IntervalSlot = tuple[str, int, int]
ActiveIntervals = dict[IntervalSlot, tuple[tuple[SectionKey, ...], str]]


def build_recipe_from_intervals(
    ref_state: ReferenceState,
    active: ActiveIntervals,
) -> dict[str, Any]:
    """Assemble a canonical Schema 1 recipe from disjoint interval replacements."""
    non_identity: list[tuple[IntervalSlot, tuple[SectionKey, ...], tuple[SectionKey, ...], str]] = []
    for (zone, start_idx, end_idx), (after_keys, anchor) in active.items():
        old_keys = tuple(
            entry  # type: ignore[misc]
            for entry in ref_state.zones[zone][start_idx:end_idx]
        )
        if old_keys == after_keys and anchor == "previous_end":
            continue
        non_identity.append(((zone, start_idx, end_idx), old_keys, after_keys, anchor))

    if not non_identity:
        return {"schema": 1, "inputs": {}, "intervals": []}

    non_identity.sort(key=lambda item: (ZONE_RANK[item[0][0]], item[0][1]))
    touched_keys: list[SectionKey] = []
    seen_keys: set[SectionKey] = set()
    for _, old_keys, after_keys, _ in non_identity:
        for key in (*old_keys, *after_keys):
            if key not in seen_keys:
                seen_keys.add(key)
                touched_keys.append(key)

    inputs_table: dict[str, list[Any]] = {}
    for key in touched_keys:
        label = ref_state.label_by_key[key]
        inputs_table[label] = [
            ref_state.digest_by_key[key],
            int(ref_state.program.by_key[key].size),
            int(ref_state.alignments[key]),
            sorted(ref_state.owners.get(key, ())),
        ]

    intervals_list: list[dict[str, Any]] = []
    for (zone, _, _), old_keys, after_keys, anchor in non_identity:
        intervals_list.append({
            "zone": zone,
            "anchor": anchor,
            "before": [ref_state.label_by_key[k] for k in old_keys],
            "after": [ref_state.label_by_key[k] for k in after_keys],
        })

    uses_gated = any(
        k in ref_state.gated
        for (zone, s_idx, e_idx), (after_k, _) in active.items()
        for k in (*ref_state.zones[zone][s_idx:e_idx], *after_k)
        if not isinstance(k, int)
    )
    recipe_out: dict[str, Any] = {
        "schema": 1,
        "inputs": inputs_table,
        "intervals": intervals_list,
    }
    if uses_gated:
        recipe_out["allow_gated"] = True
    return recipe_out


def active_intervals_from_recipe(
    ref_state: ReferenceState,
    recipe: Mapping[str, Any],
) -> ActiveIntervals | None:
    """Reconstruct `ActiveIntervals` from a valid Schema 1 `recipe` for warm-starting search."""
    intervals = recipe.get("intervals")
    if not intervals:
        return {}
    try:
        keys = hl.recipe_inputs(
            dict(recipe),
            ref_state.program,
            ref_state.alignments,
            ref_state.owners,
            ref_state.gated,
        )
    except (hl.RecipeDrift, hl.LayoutError, KeyError, TypeError, ValueError):
        return None
    active: ActiveIntervals = {}
    for group in intervals:
        zone = str(group["zone"])
        if zone not in ref_state.zones:
            return None
        try:
            old_keys = [keys[str(lbl)] for lbl in group["before"]]
            after_keys = tuple(keys[str(lbl)] for lbl in group["after"])
        except KeyError:
            return None
        if not old_keys:
            return None
        anchor = str(group["anchor"])
        z_entries = ref_state.zones[zone]
        try:
            start_idx = z_entries.index(old_keys[0])
        except ValueError:
            return None
        end_idx = start_idx + len(old_keys)
        if list(z_entries[start_idx:end_idx]) != old_keys:
            return None
        active[(zone, start_idx, end_idx)] = (after_keys, anchor)
    return active


def _extract_slot_keys(
    ref_state: ReferenceState,
    active: ActiveIntervals,
    slot: IntervalSlot,
    *,
    allow_gated: bool = False,
) -> tuple[SectionKey, ...] | None:
    """Return current keys in `slot`, or `None` if `slot` partially crosses an active interval."""
    zone, s_idx, e_idx = slot
    entries = ref_state.zones[zone][s_idx:e_idx]
    if not entries or any(
        isinstance(e, int) or (not allow_gated and e in ref_state.gated) for e in entries
    ):
        return None
    if slot in active:
        return active[slot][0]
    for (a_zone, a_start, a_end), _ in active.items():
        if a_zone != zone:
            continue
        if not (e_idx <= a_start or s_idx >= a_end):
            return None
    return tuple(entries)  # type: ignore[arg-type]


def _slots_overlap(a: IntervalSlot, b: IntervalSlot) -> bool:
    """Return whether two half-open slots share an entry of one zone."""
    return a[0] == b[0] and a[1] < b[2] and b[1] < a[2]


@dataclass(frozen=True)
class _HoleTarget:
    """A single-section slot that a block of other sections may fill."""

    slot: IntervalSlot
    key: SectionKey
    size: int
    starts: tuple[tuple[str, int], ...]  # Each anchor with its start address.
    end: int


class _MoveProposals:
    """Collects distinct neighbors of an interval plan up to a cap."""

    def __init__(
        self, ref_state: ReferenceState, active: ActiveIntervals, cap: int, *, allow_gated: bool,
    ) -> None:
        self.ref_state = ref_state
        self.active = active
        self.cap = cap
        self.allow_gated = allow_gated
        self.sizes = {k: int(ref_state.program.by_key[k].size) for k in ref_state.selector_by_key}
        self.proposals: list[ActiveIntervals] = []
        self._seen: set[tuple[Any, ...]] = set()

    def full(self) -> bool:
        return len(self.proposals) >= self.cap

    def current_keys(self, slot: IntervalSlot) -> tuple[SectionKey, ...] | None:
        return _extract_slot_keys(self.ref_state, self.active, slot, allow_gated=self.allow_gated)

    def reference_keys(self, slot: IntervalSlot) -> tuple[SectionKey, ...]:
        return tuple(self.ref_state.zones[slot[0]][slot[1] : slot[2]])  # type: ignore[misc]

    def anchor(self, slot: IntervalSlot, keys: tuple[SectionKey, ...]) -> str | None:
        """Return an anchor at which `keys` fit in `slot`."""
        return find_valid_anchor(
            self.ref_state, slot[0], slot[1], self.reference_keys(slot), keys, allow_gated=self.allow_gated
        )

    def fits(self, target: _HoleTarget, keys: tuple[SectionKey, ...], anchor: str) -> bool:
        return _interval_fits(
            self.ref_state, target.slot[0], target.slot[1], self.reference_keys(target.slot), keys, anchor,
            allow_gated=self.allow_gated,
        )

    def record(self, changes: ActiveIntervals) -> bool:
        """Keep the plan with `changes` applied and return whether it is new."""
        cleaned: ActiveIntervals = {}
        for slot, (after_k, anchor) in {**self.active, **changes}.items():
            if self.reference_keys(slot) == after_k and anchor == "previous_end":
                continue
            cleaned[slot] = (after_k, anchor)
        sig = tuple(sorted(cleaned.items()))
        if sig in self._seen:
            return False
        self._seen.add(sig)
        self.proposals.append(cleaned)
        return True

    def hole_target(self, slot: IntervalSlot) -> _HoleTarget | None:
        """Describe `slot`, or return None unless it holds one section."""
        keys = self.current_keys(slot)
        if keys is None or len(keys) != 1:
            return None
        old = self.reference_keys(slot)
        aligns = self.ref_state.alignments
        at = _zone_cursor_at(self.ref_state, slot[0], slot[1])
        return _HoleTarget(
            slot, keys[0], self.sizes[keys[0]],
            (("previous_end", at), ("first_input", hl.align_up(at, aligns[old[0]]))),
            hl.planned_end(self.ref_state.program, old, aligns, at),
        )

    def donors(
        self, spans: Sequence[MovableSpan], targets: Sequence[_HoleTarget], max_block: int,
    ) -> Iterator[tuple[IntervalSlot, tuple[SectionKey, ...]]]:
        """Yield disjoint blocks of 2 to `max_block` sections about as large as `targets` together."""
        size = sum(target.size for target in targets)
        for span in spans:
            span_end = span.start_index + len(span.keys)
            taken = [target.slot for target in targets if target.slot[0] == span.zone]
            for start in range(span.start_index, span_end):
                last = min(span_end, start + max_block, *(s for _, s, e in taken if e > start))
                for end in range(start + 2, last + 1):
                    slot = (span.zone, start, end)
                    keys = self.current_keys(slot)
                    if keys is None:
                        break
                    block_size = sum(self.sizes[k] for k in keys)
                    if block_size > size + 32:
                        break
                    if block_size + 32 >= size:
                        yield slot, keys


def _movable_spans(ref_state: ReferenceState, *, allow_gated: bool) -> list[MovableSpan]:
    """Return the maximal runs of sections that intervals may move."""
    movable_spans: list[MovableSpan] = []
    for zone_name in ZONE_NAMES:
        entries = ref_state.zones[zone_name]
        run_start: int | None = None
        run_keys: list[SectionKey] = []
        for idx, entry in enumerate(entries):
            if not isinstance(entry, int) and (allow_gated or entry not in ref_state.gated):
                if run_start is None:
                    run_start = idx
                run_keys.append(entry)
            elif run_start is not None:
                movable_spans.append(MovableSpan(zone_name, run_start, idx, tuple(run_keys)))
                run_start = None
                run_keys = []
        if run_start is not None:
            movable_spans.append(MovableSpan(zone_name, run_start, len(entries), tuple(run_keys)))
    return movable_spans


def _propose_swaps(
    moves: _MoveProposals,
    spans: Sequence[MovableSpan],
    focus_keys: frozenset[SectionKey] | None,
    edge_weights: Mapping[tuple[SectionKey, SectionKey], float] | None,
    rng: random.Random,
    limit: int,
) -> None:
    """Record up to `limit` contiguous swaps, block rotations and ExtTSP chain seedings."""
    stop = min(moves.cap, len(moves.proposals) + limit)
    if len(moves.proposals) >= stop:
        return
    for span in spans:
        n = len(span.keys)
        if n < 2:
            continue
        if focus_keys and not (set(span.keys) & focus_keys):
            continue
        max_win = min(n, 8)
        starts = list(range(n - 1))
        rng.shuffle(starts)
        if focus_keys:
            starts.sort(
                key=lambda ri: not bool(set(span.keys[ri : min(n, ri + max_win)]) & focus_keys)
            )
        for rel_i in starts[:8]:
            for win_len in (2, min(max_win, n - rel_i)):
                slot: IntervalSlot = (
                    span.zone,
                    span.start_index + rel_i,
                    span.start_index + rel_i + win_len,
                )
                cur_keys = moves.current_keys(slot)
                if cur_keys is None or len(cur_keys) < 2:
                    continue
                if focus_keys and not (set(cur_keys) & focus_keys):
                    continue
                for new_order in _window_orders(cur_keys, moves.sizes, edge_weights, rng):
                    if new_order == cur_keys:
                        continue
                    anchor = moves.anchor(slot, new_order)
                    if (anchor is not None and moves.record({slot: (new_order, anchor)})
                            and len(moves.proposals) >= stop):
                        return


def _window_orders(
    keys: tuple[SectionKey, ...],
    sizes: Mapping[SectionKey, int],
    edge_weights: Mapping[tuple[SectionKey, SectionKey], float] | None,
    rng: random.Random,
) -> list[tuple[SectionKey, ...]]:
    """Return the swap of a pair, or rotations and the ExtTSP chain of a longer window."""
    if len(keys) == 2:
        return [(keys[1], keys[0])]
    cut = rng.randint(1, len(keys) - 1)
    orders = [keys[cut:] + keys[:cut], keys[-1:] + keys[:-1]]
    if len(keys) >= 4:
        orders.append(keys[-2:] + keys[:-2])
    if edge_weights:
        orders.append(tuple(cache_directed_chain_order(keys, sizes, edge_weights)))
    return orders


def _dest_coloring_score(
    moves: _MoveProposals,
    dest_slot: IntervalSlot,
    moving_keys: tuple[SectionKey, ...],
    conflicting_sets: frozenset[int],
    free_sets: frozenset[int],
) -> int:
    """Score how well placing `moving_keys` at `dest_slot` avoids `conflicting_sets`."""
    ref_state = moves.ref_state
    zone, index, _ = dest_slot
    if zone == "cold":
        entry = ref_state.zones[zone][index]
        assert not isinstance(entry, int)
        cursor = ref_state.reference_placement[ref_state.selector_by_key[entry]][0]
    else:
        cursor = _zone_cursor_at(ref_state, zone, index)
    score = 0
    for key in moving_keys:
        addr = hl.align_up(cursor, ref_state.alignments[key])
        size = moves.sizes[key]
        first_l = addr >> 5
        last_l = (addr + max(1, size) - 1) >> 5
        for line in range(first_l, last_l + 1):
            cs = line & 511
            if cs in free_sets:
                score += 2
            elif cs in conflicting_sets:
                score -= 3
        cursor = addr + size
    return score


def _propose_exchanges(
    moves: _MoveProposals,
    focus_slots: Sequence[IntervalSlot],
    atomic_slots: Sequence[IntervalSlot],
    conflicting_sets: frozenset[int],
    free_sets: frozenset[int],
    limit: int,
) -> None:
    """Record up to `limit` distant slot exchanges, preferring destinations in free sets."""
    stop = min(moves.cap, len(moves.proposals) + limit)
    if len(moves.proposals) >= stop:
        return
    for slot1 in focus_slots[:24]:
        keys1 = moves.current_keys(slot1)
        if keys1 is None:
            continue
        dest_pool = [s for s in atomic_slots[:128] if not _slots_overlap(slot1, s)]
        if conflicting_sets or free_sets:
            dest_pool.sort(
                key=lambda s: _dest_coloring_score(moves, s, keys1, conflicting_sets, free_sets),
                reverse=True,
            )
        for slot2 in dest_pool[:24]:
            keys2 = moves.current_keys(slot2)
            if keys2 is None:
                continue
            anchor1 = moves.anchor(slot1, keys2)
            if anchor1 is None:
                continue
            anchor2 = moves.anchor(slot2, keys1)
            if anchor2 is None:
                continue
            if (moves.record({slot1: (keys2, anchor1), slot2: (keys1, anchor2)})
                    and len(moves.proposals) >= stop):
                return


def _fill_one_hole(moves: _MoveProposals, spans: Sequence[MovableSpan], target: _HoleTarget) -> bool:
    """Exchange `target` with contiguous blocks that fill its place, returning True at the cap."""
    aligns = moves.ref_state.alignments
    for donor_slot, donor_keys in moves.donors(spans, (target,), 14):
        donor_anchor = moves.anchor(donor_slot, (target.key,))
        if donor_anchor is None:
            continue
        for anchor, start in target.starts:
            fill = find_aligned_hole_fill(
                donor_keys, moves.sizes, aligns, start, target.end, require_all=True)
            if fill is not None and moves.fits(target, fill, anchor):
                moves.record({target.slot: (fill, anchor), donor_slot: ((target.key,), donor_anchor)})
                if moves.full():
                    return True
                break
    return False


def _fill_two_holes(
    moves: _MoveProposals, spans: Sequence[MovableSpan], first: _HoleTarget, second: _HoleTarget,
) -> bool:
    """Exchange two targets with blocks partitioned between their places, returning True at the cap."""
    aligns = moves.ref_state.alignments
    for donor_slot, donor_keys in moves.donors(spans, (first, second), 16):
        for pair in ((first.key, second.key), (second.key, first.key)):
            donor_anchor = moves.anchor(donor_slot, pair)
            if donor_anchor is not None:
                break
        else:
            continue
        for anchor1, start1 in first.starts:
            for anchor2, start2 in second.starts:
                fill1 = find_aligned_hole_fill(
                    donor_keys, moves.sizes, aligns, start1, first.end, require_all=False,
                    complement_check=(start2, second.end),
                )
                if fill1 is None:
                    continue
                filled = set(fill1)
                rest = [k for k in donor_keys if k not in filled]
                fill2 = find_aligned_hole_fill(
                    rest, moves.sizes, aligns, start2, second.end, require_all=True)
                if (fill2 is None or not moves.fits(first, fill1, anchor1)
                        or not moves.fits(second, fill2, anchor2)):
                    continue
                moves.record({first.slot: (fill1, anchor1), second.slot: (fill2, anchor2),
                              donor_slot: (pair, donor_anchor)})
                if moves.full():
                    return True
    return False


def _propose_hole_fills(
    moves: _MoveProposals, spans: Sequence[MovableSpan], slots: Sequence[IntervalSlot],
) -> None:
    """Record alignment-aware exchanges of one or two of `slots` with contiguous blocks."""
    targets = [target for slot in slots if (target := moves.hole_target(slot)) is not None]
    for first in targets:
        if _fill_one_hole(moves, spans, first):
            return
        for second in targets:
            if not _slots_overlap(second.slot, first.slot) and _fill_two_holes(moves, spans, first, second):
                return


def propose_neighbor_moves(
    ref_state: ReferenceState,
    active: ActiveIntervals,
    *,
    focus_keys: frozenset[SectionKey] | None = None,
    edge_weights: Mapping[tuple[SectionKey, SectionKey], float] | None = None,
    rng: random.Random,
    max_proposals: int = 24,
    conflicting_sets: frozenset[int] = frozenset(),
    free_sets: frozenset[int] = frozenset(),
    allow_gated: bool = False,
) -> list[ActiveIntervals]:
    """Generate conflict-directed swaps, distant cross-zone exchanges and hole fills."""
    moves = _MoveProposals(ref_state, active, max_proposals, allow_gated=allow_gated)
    movable_spans = _movable_spans(ref_state, allow_gated=allow_gated)

    def in_focus(slot: IntervalSlot) -> bool:
        return not focus_keys or bool(set(moves.current_keys(slot) or ()) & focus_keys)

    # Reserved quotas so local swaps cannot starve distant cross-zone swaps or hole fills.
    swap_limit = max(2, max_proposals // 4)
    exchange_limit = max(2, (max_proposals - swap_limit) // 2)

    span_list = list(movable_spans)
    rng.shuffle(span_list)
    if focus_keys:
        span_list.sort(key=lambda sp: not bool(set(sp.keys) & focus_keys))
    _propose_swaps(moves, span_list, focus_keys, edge_weights, rng, swap_limit)

    free_singletons = [
        slot
        for span in movable_spans
        for idx in range(span.start_index, span.start_index + len(span.keys))
        if moves.current_keys(slot := (span.zone, idx, idx + 1)) is not None
    ]
    atomic_slots = list(active.keys()) + free_singletons
    rng.shuffle(atomic_slots)
    focus_slots = [s for s in atomic_slots if in_focus(s)]
    _propose_exchanges(moves, focus_slots, atomic_slots, conflicting_sets, free_sets, exchange_limit)

    warm_singletons = [s for s in free_singletons if s[0] != "cold"]
    hole_slots = [s for s in warm_singletons if in_focus(s)] or warm_singletons
    rng.shuffle(hole_slots)
    _propose_hole_fills(moves, span_list, hole_slots[:8])
    return moves.proposals
