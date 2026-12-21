# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Late-acceptance search on incremental temporal reuse masks."""

from __future__ import annotations

from collections import Counter, defaultdict
from collections.abc import Sequence
import math
import random
from time import perf_counter
from typing import TYPE_CHECKING

from hot_layout import CACHE_LINE_BYTES, CACHE_SETS, MAX_LINES_PER_SET
from layout_model import QUALIFICATION_LIMIT_US, compute_headroom_value

if TYPE_CHECKING:
    from layout_search import ReferenceState
    from layout_trg import TrgWindow


class _Window:
    """Window-local virtual line masks and conflict misses per physical set."""

    def __init__(self, window: TrgWindow, seed: dict[str, int], anchor: float):
        """Index each active selector by its virtual lines in this window."""
        self.trace = window
        self.anchor = anchor
        self.masks = [0] * CACHE_SETS
        self.sections = defaultdict(list)
        for index, (owner, offset) in enumerate(window.lines):
            bit = 1 << index
            if isinstance(owner, str):
                self.sections[owner].append((offset, bit))
                offset += seed[owner]
            self.masks[offset % CACHE_SETS] |= bit
        self.misses = [self.count(mask) for mask in self.masks]
        self.baseline = sum(self.misses)
        self.delta = 0

    def count(self, mask: int) -> int:
        """Count recurrent misses among the lines assigned to one set."""
        if mask.bit_count() < 3:
            return 0
        episodes = self.trace.episodes
        remaining = mask
        total = 0
        while remaining:
            bit = remaining & -remaining
            remaining ^= bit
            for intervening, frequency in episodes[bit.bit_length() - 1]:
                if (mask & intervening).bit_count() >= 2:
                    total += frequency
        return total


class _Evaluator:
    """Persistent replay state indexed by active section and workload window."""

    def __init__(self, windows, seed, anchors, untraced, cost, calibrated, target_frames=None):
        """Anchor conflict deltas to exact seed predictions."""
        self.windows = []
        self.index = defaultdict(list)
        self.untraced = untraced
        self.fallback = dict(untraced)
        self.cost_high = cost if calibrated else 1.25 * cost
        self.cost_low = cost if calibrated else 0.75 * cost
        for trace in windows:
            state = _Window(trace, seed, anchors[trace.workload_id, trace.frame])
            self.windows.append(state)
            state.targeted = target_frames is None or (trace.workload_id, trace.frame) in target_frames
            self.fallback.pop(trace.workload_id, None)
            for name, lines in state.sections.items():
                self.index[name].append((state, lines))

    def update(self, colors, changes):
        """Apply simultaneous recolors and return the dirty sets' undo records."""
        dirty = defaultdict(dict)
        for name, new in changes.items():
            old = colors[name]
            if old == new:
                continue
            for state, lines in self.index[name]:
                before = dirty[state]
                masks = state.masks
                for offset, bit in lines:
                    src = (old + offset) % CACHE_SETS
                    dst = (new + offset) % CACHE_SETS
                    before.setdefault(src, (masks[src], state.misses[src]))
                    before.setdefault(dst, (masks[dst], state.misses[dst]))
                    masks[src] ^= bit
                    masks[dst] ^= bit
        for state, before in dirty.items():
            for s, (_, old_count) in before.items():
                count = state.count(state.masks[s])
                state.misses[s] = count
                state.delta += count - old_count
        return dirty

    @staticmethod
    def undo(dirty):
        """Restore masks and costs of a rejected proposal without replay."""
        for state, before in dirty.items():
            for s, (mask, count) in before.items():
                state.delta += count - state.misses[s]
                state.masks[s] = mask
                state.misses[s] = count

    def peaks(self, controls=None):
        """Track the original peak frames separately from the control envelope."""
        peaks = dict(self.fallback)
        for state in self.windows:
            cost = self.cost_high if state.delta > 0 else self.cost_low
            predicted = state.anchor + state.delta * cost
            name = state.trace.workload_id
            if state.targeted:
                peaks[name] = max(peaks.get(name, 0), predicted)
            if controls is not None:
                controls[name] = max(controls.get(name, 0), predicted)
        return peaks

    def rank(self, limits, objective):
        """Minimize control slack before maximizing the selected headroom objective."""
        controls = dict(self.untraced)
        peaks = self.peaks(controls)
        slack = sum(max(0, peak - limits[name]) for name, peak in controls.items())
        headrooms = [QUALIFICATION_LIMIT_US - peak for peak in peaks.values()]
        minimum = min(headrooms, default=QUALIFICATION_LIMIT_US)
        if objective == "headroom_value":
            return -slack, compute_headroom_value(headrooms), minimum
        return -slack, minimum, sum(sorted(headrooms)[:3])

    def pressure(self):
        """Weight peak-window conflict costs by inverse workload headroom."""
        peaks = self.peaks()
        for state in self.windows:
            if not state.targeted:
                continue
            peak = peaks[state.trace.workload_id]
            cost = self.cost_high if state.delta > 0 else self.cost_low
            if state.anchor + cost * state.delta >= peak:
                yield state, cost / max(1, QUALIFICATION_LIMIT_US - peak)


def estimate(windows, seed, colors, anchors, limits, untraced, *, cost, calibrated, objective,
             target_frames=None):
    """Return a snapshot of pre-replay surrogate estimates for one coloring."""
    evaluator = _Evaluator(windows, seed, anchors, untraced, cost, calibrated, target_frames)
    evaluator.update(seed, colors)
    controls = dict(untraced)
    peaks = evaluator.peaks(controls)
    rank = evaluator.rank(limits, objective)
    predictions = {}
    deltas = {}
    for state in evaluator.windows:
        wid, frame = state.trace.workload_id, str(state.trace.frame)
        rate = evaluator.cost_high if state.delta > 0 else evaluator.cost_low
        predictions.setdefault(wid, {})[frame] = state.anchor + state.delta * rate
        deltas.setdefault(wid, {})[frame] = state.delta
    return dict(
        rank=rank, score=rank[1], admissible=rank[0] == 0, peaks=peaks,
        windows=predictions, miss_deltas=deltas,
        slack={wid: limits[wid] - peak for wid, peak in controls.items()},
    )


def worst_sets(windows, seed, colors, anchors, untraced, *, cost, calibrated, count=16,
               target_frames=None) -> list[int]:
    """Select a large neighborhood by marginal loss of peak headroom."""
    evaluator = _Evaluator(windows, seed, anchors, untraced, cost, calibrated, target_frames)
    evaluator.update(seed, colors)
    losses = [0.0] * CACHE_SETS
    for state, weight in evaluator.pressure():
        for s, misses in enumerate(state.misses):
            losses[s] += weight * misses
    return sorted(range(CACHE_SETS), key=losses.__getitem__, reverse=True)[:count]


class _Capacity:
    """Residual per-set page depth for active zones and independent hot gates."""

    def __init__(self, ref: ReferenceState, colors):
        """Count wrapped sections once per physical line, including full revolutions."""
        self.stride = {}
        self.length = {}
        self.groups = defaultdict(list)
        self.free = []
        self.peers = {}
        for name in sorted(colors):
            key = ref.key_by_selector[name]
            size = ref.program.by_key[key].size
            self.length[name] = math.ceil(size / CACHE_LINE_BYTES)
            self.stride[name] = max(1, ref.alignments[key] // CACHE_LINE_BYTES)

        def register(entries, limit=None):
            """Allocate one occupancy row shared by the group's active sections."""
            names = [ref.selector_by_key[k] for k in entries if not isinstance(k, int)
                     and ref.selector_by_key[k] in colors]
            if limit is None:
                limit = math.ceil(sum(self.length[n] for n in names) / CACHE_SETS) + 1
                by_length = defaultdict(list)
                for name in names:
                    pool = by_length[self.length[name]]
                    pool.append(name)
                    self.peers[name] = pool
            free = [limit] * CACHE_SETS
            self.free.append(free)
            for name in names:
                self.groups[name].append(free)

        for entries in ref.zones.values():
            register(entries)
        for keys in ref.gated_by_effect.values():
            register(keys, MAX_LINES_PER_SET)
        self.adjust(colors, -1)

    def adjust(self, changes, delta):
        """Reserve or release complete section footprints."""
        for name, color in changes.items():
            for free in self.groups[name]:
                for offset in range(self.length[name]):
                    free[(color + offset) % CACHE_SETS] += delta

    def try_move(self, colors, changes):
        """Reserve a joint move only when all its new lines fit."""
        if any(c % self.stride[n] for n, c in changes.items()):
            return False
        old = {name: colors[name] for name in changes}
        self.adjust(old, 1)
        self.adjust(changes, -1)
        for name, color in changes.items():
            for free in self.groups[name]:
                for offset in range(self.length[name]):
                    if free[(color + offset) % CACHE_SETS] < 0:
                        self.adjust(changes, 1)
                        self.adjust(old, -1)
                        return False
        return True

    def repair(self, colors, rng):
        """Relocate flexible sections covering oversized seed buckets."""
        if any(c % self.stride[n] for n, c in colors.items()):
            return False
        if all(min(row) >= 0 for row in self.free):
            return True
        order = sorted(colors)
        rng.shuffle(order)
        order.sort(key=lambda n: (len(self.groups[n]), -self.length[n]))
        for name in order:
            old = colors[name]
            if not any(row[(old + i) % CACHE_SETS] < 0 for row in self.groups[name]
                       for i in range(self.length[name])):
                continue
            stride = self.stride[name]
            self.adjust({name: old}, 1)
            turns, length = divmod(self.length[name], CACHE_SETS)
            if not turns or all(min(row) >= turns for row in self.groups[name]):
                for shift in range(stride, CACHE_SETS, stride):
                    color = (old + shift) % CACHE_SETS
                    if all(row[(color + i) % CACHE_SETS] > turns for row in self.groups[name]
                           for i in range(length)):
                        colors[name] = color
                        break
            self.adjust({name: colors[name]}, -1)
        if all(min(row) >= 0 for row in self.free):
            return True
        return self._redistribute(colors, rng)

    def _redistribute(self, colors, rng):
        """Allow intermediate overlaps when no single relocation fits outright."""
        for _ in range(16):
            order = sorted(colors)
            rng.shuffle(order)
            order.sort(key=lambda n: (len(self.groups[n]), -self.length[n]))
            for name in order:
                old = colors[name]
                turns, length = divmod(self.length[name], CACHE_SETS)
                # Only the partial revolution changes occupancy on a move.
                if not any(row[(old + i) % CACHE_SETS] < 0 for row in self.groups[name]
                           for i in range(length)):
                    continue
                self.adjust({name: old}, 1)
                colors[name] = self._least_overflow(name, turns, length, rng)
                self.adjust({name: colors[name]}, -1)
            if all(min(row) >= 0 for row in self.free):
                return True
        return False

    def _least_overflow(self, name, turns, length, rng):
        """Slide the footprint around the ring, minimizing gate overflow before zone overflow."""
        zone, *gates = self.groups[name]
        costs = [max(0, turns + 1 - free) for free in zone]
        # One excess gate line outweighs the largest possible zone cost.
        weight = 1 + length * max(costs)
        for gate in gates:
            for i, free in enumerate(gate):
                if free <= turns:
                    costs[i] += weight * (turns + 1 - free)
        score = best = sum(costs[:length])
        choices = [0]
        for start in range(1, CACHE_SETS):
            score += costs[(start + length - 1) % CACHE_SETS] - costs[start - 1]
            if start % self.stride[name]:
                continue
            if score < best:
                best = score
                choices = [start]
            elif score == best:
                choices.append(start)
        return rng.choice(choices)


def repair_seed(ref_state: ReferenceState, seed: dict[str, int], random_seed: int) -> dict[str, int]:
    """Repair an overflowing page-depth hint, keeping the original if repair fails."""
    rng = random.Random(random_seed)
    for _ in range(3):
        colors = seed.copy()
        if _Capacity(ref_state, colors).repair(colors, rng):
            return colors
    return seed.copy()


def _conflicts(evaluator, capacity):
    """Sample movable participants in costly sets, favoring shorter relocations."""
    weights = defaultdict(float)
    for state, pressure in evaluator.pressure():
        for s, count in enumerate(state.misses):
            if count:
                mask = state.masks[s]
                while mask:
                    bit = mask & -mask
                    mask ^= bit
                    owner, _ = state.trace.lines[bit.bit_length() - 1]
                    if isinstance(owner, str):
                        weights[owner] += count * pressure / capacity.length[owner]
    return weights


def _retain(elites, rank, colors):
    """Keep the best sixteen mutually distant assignments."""
    if len(elites) == 16 and rank <= elites[-1][0]:
        return
    neighbors = []
    for entry in elites:
        previous = entry[1]
        distance = 0
        for name, color in colors.items():
            if color != previous[name]:
                distance += 1
                if distance >= 16:
                    break
        else:
            if entry[0] >= rank:
                return
            neighbors.append(entry)
    for entry in neighbors:
        elites.remove(entry)
    elites.append((rank, colors.copy()))
    elites.sort(key=lambda entry: entry[0], reverse=True)
    del elites[16:]


def polish(
    ref_state: ReferenceState,
    windows: Sequence[TrgWindow],
    seed: dict[str, int],
    anchors: dict[tuple[str, int], float],
    limits: dict[str, float],
    untraced: dict[str, float],
    starts: Sequence[dict[str, int]],
    *,
    cost: float,
    calibrated: bool,
    objective: str,
    random_seed: int,
    moves: int = 8000,
    focus: Sequence[str] = (),
    telemetry=None,
    target_frames=None,
) -> list[dict[str, int]]:
    """Polish feasible starts by late acceptance, using the aligned seed as fallback."""
    if not seed:
        return []
    evaluator = _Evaluator(windows, seed, anchors, untraced, cost, calibrated, target_frames)
    rng = random.Random(random_seed)
    names = sorted(seed)
    focused = sorted(set(focus).intersection(seed))
    elites = []
    previous = seed
    for index, start in enumerate(starts or [seed]):
        begin = perf_counter()
        colors = start.copy()
        capacity = _Capacity(ref_state, colors)
        if not capacity.repair(colors, rng):
            if telemetry is not None:
                telemetry.event("polish", start_index=index, random_seed=random_seed,
                                reason="infeasible_start", duration_s=perf_counter() - begin)
            continue
        repair_s = perf_counter() - begin
        repair_distance = sum(colors[k] != v for k, v in start.items())
        evaluator.update(previous, colors)
        previous = colors
        current = evaluator.rank(limits, objective)
        initial = current
        proposals = Counter()
        legal = Counter()
        accepted = Counter()
        rejected = Counter()
        _retain(elites, current, colors)
        history = [current] * 50
        slot = 0
        for step in range(moves):
            if step % 100 == 0:
                weights = _conflicts(evaluator, capacity)
                targets = rng.choices(list(weights), weights=list(weights.values()), k=100) if weights else []
            if focused and rng.random() < 0.8:
                name = rng.choice(focused)
            else:
                name = targets.pop() if targets and rng.random() < 0.6 else rng.choice(names)
            kind = rng.random()
            if kind < 0.65 or len(names) == 1:
                stride = capacity.stride[name]
                if kind < 0.2:
                    operator = "shift"
                    shift = rng.choice((-2, -1, 1, 2)) * stride
                    changes = {name: (colors[name] + shift) % CACHE_SETS}
                else:
                    operator = "recolor"
                    changes = {name: rng.randrange(0, CACHE_SETS, stride)}
            else:
                peers = capacity.peers[name]
                pool = peers if len(peers) >= 3 and rng.random() < 0.7 else names
                if kind < 0.9 or len(names) == 2:
                    operator = "swap"
                    other = rng.choice(pool)
                    changes = {name: colors[other], other: colors[name]}
                else:
                    operator = "cycle"
                    second, third = rng.sample(pool, 2)
                    if name in (second, third):
                        proposals[operator] += 1
                        rejected["duplicate_selector"] += 1
                        continue
                    changes = {name: colors[second], second: colors[third], third: colors[name]}
            proposals[operator] += 1
            if changes[name] == colors[name]:
                rejected["unchanged"] += 1
                continue
            if not capacity.try_move(colors, changes):
                rejected["infeasible"] += 1
                continue
            legal[operator] += 1
            undo = evaluator.update(colors, changes)
            rank = evaluator.rank(limits, objective)
            if rank >= current or rank >= history[slot]:
                accepted[operator] += 1
                colors.update(changes)
                current = rank
                if rank > elites[0][0] or step % 10 == 0:
                    _retain(elites, rank, colors)
            else:
                rejected["late_acceptance"] += 1
                evaluator.undo(undo)
                capacity.adjust(changes, 1)
                capacity.adjust({n: colors[n] for n in changes}, -1)
            history[slot] = current
            slot = (slot + 1) % len(history)
        _retain(elites, current, colors)
        if telemetry is not None:
            duration = perf_counter() - begin
            telemetry.event(
                "polish", start_index=index, random_seed=random_seed, duration_s=duration,
                repair_s=repair_s, repair_distance=repair_distance,
                color_distance=sum(colors[k] != v for k, v in start.items()),
                initial_rank=initial, final_rank=current, best_rank=elites[0][0],
                proposals=proposals, legal=legal, accepted=accepted, rejected=rejected,
                proposals_per_s=sum(proposals.values()) / duration if duration else None,
                legal_moves_per_s=sum(legal.values()) / duration if duration else None,
            )
    return [colors for _, colors in elites]
