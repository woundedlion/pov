# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Transactional per-window index for offline two-way cache replay."""

from __future__ import annotations

from array import array
from bisect import bisect_left
from collections.abc import Mapping, Sequence
from copy import copy
from dataclasses import dataclass
import heapq
import struct

import layout_model as lm
import layout_replay
from teensy_memory import region_for_address

try:
    import layout_native
except ModuleNotFoundError as exc:
    if exc.name != "layout_native":
        raise
    layout_native = None


INDEX_VERSION = 1
_ACCESS = struct.Struct("=QI")
_Event = tuple[int, int]
_Result = tuple[lm.TwoWayReplayState, int, int]
_Placement = Mapping[str, tuple[int, int]]


@dataclass(frozen=True)
class _Section:
    """Time-ordered access streams contributed by one selector."""

    sets: dict[int, bytearray]
    accesses: int
    crossings: int
    jumps: int


@dataclass(frozen=True)
class _Snapshot:
    """Immutable index roots for one physical placement."""

    bases: tuple[int | None, ...]
    sections: tuple[_Section, ...]
    streams: tuple[dict[int, bytearray], ...]
    misses: tuple[_Event, ...]
    result: _Result
    fallback_reason: str | None = None
    changed_sets: frozenset[int] | None = None


def _splice(
    ordered: tuple[_Event, ...], removed: set[_Event], inserted: set[_Event], sequential: int
) -> tuple[tuple[_Event, ...], int]:
    """Update changed refill edges, including the next untouched event after each edit."""
    if not removed and not inserted:
        return ordered, sequential
    result: list[_Event] = []
    start = 0
    for event in sorted(removed | inserted):
        stop = bisect_left(ordered, event, start)
        result.extend(ordered[start:stop])
        deleting = event in removed
        before = result[-1][1] if result else -2
        after = stop + int(deleting)
        following = ordered[after][1] if after < len(ordered) else -3
        line = event[1]
        delta = (line == before + 1) + (following == line + 1) - (following == before + 1)
        if deleting:
            sequential -= delta
        else:
            sequential += delta
            result.append(event)
        start = after
    result.extend(ordered[start:])
    return tuple(result), sequential


def _warm_sets(lines: Sequence[int]) -> dict[int, list[int]]:
    """Preserve replacement order independently for each warm set."""
    grouped: dict[int, list[int]] = {}
    for line in lines:
        grouped.setdefault(line % lm.CACHE_SETS, []).append(line)
    return grouped


class ReplayIndex:
    """Index a certified compact window and stage one reversible placement change at a time."""

    def __init__(
        self,
        runs_arr: array,
        selectors: Sequence[str],
        placement: _Placement,
        *,
        policy: str = "lru",
        warmup_lines: Sequence[int] = (),
        initial_state: str | None = None,
        compute_locality: bool = True,
        crossover: int = lm.CACHE_SETS,
    ) -> None:
        if not 0 <= crossover <= lm.CACHE_SETS:
            raise ValueError("dirty-set crossover outside cache geometry")
        self._selectors = tuple(selectors)
        self._policy = policy
        self._locality = compute_locality
        self._crossover = crossover
        self._runs = array("I", runs_arr)
        self._positions = tuple(array("I") for _ in selectors)
        self._steps = array("Q")
        step = 0
        for i, (sid, _, length, repeat) in enumerate(struct.iter_unpack("4I", self._runs)):
            if not length or not repeat:
                raise ValueError("compact run length and repeat must be positive")
            self._positions[sid].append(i)
            self._steps.append(step)
            step += repeat
        self._pending: _Snapshot | None = None
        self._current = self._build(placement, self._bases(placement), warmup_lines, initial_state)

    def _bases(self, placement: _Placement) -> tuple[int | None, ...]:
        """Resolve the flash selectors without looking up ITCM symbols."""
        return tuple(
            None if name.startswith("itcm:") or region_for_address(placement[name][0]) != "FLASH"
            else placement[name][0]
            for name in self._selectors
        )

    def _section(self, sid: int, base: int | None) -> _Section:
        """Materialize one selector's physical lines, retaining the global run keys."""
        sets: dict[int, bytearray] = {}
        accesses = crossings = jumps = 0
        if base is None:
            return _Section(sets, 0, 0, 0)
        runs = self._runs
        for pos in self._positions[sid]:
            i = pos * 4
            address = base + runs[i + 1]
            first = address >> 5
            count = ((address + runs[i + 2] - 1) >> 5) - first + 1
            repeat = runs[i + 3]
            accesses += count * repeat
            crossings += (count - 1) * repeat
            jumps += (count - 1) * (repeat - 1)
            # One touch per set leaves every subsequent repetition resident.
            copies = 1 if count <= lm.CACHE_SETS else repeat
            for r in range(copies):
                key = (self._steps[pos] + r) << 16
                for offset in range(count):
                    line = first + offset
                    bucket = sets.get(line % lm.CACHE_SETS)
                    if bucket is None:
                        bucket = sets[line % lm.CACHE_SETS] = bytearray()
                    bucket.extend(_ACCESS.pack(key + offset, line))
        return _Section(sets, accesses, crossings, jumps)

    def _build(
        self, placement: _Placement, bases: tuple[int | None, ...],
        warm: Sequence[int], state: str | None, reason: str | None = None,
        sections: tuple[_Section, ...] | None = None,
        changed_sets: frozenset[int] | None = None,
    ) -> _Snapshot:
        """Create a full replay anchor for initialization or a crossover."""
        result = layout_replay.replay(
            self._runs, self._selectors, placement, policy=self._policy,
            warmup_lines=warm, initial_state=state, compute_locality=self._locality,
        )
        if sections is None:
            sections = tuple(self._section(i, base) for i, base in enumerate(bases))
        streams: tuple[dict[int, bytearray], ...] = tuple({} for _ in range(lm.CACHE_SETS))
        for i, section in enumerate(sections):
            for s, stream in section.sets.items():
                streams[s][i] = stream
        misses = tuple(heapq.merge(*result[0].refill_events_by_set))
        return _Snapshot(bases, sections, streams, misses, result, reason, changed_sets)

    @property
    def result(self) -> _Result:
        """Return the visible replay, crossing count and jump distance."""
        return (self._pending or self._current).result

    @property
    def fallback_reason(self) -> str | None:
        """Return the cause of a full replay on the visible placement."""
        return (self._pending or self._current).fallback_reason

    @property
    def dirty_sets(self) -> frozenset[int]:
        """Return the number and identity of dirty sets before any crossover."""
        visible = self._pending or self._current
        if visible.changed_sets is not None:
            return visible.changed_sets
        return visible.result[0].replayed_sets

    def fork(self) -> ReplayIndex:
        """Start an independent trajectory at the visible placement, sharing immutable streams."""
        child = copy(self)
        child._current = self._pending or self._current
        child._pending = None
        return child

    def commit(self) -> None:
        """Accept the staged change and release its predecessor."""
        if self._pending is None:
            raise RuntimeError("no placement staged")
        self._current, self._pending = self._pending, None

    def undo(self) -> None:
        """Discard the staged change, including locality and warmup updates."""
        if self._pending is None:
            raise RuntimeError("no placement staged")
        self._pending = None

    def _edge_delta(
        self, changed: set[int], bases: tuple[int | None, ...]
    ) -> int:
        """Count every incident inter-run edge once, skipping intervening ITCM runs."""
        runs = self._runs
        old = self._current.bases
        delta = 0
        for sid in changed:
            for pos in self._positions[sid]:
                i = pos * 4
                for stride in (-4, 4):
                    j = i + stride
                    while 0 <= j < len(runs) and bases[runs[j]] is None:
                        j += stride
                    if not 0 <= j < len(runs) or (stride < 0 and runs[j] in changed):
                        continue
                    left, right = (j, i) if j < i else (i, j)
                    a, b = runs[left], runs[right]
                    end = runs[left + 1] + runs[left + 2] - 1
                    start = runs[right + 1]
                    delta += abs(((bases[a] + end) >> 5) - ((bases[b] + start) >> 5))
                    delta -= abs(((old[a] + end) >> 5) - ((old[b] + start) >> 5))
        return delta

    def apply(
        self, new_placement: _Placement, *,
        warmup_lines: Sequence[int] | None = None, initial_state: str | None = None,
    ) -> _Result:
        """Stage the complete packed placement and optional replacement incoming history."""
        if self._pending is not None:
            raise RuntimeError("commit or undo the current placement first")
        current = self._current
        old, crossings, distance = current.result
        bases = self._bases(new_placement)
        changed = {i for i, base in enumerate(bases) if base != current.bases[i]}
        warm = old.warmup_lines if warmup_lines is None else tuple(map(int, warmup_lines))
        state = (
            old.initial_state if initial_state is None and warmup_lines is None
            else lm._normalize_initial_state(initial_state, warm)
        )
        if any(bases[i] is None or current.bases[i] is None for i in changed):
            self._pending = self._build(new_placement, bases, warm, state, "flash membership changed")
            return self.result
        if state != old.initial_state:
            self._pending = self._build(new_placement, bases, warm, state, "initial state changed")
            return self.result
        streams = list(current.streams)
        dirty: set[int] = set()
        by_set = _warm_sets(warm) if state == "warmup" else {}
        if state == "warmup" and warm != old.warmup_lines:
            previous = _warm_sets(old.warmup_lines)
            dirty.update(s for s in previous.keys() | by_set.keys() if previous.get(s) != by_set.get(s))
        sections = list(current.sections)
        accesses = old.accesses
        for i in changed:
            before = sections[i]
            after = sections[i] = self._section(i, bases[i])
            for s in before.sets.keys() | after.sets.keys():
                if streams[s] is current.streams[s]:
                    streams[s] = streams[s].copy()
                if s in after.sets:
                    streams[s][i] = after.sets[s]
                else:
                    del streams[s][i]
                dirty.add(s)
            accesses += after.accesses - before.accesses
            if self._locality:
                crossings += after.crossings - before.crossings
                distance += after.jumps - before.jumps
        if len(dirty) >= self._crossover:
            self._pending = self._build(
                new_placement, bases, warm, state, "dirty-set crossover", tuple(sections),
                frozenset(dirty),
            )
            return self.result
        if self._locality:
            distance += self._edge_delta(changed, bases)
        touches = list(old.first_touches_by_set)
        counts = list(old.refills_by_set)
        events = list(old.refill_events_by_set)
        removed: set[_Event] = set()
        inserted: set[_Event] = set()
        replay = (
            layout_native.replay_set if layout_native is not None and layout_native.enabled()
            else lm._replay_single_two_way_set
        )
        for s in dirty:
            sources = [_ACCESS.iter_unpack(stream) for stream in streams[s].values()]
            accesses_s = list(heapq.merge(*sources))
            touches[s], counts[s], updated = replay(
                accesses_s, policy=self._policy, initial_state=state, set_warmup=by_set.get(s, ()),
            )
            removed.update(set(events[s]).difference(updated))
            inserted.update(set(updated).difference(events[s]))
            events[s] = updated
        misses, seq = _splice(current.misses, removed, inserted, old.sequential_refills)
        result = lm.TwoWayReplayState(
            policy=self._policy, initial_state=state, accesses=accesses,
            first_touches=sum(touches), refills=len(misses), sequential_refills=seq,
            nonsequential_refills=len(misses) - seq, first_touches_by_set=tuple(touches),
            refills_by_set=tuple(counts), refill_events_by_set=tuple(events),
            replayed_sets=frozenset(dirty), reused_set_count=lm.CACHE_SETS - len(dirty),
            placement=dict(new_placement), warmup_lines=warm,
        )
        self._pending = _Snapshot(
            bases, tuple(sections), tuple(streams), misses, (result, crossings, distance)
        )
        return self.result
