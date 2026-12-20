# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Single-pass two-way flash replay over compact trace windows."""

from __future__ import annotations

from array import array
from collections.abc import Mapping, Sequence
import struct

import layout_model as lm
import layout_native
from teensy_memory import region_for_address


def replay(runs_arr, selectors, placement, **options):
    """Dispatch one compact window to the configured offline backend."""
    implementation = layout_native.replay if layout_native.enabled() else replay_python
    return implementation(runs_arr, selectors, placement, **options)


def replay_batch(runs_arr, selectors, placements, **options):
    """Replay multiple placements against a shared compact window."""
    if layout_native.enabled():
        return layout_native.replay_batch(runs_arr, selectors, placements, **options)
    return [replay_python(runs_arr, selectors, placement, **options) for placement in placements]


def _trace_placement(
    selectors: Sequence[str], placement: Mapping[str, tuple[int, int]],
) -> lm.Placement:
    """Resolve a linker island label only when the target has a unique stub."""
    resolved = {}
    stubs: dict[str, list[tuple[int, int]]] | None = None
    for name in selectors:
        if name.startswith("itcm:"):
            continue
        if name in placement:
            resolved[name] = placement[name]
            continue
        if not name.startswith("veneer:"):
            raise ValueError(f"missing trace selector {name!r}")
        target = name.removeprefix("veneer:").rsplit("|", 1)[-1]
        if stubs is None:
            stubs = {}
            for key, value in placement.items():
                if key.startswith("veneer:"):
                    symbol = key.removeprefix("veneer:").rsplit("|", 1)[-1]
                    stubs.setdefault(symbol, []).append(value)
        matches = stubs.get(target, [])
        if not target or len(matches) != 1:
            raise ValueError(f"expected a unique relinked veneer for {name!r}")
        resolved[name] = matches[0]
    return resolved


def fetch_footprint_counts(
    runs_arr: array,
    selectors: Sequence[str],
    placements: Sequence[Mapping[str, tuple[int, int]]],
    *,
    policy: str = "round_robin",
    extra_bytes: int = lm.CACHE_LINE_BYTES,
    warmup_lines: Sequence[int] = (),
    initial_state: str | None = None,
) -> list[tuple[int, int]]:
    """Stress each flash run with trailing fetches, returning sequential and other misses.

    The extension may cross a section boundary. Apply the same extension to
    both images. Zero bytes reproduces demand replay at the supplied addresses.
    """
    if not isinstance(extra_bytes, int) or isinstance(extra_bytes, bool) or extra_bytes < 0:
        raise ValueError("extra_bytes must be a non-negative integer")
    if len(runs_arr) % 4:
        raise ValueError("incomplete compact run")
    resolved = [_trace_placement(selectors, p) for p in placements]
    for candidate in resolved[1:]:
        for name, (_, size) in candidate.items():
            if size != resolved[0][name][1]:
                raise ValueError(f"trace selector {name!r} changed size")
    runs = runs_arr
    if extra_bytes:
        runs = array("I", runs_arr)
        lengths = runs[2::4]
        if lengths and (not min(lengths) or max(lengths) + extra_bytes > 0xFFFFFFFF):
            raise ValueError("invalid compact run length")
        runs[2::4] = array("I", (size + extra_bytes for size in lengths))
    options = dict(policy=policy, initial_state=initial_state, warmup_lines=warmup_lines, compute_locality=False)
    if layout_native.enabled():
        return layout_native.replay_batch(runs, selectors, resolved, counts_only=True, **options)
    return [
        (state.sequential_refills, state.nonsequential_refills)
        for state, _, _ in replay_batch(runs, selectors, resolved, **options)
    ]


def replay_python(
    runs_arr: array,
    selectors: Sequence[str],
    placement: Mapping[str, tuple[int, int]],
    *,
    policy: str = "lru",
    warmup_lines: Sequence[int] = (),
    initial_state: str | None = None,
    compute_locality: bool = True,
    adversarial_counts: list[tuple[int, int]] | None = None,
) -> tuple[lm.TwoWayReplayState, int, int]:
    """Replay one window and optionally append adversarial sequential and nonsequential counts."""
    if policy not in lm.PER_SET_POLICIES:
        raise ValueError(f"unsupported per-set cache policy {policy!r}")
    warm = tuple(int(line) for line in warmup_lines)
    state = lm._normalize_initial_state(initial_state, warm)
    # Two-way tree PLRU and LRU have the same victim bit.
    promote = policy in ("lru", "plru")
    adversarial = state == "adversarial"
    older: list[int | None] = [None] * lm.CACHE_SETS
    newer: list[int | None] = [None] * lm.CACHE_SETS
    if state == "warmup":
        for line in warm:
            index = line & 511
            if newer[index] != line and (promote or older[index] != line):
                older[index], newer[index] = newer[index], line

    bases = [
        None if sel.startswith("itcm:") or region_for_address(placement[sel][0]) != "FLASH"
        else placement[sel][0]
        for sel in selectors
    ]
    events: list[list[tuple[int, int]]] = [[] for _ in range(lm.CACHE_SETS)]
    seen: set[int] = set()
    accesses = step = sequential = crossings = distance = 0
    alt_old = [None] * lm.CACHE_SETS
    alt_new = [None] * lm.CACHE_SETS
    alt_total = alt_seq = 0
    alt_prev = -2
    prev_last = None
    prev_miss = -2
    for sid, offset, length, repeat in struct.iter_unpack("4I", runs_arr):
        if length == 0 or repeat == 0:
            raise ValueError("compact run length and repeat must be positive")
        start = bases[sid]
        if start is None:
            step += repeat
            continue
        addr = start + offset
        first = addr >> 5
        last = (addr + length - 1) >> 5
        span = last - first
        accesses += (span + 1) * repeat
        if compute_locality:
            crossings += span * repeat
            if prev_last is not None:
                distance += abs(first - prev_last)
            if repeat > 1:
                distance += span * (repeat - 1)
            prev_last = last

        # Up to one line per set leaves the next repetition entirely resident.
        end_step = step + repeat
        line = first
        while True:
            index = line & 511
            seen.add(line)
            if newer[index] != line:
                if older[index] == line:
                    if promote:
                        older[index], newer[index] = newer[index], line
                elif adversarial and newer[index] is None:
                    # The first measured touch hits the oldest slot next to a foreign line.
                    older[index], newer[index] = (-1, line) if promote else (line, -1)
                else:
                    older[index], newer[index] = newer[index], line
                    events[index].append(((step << 16) + (line - first), line))
                    if line == prev_miss + 1:
                        sequential += 1
                    prev_miss = line
            if adversarial_counts is not None and alt_new[index] != line:
                if alt_old[index] == line:
                    if promote:
                        alt_old[index], alt_new[index] = alt_new[index], line
                elif alt_new[index] is None:
                    alt_old[index], alt_new[index] = (-1, line) if promote else (line, -1)
                else:
                    alt_old[index], alt_new[index] = alt_new[index], line
                    alt_total += 1
                    if line == alt_prev + 1:
                        alt_seq += 1
                    alt_prev = line
            if line == last:
                if span < 512 or step + 1 == end_step:
                    break
                step += 1
                line = first
            else:
                line += 1
        step = end_step

    if adversarial_counts is not None:
        adversarial_counts.append((alt_seq, alt_total - alt_seq))
    touches = [0] * lm.CACHE_SETS
    for line in seen:
        touches[line & 511] += 1
    misses = tuple(map(len, events))
    refills = sum(misses)
    result = lm.TwoWayReplayState(
        policy=policy,
        initial_state=state,
        accesses=accesses,
        first_touches=len(seen),
        refills=refills,
        sequential_refills=sequential,
        nonsequential_refills=refills - sequential,
        first_touches_by_set=tuple(touches),
        refills_by_set=misses,
        refill_events_by_set=tuple(map(tuple, events)),
        replayed_sets=frozenset(range(lm.CACHE_SETS)),
        reused_set_count=0,
        placement=dict(placement),
        warmup_lines=warm,
    )
    return result, crossings, distance
