# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Set-by-set replay of compact traces, compared against the production backends."""

from __future__ import annotations

from array import array
from collections.abc import Mapping, Sequence
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import layout_model as lm
import layout_search as ls


def full_replay_compact_two_way(
    runs_arr: array,
    selectors: Sequence[str],
    placement: Mapping[str, tuple[int, int]],
    *,
    policy: str = "lru",
    warmup_lines: Sequence[int] = (),
    initial_state: str | None = None,
    compute_locality: bool = True,
) -> tuple[lm.TwoWayReplayState, int, int]:
    """Full 512-set two-way replay directly over a compact `array('I')` run stream."""
    warm_tuple = tuple(int(line) for line in warmup_lines)
    effective_state = lm.normalize_initial_state(initial_state, warm_tuple)
    warm_by_set: list[list[int]] = [[] for _ in range(lm.CACHE_SETS)]
    for line in warm_tuple:
        warm_by_set[line % lm.CACHE_SETS].append(line)

    total_accesses, buckets, line_crossings, jump_distance = ls._bucket_compact_runs(
        runs_arr,
        selectors,
        placement,
        target_sets=None,
        compute_locality=compute_locality,
    )
    first_touches_list = [0] * lm.CACHE_SETS
    refills_list = [0] * lm.CACHE_SETS
    events_list: list[tuple[tuple[int, int], ...]] = [()] * lm.CACHE_SETS

    for s in range(lm.CACHE_SETS):
        ft, rf, evs = lm._replay_single_two_way_set(
            buckets[s],
            policy=policy,
            initial_state=effective_state,
            set_warmup=warm_by_set[s],
        )
        first_touches_list[s] = ft
        refills_list[s] = rf
        events_list[s] = evs

    seq_refills, nonseq_refills = lm._classify_merged_refills(events_list)
    state = lm.TwoWayReplayState(
        policy=policy,
        initial_state=effective_state,
        accesses=total_accesses,
        first_touches=sum(first_touches_list),
        refills=sum(refills_list),
        sequential_refills=seq_refills,
        nonsequential_refills=nonseq_refills,
        first_touches_by_set=tuple(first_touches_list),
        refills_by_set=tuple(refills_list),
        refill_events_by_set=tuple(events_list),
        replayed_sets=frozenset(range(lm.CACHE_SETS)),
        reused_set_count=0,
        placement=dict(placement),
        warmup_lines=warm_tuple,
    )
    return state, line_crossings, jump_distance
