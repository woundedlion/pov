# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Measure shared sets for recurring groups, including pairs with no direct transfer."""

import numpy as np

import layout_model as lm


FIELDS = ("indirect_overlap", "excess", "indirect_excess", "triple_excess")
LOOKAHEAD = (0, lm.CACHE_LINE_BYTES)


def _sample(raw, ids, group, windows, width):
    """Sample contiguous dynamic runs, retaining clusters present in both halves."""
    ends = np.cumsum(raw[:, 3], dtype=np.int64)
    width = min(int(ends[-1]), width)
    if width < 2:
        return np.empty((0, 4), dtype=np.int64), np.empty(0)
    count = min(windows, int(ends[-1]) // width)
    # Center one window per stratum. Repetitions may cross a window boundary.
    starts = ((2 * np.arange(count) + 1) * ends[-1] // count - width) // 2
    positions = np.searchsorted(ends, starts[:, None] + np.arange(width), side="right")
    clusters = group[ids[positions]]
    window = np.broadcast_to(np.arange(count)[:, None], positions.shape)
    codes = window * len(group) + clusters
    middle = width // 2
    half = np.arange(width) >= middle
    seen = np.bincount((2 * codes + half).ravel(), minlength=count * len(group) * 2)
    recurring = np.all(seen.reshape(-1, 2) > 0, axis=1)[codes]
    index = positions[recurring]
    spans = np.column_stack((window[recurring], ids[index], raw[index, 1], raw[index, 2]))
    return np.unique(spans, axis=0, return_counts=True)


def _pressure(window, line, owner, weight, linked):
    """Attribute overlap only to lines belonging to one group in this window."""
    result = dict.fromkeys(FIELDS, 0.)
    if not len(line):
        return result
    bucket = window * lm.CACHE_SETS + line % lm.CACHE_SETS
    order = np.lexsort((owner, line, bucket))
    bucket, line, owner = bucket[order], line[order], owner[order]
    first = np.flatnonzero(np.r_[True, (line[1:] != line[:-1]) | (bucket[1:] != bucket[:-1])])
    last = np.r_[first[1:], len(line)] - 1
    mass = np.add.reduceat(weight[order], first)
    exclusive = owner[first] == owner[last]
    sets, keys = np.unique(bucket[first], return_inverse=True)
    keys = keys.ravel()
    present = np.zeros((len(sets), len(linked)), dtype=bool)
    present[keys[exclusive], owner[first[exclusive]]] = True
    triple = present.sum(axis=1) >= 3
    indirect = ((present @ ~linked) & present).any(axis=1)
    total = float(mass.sum())
    result["indirect_overlap"] = float(mass[indirect[keys]].sum()) / total

    # Excess is counted once per physical line, including shared lines.
    order = np.lexsort((-mass, keys))
    ways = lm.CACHE_WAYS
    overflow = order[ways:][keys[order[ways:]] == keys[order[:-ways]]]
    result["excess"] = float(mass[overflow].sum()) / total
    result["indirect_excess"] = float(mass[overflow][indirect[keys[overflow]]].sum()) / total
    result["triple_excess"] = float(mass[overflow][triple[keys[overflow]]].sum()) / total
    return result


class Coactivity:
    def __init__(self, raw, ids, group, transfers, *, windows=64, width=1024):
        spans, self.weight = _sample(raw, ids, group, windows, width)
        self.window, self.section, self.offset, self.length = spans.T
        self.owner = group[self.section]
        self.linked = (transfers + transfers.T) > 0
        np.fill_diagonal(self.linked, True)

    def evaluate(self, pc):
        start = pc[self.section] + self.offset
        first = start // lm.CACHE_LINE_BYTES
        result = {}
        for extra in LOOKAHEAD:
            n = (start + self.length + extra - 1) // lm.CACHE_LINE_BYTES - first + 1
            index = np.repeat(np.arange(len(n)), n)
            lines = (first + n - n.cumsum())[index] + np.arange(len(index))
            metrics = _pressure(self.window[index], lines, self.owner[index], self.weight[index], self.linked)
            result.update({f"co_{extra}_{k}": v for k, v in metrics.items()})
        return result
