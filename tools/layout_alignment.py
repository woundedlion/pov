# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Alignment of executed code within and between transfer communities."""

import numpy as np

import layout_model as lm


WIDTHS = (8, lm.CACHE_LINE_BYTES)
SPLITS = [f"{kind}_{width}_{sign}" for width in WIDTHS
          for kind in ("entry", "split") for sign in ("loss", "gain")]
PRESSURE = ["internal_excess", "joint_excess"]


def _merge(lines, weights):
    unique, inverse = np.unique(lines, return_inverse=True)
    return unique, np.bincount(inverse.ravel(), weights=weights)


def span_lines(start, stop):
    """Expand inclusive byte spans into (span indices, physical lines)."""
    first = start // lm.CACHE_LINE_BYTES
    n = stop // lm.CACHE_LINE_BYTES - first + 1
    indices = np.repeat(np.arange(len(n)), n)
    return indices, (first + n - n.cumsum())[indices] + np.arange(len(indices))


def overflow(sets, weights):
    """Indices outside the heaviest `CACHE_WAYS` entries of each set."""
    order = np.lexsort((-weights, sets))
    ways = lm.CACHE_WAYS
    return order[ways:][sets[order[ways:]] == sets[order[:-ways]]]


def _excess(lines, weights):
    """Contact mass outside the busiest two distinct physical lines in each set."""
    return weights[overflow(lines % lm.CACHE_SETS, weights)].sum()


class ClusterAlignment:
    """Preaggregate identical spans. Keep both ends to include every crossed line."""

    def __init__(self, raw, ids, group, transfers):
        # Three mixed-radix fields avoid sorting millions of multi-column records.
        offset = raw[:, 1].astype(np.int64)
        length = raw[:, 2].astype(np.int64)
        offsets, lengths = int(offset.max()) + 1, int(length.max()) + 1
        if len(group) * offsets * lengths > np.iinfo(np.int64).max:
            raise ValueError("run coordinates exceed alignment key range")
        codes, indices = np.unique((ids * offsets + offset) * lengths + length, return_inverse=True)
        self.length = codes % lengths
        self.section, self.offset = np.divmod(codes // lengths, offsets)
        self.group = group[self.section]
        self.hits = np.bincount(indices.ravel(), weights=raw[:, 3])
        self.hits /= self.hits.sum()
        self.count = len(transfers)
        traffic = np.triu(transfers + transfers.T, 1)
        left, right = np.nonzero(traffic)
        weights = traffic[left, right]
        self.neighbors = list(zip(left, right, weights / max(1, weights.sum()), strict=True))

    def _contacts(self, start, stop):
        # Enumerate a span once, independently of its dynamic execution count.
        indices, lines = span_lines(start, stop)
        labels = self.group[indices]
        order = np.argsort(labels)
        ends = np.bincount(labels, minlength=self.count).cumsum()
        return [_merge(lines[i], self.hits[indices[i]]) for i in np.split(order, ends[:-1])]

    def evaluate(self, pc):
        start = pc[self.section] + self.offset
        stop = start + self.length - 1
        result = {}
        for width in WIDTHS:
            for kind, cost in (("entry", start % width != 0), ("split", stop // width - start // width)):
                result[f"{kind}_{width}"] = np.bincount(self.group, weights=cost * self.hits,
                                                         minlength=self.count)

        contacts = self._contacts(start, stop)
        total = sum(weights.sum() for _, weights in contacts)
        result["internal_excess"] = sum(_excess(*item) for item in contacts) / total
        joint = 0.
        for a, b, weight in self.neighbors:
            lines = np.concatenate((contacts[a][0], contacts[b][0]))
            weights = np.concatenate((contacts[a][1], contacts[b][1]))
            lines, weights = _merge(lines, weights)
            joint += weight * _excess(lines, weights) / weights.sum()
        result["joint_excess"] = joint
        return result


def changes(before, after):
    """Keep losses in a hot community visible even when another community improves."""
    values = {}
    for key in before:
        delta = after[key] - before[key]
        if key in PRESSURE:
            values[key] = float(delta)
        else:
            values[key + "_loss"] = float(np.maximum(delta, 0).sum())
            values[key + "_gain"] = float(np.maximum(-delta, 0).sum())
    return values
