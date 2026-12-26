# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Estimate forward-read waits between demand refills on measured peak frames."""

from collections import Counter, defaultdict
import heapq

import hot_layout as hl
import layout_compact as compact
import layout_model as lm
import layout_replay as replay


def miss_edges(runs, selectors, placement, config):
    """Count transitions from the line starting each forward read to later demand misses."""
    import numpy as np

    placement = replay.trace_placement(selectors, placement)
    state, _, _ = replay.replay(runs, selectors, placement, policy="round_robin", compute_locality=False)
    raw = np.asarray(runs, dtype=np.uint32).reshape(-1, 4)
    steps = raw[:, 3].cumsum()
    issued = ((raw[:, 2].astype(np.uint64) + config.issue_bytes - 1) // config.issue_bytes)
    elapsed = (issued * raw[:, 3]).cumsum()
    start = None
    edges = Counter()
    row = 0
    for key, line in heapq.merge(*state.refill_events_by_set):
        step = key >> lm.STEP_KEY_SHIFT
        while step >= steps[row]:
            row += 1
        name = selectors[raw[row, 0]]
        base = placement[name][0]
        offset = max(int(raw[row, 1]), line * hl.CACHE_LINE_BYTES - base)
        tick = (int(elapsed[row]) - (int(steps[row]) - step) * int(issued[row])
                + (offset - int(raw[row, 1])) // config.issue_bytes)
        if start is not None:
            source, at, first, began = start
            if name != source:
                gap = min(tick - began, config.prefetch_bytes // hl.CACHE_LINE_BYTES * config.line_cycles)
                edges[source, at, name, offset, gap] += 1
            if 0 <= (line - first) * hl.CACHE_LINE_BYTES < config.prefetch_bytes:
                continue
        start = name, offset, line, tick
    return edges


class ForwardReads:
    """Estimate the change in exposed wait on the incumbent's miss sequence."""

    def __init__(self, placement, edges, config):
        self.config = config
        self.placement = placement
        self.by_name = defaultdict(list)
        self.pairs = Counter()
        for edge, count in edges.items():
            source, _, dest, _, _ = edge
            cost = self.wait(edge, {})
            for name in (source, dest):
                self.by_name[name].append((edge, count, cost))
            self.pairs[source, dest] += count * cost

    def wait(self, edge, moved):
        source, at, dest, offset, elapsed = edge
        left = moved.get(source, self.placement[source])[0] + at
        right = moved.get(dest, self.placement[dest])[0] + offset
        distance = right // hl.CACHE_LINE_BYTES - left // hl.CACHE_LINE_BYTES
        cfg = self.config
        if 0 <= distance * hl.CACHE_LINE_BYTES < cfg.prefetch_bytes:
            return max(0, distance * cfg.line_cycles - elapsed)
        remaining = (cfg.prefetch_bytes // hl.CACHE_LINE_BYTES - 1) * cfg.line_cycles
        return cfg.startup_cycles + cfg.line_cycles + (cfg.abort_cycles if elapsed < remaining else 0)

    def saved(self, moved):
        """Score each affected transition once, including loss of existing reuse."""
        result = 0
        for name in moved:
            for edge, count, before in self.by_name.get(name, ()):
                if name == edge[2] and edge[0] in moved:
                    continue
                result += count * (before - self.wait(edge, moved))
        return result


def peak_reads(meta, targets, placement, config):
    """Aggregate tied peak frames before full per-frame candidate screening."""
    placement = replay.trace_placement(meta.selectors, placement)
    edges = Counter()
    for window in meta.windows:
        if window.frame in targets:
            runs = compact.load_compact_window_runs(meta, window)
            edges.update(miss_edges(runs, meta.selectors, placement, config))
    return ForwardReads(placement, edges, config)
