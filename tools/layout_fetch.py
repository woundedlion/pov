# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Relocate predicted transfers and measure exposed flash latency for a compact window."""

from __future__ import annotations

from bisect import bisect_right

import layout_native as native
import layout_replay as replay
from teensy_memory import region_for_address


class FetchWindow:
    """One flash trace with selector-relative instructions and direct destinations."""

    def __init__(self, program, selectors, runs):
        import numpy as np

        self.selectors = tuple(selectors)
        if not selectors or len(set(selectors)) != len(selectors):
            raise ValueError("expected unique flash selectors")
        source = replay._trace_placement(selectors, program.placement)
        self.sizes = [source[name][1] for name in selectors]
        starts = [source[name][0] for name in selectors]
        order = sorted(range(len(starts)), key=starts.__getitem__)
        addresses = [starts[i] for i in order]
        raw = np.asarray(runs)
        if raw.dtype.kind not in "iu" or not raw.size or raw.min() < 0 or raw.max() > 0xffffffff:
            raise ValueError("invalid compact runs")
        self.runs = np.ascontiguousarray(raw, dtype=np.uint32).reshape(-1, 4)
        sid, offset, length, repeat = self.runs.T
        if (sid.max() >= len(selectors) or not length.all() or not repeat.all()
                or ((offset | length) & 1).any()
                or (offset.astype(np.uint64) + length > np.asarray(self.sizes)[sid]).any()):
            raise ValueError("invalid compact span")

        sites = []
        targets = []
        for index, start in enumerate(starts):
            stop = start + self.sizes[index]
            first, last = np.searchsorted(program.pc, [start, stop])
            for site in range(first, last):
                pc = int(program.pc[site])
                width = int(program.width[site])
                if pc + width > stop:
                    raise ValueError("selector cuts a branch instruction")
                target = int(program.target[site])
                pos = bisect_right(addresses, target) - 1
                if pos >= 0:
                    dest = order[pos]
                    delta = target - starts[dest]
                    if delta < self.sizes[dest]:
                        targets.append((len(sites), dest, delta))
                sites.append((index, pc - start, width, program.kind[site], 0))
        self.sites = np.asarray(sites, dtype=np.uint32).reshape(-1, 5)
        self.targets = np.asarray(targets, dtype=np.uint32).reshape(-1, 3).T
        self.control = None

    def _bases(self, placement):
        spans = replay._trace_placement(self.selectors, placement)
        bases = []
        for name, size in zip(self.selectors, self.sizes, strict=True):
            addr, extent = spans[name]
            if (size != extent or addr % 2 or region_for_address(addr) != "FLASH"
                    or region_for_address(addr + size - 1) != "FLASH"):
                raise ValueError(f"invalid relocated flash span {name!r}")
            bases.append(addr)
        return tuple(bases)

    def _simulate(self, bases, config):
        import numpy as np

        addresses = np.asarray(bases, dtype=np.uint32)
        indices, destinations, offsets = self.targets
        sites = self.sites.copy()
        sites[indices, 4] = addresses[destinations] + offsets
        return native.fetch_replay(self.runs, addresses, sites, config)

    def simulate(self, placement, config=None):
        """Return the hardware hypothesis counters for one placement."""
        return self._simulate(self._bases(placement), config or native.FetchConfig())

    def features(self, control, candidate, config=None):
        """Compare cold windows in microseconds at the benchmark's 600 MHz."""
        config = config or native.FetchConfig()
        bases = self._bases(control)
        if self.control is None or self.control[:2] != (bases, config):
            self.control = bases, config, self._simulate(bases, config)
        before = self.control[2]
        after = self.simulate(candidate, config)
        return dict(flash_stall_us_saved=(before.stall_cycles - after.stall_cycles) / 600,
                    flash_busy_us_saved=(before.busy_cycles - after.busy_cycles) / 600,
                    flash_aborts_saved=before.aborts - after.aborts,
                    flash_buffer_hits_gained=after.buffer_hits - before.buffer_hits,
                    speculative_misses_saved=before.speculative_misses - after.speculative_misses)


def fetch_window(program, selectors, runs):
    """Bind the ordered runs to decoded sites in the original ELF."""
    return FetchWindow(program, selectors, runs)
