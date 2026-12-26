# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Pack active flash colors and untraced fillers into phase-locked linker zones."""

from __future__ import annotations

from bisect import bisect_left, bisect_right
from collections import defaultdict
from collections.abc import Iterable, Mapping
import math
from pathlib import Path
from typing import Any

import hot_layout as hl
from layout_intervals import SectionKey, ZONE_NAMES
from layout_polish import color_stride
from layout_records import SearchDefaults
import layout_reference as lref
from teensy_budget_schema import load_budgets


class _Packer:
    """Track the linker cursor and the shared pool of untraced sections."""

    def __init__(self, ref: lref.ReferenceState, active: dict[SectionKey, int],
                 edges: Iterable[tuple[str, str, float]]) -> None:
        """Partition active color buckets and best-fit lists by zone and alignment.

        Gated sections without a color keep their reference addresses.
        """
        self.ref = ref
        self.at = ref.start
        self.zones = {zone: [] for zone in ZONE_NAMES}
        self.buckets = {zone: defaultdict(list) for zone in ZONE_NAMES}
        self.fillers = defaultdict(list)
        self.pins: list[tuple[int, SectionKey]] = []
        self.adjacency = defaultdict(float)
        for src, dst, weight in edges:
            self.adjacency[src, dst] += weight
        for zone in ZONE_NAMES:
            for key in ref.zones[zone]:
                if isinstance(key, int):
                    continue
                if key in active:
                    dest = "hot" if key in ref.gated else zone
                    self.buckets[dest][active[key]].append(key)
                elif key in ref.gated:
                    self.pins.append((ref.reference_placement[ref.selector_by_key[key]][0], key))
                else:
                    self.fillers[zone, ref.alignments[key]].append(
                        (ref.program.by_key[key].size, ref.label_by_key[key])
                    )
        for pool in self.fillers.values():
            pool.sort()
        self.pins.sort(reverse=True)

    def _fill(self, zone: str, target: int) -> None:
        """Fill a gap with the largest aligned inputs that fit, then pad the remainder."""
        while self.at < target:
            best = None
            for (source, alignment), pool in self.fillers.items():
                if not pool or (zone == "cold" and source != "cold"):
                    continue
                start = hl.align_up(self.at, alignment)
                i = bisect_right(pool, target - start, key=lambda item: item[0]) - 1
                if i < 0:
                    continue
                size, _ = pool[i]
                rank = (size, source == zone, -start)
                if best is None or rank > best[0]:
                    best = (rank, pool, i, start)
            if best is None:
                self.zones[zone].append(target - self.at)
                self.at = target
                break
            _, pool, i, start = best
            size, label = pool.pop(i)
            self.zones[zone].append(label)
            self.at = start + size

    def _flush(self, zone: str) -> None:
        """Place the zone's unused fillers in descending alignment order."""
        for (source, alignment), pool in sorted(self.fillers.items(), reverse=True):
            if source != zone:
                continue
            for size, label in pool:
                self.zones[zone].append(label)
                self.at = hl.align_up(self.at, alignment) + size
            pool.clear()

    def _place(self, zone: str, key: SectionKey) -> None:
        """Append an input that starts at the cursor."""
        self.zones[zone].append(self.ref.label_by_key[key])
        self.at += self.ref.program.by_key[key].size

    def _nearest(self, zone: str, occupied: list[int]) -> tuple[int, int, list[SectionKey]] | None:
        """Return the next color whose inputs fit before a pinned section, its address and those inputs."""
        cursor = hl.align_up(self.at, hl.CACHE_LINE_BYTES)
        current = cursor // hl.CACHE_LINE_BYTES % hl.CACHE_SETS
        first = bisect_left(occupied, current)
        limit = self.pins[-1][0] if zone == "hot" and self.pins else math.inf
        for color in occupied[first:] + occupied[:first]:
            target = cursor + (color - current) % hl.CACHE_SETS * hl.CACHE_LINE_BYTES
            keys = [key for key in self.buckets[zone][color]
                    if target + self.ref.program.by_key[key].size <= limit]
            if keys:
                return color, target, keys
        return None

    def _sweep(self, zone: str) -> int:
        """Visit the nearest occupied colors and return the last active line boundary."""
        buckets = self.buckets[zone]
        occupied = sorted(buckets)
        previous = None
        while occupied or (zone == "hot" and self.pins):
            nearest = self._nearest(zone, occupied)
            if nearest is None:
                target, key = self.pins.pop()
                self._fill(zone, target)
                self._place(zone, key)
                previous = self.ref.selector_by_key[key]
                continue
            color, target, fitting = nearest
            self._fill(zone, target)
            bucket = buckets[color]

            def priority(key: SectionKey) -> tuple[int, float, int]:
                """Prefer immediate access to deep buckets, then hot edges and large inputs."""
                size = self.ref.program.by_key[key].size
                following = hl.align_up(target + size, hl.CACHE_LINE_BYTES)
                next_color = following // hl.CACHE_LINE_BYTES % hl.CACHE_SETS
                depth = len(buckets.get(next_color, ())) - int(color == next_color)
                edge = self.adjacency.get((previous, self.ref.selector_by_key[key]), 0.0)
                return depth, edge, size

            key = max(fitting, key=priority)
            bucket.remove(key)
            if not bucket:
                occupied.remove(color)
            self._place(zone, key)
            previous = self.ref.selector_by_key[key]
        return hl.align_up(self.at, hl.CACHE_LINE_BYTES) if previous is not None else 0

    def run(self) -> None:
        """Separate active lines from fixed blocks and lock both block phases."""
        hot_tail = self._sweep("hot")
        self._flush("hot")
        warm_tail = self._sweep("warm")
        self._fill("warm", max(hot_tail, warm_tail))
        self._flush("warm")
        self._fill("warm", self.at + (self.ref.ref_warm_end - self.at) % hl.CACHE_WAY_BYTES)

        # The phase lock preserves every intermediate input's alignment gap.
        self.at += self.ref.cold_offset
        cold_tail = self._sweep("cold")
        self._fill("cold", cold_tail)
        self._flush("cold")
        self._fill("cold", self.at + (self.ref.ref_cold_end - self.at) % hl.CACHE_WAY_BYTES)


def pack_colored_zones(
    ref_state: lref.ReferenceState,
    colors: Mapping[str, int],
    *,
    max_added_padding_bytes: int = SearchDefaults.max_added_padding_bytes,
    flash_bytes: int = 0,
    edges: Iterable[tuple[str, str, float]] = (),
    pin_gated: bool = False,
) -> dict[str, Any]:
    """Build a verified Schema 2 recipe from active selector colors and reference flash usage.

    `pin_gated` keeps gated sections, which then take no color, at their reference addresses.
    """
    ref = ref_state
    active = {}
    for selector, color in colors.items():
        key = ref.key_by_selector.get(selector)
        if key is None or key in active:
            raise hl.LayoutError(f"unknown or repeated active selector {selector}")
        if type(color) is not int or not 0 <= color < hl.CACHE_SETS:
            raise hl.LayoutError(f"invalid color for {selector}")
        if hl.CACHE_WAY_BYTES % ref.alignments[key] or color % color_stride(ref, selector):
            raise hl.LayoutError(f"illegal alignment for {selector} at color {color}")
        active[key] = color
    if pin_gated and not ref.gated.isdisjoint(active):
        raise hl.LayoutError("active color for pinned gated section")
    if not pin_gated and not ref.gated.issubset(active):
        raise hl.LayoutError("missing active color for gated section")

    packer = _Packer(ref, active, edges)
    packer.run()
    added = packer.at - ref.ref_cold_end
    if added > max_added_padding_bytes:
        raise hl.LayoutError(f"layout adds {added} bytes, padding budget is {max_added_padding_bytes}")
    budgets = load_budgets(Path(__file__).with_name("teensy_budgets.json"))
    limit = budgets["phantasm"]["regions"]["flash"]["max_bytes"]
    if flash_bytes + added >= limit:
        raise hl.LayoutError(f"layout exceeds flash budget ({flash_bytes + added} >= {limit})")

    recipe = {
        "schema": 2,
        "solver_version": lref.SCHEMA2_SOLVER_VERSION,
        "inputs": {label: ref.input_record(key) for key, label in ref.label_by_key.items()},
        "zones": packer.zones,
        "phase_locks": {
            "hot_start_mod_16k": ref.start % hl.CACHE_WAY_BYTES,
            "warm_end_mod_16k": ref.ref_warm_end % hl.CACHE_WAY_BYTES,
            "cold_end_mod_16k": ref.ref_cold_end % hl.CACHE_WAY_BYTES,
        },
    }
    try:
        resolved = lref.resolve_recipe_against_reference(ref, recipe)
    except hl.RecipeDrift as exc:
        raise hl.LayoutError(f"packed recipe drift: {exc}") from exc
    for key, color in active.items():
        selector = ref.selector_by_key[key]
        address, _ = resolved.placement[selector]
        if address % hl.CACHE_WAY_BYTES != color * hl.CACHE_LINE_BYTES:
            raise hl.LayoutError(f"packed address does not match color for {selector}")
    return recipe
