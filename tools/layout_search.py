# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Global flash coloring, local interval search and finalist relink verification."""

from __future__ import annotations

from array import array
from collections import Counter, defaultdict
from collections.abc import Iterable, Mapping, Sequence
from concurrent.futures import ProcessPoolExecutor
import copy
from dataclasses import dataclass, field, replace
from functools import cached_property, lru_cache
import gc
import hashlib
from importlib import metadata
import json
import math
import os
from pathlib import Path
import random
import re
import struct
import tempfile
import time
from typing import Any

import armv7m_trace as at
import hot_layout as hl
import layout_audit
import layout_cache as lc
import layout_frontier
import layout_calibration
import layout_index
import layout_native
from layout_population import VARIANTS as SEARCH_VARIANTS
import layout_replay
import layout_model as lm
import layout_qualify as lq
import layout_records as lr
from teensy_memory import region_for_address

ZONE_NAMES = ("hot", "warm", "cold")
ZONE_RANK = {"hot": 0, "warm": 1, "cold": 2}
SOLVER_VERSION = "seeded-local-search-1.0"
SCHEMA2_SOLVER_VERSION = "trg-cpsat-2.0"
DEFAULT_POLICY_VERSION = "schema1-headroom-v1"

SEARCH_CODE: tuple[str, ...] = (
    "layout_search.py", "layout_model.py", "layout_records.py", "hot_layout.py",
    "layout_trg.py", "layout_cpsat.py", "layout_pack.py", "layout_polish.py", "layout_replay.py",
    "layout_population.py", "layout_telemetry.py", "layout_calibration.py", "layout_frontier.py",
    "layout_native.py", "layout_index.py", "layout_neighborhood.py",
    "teensy_memory.py", "teensy_budget_schema.py", "teensy_budgets.json",
)


def effective_margin(model: lr.ModelRecord, requested: float | None) -> float | None:
    """Keep an explicitly requested margin at least as tight as the validated margin."""
    if requested is not None and (not math.isfinite(requested) or requested < 0):
        raise ValueError("minimum margin must be finite and non-negative")
    if not model.calibrated:
        return requested
    return max(requested or 0.0, layout_calibration.proposed_margin_us(model))

def solver_identity(solver: str) -> dict[str, str | None]:
    """Keep stage and candidate caches separate across code and optional solver changes."""
    try:
        version = metadata.version("ortools") if solver == "cpsat" else None
    except metadata.PackageNotFoundError:
        version = None
    return {"code": lc.code_digest(SEARCH_CODE), "ortools_version": version,
            "native_backend": layout_native.build_digest(), "index": str(layout_index.INDEX_VERSION)}


SectionKey = tuple[hl.Origin, str]
ZoneEntry = SectionKey | int


def _align_up(address: int, alignment: int) -> int:
    return (address + alignment - 1) // alignment * alignment


@dataclass(frozen=True)
class SyntheticProgram:
    """Minimal `hot_layout.Program` stand-in for offline recipe resolution and tests."""

    sections: tuple[hl.Section, ...]
    by_key: Mapping[SectionKey, hl.Section]


@dataclass(frozen=True)
class ReferenceState:
    """Frozen post-grouping reference zones, section metadata and flash placement."""

    program: Any
    zones: dict[str, list[ZoneEntry]]
    alignments: dict[SectionKey, int]
    owners: dict[SectionKey, set[str]]
    gated: frozenset[SectionKey]
    start: int
    cold_offset: int
    selector_by_key: dict[SectionKey, str]
    key_by_selector: dict[str, SectionKey]
    label_by_key: dict[SectionKey, str]
    digest_by_key: dict[SectionKey, str]
    extra_placement: dict[str, tuple[int, int]]
    reference_placement: lm.Placement
    parent_layout_sha256: str
    gated_by_effect: dict[str, frozenset[SectionKey]]
    ref_warm_end: int
    ref_cold_end: int
    probe_inter: tuple[SectionKey, ...] = ()
    hot_sets: dict[str, hl.EffectHotSet] | None = None
    warm: list[SectionKey] | None = None
    warm_sets: dict[str, hl.EffectHotSet] | None = None

    @cached_property
    def relocation_index(self) -> dict[str, SectionKey | None]:
        return hl._input_index(self.program, self.alignments)


def _assign_unique_labels(
    keys: Sequence[SectionKey],
    selector_by_key: Mapping[SectionKey, str],
    preferred_labels: Mapping[SectionKey, str] | None = None,
) -> dict[SectionKey, str]:
    used: set[str] = set()
    labels: dict[SectionKey, str] = {}
    for key in keys:
        if preferred_labels and key in preferred_labels:
            base = preferred_labels[key]
        else:
            sel = selector_by_key[key]
            raw_tail = sel.rpartition("|")[2] or sel
            cleaned = re.sub(r"^\.text\.(?:hot|unlikely)\.", "", raw_tail)
            cleaned = re.sub(r"[^A-Za-z0-9_]+", "_", cleaned).strip("_")
            base = cleaned or "sec"
        candidate = base
        suffix = 2
        while candidate in used:
            candidate = f"{base}_{suffix}"
            suffix += 1
        used.add(candidate)
        labels[key] = candidate
    return labels


def compute_zones_placement(
    program: Any,
    zones: Mapping[str, Sequence[ZoneEntry]],
    alignments: Mapping[SectionKey, int],
    start: int,
    *,
    selector_by_key: Mapping[SectionKey, str],
    reference_cold: Sequence[ZoneEntry] | None = None,
    cold_consumed_in_ref: int | None = None,
    cold_offset: int = 0,
    extra_placement: Mapping[str, tuple[int, int]] | None = None,
    ref_warm_end: int | None = None,
    ref_cold_end: int | None = None,
) -> tuple[lm.Placement, int]:
    """Place `hot`, `warm` and full `cold` order from `start`, returning `(placement, padding_bytes)`."""
    placement: lm.Placement = dict(extra_placement or {})
    padding_bytes = 0
    cursor = start

    for zone_name in ("hot", "warm"):
        for entry in zones.get(zone_name, ()):
            if isinstance(entry, int):
                padding_bytes += entry
                cursor += entry
                continue
            aligned = _align_up(cursor, alignments[entry])
            padding_bytes += aligned - cursor
            size = int(program.by_key[entry].size)
            sel = selector_by_key[entry]
            if sel in placement:
                raise hl.LayoutError(f"duplicate physical placement for {sel!r}")
            placement[sel] = (aligned, size)
            cursor = aligned + size

    warm_end = cursor
    cursor += cold_offset
    cold_entries = list(zones.get("cold", ()))
    if reference_cold is not None and cold_consumed_in_ref is not None:
        cold_entries = cold_entries + list(reference_cold[cold_consumed_in_ref:])

    for entry in cold_entries:
        if isinstance(entry, int):
            padding_bytes += entry
            cursor += entry
            continue
        aligned = _align_up(cursor, alignments[entry])
        padding_bytes += aligned - cursor
        size = int(program.by_key[entry].size)
        sel = selector_by_key[entry]
        if sel in placement:
            raise hl.LayoutError(f"duplicate physical placement for {sel!r}")
        placement[sel] = (aligned, size)
        cursor = aligned + size

    if ref_warm_end is not None and ref_cold_end is not None:
        for sel, (addr, size) in (extra_placement or {}).items():
            if sel.startswith("itcm:") or region_for_address(addr) != "FLASH" or addr < ref_warm_end:
                continue
            shift = cursor - ref_cold_end if addr >= ref_cold_end else warm_end - ref_warm_end
            if shift % hl.CACHE_WAY_BYTES:
                raise hl.RecipeDrift("fixed flash block changed cache phase")
            placement[sel] = (addr + shift, size)
    return placement, padding_bytes


def _placement_digest(
    zones: Mapping[str, Sequence[ZoneEntry]],
    placement: Mapping[str, tuple[int, int]],
    selector_by_key: Mapping[SectionKey, str],
) -> str:
    serial_zones = {
        z: [entry if isinstance(entry, int) else selector_by_key[entry] for entry in entries]
        for z, entries in zones.items()
    }
    payload = {
        "zones": serial_zones,
        "placement": {k: [addr, size] for k, (addr, size) in sorted(placement.items())},
    }
    encoded = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(encoded).hexdigest()


def _reference_extras(program, incumbent, movable, alignments, start, probe_inter, warm_end, cold_end):
    """Rebase the incumbent's fixed blocks to un-reciped boundaries, honoring input alignment."""
    extras = {sel: span for sel, span in incumbent.items() if sel not in movable}
    inter = set(probe_inter)
    middle, tail = warm_end, cold_end
    for sec in sorted(program.sections, key=lambda section: section.address):
        if sec.output != hl.FLASH_OUTPUT or sec.address < start:
            continue
        sel = hl.input_name(sec.key)
        if sel not in extras:
            continue
        if sec.key in inter:
            at = _align_up(middle, alignments[sec.key])
            middle = at + sec.size
        else:
            if sec.name == ".init":
                tail = _align_up(tail, 4)
            at = _align_up(tail, alignments[sec.key])
            tail = at + sec.size
        extras[sel] = (at, sec.size)

    # The trailing stub island follows .fini, ahead of preinit/init arrays.
    fini = [addr + size for sel, (addr, size) in extras.items() if sel.endswith("|.fini")]
    if fini:
        shift = _align_up(max(fini), 8) - _align_up(max(
            addr + size for sel, (addr, size) in incumbent.items() if sel.endswith("|.fini")), 8)
        for sel, (addr, size) in incumbent.items():
            if sel.startswith("veneer:") or sel.endswith(("|.preinit_array", "|.init_array")):
                extras[sel] = (addr + shift, size)
    return extras


def build_reference_state(
    program: hl.Program,
    symbols: Mapping[str, int],
    effects: list[str],
    alignments: Mapping[SectionKey, int],
    *,
    extra_placement: Mapping[str, tuple[int, int]] | None = None,
    incumbent_placement: lm.Placement | None = None,
) -> ReferenceState:
    """Compute post-grouping reference zones (`hot`, `warm`, `cold`) and placement."""
    if hl.START_SYMBOL not in symbols:
        raise hl.LayoutError(f"probe map defines no {hl.START_SYMBOL}")
    start = int(symbols[hl.START_SYMBOL])
    align_dict = dict(alignments)
    hot_sets = program.hot_sets(effects)
    warm = program.warm(hot_sets, hl.column_range(dict(symbols)))
    warm_sets = program.warm_sets(effects, warm, hot_sets)
    order, warm_order = hl.plan_layout(program, hot_sets, warm, warm_sets, align_dict, start)
    hl.group_sampling_callbacks(program, hot_sets, order, align_dict, start)
    hl.group_shared_shaders(program, hot_sets, order, align_dict, start)

    owners: dict[SectionKey, set[str]] = {}
    for groups in (hot_sets, warm_sets):
        for effect, group in groups.items():
            for _, key in group.ranked:
                owners.setdefault(key, set()).add(effect.partition(".")[0])
    gated = frozenset(key for group in hot_sets.values() for key in group.gated)
    used = {entry for entry in order if not isinstance(entry, int)} | {
        entry for entry in warm_order if not isinstance(entry, int)
    }
    cold = hl.cold_sections(program, used)
    probe_inter = hl.probe_intermediate(program, start)
    zones: dict[str, list[ZoneEntry]] = {
        "hot": list(order),
        "warm": list(warm_order),
        "cold": cold,
    }
    all_keys = [
        entry
        for zone_name in ZONE_NAMES
        for entry in zones[zone_name]
        if not isinstance(entry, int)
    ]
    selector_by_key = {key: hl.input_name(key) for key in all_keys}
    key_by_selector = {sel: key for key, sel in selector_by_key.items()}
    digest_by_key = {
        key: hashlib.sha256(hl.input_name(key).encode("utf-8")).hexdigest()
        for key in all_keys
    }
    label_by_key = _assign_unique_labels(all_keys, selector_by_key)
    warm_end, cold_start, cold_end = hl.layout_bounds(program, zones, align_dict, start, probe_inter)
    cold_offset = cold_start - warm_end
    if incumbent_placement is not None:
        extra_placement = _reference_extras(
            program, incumbent_placement, key_by_selector, align_dict, start, probe_inter, warm_end, cold_end,
        )
    placement, _ = compute_zones_placement(
        program,
        zones,
        align_dict,
        start,
        selector_by_key=selector_by_key,
        cold_offset=cold_offset,
        extra_placement=extra_placement,
    )
    digest = _placement_digest(zones, placement, selector_by_key)
    return ReferenceState(
        program=program,
        zones=zones,
        alignments=align_dict,
        owners=owners,
        gated=gated,
        gated_by_effect={name: frozenset(hs.gated) for name, hs in hot_sets.items()},
        hot_sets=hot_sets,
        warm=warm,
        warm_sets=warm_sets,
        ref_warm_end=warm_end,
        ref_cold_end=cold_end,
        probe_inter=probe_inter,
        start=start,
        cold_offset=cold_offset,
        selector_by_key=selector_by_key,
        key_by_selector=key_by_selector,
        label_by_key=label_by_key,
        digest_by_key=digest_by_key,
        extra_placement=dict(extra_placement or {}),
        reference_placement=placement,
        parent_layout_sha256=digest,
    )


def _parse_selector_to_key(selector: str) -> SectionKey:
    if selector.count("|") == 2:
        path, member, sec_name = selector.split("|")
        return (hl.Origin(path, member), sec_name)
    return (hl.Origin("src/Phantasm.ino.cpp.o", ""), selector)


def build_reference_zones(
    zones: Mapping[str, Sequence[str | SectionKey | int]],
    sizes: Mapping[str | SectionKey, int],
    alignments: Mapping[str | SectionKey, int],
    *,
    owners: Mapping[str | SectionKey, Iterable[str]] | None = None,
    gated: Iterable[str | SectionKey] = (),
    gated_by_effect: Mapping[str, Iterable[str | SectionKey]] | None = None,
    start: int = 0x60010000,
    cold_offset: int = 0,
    extra_placement: Mapping[str, tuple[int, int]] | None = None,
    preferred_labels: Mapping[str | SectionKey, str] | None = None,
) -> ReferenceState:
    """Construct a `ReferenceState` directly from zone lists without invoking binutils."""
    norm_zones: dict[str, list[ZoneEntry]] = {"hot": [], "warm": [], "cold": []}
    selector_by_key: dict[SectionKey, str] = {}
    key_by_raw: dict[str | SectionKey, SectionKey] = {}
    ordered_keys: list[SectionKey] = []

    for zone_name in ZONE_NAMES:
        for item in zones.get(zone_name, ()):
            if isinstance(item, int):
                norm_zones[zone_name].append(item)
                continue
            if isinstance(item, tuple) and len(item) == 2 and isinstance(item[0], hl.Origin):
                key = item
                sel = hl.input_name(key)
            else:
                sel = str(item)
                key = _parse_selector_to_key(sel)
            if key in selector_by_key:
                raise ValueError(f"duplicate section key in reference zones: {sel!r}")
            selector_by_key[key] = sel
            key_by_raw[item] = key
            key_by_raw[sel] = key
            key_by_raw[key] = key
            ordered_keys.append(key)
            norm_zones[zone_name].append(key)

    def resolve_key(raw: str | SectionKey) -> SectionKey:
        if raw in key_by_raw:
            return key_by_raw[raw]
        if isinstance(raw, str):
            parsed = _parse_selector_to_key(raw)
            if parsed in selector_by_key:
                return parsed
        raise KeyError(f"unknown section identifier {raw!r}")

    sections: list[hl.Section] = []
    align_dict: dict[SectionKey, int] = {}
    for key in ordered_keys:
        sel = selector_by_key[key]
        size_val = sizes.get(key, sizes.get(sel))
        align_val = alignments.get(key, alignments.get(sel))
        if size_val is None or int(size_val) <= 0:
            raise ValueError(f"positive size required for {sel!r}")
        if align_val is None or int(align_val) <= 0:
            raise ValueError(f"positive alignment required for {sel!r}")
        sections.append(hl.Section(hl.FLASH_OUTPUT, key[1], key[0], 0, int(size_val)))
        align_dict[key] = int(align_val)

    # Ensure Phantasm marker section exists if callers run hl.apply_recipe directly.
    has_phantasm_obj = any(
        s.origin.path.replace("\\", "/").endswith("Phantasm.ino.cpp.o") for s in sections
    )
    if not has_phantasm_obj:
        marker = hl.Section(
            ".data",
            ".data.phantasm_marker",
            hl.Origin("src/Phantasm.ino.cpp.o", ""),
            0,
            4,
        )
        sections_all = (*sections, marker)
    else:
        sections_all = tuple(sections)

    program = SyntheticProgram(
        sections=sections_all,
        by_key={sec.key: sec for sec in sections_all},
    )
    owners_dict: dict[SectionKey, set[str]] = {}
    if owners:
        for raw_k, effs in owners.items():
            owners_dict[resolve_key(raw_k)] = {str(e) for e in effs}

    gated_set = frozenset(resolve_key(raw_g) for raw_g in gated)
    if gated_by_effect is not None:
        gates = {name: frozenset(map(resolve_key, keys)) for name, keys in gated_by_effect.items()}
        gated_set = frozenset(key for group in gates.values() for key in group)
    else:
        grouped = defaultdict(set)
        for key in gated_set:
            for name in owners_dict.get(key) or ("unowned",):
                grouped[name].add(key)
        gates = {name: frozenset(group) for name, group in grouped.items()}
    warm_end, _, cold_end = hl.layout_bounds(program, norm_zones, align_dict, start, (), cold_offset)
    pref_labels: dict[SectionKey, str] = {}
    if preferred_labels:
        for raw_k, lbl in preferred_labels.items():
            pref_labels[resolve_key(raw_k)] = str(lbl)
    else:
        for key, sel in selector_by_key.items():
            if "|" not in sel and re.fullmatch(r"[A-Za-z0-9_]+", sel):
                pref_labels[key] = sel

    label_by_key = _assign_unique_labels(ordered_keys, selector_by_key, pref_labels)
    digest_by_key = {
        key: hashlib.sha256(hl.input_name(key).encode("utf-8")).hexdigest()
        for key in ordered_keys
    }
    key_by_selector = {sel: key for key, sel in selector_by_key.items()}
    for key in ordered_keys:
        key_by_selector.setdefault(hl.input_name(key), key)

    placement, _ = compute_zones_placement(
        program,
        norm_zones,
        align_dict,
        start,
        selector_by_key=selector_by_key,
        cold_offset=cold_offset,
        extra_placement=extra_placement,
    )
    digest = _placement_digest(norm_zones, placement, selector_by_key)
    return ReferenceState(
        program=program,
        zones=norm_zones,
        alignments=align_dict,
        owners=owners_dict,
        gated=gated_set,
        gated_by_effect=gates,
        ref_warm_end=warm_end,
        ref_cold_end=cold_end,
        start=start,
        cold_offset=cold_offset,
        selector_by_key=selector_by_key,
        key_by_selector=key_by_selector,
        label_by_key=label_by_key,
        digest_by_key=digest_by_key,
        extra_placement=dict(extra_placement or {}),
        reference_placement=placement,
        parent_layout_sha256=digest,
    )


ReferenceZones = build_reference_zones


@dataclass(frozen=True)
class ResolvedRecipe:
    """Validated recipe, resolved placement and changes from the reference."""

    recipe: dict[str, Any]
    zones: dict[str, list[ZoneEntry]]
    placement: lm.Placement
    padding_bytes: int
    moved_bytes: int
    changed_selectors: frozenset[str]
    canonical_key: tuple[Any, ...]


def resolve_recipe_against_reference(
    ref_state: ReferenceState,
    recipe: Mapping[str, Any],
) -> ResolvedRecipe:
    """Resolve a partial or complete recipe against the probe-derived reference."""
    if (type(recipe.get("schema", 1)) is int and recipe.get("schema", 1) == 1
            and not recipe.get("intervals") and not recipe.get("inputs")):
        ref_padding = compute_zones_placement(
            ref_state.program,
            ref_state.zones,
            ref_state.alignments,
            ref_state.start,
            selector_by_key=ref_state.selector_by_key,
            cold_offset=ref_state.cold_offset,
            extra_placement=ref_state.extra_placement,
        )[1]
        return ResolvedRecipe(
            recipe={"schema": 1, "inputs": {}, "intervals": []},
            zones={z: list(entries) for z, entries in ref_state.zones.items()},
            placement=dict(ref_state.reference_placement),
            padding_bytes=ref_padding,
            moved_bytes=0,
            changed_selectors=frozenset(),
            canonical_key=(1,),
        )

    keys = hl.recipe_inputs(
        recipe,
        ref_state.program,
        ref_state.alignments,
        ref_state.owners,
        ref_state.gated,
    )
    if recipe["schema"] == 2:
        resolved_zones = hl.complete_order(
            recipe, keys, ref_state.program, ref_state.alignments, ref_state.zones,
            ref_state.start, ref_state.gated_by_effect, ref_state.probe_inter,
            None if ref_state.probe_inter else ref_state.cold_offset,
        )
        cold_consumed = None
        canonical_key = (2,) + tuple(tuple(
            (0, key) if isinstance(key, int) else (1, ref_state.selector_by_key[key])
            for key in resolved_zones[name]
        ) for name in ZONE_NAMES)
    else:
        resolved_zones = hl.recipe_order(
            recipe, keys, ref_state.program, ref_state.alignments, ref_state.zones, ref_state.start,
        )
        cold_consumed = 0
        for group in recipe["intervals"]:
            if group["zone"] == "cold":
                first_key = keys[group["before"][0]]
                idx = ref_state.zones["cold"].index(first_key)
                cold_consumed = max(cold_consumed, idx + len(group["before"]))
        canonical_key = (1,) + tuple(
            (
                ZONE_RANK.get(group["zone"], 99),
                group["anchor"],
                tuple(ref_state.selector_by_key[keys[lbl]] for lbl in group["before"]),
                tuple(ref_state.selector_by_key[keys[lbl]] for lbl in group["after"]),
            )
            for group in recipe["intervals"]
        )

    placement, padding_bytes = compute_zones_placement(
        ref_state.program,
        resolved_zones,
        ref_state.alignments,
        ref_state.start,
        selector_by_key=ref_state.selector_by_key,
        reference_cold=ref_state.zones["cold"],
        cold_consumed_in_ref=cold_consumed,
        ref_warm_end=ref_state.ref_warm_end,
        ref_cold_end=ref_state.ref_cold_end,
        cold_offset=ref_state.cold_offset,
        extra_placement=ref_state.extra_placement,
    )
    changed = frozenset(
        sel
        for sel, span in placement.items()
        if ref_state.reference_placement.get(sel) != span
    )
    if recipe["schema"] == 1 and recipe.get("allow_gated") and ref_state.gated:
        moved = {ref_state.key_by_selector.get(sel) for sel in changed}
        affected = {name: gate for name, gate in ref_state.gated_by_effect.items()
                    if not moved.isdisjoint(gate)}
        addresses = {k: placement[ref_state.selector_by_key[k]][0] for k in ref_state.gated}
        hl.check_gate_lines(affected, addresses, ref_state.program, hl.LayoutError)
    moved_bytes = sum(placement[sel][1] for sel in changed)
    return ResolvedRecipe(
        recipe=copy.deepcopy(dict(recipe)),
        zones=resolved_zones,
        placement=placement,
        padding_bytes=padding_bytes,
        moved_bytes=moved_bytes,
        changed_selectors=changed,
        canonical_key=canonical_key,
    )


@dataclass(frozen=True)
class IncumbentCheckResult:
    """Whole-recipe incumbent compatibility verdict against `ref_state`."""

    compatible: bool
    status: str
    resolved: ResolvedRecipe | None
    reason: str | None = None


def check_incumbent_recipe(
    ref_state: ReferenceState,
    recipe: Mapping[str, Any],
) -> IncumbentCheckResult:
    """Check whole incumbent recipe compatibility without partial patch stacking."""
    try:
        phase = recipe.get("departure")
        if recipe.get("schema") == 1 and phase and ref_state.hot_sets is not None:
            if phase["effect"] not in ref_state.hot_sets:
                raise hl.RecipeDrift("departure effect unavailable")
            hot, warm, prefix, _ = hl.phase_order(
                ref_state.program, ref_state.hot_sets, ref_state.warm_sets, ref_state.warm,
                ref_state.alignments, ref_state.start, phase, recipe=recipe,
            )
            cold = hl.cold_sections(ref_state.program, set(hot) | set(warm) | set(prefix))
            zones = {"hot": hot, "warm": warm, "cold": prefix + cold}
            end, start, tail = hl.layout_bounds(
                ref_state.program, zones, ref_state.alignments, ref_state.start, ref_state.probe_inter
            )
            extras = _reference_extras(
                ref_state.program, ref_state.reference_placement, ref_state.key_by_selector,
                ref_state.alignments, ref_state.start, ref_state.probe_inter, end, tail,
            )
            placement, padding = compute_zones_placement(
                ref_state.program, zones, ref_state.alignments, ref_state.start,
                selector_by_key=ref_state.selector_by_key, cold_offset=start - end, extra_placement=extras,
            )
            changed = frozenset(s for s, span in placement.items()
                                if ref_state.reference_placement.get(s) != span)
            resolved = ResolvedRecipe(
                dict(recipe), zones, placement, padding, sum(placement[s][1] for s in changed),
                changed, (1, ("departure", lc.digest(recipe))),
            )
        else:
            resolved = resolve_recipe_against_reference(ref_state, recipe)
    except hl.RecipeDrift as exc:
        return IncumbentCheckResult(
            compatible=False,
            status=f"reference layout, requalify: {exc}",
            resolved=None,
            reason=str(exc),
        )
    return IncumbentCheckResult(
        compatible=True,
        status="applied",
        resolved=resolved,
        reason=None,
    )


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


@dataclass(frozen=True)
class SearchWorkload:
    """Protected workload input to offline search and finalist verification."""

    workload_id: str
    effect: str
    trace: lr.TraceRecord | None = None
    anchor_peak_us: float | None = None
    untraced_anchor_peak_us: float | None = None
    allowances_us: Mapping[str, float] | float | None = None
    control_peaks_us: Mapping[str, float] = field(default_factory=dict)
    warmup_lines: tuple[int, ...] = ()
    calibrated: bool | None = None
    predecessor: str = "boot"
    is_transition: bool = False
    trace_path: Path | None = None
    warmup_runs: tuple[lr.ByteRun, ...] = ()
    warmup_path: Path | None = None
    warmup_frame: int | None = None


@dataclass(frozen=True)
class MovableSpan:
    """Contiguous non-gated span within one reference zone."""

    zone: str
    start_index: int
    end_index: int
    keys: tuple[SectionKey, ...]


@dataclass(frozen=True)
class LayoutDependencies:
    """Section-to-workload ownership, shared physical boundary lines and movable spans."""

    section_workloads: dict[str, frozenset[str]]
    unowned_selectors: frozenset[str]
    line_occupants: dict[int, tuple[str, ...]]
    shared_boundary_lines: dict[int, tuple[str, ...]]
    shared_line_neighbors: dict[str, frozenset[str]]
    veneer_workloads: dict[str, frozenset[str]]
    movable_spans: tuple[MovableSpan, ...]
    overlapping_workload_groups: tuple[frozenset[str], ...]
    mutually_exclusive_pairs: tuple[tuple[str, str], ...]


@dataclass(frozen=True)
class CompactWindowMeta:
    """On-disk byte-offset index for one frame window in a compact binary trace."""

    frame: int
    anchor_us: float | None
    byte_offset: int
    n_runs: int


@dataclass(frozen=True)
class CompactTraceMeta:
    """Lightweight metadata for a workload trace stored as a compact binary array on disk."""

    workload_id: str
    evidence_level: str
    trace_source: str
    device_validated: bool
    has_device_observation: bool
    control_flow_matched: bool
    render_output_matched: bool
    simulator_self_check_only: bool
    unknowns: tuple[str, ...]
    selectors: tuple[str, ...]
    windows: tuple[CompactWindowMeta, ...]
    edges: tuple[tuple[str, str, float], ...]
    runs_bin_path: Path


def _atomic_write_json_search(path: Path, payload: Mapping[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.tmp-{os.getpid()}")
    tmp.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    os.replace(tmp, path)


def _ensure_compact_trace(trace_path: Path, cache_dir: Path) -> CompactTraceMeta:
    """Convert a `.json`/`.json.gz` trace once into a compact binary `runs.bin` + tiny `meta.json`."""
    st = trace_path.stat()
    key_str = f"{trace_path.resolve()}|{st.st_size}|{st.st_mtime_ns}"
    digest = hashlib.sha256(key_str.encode("utf-8")).hexdigest()[:16]
    stem = f"{trace_path.name.split('.')[0]}_{digest}"
    cache_dir.mkdir(parents=True, exist_ok=True)
    meta_path = cache_dir / f"{stem}.meta.json"
    runs_path = cache_dir / f"{stem}.runs.bin"

    if meta_path.is_file() and runs_path.is_file():
        meta = json.loads(meta_path.read_text(encoding="utf-8"))
        if (
            meta.get("schema") == 1
            and meta.get("source_size") == st.st_size
            and meta.get("source_mtime_ns") == st.st_mtime_ns
        ):
            return CompactTraceMeta(
                workload_id=str(meta["workload_id"]),
                evidence_level=str(meta["evidence_level"]),
                trace_source=str(meta["trace_source"]),
                device_validated=bool(meta["device_validated"]),
                has_device_observation=bool(meta["has_device_observation"]),
                control_flow_matched=bool(meta["control_flow_matched"]),
                render_output_matched=bool(meta["render_output_matched"]),
                simulator_self_check_only=bool(meta["simulator_self_check_only"]),
                unknowns=tuple(str(u) for u in meta.get("unknowns", ())),
                selectors=tuple(str(s) for s in meta.get("selectors", ())),
                windows=tuple(
                    CompactWindowMeta(
                        frame=int(w["frame"]),
                        anchor_us=float(w["anchor_us"]) if w.get("anchor_us") is not None else None,
                        byte_offset=int(w["byte_offset"]),
                        n_runs=int(w["n_runs"]),
                    )
                    for w in meta.get("windows", ())
                ),
                edges=tuple(
                    (str(e[0]), str(e[1]), float(e[2])) for e in meta.get("edges", ())
                ),
                runs_bin_path=runs_path,
            )

    raw = at.read_trace_json(trace_path)
    sel_to_id: dict[str, int] = {}
    selectors: list[str] = []

    def intern_sel(sel: str) -> int:
        idx = sel_to_id.get(sel)
        if idx is None:
            idx = len(selectors)
            sel_to_id[sel] = idx
            selectors.append(sel)
        return idx

    for span in raw.get("spans", ()):
        if isinstance(span, Mapping) and span.get("selector"):
            intern_sel(str(span["selector"]))
    for spath in raw.get("sampled_paths", ()):
        if isinstance(spath, Mapping):
            for span in spath.get("spans", ()):
                if isinstance(span, Mapping) and span.get("selector"):
                    intern_sel(str(span["selector"]))

    edge_counts: Counter[tuple[int, int]] = Counter()
    win_metas: list[dict[str, Any]] = []
    tmp_runs = runs_path.with_name(f".{runs_path.name}.tmp-{os.getpid()}")
    byte_offset = 0

    with tmp_runs.open("wb") as handle:
        for win in raw.get("windows", ()):
            raw_runs = win.get("runs", ())
            arr = array("I")
            prev_sid: int | None = None
            n_runs = 0
            for item in raw_runs:
                if isinstance(item, Mapping):
                    sid = intern_sel(str(item["selector"]))
                    off = int(item["offset"])
                    length = int(item["length"])
                    rep = int(item.get("repeat", 1))
                else:
                    sid = intern_sel(str(item[0]))
                    off = int(item[1])
                    length = int(item[2])
                    rep = int(item[3]) if len(item) > 3 else 1
                arr.append(sid)
                arr.append(off)
                arr.append(length)
                arr.append(rep)
                n_runs += 1
                if prev_sid is not None and sid != prev_sid:
                    edge_counts[(prev_sid, sid)] += rep
                prev_sid = sid
            arr.tofile(handle)
            win_metas.append(
                {
                    "frame": int(win["frame"]),
                    "anchor_us": float(win["anchor_us"]) if win.get("anchor_us") is not None else None,
                    "byte_offset": byte_offset,
                    "n_runs": n_runs,
                }
            )
            byte_offset += len(arr) * arr.itemsize
            del arr

    os.replace(tmp_runs, runs_path)
    edges_list = [
        [selectors[a], selectors[b], float(w)] for (a, b), w in edge_counts.items()
    ]
    meta_payload = {
        "schema": 1,
        "source_size": st.st_size,
        "source_mtime_ns": st.st_mtime_ns,
        "workload_id": str(raw["workload_id"]),
        "evidence_level": str(raw.get("evidence_level", "ordered")),
        "trace_source": str(raw.get("trace_source", "armv7em_emulator")),
        "device_validated": bool(raw.get("device_validated", False)),
        "has_device_observation": bool(raw.get("has_device_observation", False)),
        "control_flow_matched": bool(raw.get("control_flow_matched", False)),
        "render_output_matched": bool(raw.get("render_output_matched", False)),
        "simulator_self_check_only": bool(raw.get("simulator_self_check_only", False)),
        "unknowns": [str(u) for u in raw.get("unknowns", ())],
        "selectors": selectors,
        "windows": win_metas,
        "edges": edges_list,
    }
    _atomic_write_json_search(meta_path, meta_payload)
    del raw
    gc.collect()

    return CompactTraceMeta(
        workload_id=meta_payload["workload_id"],
        evidence_level=meta_payload["evidence_level"],
        trace_source=meta_payload["trace_source"],
        device_validated=meta_payload["device_validated"],
        has_device_observation=meta_payload["has_device_observation"],
        control_flow_matched=meta_payload["control_flow_matched"],
        render_output_matched=meta_payload["render_output_matched"],
        simulator_self_check_only=meta_payload["simulator_self_check_only"],
        unknowns=tuple(meta_payload["unknowns"]),
        selectors=tuple(selectors),
        windows=tuple(
            CompactWindowMeta(
                frame=w["frame"],
                anchor_us=w["anchor_us"],
                byte_offset=w["byte_offset"],
                n_runs=w["n_runs"],
            )
            for w in win_metas
        ),
        edges=tuple((e[0], e[1], e[2]) for e in edges_list),
        runs_bin_path=runs_path,
    )


def _load_compact_window_runs(meta: CompactTraceMeta, win: CompactWindowMeta) -> array:
    arr = array("I")
    if win.n_runs <= 0:
        return arr
    with meta.runs_bin_path.open("rb") as handle:
        handle.seek(win.byte_offset)
        arr.fromfile(handle, win.n_runs * 4)
    return arr


def _compact_runs_to_spans(
    runs_arr: array,
    selectors: Sequence[str],
) -> list[lm.ByteRunSpan]:
    return [
        lm.ByteRunSpan(selectors[runs_arr[i]], runs_arr[i + 1], runs_arr[i + 2], runs_arr[i + 3])
        for i in range(0, len(runs_arr), 4)
    ]


def _bucket_compact_runs(
    runs_arr: array,
    selectors: Sequence[str],
    placement: Mapping[str, tuple[int, int]],
    *,
    target_sets: frozenset[int] | None = None,
    compute_locality: bool = False,
) -> tuple[int, dict[int, list[tuple[int, int]]], int, int]:
    """Fast tight-loop bucketing of a compact `array('I')` run stream into 512 cache sets."""
    n_sels = len(selectors)
    sel_base = [-1] * n_sels
    sel_dirty = [False] * n_sels
    for idx, sel in enumerate(selectors):
        span = placement.get(sel)
        if span is None:
            raise KeyError(f"missing placement for selector {sel!r}")
        addr, size = span
        if sel.startswith("itcm:") and region_for_address(addr) == "ITCM":
            continue
        sel_base[idx] = addr
        if target_sets is None:
            sel_dirty[idx] = True
        else:
            first_l = addr >> 5
            last_l = (addr + max(1, size) - 1) >> 5
            if last_l - first_l + 1 >= lm.CACHE_SETS:
                sel_dirty[idx] = True
            else:
                for line in range(first_l, last_l + 1):
                    if (line & 511) in target_sets:
                        sel_dirty[idx] = True
                        break

    buckets: dict[int, list[tuple[int, int]]] = (
        {s: [] for s in target_sets}
        if target_sets is not None
        else {s: [] for s in range(lm.CACHE_SETS)}
    )
    total_accesses = 0
    base_rep = 0
    line_crossings = 0
    jump_distance = 0
    prev_last_line: int | None = None
    n_ints = len(runs_arr)

    for i in range(0, n_ints, 4):
        sid = runs_arr[i]
        base = sel_base[sid]
        rep = runs_arr[i + 3]
        if base < 0:
            base_rep += rep
            continue
        start_addr = base + runs_arr[i + 1]
        first_line = start_addr >> 5
        last_line = (start_addr + runs_arr[i + 2] - 1) >> 5
        line_count = last_line - first_line + 1
        total_accesses += line_count * rep

        if compute_locality:
            if line_count > 1:
                line_crossings += (line_count - 1) * rep
            if prev_last_line is not None:
                jump_distance += abs(first_line - prev_last_line)
                if rep > 1:
                    jump_distance += abs(first_line - last_line) * (rep - 1)
            elif rep > 1:
                jump_distance += abs(first_line - last_line) * (rep - 1)
            prev_last_line = last_line

        if sel_dirty[sid]:
            if line_count == 1:
                cs = first_line & 511
                if target_sets is None or cs in target_sets:
                    b = buckets[cs]
                    if rep == 1:
                        b.append((base_rep << 16, first_line))
                    else:
                        for r in range(rep):
                            b.append(((base_rep + r) << 16, first_line))
            elif target_sets is None:
                for r in range(rep):
                    rep_prefix = (base_rep + r) << 16
                    for sub_idx in range(line_count):
                        line = first_line + sub_idx
                        buckets[line & 511].append((rep_prefix + sub_idx, line))
            else:
                filtered = [
                    (sub_idx, first_line + sub_idx, (first_line + sub_idx) & 511)
                    for sub_idx in range(line_count)
                    if ((first_line + sub_idx) & 511) in target_sets
                ]
                if filtered:
                    for r in range(rep):
                        rep_prefix = (base_rep + r) << 16
                        for sub_idx, line, cs in filtered:
                            buckets[cs].append((rep_prefix + sub_idx, line))
        base_rep += rep

    return total_accesses, buckets, line_crossings, jump_distance


def _full_replay_compact_two_way(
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
    effective_state = lm._normalize_initial_state(initial_state, warm_tuple)
    warm_by_set: list[list[int]] = [[] for _ in range(lm.CACHE_SETS)]
    for line in warm_tuple:
        warm_by_set[line % lm.CACHE_SETS].append(line)

    total_accesses, buckets, line_crossings, jump_distance = _bucket_compact_runs(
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


def _incremental_replay_compact_two_way(
    previous_state: lm.TwoWayReplayState,
    runs_arr: array,
    selectors: Sequence[str],
    new_placement: Mapping[str, tuple[int, int]],
    *,
    changed_selectors: Iterable[str],
    compute_locality: bool = True,
) -> tuple[lm.TwoWayReplayState, int, int]:
    """Incremental dirty-set two-way replay directly over a compact `array('I')` run stream."""
    old_placement = previous_state.placement
    if old_placement is None:
        raise ValueError("incremental replay requires placement-backed previous_state")

    sel_set = set(selectors)
    dirty_sels = sel_set & set(changed_selectors)
    dirty_sets_mut: set[int] = set()
    for sel in dirty_sels:
        dirty_sets_mut.update(lm._selector_sets(sel, old_placement))
        dirty_sets_mut.update(lm._selector_sets(sel, new_placement))
    dirty_sets = frozenset(dirty_sets_mut)

    if not dirty_sets:
        return previous_state, 0, 0

    if len(dirty_sets) == lm.CACHE_SETS:
        return layout_replay.replay(
            runs_arr, selectors, new_placement, policy=previous_state.policy,
            warmup_lines=previous_state.warmup_lines, initial_state=previous_state.initial_state,
            compute_locality=compute_locality,
        )

    total_accesses, dirty_buckets, line_crossings, jump_distance = _bucket_compact_runs(
        runs_arr,
        selectors,
        new_placement,
        target_sets=dirty_sets,
        compute_locality=compute_locality,
    )

    warm_by_set: list[list[int]] = [[] for _ in range(lm.CACHE_SETS)]
    for line in previous_state.warmup_lines:
        warm_by_set[line % lm.CACHE_SETS].append(line)

    first_touches_list = list(previous_state.first_touches_by_set)
    refills_list = list(previous_state.refills_by_set)
    events_list = list(previous_state.refill_events_by_set)

    for s in dirty_sets:
        ft, rf, evs = lm._replay_single_two_way_set(
            dirty_buckets[s],
            policy=previous_state.policy,
            initial_state=previous_state.initial_state,
            set_warmup=warm_by_set[s],
        )
        first_touches_list[s] = ft
        refills_list[s] = rf
        events_list[s] = evs

    seq_refills, nonseq_refills = lm._classify_merged_refills(events_list)
    state = lm.TwoWayReplayState(
        policy=previous_state.policy,
        initial_state=previous_state.initial_state,
        accesses=total_accesses,
        first_touches=sum(first_touches_list),
        refills=sum(refills_list),
        sequential_refills=seq_refills,
        nonsequential_refills=nonseq_refills,
        first_touches_by_set=tuple(first_touches_list),
        refills_by_set=tuple(refills_list),
        refill_events_by_set=tuple(events_list),
        replayed_sets=dirty_sets,
        reused_set_count=lm.CACHE_SETS - len(dirty_sets),
        placement=dict(new_placement),
        warmup_lines=previous_state.warmup_lines,
    )
    return state, line_crossings, jump_distance


def build_dependencies(
    ref_state: ReferenceState,
    *,
    workloads: Sequence[SearchWorkload] = (),
    manifest: Mapping[str, Any] | None = None,
    compact_meta_by_id: Mapping[str, CompactTraceMeta] | None = None,
) -> LayoutDependencies:
    """Map sections, veneers and shared 32-byte physical boundary lines to consumer workloads."""
    workloads_by_effect: dict[str, set[str]] = defaultdict(set)
    for wl in workloads:
        workloads_by_effect[wl.effect].add(wl.workload_id)

    sec_users: dict[str, set[str]] = defaultdict(set)
    unowned: set[str] = set()

    for key, sel in ref_state.selector_by_key.items():
        effs = set(ref_state.owners.get(key, ()))
        if manifest and sel in manifest.get("inputs", {}):
            effs.update(manifest["inputs"][sel].get("owners", ()))
        if not effs:
            unowned.add(sel)
        for eff in effs:
            if eff in workloads_by_effect:
                sec_users[sel].update(workloads_by_effect[eff])
            else:
                sec_users[sel].add(eff)

    veneer_users: dict[str, set[str]] = defaultdict(set)
    if manifest:
        for name, entry in manifest.get("veneers", {}).items():
            sel = name if name.startswith("veneer:") else f"veneer:{name}"
            for eff in entry.get("owners", ()):
                if eff in workloads_by_effect:
                    veneer_users[sel].update(workloads_by_effect[eff])
                else:
                    veneer_users[sel].add(eff)

    for wl in workloads:
        touched_sels: set[str] = set()
        if wl.trace is not None:
            touched_sels.update(span.selector for span in wl.trace.spans)
            for path in wl.trace.sampled_paths:
                touched_sels.update(span.selector for span in path.spans)
            for win in wl.trace.windows:
                touched_sels.update(run.selector for run in win.runs)
        elif compact_meta_by_id and wl.workload_id in compact_meta_by_id:
            touched_sels.update(compact_meta_by_id[wl.workload_id].selectors)
        if not touched_sels:
            continue
        for sel in touched_sels:
            if sel.startswith("veneer:"):
                veneer_users[sel].add(wl.workload_id)
            elif not sel.startswith("itcm:"):
                sec_users[sel].add(wl.workload_id)
                unowned.discard(sel)

    line_map: dict[int, list[str]] = defaultdict(list)
    for sel, (addr, size) in sorted(ref_state.reference_placement.items()):
        if sel.startswith("itcm:"):
            continue
        try:
            lines = lm.instruction_flash_lines(addr, size)
        except ValueError:
            continue
        for line in lines:
            if sel not in line_map[line]:
                line_map[line].append(sel)

    line_occupants = {line: tuple(sels) for line, sels in line_map.items()}
    shared_lines = {line: sels for line, sels in line_occupants.items() if len(sels) > 1}
    neighbors: dict[str, set[str]] = defaultdict(set)
    for sels in shared_lines.values():
        for s1 in sels:
            for s2 in sels:
                if s1 != s2:
                    neighbors[s1].add(s2)

    spans: list[MovableSpan] = []
    for zone_name in ZONE_NAMES:
        entries = ref_state.zones[zone_name]
        run_start: int | None = None
        run_keys: list[SectionKey] = []
        for idx, entry in enumerate(entries):
            is_movable = not isinstance(entry, int) and entry not in ref_state.gated
            if is_movable:
                if run_start is None:
                    run_start = idx
                run_keys.append(entry)
            elif run_start is not None:
                spans.append(MovableSpan(zone_name, run_start, idx, tuple(run_keys)))
                run_start = None
                run_keys = []
        if run_start is not None:
            spans.append(MovableSpan(zone_name, run_start, len(entries), tuple(run_keys)))

    overlapping_groups: list[frozenset[str]] = []
    exclusive_pairs: list[tuple[str, str]] = []
    for i, w1 in enumerate(workloads):
        for w2 in workloads[i + 1 :]:
            shares_scenario = (
                w1.effect == w2.effect
                or (w1.is_transition and w1.predecessor == w2.effect)
                or (w2.is_transition and w2.predecessor == w1.effect)
                or (w1.predecessor not in ("boot", "any") and w1.predecessor == w2.effect and w1.is_transition)
                or (w2.predecessor not in ("boot", "any") and w2.predecessor == w1.effect and w2.is_transition)
            )
            if shares_scenario:
                overlapping_groups.append(frozenset({w1.workload_id, w2.workload_id}))
            else:
                exclusive_pairs.append((w1.workload_id, w2.workload_id))

    return LayoutDependencies(
        section_workloads={sel: frozenset(users) for sel, users in sec_users.items()},
        unowned_selectors=frozenset(unowned),
        line_occupants=line_occupants,
        shared_boundary_lines=shared_lines,
        shared_line_neighbors={sel: frozenset(n) for sel, n in neighbors.items()},
        veneer_workloads={sel: frozenset(users) for sel, users in veneer_users.items()},
        movable_spans=tuple(spans),
        overlapping_workload_groups=tuple(overlapping_groups),
        mutually_exclusive_pairs=tuple(exclusive_pairs),
    )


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
        gap = _align_up(at, ref_state.alignments[old_keys[0]]) - at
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
            cur = _align_up(cur, alignments[k]) + sizes[k]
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
            nxt = _align_up(cursor, raw_aligns[idx]) + raw_sizes[idx]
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


def _active_intervals_from_recipe(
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
    sizes = {k: int(ref_state.program.by_key[k].size) for k in ref_state.selector_by_key}
    aligns = ref_state.alignments
    proposals: list[ActiveIntervals] = []
    seen_sigs: set[tuple[Any, ...]] = set()

    def record_proposal(candidate_active: ActiveIntervals) -> bool:
        cleaned: ActiveIntervals = {}
        for slot, (after_k, anchor) in candidate_active.items():
            old_k = tuple(ref_state.zones[slot[0]][slot[1] : slot[2]])
            if old_k == after_k and anchor == "previous_end":
                continue
            cleaned[slot] = (after_k, anchor)
        sig = tuple(sorted((slot, val) for slot, val in cleaned.items()))
        if sig not in seen_sigs:
            seen_sigs.add(sig)
            proposals.append(cleaned)
            return True
        return False

    def _dest_coloring_score(dest_slot: IntervalSlot, moving_keys: tuple[SectionKey, ...]) -> int:
        """Score how well placing `moving_keys` at `dest_slot` avoids `conflicting_sets`."""
        if not conflicting_sets and not free_sets:
            return 0
        zone, index, _ = dest_slot
        if zone == "cold":
            entry = ref_state.zones[zone][index]
            assert not isinstance(entry, int)
            cursor = ref_state.reference_placement[ref_state.selector_by_key[entry]][0]
        else:
            cursor = _zone_cursor_at(ref_state, zone, index)
        score = 0
        for key in moving_keys:
            addr = _align_up(cursor, aligns[key])
            size = sizes[key]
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

    # Reserved quotas so local swaps cannot starve distant cross-zone swaps or hole fills.
    q1_limit = max(2, max_proposals // 4)
    q2_limit = max(2, (max_proposals - q1_limit) // 2)

    # 1. Contiguous swaps, block rotations and ExtTSP chain seedings (focus-directed).
    span_list = list(movable_spans)
    rng.shuffle(span_list)
    if focus_keys:
        span_list.sort(key=lambda sp: not bool(set(sp.keys) & focus_keys))
    move1_count = 0
    for span in span_list:
        if move1_count >= q1_limit or len(proposals) >= max_proposals:
            break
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
            if move1_count >= q1_limit or len(proposals) >= max_proposals:
                break
            for win_len in (2, min(max_win, n - rel_i)):
                if win_len < 2 or move1_count >= q1_limit or len(proposals) >= max_proposals:
                    break
                slot: IntervalSlot = (
                    span.zone,
                    span.start_index + rel_i,
                    span.start_index + rel_i + win_len,
                )
                cur_keys = _extract_slot_keys(ref_state, active, slot, allow_gated=allow_gated)
                if cur_keys is None:
                    continue
                if focus_keys and not (set(cur_keys) & focus_keys):
                    continue
                old_keys = tuple(
                    ref_state.zones[span.zone][slot[1] : slot[2]]  # type: ignore[misc]
                )
                candidate_orders: list[tuple[SectionKey, ...]] = []
                if win_len == 2:
                    candidate_orders.append((cur_keys[1], cur_keys[0]))
                else:
                    cut = rng.randint(1, win_len - 1)
                    candidate_orders.append(cur_keys[cut:] + cur_keys[:cut])
                    candidate_orders.append(cur_keys[-1:] + cur_keys[:-1])
                    if win_len >= 4:
                        candidate_orders.append(cur_keys[-2:] + cur_keys[:-2])
                    if edge_weights:
                        tsp = tuple(cache_directed_chain_order(cur_keys, sizes, edge_weights))
                        if tsp != cur_keys:
                            candidate_orders.append(tsp)
                for new_order in candidate_orders:
                    if new_order == cur_keys:
                        continue
                    anchor = find_valid_anchor(
                        ref_state, span.zone, slot[1], old_keys, new_order, allow_gated=allow_gated
                    )
                    if anchor is not None:
                        nxt = dict(active)
                        nxt[slot] = (new_order, anchor)
                        if record_proposal(nxt):
                            move1_count += 1
                            if move1_count >= q1_limit or len(proposals) >= max_proposals:
                                break

    # Collect atomic non-overlapping candidate slots (active intervals + free singletons).
    free_singletons: list[IntervalSlot] = []
    for span in movable_spans:
        for offset in range(len(span.keys)):
            idx = span.start_index + offset
            slot = (span.zone, idx, idx + 1)
            if _extract_slot_keys(ref_state, active, slot, allow_gated=allow_gated) is not None:
                free_singletons.append(slot)

    atomic_slots = list(active.keys()) + free_singletons
    rng.shuffle(atomic_slots)
    if focus_keys:
        focus_slots = [
            s
            for s in atomic_slots
            if set(_extract_slot_keys(ref_state, active, s, allow_gated=allow_gated) or ())
            & focus_keys
        ]
    else:
        focus_slots = list(atomic_slots)

    # 2. Distant 1-to-1 and active-interval exchanges directed into free/non-conflicting sets.
    move2_count = 0
    for slot1 in focus_slots[:24]:
        if move2_count >= q2_limit or len(proposals) >= max_proposals:
            break
        keys1 = _extract_slot_keys(ref_state, active, slot1, allow_gated=allow_gated)
        if keys1 is None:
            continue
        old1 = tuple(ref_state.zones[slot1[0]][slot1[1] : slot1[2]])  # type: ignore[misc]
        # Rank candidate destination slots by cache-coloring gain into free_sets.
        dest_pool = [
            s
            for s in atomic_slots[:128]
            if not (slot1[0] == s[0] and not (slot1[2] <= s[1] or s[2] <= slot1[1]))
        ]
        if conflicting_sets or free_sets:
            dest_pool.sort(key=lambda s: _dest_coloring_score(s, keys1), reverse=True)
        for slot2 in dest_pool[:24]:
            if move2_count >= q2_limit or len(proposals) >= max_proposals:
                break
            keys2 = _extract_slot_keys(ref_state, active, slot2, allow_gated=allow_gated)
            if keys2 is None:
                continue
            old2 = tuple(ref_state.zones[slot2[0]][slot2[1] : slot2[2]])  # type: ignore[misc]
            anchor1 = find_valid_anchor(
                ref_state, slot1[0], slot1[1], old1, keys2, allow_gated=allow_gated
            )
            if anchor1 is None:
                continue
            anchor2 = find_valid_anchor(
                ref_state, slot2[0], slot2[1], old2, keys1, allow_gated=allow_gated
            )
            if anchor2 is None:
                continue
            nxt = dict(active)
            nxt[slot1] = (keys2, anchor1)
            nxt[slot2] = (keys1, anchor2)
            if record_proposal(nxt):
                move2_count += 1

    # 3. Alignment-aware subset-sum multi-input hole fills (1 <-> k and 2 <-> k).
    target_singletons = [
        s for s in free_singletons
        if s[0] != "cold"
        and (
            not focus_keys
            or (set(_extract_slot_keys(ref_state, active, s, allow_gated=allow_gated) or ()) & focus_keys)
        )
    ]
    if not target_singletons:
        target_singletons = [s for s in free_singletons if s[0] != "cold"]
    rng.shuffle(target_singletons)

    for slot_t in target_singletons[:8]:
        t_keys = _extract_slot_keys(ref_state, active, slot_t, allow_gated=allow_gated)
        if t_keys is None or len(t_keys) != 1:
            continue
        t_key = t_keys[0]
        t_size = sizes[t_key]
        at_t = _zone_cursor_at(ref_state, slot_t[0], slot_t[1])
        end_t = hl.planned_end(ref_state.program, [t_key], aligns, at_t)

        # 3a. 1 <-> k contiguous block hole fill (e.g. process_event <-> 3 smaller inputs).
        for span in span_list:
            m = len(span.keys)
            for rel_start in range(m):
                acc_size = 0
                for rel_end in range(rel_start + 2, min(m, rel_start + 14) + 1):
                    donor_slot: IntervalSlot = (
                        span.zone,
                        span.start_index + rel_start,
                        span.start_index + rel_end,
                    )
                    if donor_slot[0] == slot_t[0] and not (
                        donor_slot[2] <= slot_t[1] or slot_t[2] <= donor_slot[1]
                    ):
                        break
                    donor_keys = _extract_slot_keys(
                        ref_state, active, donor_slot, allow_gated=allow_gated
                    )
                    if donor_keys is None:
                        break
                    acc_size = sum(sizes[k] for k in donor_keys)
                    if acc_size > t_size + 32:
                        break
                    if acc_size + 32 < t_size:
                        continue
                    old_donor = tuple(
                        ref_state.zones[donor_slot[0]][donor_slot[1] : donor_slot[2]]  # type: ignore[misc]
                    )
                    donor_anchor = find_valid_anchor(
                        ref_state,
                        donor_slot[0],
                        donor_slot[1],
                        old_donor,
                        (t_key,),
                        allow_gated=allow_gated,
                    )
                    if donor_anchor is None:
                        continue
                    for t_anchor in ("previous_end", "first_input"):
                        gap = (
                            _align_up(at_t, aligns[t_key]) - at_t
                            if t_anchor == "first_input"
                            else 0
                        )
                        ordered_fill = find_aligned_hole_fill(
                            donor_keys,
                            sizes,
                            aligns,
                            at_t + gap,
                            end_t,
                            require_all=True,
                        )
                        if ordered_fill is not None and _interval_fits(
                            ref_state,
                            slot_t[0],
                            slot_t[1],
                            (t_key,),
                            ordered_fill,
                            t_anchor,
                            allow_gated=allow_gated,
                        ):
                            nxt = dict(active)
                            nxt[slot_t] = (ordered_fill, t_anchor)
                            nxt[donor_slot] = ((t_key,), donor_anchor)
                            record_proposal(nxt)
                            if len(proposals) >= max_proposals:
                                return proposals
                            break

        # 3b. 2 <-> k partitioned subset-sum hole fill (e.g. AshCloud sample + timed <-> cold block).
        for slot_t2 in target_singletons[:8]:
            if slot_t2 == slot_t:
                continue
            if slot_t2[0] == slot_t[0] and not (
                slot_t2[2] <= slot_t[1] or slot_t[2] <= slot_t2[1]
            ):
                continue
            t2_keys = _extract_slot_keys(ref_state, active, slot_t2, allow_gated=allow_gated)
            if t2_keys is None or len(t2_keys) != 1:
                continue
            t2_key = t2_keys[0]
            pair_size = t_size + sizes[t2_key]
            at_t2 = _zone_cursor_at(ref_state, slot_t2[0], slot_t2[1])
            end_t2 = hl.planned_end(ref_state.program, [t2_key], aligns, at_t2)

            for span in span_list:
                m = len(span.keys)
                for rel_start in range(m):
                    for rel_end in range(rel_start + 2, min(m, rel_start + 16) + 1):
                        donor_slot = (
                            span.zone,
                            span.start_index + rel_start,
                            span.start_index + rel_end,
                        )
                        overlaps = any(
                            donor_slot[0] == s[0]
                            and not (donor_slot[2] <= s[1] or s[2] <= donor_slot[1])
                            for s in (slot_t, slot_t2)
                        )
                        if overlaps:
                            break
                        donor_keys = _extract_slot_keys(
                            ref_state, active, donor_slot, allow_gated=allow_gated
                        )
                        if donor_keys is None:
                            break
                        d_sum = sum(sizes[k] for k in donor_keys)
                        if d_sum > pair_size + 32:
                            break
                        if d_sum + 32 < pair_size:
                            continue
                        old_donor = tuple(
                            ref_state.zones[donor_slot[0]][donor_slot[1] : donor_slot[2]]  # type: ignore[misc]
                        )
                        donor_pair_order: tuple[SectionKey, ...] | None = None
                        donor_anchor = None
                        for pair_cand in ((t_key, t2_key), (t2_key, t_key)):
                            da = find_valid_anchor(
                                ref_state,
                                donor_slot[0],
                                donor_slot[1],
                                old_donor,
                                pair_cand,
                                allow_gated=allow_gated,
                            )
                            if da is not None:
                                donor_pair_order = pair_cand
                                donor_anchor = da
                                break
                        if donor_pair_order is None or donor_anchor is None:
                            continue

                        for a1 in ("previous_end", "first_input"):
                            gap1 = (
                                _align_up(at_t, aligns[t_key]) - at_t
                                if a1 == "first_input"
                                else 0
                            )
                            for a2 in ("previous_end", "first_input"):
                                gap2 = (
                                    _align_up(at_t2, aligns[t2_key]) - at_t2
                                    if a2 == "first_input"
                                    else 0
                                )
                                sub1 = find_aligned_hole_fill(
                                    donor_keys,
                                    sizes,
                                    aligns,
                                    at_t + gap1,
                                    end_t,
                                    require_all=False,
                                    complement_check=(at_t2 + gap2, end_t2),
                                )
                                if sub1 is None:
                                    continue
                                sub1_set = set(sub1)
                                rem = [k for k in donor_keys if k not in sub1_set]
                                sub2 = find_aligned_hole_fill(
                                    rem,
                                    sizes,
                                    aligns,
                                    at_t2 + gap2,
                                    end_t2,
                                    require_all=True,
                                )
                                if sub2 is None:
                                    continue
                                if _interval_fits(
                                    ref_state,
                                    slot_t[0],
                                    slot_t[1],
                                    (t_key,),
                                    sub1,
                                    a1,
                                    allow_gated=allow_gated,
                                ) and _interval_fits(
                                    ref_state,
                                    slot_t2[0],
                                    slot_t2[1],
                                    (t2_key,),
                                    sub2,
                                    a2,
                                    allow_gated=allow_gated,
                                ):
                                    nxt = dict(active)
                                    nxt[slot_t] = (sub1, a1)
                                    nxt[slot_t2] = (sub2, a2)
                                    nxt[donor_slot] = (donor_pair_order, donor_anchor)
                                    record_proposal(nxt)
                                    if len(proposals) >= max_proposals:
                                        return proposals

    return proposals


@dataclass(frozen=True)
class SearchBudgets:
    """Candidate, relink, board-time and wall-clock limits for bounded local search."""

    max_candidates: int = 64
    max_steps_per_seed: int = 32
    max_relinks: int = 8
    max_board_minutes: float = 30.0
    time_limit_s: float | None = None

    def __post_init__(self) -> None:
        if self.max_candidates < 0 or self.max_steps_per_seed < 0 or self.max_relinks < 0:
            raise ValueError("search integer budgets must be non-negative")
        if not math.isfinite(self.max_board_minutes) or self.max_board_minutes < 0:
            raise ValueError("max_board_minutes must be finite and non-negative")
        if self.time_limit_s is not None and (
            not math.isfinite(self.time_limit_s) or self.time_limit_s < 0
        ):
            raise ValueError("time_limit_s must be finite and non-negative")

    def to_dict(self) -> dict[str, int | float]:
        out: dict[str, int | float] = {
            "max_candidates": self.max_candidates,
            "max_steps_per_seed": self.max_steps_per_seed,
            "max_relinks": self.max_relinks,
            "max_board_minutes": self.max_board_minutes,
        }
        if self.time_limit_s is not None:
            out["time_limit_s"] = self.time_limit_s
        return out


@dataclass(frozen=True)
class EvaluatedSearchCandidate:
    """One fully resolved and replayed recipe candidate."""

    candidate_id: str
    resolved: ResolvedRecipe
    layout: lm.CandidateLayout
    frame_replays: Mapping[tuple[str, int], lm.TwoWayReplayState]
    total_refills_by_workload: Mapping[str, int]
    changed_interval_signature: frozenset[tuple[str, tuple[str, ...]]]
    conflicting_sets_by_workload: Mapping[str, frozenset[int]] = field(default_factory=dict)


@dataclass(frozen=True)
class WiderMoveDiagnostic:
    """Protected workload still leaving `> min_gain_us` above floor under Schema 1."""

    workload_id: str
    optimal_refills: int
    best_schema1_refills: int
    remaining_refills_above_floor: int
    remaining_recoverable_us: float


@dataclass(frozen=True)
class SearchResult:
    """Search outcome with shortlist, floors and audit record."""

    status: str
    decision: str
    preserve_baseline: bool
    reference_candidate: EvaluatedSearchCandidate
    evaluated_candidates: tuple[EvaluatedSearchCandidate, ...]
    ranking: lm.RankingReport
    shortlist: tuple[EvaluatedSearchCandidate, ...]
    held_candidates: tuple[EvaluatedSearchCandidate, ...]
    workload_floors: Mapping[str, lm.WorkloadFloor]
    skipped_below_floor_workloads: tuple[str, ...]
    wider_moves_candidates: tuple[WiderMoveDiagnostic, ...]
    incumbent_check: IncumbentCheckResult | None
    trial_record: lr.TrialRecord

    @property
    def frontier(self) -> dict[str, Any]:
        """Return the measured trade-offs and fixed-mapping opportunities."""
        return self.trial_record.static_checks.get("frontier", {})


def _extract_trace_edges(
    ref_state: ReferenceState,
    workloads: Sequence[SearchWorkload],
    *,
    compact_meta_by_id: Mapping[str, CompactTraceMeta] | None = None,
) -> dict[tuple[SectionKey, SectionKey], float]:
    weights: Counter[tuple[SectionKey, SectionKey]] = Counter()
    for wl in workloads:
        if wl.trace is not None:
            for win in wl.trace.windows:
                prev_key: SectionKey | None = None
                for run in win.runs:
                    cur_key = ref_state.key_by_selector.get(run.selector)
                    if cur_key is not None and prev_key is not None and cur_key != prev_key:
                        weights[(prev_key, cur_key)] += float(run.repeat)
                    if cur_key is not None:
                        prev_key = cur_key
        elif compact_meta_by_id and wl.workload_id in compact_meta_by_id:
            for sel_a, sel_b, w in compact_meta_by_id[wl.workload_id].edges:
                ka = ref_state.key_by_selector.get(sel_a)
                kb = ref_state.key_by_selector.get(sel_b)
                if ka is not None and kb is not None and ka != kb:
                    weights[(ka, kb)] += w
    return dict(weights)


def _workload_anchor_for_window(
    wl: SearchWorkload,
    window: lr.FrameTraceWindow | CompactWindowMeta,
) -> float:
    if window.anchor_us is not None:
        return float(window.anchor_us)
    if wl.anchor_peak_us is not None:
        return float(wl.anchor_peak_us)
    raise ValueError(f"modeled workload {wl.workload_id!r} missing frame or slot anchor_us")


def _conflicting_sets_from_replay(st: lm.TwoWayReplayState) -> frozenset[int]:
    return frozenset(
        set_idx
        for set_idx, rf in enumerate(st.refills_by_set)
        if rf > st.first_touches_by_set[set_idx]
        or st.first_touches_by_set[set_idx] > lm.CACHE_WAYS
    )


def _floor_from_precomputed_dict(
    raw: Mapping[str, Any],
    *,
    upper_cost: float,
) -> lm.WorkloadFloor:
    two_way = int(raw["two_way_refills"])
    opt = int(raw["optimal_refills"])
    fa = int(raw["fa_lru_refills"])
    above = int(raw.get("refills_above_floor", max(0, two_way - opt)))
    recov = float(raw.get("recoverable_us", above * upper_cost))
    empty_opt = lm.CacheReplayComparison("optimal", 0, 0, two_way, opt, 0, 0, 0, 0)
    empty_fa = lm.CacheReplayComparison("lru", 0, 0, two_way, fa, 0, 0, 0, 0)
    return lm.WorkloadFloor(
        capacity_lines=lm.FULL_CACHE_LINES,
        accesses=int(raw.get("accesses", 0)),
        distinct_lines=int(raw.get("distinct_lines", 0)),
        two_way_refills=two_way,
        optimal_refills=opt,
        fa_lru_refills=fa,
        beats_fa_lru=bool(raw.get("beats_fa_lru", two_way < fa)),
        refills_above_floor=above,
        recoverable_us=recov,
        vs_optimal=lm.CacheReplayComparison(**raw["vs_optimal"]) if "vs_optimal" in raw else empty_opt,
        vs_fa_lru=lm.CacheReplayComparison(**raw["vs_fa_lru"]) if "vs_fa_lru" in raw else empty_fa,
    )


def _interval_signature(recipe: Mapping[str, Any]) -> frozenset[tuple[str, tuple[str, ...]]]:
    return frozenset(
        (str(group["zone"]), tuple(str(lbl) for lbl in group["before"]))
        for group in recipe.get("intervals", ())
    )


@lru_cache(maxsize=2)
def _window_index(
    path: str, offset: int, count: int, selectors: tuple[str, ...],
    spans: tuple[tuple[str, tuple[int, int]], ...], policy: str, initial_state: str,
    warmup: tuple[int, ...], locality: bool, backend: str,
) -> layout_index.ReplayIndex:
    """Cache immutable reference indexes for content-addressed compact traces per worker."""
    runs = array("I")
    with Path(path).open("rb") as source:
        source.seek(offset)
        runs.fromfile(source, count * 4)
    return layout_index.ReplayIndex(runs, selectors, dict(spans), policy=policy,
                                    warmup_lines=warmup, initial_state=initial_state,
                                    compute_locality=locality)


def _score_compact_wl_worker(
    args: tuple[
        str,
        str,
        tuple[tuple[int, int, int], ...],
        tuple[str, ...],
        dict[int, lm.TwoWayReplayState],
        dict[str, tuple[int, int]],
        frozenset[str],
        bool,
        bool,
        bool,
    ],
) -> tuple[str, list[tuple[int, int, int, int]], frozenset[int], int, int, dict[tuple[str, str, int], tuple[int, int]]]:
    """Top-level worker to incrementally replay one compact workload from disk."""
    (
        wl_id,
        runs_bin_str,
        win_specs,
        selectors,
        ref_states_by_frame,
        sub_placement,
        changed_sub,
        compute_locality,
        dual,
        use_index,
    ) = args
    runs_path = Path(runs_bin_str)
    win_results: list[tuple[int, int, int, int]] = []
    conflicts: set[int] = set()
    alternates = {}
    tot_lc = 0
    tot_jd = 0
    for frame, byte_offset, n_runs in win_specs:
        ref_st = ref_states_by_frame[frame]
        indexed = (use_index and ref_st.placement is not None
                   and len(changed_sub) * 2 < len(selectors))
        arr = array("I")
        if n_runs > 0 and not indexed:
            with runs_path.open("rb") as handle:
                handle.seek(byte_offset)
                arr.fromfile(handle, n_runs * 4)
        if indexed:
            index = _window_index(
                runs_bin_str, byte_offset, n_runs, selectors, tuple(sorted(ref_st.placement.items())),
                ref_st.policy, ref_st.initial_state, ref_st.warmup_lines, compute_locality,
                layout_native.build_digest(),
            )
            cand_st, w_lc, w_jd = index.fork().apply(sub_placement)
        elif len(changed_sub) * 2 >= len(selectors):
            counts = [] if dual else None
            cand_st, w_lc, w_jd = layout_replay.replay(
                arr, selectors, sub_placement, policy=ref_st.policy,
                initial_state=ref_st.initial_state, warmup_lines=ref_st.warmup_lines,
                compute_locality=compute_locality, adversarial_counts=counts,
            )
            if counts:
                alternates[ref_st.policy, "adversarial", frame] = counts[0]
        else:
            cand_st, w_lc, w_jd = _incremental_replay_compact_two_way(
                ref_st,
                arr,
                selectors,
                sub_placement,
                changed_selectors=changed_sub,
                compute_locality=compute_locality,
            )
        del arr
        win_results.append(
            (frame, cand_st.refills, cand_st.sequential_refills, cand_st.nonsequential_refills)
        )
        conflicts.update(_conflicting_sets_from_replay(cand_st))
        tot_lc += w_lc
        tot_jd += w_jd
    return wl_id, win_results, frozenset(conflicts), tot_lc, tot_jd, alternates


def _combine_floors(windows: Sequence[lm.WorkloadFloor], distinct: int) -> lm.WorkloadFloor:
    """Aggregate independent window floors and their per-access comparisons."""
    def combine(parts: list[lm.CacheReplayComparison]) -> lm.CacheReplayComparison:
        return lm.CacheReplayComparison(
            policy=parts[0].policy,
            warmed_lines=parts[0].warmed_lines,
            accesses=sum(p.accesses for p in parts),
            two_way_misses=sum(p.two_way_misses for p in parts),
            fully_associative_misses=sum(p.fully_associative_misses for p in parts),
            both_miss=sum(p.both_miss for p in parts),
            both_hit=sum(p.both_hit for p in parts),
            two_way_miss_fa_hit=sum(p.two_way_miss_fa_hit for p in parts),
            two_way_hit_fa_miss=sum(p.two_way_hit_fa_miss for p in parts),
        )

    two_way = sum(w.two_way_refills for w in windows)
    lru = sum(w.fa_lru_refills for w in windows)
    return lm.WorkloadFloor(
        capacity_lines=windows[0].capacity_lines,
        accesses=sum(w.accesses for w in windows),
        distinct_lines=distinct,
        two_way_refills=two_way,
        optimal_refills=sum(w.optimal_refills for w in windows),
        fa_lru_refills=lru,
        beats_fa_lru=two_way < lru,
        refills_above_floor=sum(w.refills_above_floor for w in windows),
        recoverable_us=sum(w.recoverable_us for w in windows),
        vs_optimal=combine([w.vs_optimal for w in windows]),
        vs_fa_lru=combine([w.vs_fa_lru for w in windows]),
    )


def _compact_lines(meta: CompactTraceMeta, window: CompactWindowMeta, placement: lm.Placement) -> array:
    """Expand compact byte runs to physical line numbers for Belady replay."""
    runs = _load_compact_window_runs(meta, window)
    lines = array("I")
    bases = [
        None if sel.startswith("itcm:") or region_for_address(placement[sel][0]) != "FLASH"
        else placement[sel][0]
        for sel in meta.selectors
    ]
    spans = {}
    for sid, offset, length, repeat in struct.iter_unpack("4I", runs):
        base = bases[sid]
        if base is None:
            continue
        addr = base + offset
        first = addr >> 5
        last = (addr + length - 1) >> 5
        if first == last and repeat == 1:
            lines.append(first)
        else:
            key = first, last, repeat
            block = spans.get(key)
            if block is None:
                block = array("I", range(first, last + 1)) * repeat
                if len(block) <= 64 and len(spans) < 4096:
                    spans[key] = block
            lines.extend(block)
    return lines


def _optimal_counts(args):
    """Compute per-frame physical Belady floors for one workload and placement."""
    wl, meta, placement, *cache = args
    warm = _physical_warmup(wl, placement, *cache)
    counts = {}
    for win in (meta or wl.trace).windows:
        lines = (_compact_lines(meta, win, placement) if meta
                 else lm.resolve_run_lines(win.runs, placement))
        distinct = set(lines)
        if len(distinct.union(warm)) <= lm.FULL_CACHE_LINES:
            counts[win.frame] = len(distinct.difference(warm))
        elif layout_native.enabled():
            counts[win.frame] = layout_native.belady(lines, warm)
        else:
            counts[win.frame] = lm._replay_belady_single_set(
                lm.FULL_CACHE_LINES, warm, lines
            ).count(False)
    return counts


_FETCH_EXTENSIONS = (hl.CACHE_LINE_BYTES, 2 * hl.CACHE_LINE_BYTES)


def _required_assumptions(model: lr.ModelRecord) -> tuple[str, ...]:
    """Enumerate every protected policy and incoming cache state."""
    policies = (model.replacement_policy,) if model.policy_measured else ("lru", "round_robin", "plru")
    states = tuple(f"{p}/{s}" for p in policies for s in lm.INITIAL_CACHE_STATES)
    if model.policy_measured:
        states += tuple(f"{model.replacement_policy}/fetch+{n}" for n in _FETCH_EXTENSIONS)
    return states


def _verify_window_counts(args) -> int:
    """Check each shortlisted placement independently of incremental and native scoring."""
    wl, meta, placement, policy, deltas, cache_dir = args
    incoming = _physical_warmup(wl, placement, cache_dir)
    windows = (meta or wl.trace).windows
    for window, expected in zip(windows, deltas, strict=True):
        if meta is not None:
            state = layout_replay.replay_python(
                _load_compact_window_runs(meta, window), meta.selectors, placement,
                policy=policy, warmup_lines=incoming, compute_locality=False,
            )[0]
        else:
            state = lm.full_replay_two_way(
                window.runs, placement, policy=policy, warmup_lines=incoming
            )
        if (window.frame, state.sequential_refills, state.nonsequential_refills) != (
            expected.frame, expected.candidate_seq_refills, expected.candidate_nonseq_refills
        ):
            raise ValueError(f"independent replay mismatch: {wl.workload_id} frame {window.frame}")
    return len(windows)


def _baseline_worker(args):
    """Replay the unmodified probe plan and the measured image over the same windows."""
    meta, wl, policy, reference, incumbent, trace_cache_dir = args
    warmup = _physical_warmup(wl, reference, trace_cache_dir)
    incoming = warmup if reference == incumbent else _physical_warmup(wl, incumbent, trace_cache_dir)
    results = []
    ref = {s: reference[s] for s in meta.selectors if s in reference}
    inc = {s: incumbent[s] for s in meta.selectors if s in incumbent}
    for win in meta.windows:
        runs = _load_compact_window_runs(meta, win)
        state, lc_count, distance = layout_replay.replay(
            runs, meta.selectors, ref, policy=policy, warmup_lines=warmup
        )
        anchor = state if ref == inc and warmup == incoming else layout_replay.replay(
            runs, meta.selectors, inc, policy=policy, warmup_lines=incoming, compute_locality=False
        )[0]
        results.append((state, anchor, lc_count, distance))
    return results


def _assumption_worker(args):
    """Compare all windows under each replacement policy and initial state."""
    wl, meta, anchor, candidate, model, primary, cached, alternates, *cache = args
    anchor_warm = _physical_warmup(wl, anchor, *cache)
    candidate_warm = _physical_warmup(wl, candidate, *cache)
    has_warmup = bool(anchor_warm or candidate_warm)
    calibrated = model.calibrated and wl.calibrated is not False
    policies = (model.replacement_policy,) if model.policy_measured else ("lru", "round_robin", "plru")
    deltas = defaultdict(list)
    predictions = {}
    if primary and not has_warmup:
        predictions[policies[0], "cold"] = predictions[policies[0], "warmup"] = primary
    for win in (meta or wl.trace).windows:
        runs = None
        for policy in policies:
            for state in lm.INITIAL_CACHE_STATES:
                if (policy, state) in predictions:
                    continue
                if state == "warmup" and not has_warmup:
                    deltas[policy, state].append(deltas[policy, "cold"][-1])
                    continue
                def counts(pl, warm):
                    nonlocal runs
                    options = dict(policy=policy, initial_state=state, warmup_lines=warm)
                    if runs is None:
                        runs = _load_compact_window_runs(meta, win) if meta else win.runs
                    replay = (layout_replay.replay(
                        runs, meta.selectors, pl, compute_locality=False, **options
                    )[0] if meta else lm.full_replay_two_way(runs, pl, **options))
                    return replay.sequential_refills, replay.nonsequential_refills

                key = policy, state, win.frame
                if key not in cached:
                    cached[key] = counts(anchor, anchor_warm)
                a = cached[key]
                b = alternates.get(key) or counts(candidate, candidate_warm)
                deltas[policy, state].append(lm.FrameRefillDelta(
                    frame=win.frame, anchor_us=_workload_anchor_for_window(wl, win),
                    anchor_seq_refills=a[0],
                    anchor_nonseq_refills=a[1],
                    candidate_seq_refills=b[0],
                    candidate_nonseq_refills=b[1],
                ))
        if model.policy_measured:
            if meta:
                names = meta.selectors
                packed = runs if runs is not None else _load_compact_window_runs(meta, win)
            else:
                indices = {}
                packed = array("I")
                for r in win.runs:
                    packed.extend((indices.setdefault(r.selector, len(indices)), r.offset, r.length, r.repeat))
                names = tuple(indices)
            policy = model.replacement_policy
            for length in _FETCH_EXTENSIONS:
                state = f"fetch+{length}"
                key = policy, state, win.frame
                if key not in cached:
                    cached[key] = layout_replay.fetch_footprint_counts(
                        packed, names, [anchor], policy=policy, extra_bytes=length,
                    )[0]
                current = layout_replay.fetch_footprint_counts(
                    packed, names, [candidate], policy=policy, extra_bytes=length,
                )[0]
                deltas[policy, state].append(lm.FrameRefillDelta(
                    win.frame, _workload_anchor_for_window(wl, win), *cached[key], *current,
                ))
    seq = model.sequential_refill_cost_us
    nonseq = model.nonsequential_refill_cost_us
    result = dict(predictions)
    for key, frames in deltas.items():
        # The wider fetch scenarios are sensitivity checks, never calibrated timings.
        use_fit = calibrated and not key[1].startswith("fetch+")
        result[key] = lm.predict_workload_headroom(
            frames, calibrated=use_fit, seq_cost_us=seq[0] if use_fit else seq,
            nonseq_cost_us=nonseq[0] if use_fit else nonseq,
            untraced_anchor_peak_us=wl.untraced_anchor_peak_us,
        )
    return result, cached


def _compact_raw(wl: SearchWorkload, directory: Path) -> CompactTraceMeta:
    """Provide the same binary run stream for in-memory CLI traces."""
    assert wl.trace is not None
    trace = wl.trace
    selectors: dict[str, int] = {}
    windows = []
    path = directory / (hashlib.sha256(wl.workload_id.encode()).hexdigest() + ".runs.bin")
    with path.open("wb") as handle:
        for win in trace.windows:
            windows.append(CompactWindowMeta(win.frame, win.anchor_us, handle.tell(), len(win.runs)))
            runs = array("I")
            for r in win.runs:
                runs.extend((selectors.setdefault(r.selector, len(selectors)), r.offset, r.length, r.repeat))
            runs.tofile(handle)
    return CompactTraceMeta(
        wl.workload_id, trace.evidence_level, trace.trace_source, trace.device_validated,
        trace.has_device_observation, trace.control_flow_matched, trace.render_output_matched,
        trace.simulator_self_check_only, trace.unknowns, tuple(selectors), tuple(windows), (), path,
    )


def _peak_limit(wl: SearchWorkload, anchor: float, objective: str) -> float:
    """Strictest control ceiling in microseconds, including the live limit."""
    controls = {"reference": anchor, **wl.control_peaks_us}
    limits = [59999.9] if anchor < lm.QUALIFICATION_LIMIT_US else []
    for name, peak in controls.items():
        allowance = wl.allowances_us
        if isinstance(allowance, Mapping):
            allowance = allowance.get(name)
        if allowance is None:
            allowance = lm.default_allowance_us(peak, objective=objective)
        limits.append(peak + allowance)
    return min(limits)


def _is_diverse(candidate: ResolvedRecipe, selected: Sequence[EvaluatedSearchCandidate],
                active: set[str]) -> bool:
    """Require at least sixteen distinct active colors between global plans."""
    return all(
        sum(((candidate.placement[s][0] ^ other.resolved.placement[s][0]) & 0x3fe0) != 0
            for s in active) >= 16
        for other in selected
    )


def run_seeded_local_search(
    ref_state: ReferenceState,
    workloads: Sequence[SearchWorkload],
    *,
    model: lr.ModelRecord,
    min_gain_us: float = 250.0,
    minimum_margin_us: float | None = None,
    seeds: Sequence[int] = (1,),
    budgets: SearchBudgets = SearchBudgets(),
    incumbent_recipe: Mapping[str, Any] | None = None,
    quarantined_workloads: Iterable[str] = (),
    edge_weights: Mapping[tuple[SectionKey, SectionKey], float] | None = None,
    shortlist_size: int = 4,
    temperature_us: float = 150.0,
    policy_version: str = DEFAULT_POLICY_VERSION,
    manifest: Mapping[str, Any] | None = None,
    evidence_refs: Sequence[str] = (),
    objective: str = "max_min",
    checkpoint_path: Path | None = None,
    trace_cache_dir: Path | None = None,
    progress_stream: Any = None,
    precomputed_floors: Mapping[str, Mapping[str, Any]] | None = None,
    workers: int = 1,
    allow_gated: bool = False,
    solver: str = "local",
    search_variant: str = "legacy",
    elite_recipes: Sequence[Mapping[str, Any]] = (),
    candidate_log_path: Path | None = None,
    coverage_revision: str = "",
    max_added_padding_bytes: int = 65536,
    cpsat_time_limit_s: float = 120.0,
    max_episodes_per_window: int = 50000,
    cache: lc.StageCache | None = None,
    incumbent_placement: lm.Placement | None = None,
    hex_sha256: str = "",
    manifest_sha256: str = "",
    flash_bytes: int = 0,
    indexed_replay: bool = False,
) -> SearchResult:
    """Search local intervals or global ring colorings against a common measured image."""
    if not math.isfinite(min_gain_us) or min_gain_us < 0:
        raise ValueError("min_gain_us must be finite and non-negative")
    if shortlist_size <= 0:
        raise ValueError("shortlist_size must be positive")
    if objective not in lm.OBJECTIVES:
        raise ValueError(f"unsupported objective {objective!r}; expected one of {lm.OBJECTIVES}")
    if workers < 1:
        raise ValueError("workers must be positive")
    if solver not in ("local", "cpsat", "local-trg"):
        raise ValueError(f"unsupported solver {solver!r}")
    if search_variant not in SEARCH_VARIANTS or (solver == "local" and search_variant != "legacy"):
        raise ValueError("unsupported solver and search variant combination")
    if elite_recipes and not search_variant.startswith("population"):
        raise ValueError("elite recipes require population search")
    minimum_margin_us = effective_margin(model, minimum_margin_us)
    calibration = model.calibration_report or {}
    if model.calibrated and calibration.get("objective") != objective:
        raise ValueError("calibration objective does not match search objective")
    if (max_added_padding_bytes < 0 or max_episodes_per_window <= 0
            or not math.isfinite(cpsat_time_limit_s) or cpsat_time_limit_s < 0):
        raise ValueError("invalid global solver budget")
    version = SOLVER_VERSION if solver == "local" else SCHEMA2_SOLVER_VERSION
    cp_enabled = solver == "cpsat" and search_variant not in (
        "seed", "lahc", "population", "population-exact",
    )
    t_start = time.monotonic()

    def _log(msg: str) -> None:
        if progress_stream is not None:
            print(msg, file=progress_stream, flush=True)

    quarantine_set = {str(w) for w in quarantined_workloads}
    quarantine_set.update(calibration.get("quarantined_workloads", ()))
    compact_meta_by_id: dict[str, CompactTraceMeta] = {}
    compact_mode = False
    for wl in workloads:
        if wl.trace is None and wl.trace_path is not None and wl.trace_path.is_file():
            compact_mode = True
            cdir = (
                trace_cache_dir
                if trace_cache_dir is not None
                else (wl.trace_path.parent / ".compact_traces")
            )
            compact_meta_by_id[wl.workload_id] = _ensure_compact_trace(wl.trace_path, cdir)

    dependencies = build_dependencies(
        ref_state,
        workloads=workloads,
        manifest=manifest,
        compact_meta_by_id=compact_meta_by_id,
    )
    active_policy = model.replacement_policy if model.policy_measured else "lru"
    upper_cost = model.upper_refill_cost_us()

    incumbent_check = (
        check_incumbent_recipe(ref_state, incumbent_recipe)
        if incumbent_recipe is not None
        else None
    )

    anchor_placement = dict(ref_state.reference_placement)
    if incumbent_placement is None and manifest and manifest.get("inputs"):
        incumbent_placement = lm.placement_from_manifest(manifest)
    if incumbent_placement:
        anchor_placement.update(incumbent_placement)
    elif incumbent_check and incumbent_check.resolved:
        anchor_placement = incumbent_check.resolved.placement
    if incumbent_check and incumbent_check.resolved and incumbent_placement:
        changed = frozenset(
            sel for sel, span in anchor_placement.items()
            if ref_state.reference_placement.get(sel) != span
        )
        incumbent_check = replace(incumbent_check, resolved=replace(
            incumbent_check.resolved, placement=anchor_placement, changed_selectors=changed,
            moved_bytes=sum(anchor_placement[sel][1] for sel in changed),
            canonical_key=(0, incumbent_check.resolved.canonical_key),
        ))

    modeled_wls: list[SearchWorkload] = []
    unknown_wls: list[SearchWorkload] = []
    eff_class_by_id: dict[str, str] = {}

    for wl in workloads:
        cmeta = compact_meta_by_id.get(wl.workload_id)
        if wl.trace is None and cmeta is None:
            eff_class_by_id[wl.workload_id] = "missing"
            unknown_wls.append(wl)
            continue
        if wl.trace is not None:
            is_valid = (
                wl.trace.device_validated
                and wl.trace.has_device_observation
                and not wl.trace.simulator_self_check_only
                and wl.trace.control_flow_matched
                and wl.trace.render_output_matched
            )
            ev_level = wl.trace.evidence_level
            tr_src = wl.trace.trace_source
            has_wins = bool(wl.trace.windows)
        else:
            assert cmeta is not None
            is_valid = (
                cmeta.device_validated
                and cmeta.has_device_observation
                and not cmeta.simulator_self_check_only
                and cmeta.control_flow_matched
                and cmeta.render_output_matched
            )
            ev_level = cmeta.evidence_level
            tr_src = cmeta.trace_source
            has_wins = bool(cmeta.windows)
        eff_class = lm.classify_trace_evidence(
            ev_level,
            trace_source=tr_src,
            validated=is_valid,
            prediction_falsified=(wl.workload_id in quarantine_set),
        )
        eff_class_by_id[wl.workload_id] = eff_class
        if eff_class == "ordered" and has_wins:
            modeled_wls.append(wl)
        else:
            unknown_wls.append(wl)

    ref_resolved = resolve_recipe_against_reference(
        ref_state, {"schema": 1, "inputs": {}, "intervals": []}
    )

    ref_frame_replays: dict[tuple[str, int], lm.TwoWayReplayState] = {}
    ref_locality: dict[str, tuple[int, int]] = {}
    ref_total_refills: dict[str, int] = {}
    floors: dict[str, lm.WorkloadFloor] = {}
    trace_selectors_by_wl: dict[str, frozenset[str]] = {}

    anchor_replays: dict[tuple[str, int], lm.TwoWayReplayState] = {}
    worker_pool = ProcessPoolExecutor(max_workers=workers) if compact_mode and workers > 1 else None
    baseline_jobs = [
        (meta, wl, active_policy, ref_state.reference_placement, anchor_placement, trace_cache_dir)
        for wl in modeled_wls if (meta := compact_meta_by_id.get(wl.workload_id))
    ]
    baselines = iter(
        worker_pool.map(_baseline_worker, baseline_jobs) if worker_pool
        else map(_baseline_worker, baseline_jobs)
    )
    for wl in modeled_wls:
        cmeta = compact_meta_by_id.get(wl.workload_id)
        tot_refills = 0
        tot_lc = 0
        tot_jd = 0
        pre_fl = (
            precomputed_floors.get(wl.workload_id)
            if isinstance(precomputed_floors, Mapping)
            else None
        )
        incoming = _physical_warmup(wl, anchor_placement, trace_cache_dir)
        warm_selectors = frozenset(run.selector for run in wl.warmup_runs)
        if wl.warmup_path:
            warm_selectors |= frozenset(_ensure_compact_trace(
                wl.warmup_path, trace_cache_dir or wl.warmup_path.parent / ".compact_traces"
            ).selectors)
        if warm_selectors:
            pre_fl = None
        if cmeta is not None:
            trace_selectors_by_wl[wl.workload_id] = frozenset(cmeta.selectors) | warm_selectors
            win_floors: list[lm.WorkloadFloor] = []
            distinct_all: set[int] = set()
            for cwin, (st, anchor, w_lc, w_jd) in zip(cmeta.windows, next(baselines), strict=True):
                anchor_replays[wl.workload_id, cwin.frame] = anchor
                ref_frame_replays[(wl.workload_id, cwin.frame)] = st
                tot_refills += st.refills
                tot_lc += w_lc
                tot_jd += w_jd
                if pre_fl is None:
                    win_lines = _compact_lines(cmeta, cwin, anchor_placement)
                    distinct_all.update(win_lines)
                    win_floors.append(
                        lm.compute_workload_floor(
                            win_lines,
                            two_way_policy=active_policy,
                            warmup_lines=incoming,
                            upper_refill_cost_us=upper_cost,
                        )
                    )
                    del win_lines
            ref_total_refills[wl.workload_id] = tot_refills
            ref_locality[wl.workload_id] = (tot_lc, tot_jd)
            if pre_fl is not None:
                floors[wl.workload_id] = _floor_from_precomputed_dict(
                    pre_fl, upper_cost=upper_cost
                )
                continue
        else:
            assert wl.trace is not None
            trace_selectors_by_wl[wl.workload_id] = frozenset(
                run.selector for win in wl.trace.windows for run in win.runs
            ) | warm_selectors
            win_floors = []
            distinct_all = set()
            for win in wl.trace.windows:
                st = lm.full_replay_two_way(
                    win.runs,
                    ref_state.reference_placement,
                    policy=active_policy,
                    warmup_lines=_physical_warmup(wl, ref_state.reference_placement, trace_cache_dir),
                )
                ref_frame_replays[(wl.workload_id, win.frame)] = st
                anchor_replays[wl.workload_id, win.frame] = (
                    st if anchor_placement == ref_state.reference_placement else lm.full_replay_two_way(
                        win.runs, anchor_placement, policy=active_policy, warmup_lines=incoming
                    )
                )
                tot_refills += st.refills
                if pre_fl is None:
                    win_lines = lm.resolve_run_lines(win.runs, anchor_placement)
                    distinct_all.update(win_lines)
                    win_floors.append(
                        lm.compute_workload_floor(
                            win_lines,
                            two_way_policy=active_policy,
                            warmup_lines=incoming,
                            upper_refill_cost_us=upper_cost,
                        )
                    )
            ref_total_refills[wl.workload_id] = tot_refills
            ord_ref = lm.score_ordered_workload(wl.trace.windows, ref_state.reference_placement)
            ref_locality[wl.workload_id] = (ord_ref.line_crossings, ord_ref.jump_distance)
            if pre_fl is not None:
                floors[wl.workload_id] = _floor_from_precomputed_dict(
                    pre_fl, upper_cost=upper_cost
                )
                continue

        floors[wl.workload_id] = _combine_floors(win_floors, len(distinct_all))

    ref_eval_holder: list[EvaluatedSearchCandidate] = []
    free_sets_by_wl: dict[str, frozenset[int]] = {}
    for wl in modeled_wls:
        max_ft = [0] * lm.CACHE_SETS
        wins_seq = (
            compact_meta_by_id[wl.workload_id].windows
            if wl.workload_id in compact_meta_by_id
            else wl.trace.windows  # type: ignore[union-attr]
        )
        for w_obj in wins_seq:
            st = ref_frame_replays[(wl.workload_id, w_obj.frame)]
            for s_idx, ft in enumerate(st.first_touches_by_set):
                if ft > max_ft[s_idx]:
                    max_ft[s_idx] = ft
        free_sets_by_wl[wl.workload_id] = frozenset(
            s_idx for s_idx, ft in enumerate(max_ft) if ft <= 1
        )
    wl_by_id: dict[str, SearchWorkload] = {wl.workload_id: wl for wl in modeled_wls}

    def _build_compact_worker_args(
        wl_id: str,
        resolved: ResolvedRecipe,
        *,
        compute_locality: bool,
    ) -> tuple[
        str,
        str,
        tuple[tuple[int, int, int], ...],
        tuple[str, ...],
        dict[int, lm.TwoWayReplayState],
        dict[str, tuple[int, int]],
        frozenset[str],
        bool,
        bool,
        bool,
    ]:
        cmeta = compact_meta_by_id[wl_id]
        win_specs = tuple((cw.frame, cw.byte_offset, cw.n_runs) for cw in cmeta.windows)
        ref_by_frame = {cw.frame: ref_frame_replays[(wl_id, cw.frame)] for cw in cmeta.windows}
        sub_pl = {sel: resolved.placement[sel] for sel in cmeta.selectors if sel in resolved.placement}
        changed_sub = frozenset(resolved.changed_selectors & set(cmeta.selectors))
        incoming = _physical_warmup(wl_by_id[wl_id], resolved.placement, trace_cache_dir)
        if any(st.warmup_lines != incoming for st in ref_by_frame.values()):
            changed_sub = frozenset(cmeta.selectors)
            ref_by_frame = {f: replace(st, warmup_lines=incoming) for f, st in ref_by_frame.items()}
        if len(changed_sub) * 2 >= len(cmeta.selectors):
            # A full replay only needs the policy and initial state. Avoid copying
            # every reference miss through the process queue for every proposal.
            ref_by_frame = {f: replace(st, refill_events_by_set=(), placement=None)
                            for f, st in ref_by_frame.items()}
        return (
            wl_id,
            str(cmeta.runs_bin_path),
            win_specs,
            cmeta.selectors,
            ref_by_frame,
            sub_pl,
            changed_sub,
            compute_locality,
            compute_locality and model.policy_measured,
            indexed_replay,
        )

    def _screen_target_refills(
        target_id: str,
        resolved_items: list[tuple[ActiveIntervals, ResolvedRecipe]],
    ) -> list[int]:
        """Fast target-only refill screening across a step's proposals (parallel when pooled)."""
        if not resolved_items:
            return []
        cmeta = compact_meta_by_id.get(target_id)
        if cmeta is not None:
            wl_sels = trace_selectors_by_wl[target_id]
            jobs: list[tuple[int, Any]] = []
            results = [ref_total_refills[target_id]] * len(resolved_items)
            for idx, (_, res) in enumerate(resolved_items):
                if res.changed_selectors.isdisjoint(wl_sels):
                    continue
                jobs.append(
                    (idx, _build_compact_worker_args(target_id, res, compute_locality=False))
                )
            if not jobs:
                return results
            if worker_pool is not None and len(jobs) >= 2:
                mapped = list(worker_pool.map(_score_compact_wl_worker, [j[1] for j in jobs]))
                for (idx, _), (_, win_res, _, _, _, _) in zip(jobs, mapped, strict=True):
                    results[idx] = sum(item[1] for item in win_res)
            else:
                for idx, arg in jobs:
                    _, win_res, _, _, _, _ = _score_compact_wl_worker(arg)
                    results[idx] = sum(item[1] for item in win_res)
            return results

        wl = wl_by_id[target_id]
        assert wl.trace is not None
        wl_sels = trace_selectors_by_wl[target_id]
        out_refills: list[int] = []
        for _, res in resolved_items:
            if res.changed_selectors.isdisjoint(wl_sels):
                out_refills.append(ref_total_refills[target_id])
                continue
            tot = 0
            for win in wl.trace.windows:
                ref_st = ref_frame_replays[(target_id, win.frame)]
                incoming = _physical_warmup(wl, res.placement, trace_cache_dir)
                cand_st = (lm.incremental_replay_two_way(
                    ref_st, win.runs, res.placement, changed_selectors=res.changed_selectors,
                ) if incoming == ref_st.warmup_lines else lm.full_replay_two_way(
                    win.runs, res.placement, policy=active_policy, warmup_lines=incoming,
                ))
                tot += cand_st.refills
            out_refills.append(tot)
        return out_refills

    assumption_anchors = defaultdict(dict)
    reference_assumptions = {}
    required_assumptions = _required_assumptions(model)

    def score_resolved(
        candidate_id: str,
        resolved: ResolvedRecipe,
        predictions_out: dict[str, lm.WorkloadHeadroomPrediction] | None = None,
    ) -> EvaluatedSearchCandidate:
        primary_predictions = {} if predictions_out is None else predictions_out
        is_ref = candidate_id == "reference"
        changed_sels = resolved.changed_selectors
        changed_lines: set[int] = set()
        for sel in changed_sels:
            for pl in (ref_state.reference_placement, resolved.placement):
                if sel in pl and not sel.startswith("itcm:"):
                    addr, size = pl[sel]
                    changed_lines.update(lm.instruction_flash_lines(addr, size))

        has_unowned_change = bool(changed_sels & dependencies.unowned_selectors)
        cand_evals: dict[str, lm.WorkloadEvaluation] = {}
        frame_replays: dict[tuple[str, int], lm.TwoWayReplayState] = {}
        conflicting_sets_map: dict[str, frozenset[int]] = {}
        total_refills: dict[str, int] = {}
        moved_unknown: set[str] = set()

        effective_refill_calibrated = model.calibrated
        touched_for_alt: list[SearchWorkload] = []
        ref_eval_cur = ref_eval_holder[0] if ref_eval_holder else None

        # Pre-dispatch touched compact workloads across the worker pool in parallel.
        parallel_compact_results: dict[
            str, tuple[list[tuple[int, int, int, int]], frozenset[int], int, int]
        ] = {}
        alternate_counts = {}
        if candidate_id not in ("reference", "incumbent") and compact_mode:
            compact_jobs: list[Any] = []
            for wl in modeled_wls:
                if (
                    wl.workload_id in compact_meta_by_id
                    and not changed_sels.isdisjoint(trace_selectors_by_wl[wl.workload_id])
                ):
                    compact_jobs.append(
                        _build_compact_worker_args(
                            wl.workload_id, resolved, compute_locality=True
                        )
                    )
            if compact_jobs:
                compact_jobs.sort(key=lambda job: -sum(spec[2] for spec in job[2]))
                dispatch = worker_pool.map if worker_pool else map
                for w_id, win_res, csets, w_lc_p, w_jd_p, alt in dispatch(
                    _score_compact_wl_worker, compact_jobs
                ):
                    alternate_counts[w_id] = alt
                    parallel_compact_results[w_id] = (win_res, csets, w_lc_p, w_jd_p)

        for wl in modeled_wls:
            cmeta = compact_meta_by_id.get(wl.workload_id)
            wl_sels = trace_selectors_by_wl[wl.workload_id]
            if (not is_ref and candidate_id != "incumbent" and ref_eval_cur is not None
                    and changed_sels.isdisjoint(wl_sels)):
                # No executed selector of this workload moved: exact reference reuse.
                cand_evals[wl.workload_id] = replace(
                    ref_eval_cur.layout.workload_evaluations[wl.workload_id],
                    holds_under_alternatives=True,
                )
                total_refills[wl.workload_id] = ref_total_refills[wl.workload_id]
                conflicting_sets_map[wl.workload_id] = ref_eval_cur.conflicting_sets_by_workload[
                    wl.workload_id
                ]
                if not compact_mode:
                    wins_iter = cmeta.windows if cmeta is not None else wl.trace.windows  # type: ignore[union-attr]
                    for w_obj in wins_iter:
                        frame_replays[(wl.workload_id, w_obj.frame)] = ref_frame_replays[
                            (wl.workload_id, w_obj.frame)
                        ]
                continue

            calibrated = (
                effective_refill_calibrated and wl.calibrated is not False
            )
            seq_cost: float | tuple[float, float] = (
                model.sequential_refill_cost_us[0]
                if calibrated
                else model.sequential_refill_cost_us
            )
            nonseq_cost: float | tuple[float, float] = (
                model.nonsequential_refill_cost_us[0]
                if calibrated
                else model.nonsequential_refill_cost_us
            )
            deltas: list[lm.FrameRefillDelta] = []
            w_refills = 0
            w_conflicts: set[int] = set()
            w_lc = 0
            w_jd = 0

            if cmeta is not None:
                if not is_ref and wl.workload_id in parallel_compact_results:
                    win_res_list, par_csets, w_lc, w_jd = parallel_compact_results[wl.workload_id]
                    w_conflicts.update(par_csets)
                    win_by_frame = {cw.frame: cw for cw in cmeta.windows}
                    for fr, rf_n, seq_n, nonseq_n in win_res_list:
                        w_refills += rf_n
                        anchor_st = anchor_replays[wl.workload_id, fr]
                        anchor_val = _workload_anchor_for_window(wl, win_by_frame[fr])
                        deltas.append(
                            lm.FrameRefillDelta(
                                frame=fr,
                                anchor_us=anchor_val,
                                anchor_seq_refills=anchor_st.sequential_refills,
                                anchor_nonseq_refills=anchor_st.nonsequential_refills,
                                candidate_seq_refills=seq_n,
                                candidate_nonseq_refills=nonseq_n,
                            )
                        )
                else:
                    for cwin in cmeta.windows:
                        ref_st = ref_frame_replays[(wl.workload_id, cwin.frame)]
                        if candidate_id == "incumbent":
                            cand_st = anchor_replays[wl.workload_id, cwin.frame]
                        elif is_ref:
                            cand_st = ref_st
                            w_lc, w_jd = ref_locality[wl.workload_id]
                        else:
                            runs_arr = _load_compact_window_runs(cmeta, cwin)
                            cand_st, win_lc, win_jd = _incremental_replay_compact_two_way(
                                ref_st,
                                runs_arr,
                                cmeta.selectors,
                                resolved.placement,
                                changed_selectors=changed_sels,
                                compute_locality=True,
                            )
                            del runs_arr
                            w_lc += win_lc
                            w_jd += win_jd
                        w_conflicts.update(_conflicting_sets_from_replay(cand_st))
                        w_refills += cand_st.refills
                        anchor_st = anchor_replays[wl.workload_id, cwin.frame]
                        anchor_val = _workload_anchor_for_window(wl, cwin)
                        deltas.append(
                            lm.FrameRefillDelta(
                                frame=cwin.frame,
                                anchor_us=anchor_val,
                                anchor_seq_refills=anchor_st.sequential_refills,
                                anchor_nonseq_refills=anchor_st.nonsequential_refills,
                                candidate_seq_refills=cand_st.sequential_refills,
                                candidate_nonseq_refills=cand_st.nonsequential_refills,
                            )
                        )
                tr_source = cmeta.trace_source
                tr_unknowns = cmeta.unknowns
            else:
                assert wl.trace is not None
                for win in wl.trace.windows:
                    ref_st = ref_frame_replays[(wl.workload_id, win.frame)]
                    incoming = _physical_warmup(wl, resolved.placement, trace_cache_dir)
                    cand_st = (
                        ref_st
                        if is_ref
                        else lm.full_replay_two_way(
                            win.runs, resolved.placement, policy=active_policy, warmup_lines=incoming
                        ) if incoming != ref_st.warmup_lines
                        else lm.incremental_replay_two_way(
                            ref_st,
                            win.runs,
                            resolved.placement,
                            changed_selectors=changed_sels,
                        )
                    )
                    frame_replays[(wl.workload_id, win.frame)] = cand_st
                    w_conflicts.update(_conflicting_sets_from_replay(cand_st))
                    w_refills += cand_st.refills
                    anchor_st = anchor_replays[wl.workload_id, win.frame]
                    anchor_val = _workload_anchor_for_window(wl, win)
                    deltas.append(
                        lm.FrameRefillDelta(
                            frame=win.frame,
                            anchor_us=anchor_val,
                            anchor_seq_refills=anchor_st.sequential_refills,
                            anchor_nonseq_refills=anchor_st.nonsequential_refills,
                            candidate_seq_refills=cand_st.sequential_refills,
                            candidate_nonseq_refills=cand_st.nonsequential_refills,
                        )
                    )
                if is_ref:
                    w_lc, w_jd = ref_locality[wl.workload_id]
                else:
                    ord_score = lm.score_ordered_workload(wl.trace.windows, resolved.placement)
                    w_lc = ord_score.line_crossings
                    w_jd = ord_score.jump_distance
                tr_source = wl.trace.trace_source
                tr_unknowns = wl.trace.unknowns

            total_refills[wl.workload_id] = w_refills
            conflicting_sets_map[wl.workload_id] = frozenset(w_conflicts)
            pred = lm.predict_workload_headroom(
                deltas,
                calibrated=calibrated,
                seq_cost_us=seq_cost,
                nonseq_cost_us=nonseq_cost,
                untraced_anchor_peak_us=wl.untraced_anchor_peak_us,
            )
            primary_predictions[wl.workload_id] = pred
            pred = pred.targeted_frames()
            w_sels = {
                s for s, users in dependencies.section_workloads.items() if wl.workload_id in users
            }
            is_affected = has_unowned_change or bool(changed_sels & w_sels)
            touches_shared = any(
                (n in w_sels)
                for sel in changed_sels
                for n in dependencies.shared_line_neighbors.get(sel, ())
            )
            cand_evals[wl.workload_id] = lm.WorkloadEvaluation(
                evidence_level="ordered",
                validated=True,
                predicted_peak_u_us=pred.predicted_peak_u_us,
                anchor_peak_us=pred.anchor_peak_us,
                allowances_us=wl.allowances_us,
                control_peaks_us=wl.control_peaks_us,
                trace_source=tr_source,
                prediction_falsified=False,
                provisional=pred.provisional,
                affected=is_affected,
                touches_shared_line=touches_shared,
                holds_under_alternatives=True,
                untraced_frames_unverified=pred.untraced_frames_unverified,
                line_crossings=w_lc,
                jump_distance=w_jd,
                unknowns=tr_unknowns,
                window_deltas=tuple(deltas),
                frame_predictions_us=pred.frame_predictions_us,
            )
            touched_for_alt.append(wl)

        if modeled_wls and (is_ref or all(
            not lm._check_control_allowances(wid, ev, ev.anchor_peak_us, objective)
            for wid, ev in cand_evals.items()
        )):
            jobs = [
                (wl, compact_meta_by_id.get(wl.workload_id), anchor_placement,
                 resolved.placement, model, primary_predictions[wl.workload_id],
                 assumption_anchors[wl.workload_id], alternate_counts.get(wl.workload_id, {}),
                 trace_cache_dir)
                for wl in touched_for_alt
            ]
            results = worker_pool.map(_assumption_worker, jobs) if worker_pool else map(
                _assumption_worker, jobs
            )
            by_workload = dict(reference_assumptions)
            for wl, (predicted, cached) in zip(touched_for_alt, results, strict=True):
                assumption_anchors[wl.workload_id] = cached
                by_workload[wl.workload_id] = predicted
            if is_ref:
                reference_assumptions.update(by_workload)
            predictions = defaultdict(dict)
            for wid, alternatives in by_workload.items():
                for key, value in alternatives.items():
                    predictions[key][wid] = value
                cand_evals[wid] = replace(cand_evals[wid], assumption_peaks_us={
                    f"{p}/{state}": pred.predicted_peak_u_us
                    for (p, state), pred in alternatives.items()
                })
            hold_report = lm.check_assumption_predictions(
                predictions, wl_by_id, objective=objective
            )
            if not hold_report.holds:
                for w_id, ev in list(cand_evals.items()):
                    cand_evals[w_id] = replace(ev, holds_under_alternatives=False)

        for wl in unknown_wls:
            w_sels = {
                s
                for s, users in dependencies.section_workloads.items()
                if wl.workload_id in users or wl.effect in users
            }
            is_affected = (not is_ref) and (has_unowned_change or bool(changed_sels & w_sels))
            w_lines: set[int] = set()
            for sel in w_sels - changed_sels:
                if sel in resolved.placement and not sel.startswith("itcm:"):
                    addr, size = resolved.placement[sel]
                    w_lines.update(lm.instruction_flash_lines(addr, size))
            touches_shared = (not is_ref) and bool(w_lines & changed_lines)
            if is_affected or touches_shared:
                moved_unknown.add(wl.workload_id)

            if wl.trace is None:
                cand_evals[wl.workload_id] = lm.WorkloadEvaluation(
                    evidence_level="missing",
                    validated=False,
                    affected=is_affected,
                    touches_shared_line=touches_shared,
                )
            else:
                is_valid = (
                    wl.trace.device_validated
                    and wl.trace.has_device_observation
                    and not wl.trace.simulator_self_check_only
                    and wl.trace.control_flow_matched
                    and wl.trace.render_output_matched
                )
                cand_evals[wl.workload_id] = lm.WorkloadEvaluation(
                    evidence_level=wl.trace.evidence_level,
                    validated=is_valid,
                    trace_source=wl.trace.trace_source,
                    prediction_falsified=(wl.workload_id in quarantine_set),
                    affected=is_affected,
                    touches_shared_line=touches_shared,
                    unknowns=wl.trace.unknowns,
                )

        locality_cost = int(
            sum(ev.line_crossings + ev.jump_distance for ev in cand_evals.values())
        )
        layout = lm.CandidateLayout(
            candidate_id=candidate_id,
            workload_evaluations=cand_evals,
            moved_bytes=resolved.moved_bytes,
            padding_bytes=resolved.padding_bytes,
            locality_cost=locality_cost,
            canonical_recipe_key=resolved.canonical_key,
            moved_unknown_workloads=tuple(sorted(moved_unknown)),
        )
        return EvaluatedSearchCandidate(
            candidate_id=candidate_id,
            resolved=resolved,
            layout=layout,
            frame_replays={} if compact_mode else frame_replays,
            total_refills_by_workload=total_refills,
            changed_interval_signature=_interval_signature(resolved.recipe),
            conflicting_sets_by_workload=conflicting_sets_map,
        )

    from layout_telemetry import CandidateLog

    checkpoint_key = lc.digest({
        "minimum_margin_us": minimum_margin_us, "indexed_replay": indexed_replay,
        "warmup_digests": {w.workload_id: lc.file_digest(w.warmup_path) for w in workloads if w.warmup_path},
        **solver_identity(solver), "flash_bytes": flash_bytes, "floors": precomputed_floors,
        "version": version, "solver": solver, "model": model, "anchor": anchor_placement,
        "manifest": manifest_sha256, "hex": hex_sha256, "padding": max_added_padding_bytes,
        "time": cpsat_time_limit_s, "episodes": max_episodes_per_window, "gated": allow_gated,
        "quarantine": quarantine_set, "workloads": workloads, "floor": min_gain_us,
        "incumbent": incumbent_recipe, "seeds": seeds if solver != "local" else None, "workers": workers,
        "traces": {wid: meta.runs_bin_path.name for wid, meta in compact_meta_by_id.items()},
        "variant": search_variant, "elite_recipes": elite_recipes, "objective": objective,
        "journal": str(candidate_log_path), "coverage_revision": coverage_revision,
    })

    rebuild = cache is not None and not cache.bypass.isdisjoint({"trg", "search"})
    journal = CandidateLog(candidate_log_path, checkpoint_key, seeds[0] if seeds else 1,
                           coverage_revision, rebuild=(rebuild or checkpoint_path is None
                                                       or not checkpoint_path.is_file()),
                           objective=objective,
                           started_at=t_start, quarantined_workloads=quarantine_set,
                           minimum_margin_us=minimum_margin_us, required_assumptions=required_assumptions)
    if candidate_log_path is not None and "reference" not in journal.results:
        rebuild = True
    journal.propose("reference", None, "reference", ref_resolved.canonical_key)
    reference_predictions = {}
    ref_eval = score_resolved("reference", ref_resolved, reference_predictions)
    journal.complete("reference", ref_eval)
    ref_eval_holder.append(ref_eval)
    ref_rank_single = lm.rank_candidates(
        [ref_eval.layout], quarantined_workloads=quarantine_set, objective=objective,
        minimum_margin_us=minimum_margin_us, required_assumptions=required_assumptions,
    )
    ref_hval = ref_rank_single.ranked[0].headroom_value if ref_rank_single.ranked else 0.0
    ref_min_h = ref_rank_single.ranked[0].min_headroom_us if ref_rank_single.ranked else 0.0
    _log(
        f"[search] reference scored in {time.monotonic() - t_start:.1f}s: "
        f"modeled={len(modeled_wls)} hval={ref_hval:.4f} min_h={ref_min_h:.1f}us "
        f"objective={objective}"
    )

    if not modeled_wls:
        if worker_pool is not None:
            worker_pool.shutdown()
        empty_ranking = lm.rank_candidates(
            [ref_eval.layout], quarantined_workloads=quarantine_set, objective=objective
        )
        unknown_tags = tuple(
            sorted(
                {f"unknown_workload:{wl.workload_id}" for wl in unknown_wls}
                | {f"downgraded:{w}" for w in empty_ranking.downgraded_to_sampled_workloads}
                | {f"quarantined:{w}" for w in empty_ranking.quarantined_workloads}
            )
        )
        trial = lr.TrialRecord(
            candidate_log=str(candidate_log_path) if candidate_log_path else None,
            coverage_revision=coverage_revision,
            policy_version=policy_version,
            model=model,
            seeds=tuple(seeds),
            budgets={**budgets.to_dict(), "max_added_padding_bytes": max_added_padding_bytes,
                     "max_episodes_per_window": max_episodes_per_window,
                     "cpsat_time_limit_s": cpsat_time_limit_s},
            parent_layout_sha256=ref_state.parent_layout_sha256,
            proposed_intervals=(),
            search_order=(),
            solver_version=version,
            solver_status="insufficient_evidence",
            static_checks={"reference_valid": True, "checked_candidates": 0},
            workload_scores={},
            workload_floors={},
            unknowns=unknown_tags,
            timings={"elapsed_s": round(time.monotonic() - t_start, 6)},
            evidence_refs=tuple(evidence_refs),
            decision="retain_incumbent",
        )
        return SearchResult(
            status="insufficient_evidence",
            decision="retain_incumbent",
            preserve_baseline=True,
            reference_candidate=ref_eval,
            evaluated_candidates=(),
            ranking=empty_ranking,
            shortlist=(),
            held_candidates=(),
            workload_floors=floors,
            skipped_below_floor_workloads=(),
            wider_moves_candidates=(),
            incumbent_check=incumbent_check,
            trial_record=trial,
        )

    combined_edges = dict(
        _extract_trace_edges(ref_state, modeled_wls, compact_meta_by_id=compact_meta_by_id)
    )
    if edge_weights:
        for pair, w in edge_weights.items():
            combined_edges[pair] = combined_edges.get(pair, 0.0) + float(w)

    skipped_below_floor = tuple(
        sorted(
            w_id
            for w_id, fl in floors.items()
            if fl.skip_below_min_gain(min_gain_us)
        )
    )
    eligible_workloads = [
        wl.workload_id
        for wl in modeled_wls
        if not floors[wl.workload_id].skip_below_min_gain(min_gain_us)
    ]

    evaluated_by_canon: dict[tuple[Any, ...], EvaluatedSearchCandidate] = {}
    search_order_log: list[str] = []
    budget_hit = False

    def _serialize_candidate_for_cp(cand: EvaluatedSearchCandidate) -> dict[str, Any]:
        evals_out: dict[str, dict[str, Any]] = {}
        for w_id, ev in cand.layout.workload_evaluations.items():
            evals_out[w_id] = {
                "evidence_level": ev.evidence_level,
                "validated": ev.validated,
                "predicted_peak_u_us": ev.predicted_peak_u_us,
                "anchor_peak_us": ev.anchor_peak_us,
                "allowances_us": (
                    dict(ev.allowances_us)
                    if isinstance(ev.allowances_us, Mapping)
                    else ev.allowances_us
                ),
                "control_peaks_us": dict(ev.control_peaks_us),
                "trace_source": ev.trace_source,
                "prediction_falsified": ev.prediction_falsified,
                "provisional": ev.provisional,
                "affected": ev.affected,
                "touches_shared_line": ev.touches_shared_line,
                "holds_under_alternatives": ev.holds_under_alternatives,
                "untraced_frames_unverified": ev.untraced_frames_unverified,
                "line_crossings": ev.line_crossings,
                "jump_distance": ev.jump_distance,
                "unknowns": list(ev.unknowns),
                "assumption_peaks_us": dict(ev.assumption_peaks_us),
                "window_deltas": [vars(delta) for delta in ev.window_deltas],
                "frame_predictions_us": list(ev.frame_predictions_us),
            }
        return {
            "candidate_id": cand.candidate_id,
            "recipe": cand.resolved.recipe,
            "moved_bytes": cand.layout.moved_bytes,
            "padding_bytes": cand.layout.padding_bytes,
            "locality_cost": cand.layout.locality_cost,
            "moved_unknown_workloads": list(cand.layout.moved_unknown_workloads),
            "total_refills_by_workload": dict(cand.total_refills_by_workload),
            "conflicting_sets_by_workload": {
                w_id: sorted(s) for w_id, s in cand.conflicting_sets_by_workload.items()
            },
            "workload_evaluations": evals_out,
        }


    pending_colors: list[dict[str, int]] | dict[str, Any] | None = None

    def _save_search_checkpoint() -> None:
        if checkpoint_path is None:
            return
        payload = {
            "schema": 1,
            "parent_layout_sha256": ref_state.parent_layout_sha256,
            "objective": objective,
            "model_policy": active_policy,
            "search_key": checkpoint_key,
            "max_candidates": budgets.max_candidates,
            "search_order": list(search_order_log),
            "pending_colors": pending_colors,
            "candidates": [
                _serialize_candidate_for_cp(c) for c in evaluated_by_canon.values()
            ],
        }
        _atomic_write_json_search(checkpoint_path, payload)

    if not rebuild and checkpoint_path is not None and checkpoint_path.is_file():
        try:
            cp_raw = json.loads(checkpoint_path.read_text(encoding="utf-8"))
            if (
                cp_raw.get("schema") == 1
                and cp_raw.get("parent_layout_sha256") == ref_state.parent_layout_sha256
                and cp_raw.get("objective") == objective
                and cp_raw.get("model_policy") == active_policy
                and cp_raw.get("search_key") == checkpoint_key
            ):
                for entry in cp_raw.get("candidates", ()):
                    if (candidate_log_path is not None
                            and journal.results.get(entry["candidate_id"], {}).get("event") != "complete"):
                        raise ValueError("checkpoint candidate has no complete journal entry")
                    try:
                        if entry["candidate_id"] == "incumbent":
                            if not incumbent_check or not incumbent_check.resolved:
                                continue
                            res = incumbent_check.resolved
                        else:
                            res = resolve_recipe_against_reference(ref_state, entry["recipe"])
                    except (hl.RecipeDrift, hl.LayoutError, KeyError, ValueError):
                        continue
                    evals_restored: dict[str, lm.WorkloadEvaluation] = {}
                    for w_id, evd in entry.get("workload_evaluations", {}).items():
                        evals_restored[w_id] = lm.WorkloadEvaluation(
                            evidence_level=str(evd["evidence_level"]),
                            validated=bool(evd["validated"]),
                            predicted_peak_u_us=(
                                float(evd["predicted_peak_u_us"])
                                if evd.get("predicted_peak_u_us") is not None
                                else None
                            ),
                            anchor_peak_us=(
                                float(evd["anchor_peak_us"])
                                if evd.get("anchor_peak_us") is not None
                                else None
                            ),
                            allowances_us=evd.get("allowances_us"),
                            control_peaks_us={
                                str(k): float(v)
                                for k, v in dict(evd.get("control_peaks_us", {})).items()
                            },
                            trace_source=str(evd.get("trace_source", "armv7em_emulator")),
                            prediction_falsified=bool(evd.get("prediction_falsified", False)),
                            provisional=bool(evd.get("provisional", False)),
                            affected=bool(evd.get("affected", False)),
                            touches_shared_line=bool(evd.get("touches_shared_line", False)),
                            holds_under_alternatives=bool(evd.get("holds_under_alternatives", True)),
                            untraced_frames_unverified=bool(
                                evd.get("untraced_frames_unverified", False)
                            ),
                            line_crossings=int(evd.get("line_crossings", 0)),
                            jump_distance=int(evd.get("jump_distance", 0)),
                            unknowns=tuple(str(u) for u in evd.get("unknowns", ())),
                            assumption_peaks_us=dict(evd["assumption_peaks_us"]),
                            window_deltas=tuple(lm.FrameRefillDelta(**d) for d in evd["window_deltas"]),
                            frame_predictions_us=tuple(evd["frame_predictions_us"]),
                        )
                    lay = lm.CandidateLayout(
                        candidate_id=str(entry["candidate_id"]),
                        workload_evaluations=evals_restored,
                        moved_bytes=int(entry.get("moved_bytes", res.moved_bytes)),
                        padding_bytes=int(entry.get("padding_bytes", res.padding_bytes)),
                        locality_cost=int(entry.get("locality_cost", 0)),
                        canonical_recipe_key=res.canonical_key,
                        moved_unknown_workloads=tuple(
                            str(w) for w in entry.get("moved_unknown_workloads", ())
                        ),
                    )
                    restored = EvaluatedSearchCandidate(
                        candidate_id=str(entry["candidate_id"]),
                        resolved=res,
                        layout=lay,
                        frame_replays={},
                        total_refills_by_workload={
                            str(k): int(v)
                            for k, v in dict(entry.get("total_refills_by_workload", {})).items()
                        },
                        changed_interval_signature=_interval_signature(res.recipe),
                        conflicting_sets_by_workload={
                            str(k): frozenset(int(s) for s in v)
                            for k, v in dict(
                                entry.get("conflicting_sets_by_workload", {})
                            ).items()
                        },
                    )
                    evaluated_by_canon[res.canonical_key] = restored
                search_order_log.extend(str(x) for x in cp_raw.get("search_order", ()))
                if len(evaluated_by_canon) == len(cp_raw.get("candidates", ())):
                    pending_colors = cp_raw.get("pending_colors")
                if evaluated_by_canon:
                    _log(
                        f"[search] resumed {len(evaluated_by_canon)}/{budgets.max_candidates} "
                        f"candidates from {checkpoint_path.name}"
                    )
        except (OSError, ValueError, TypeError, KeyError, AttributeError) as exc:
            _log(f"[search] ignoring incomplete checkpoint: {exc}")
            evaluated_by_canon.clear()
            search_order_log.clear()
            pending_colors = None

    def budget_expired() -> bool:
        if len(evaluated_by_canon) >= budgets.max_candidates:
            return True
        if budgets.time_limit_s is not None and (time.monotonic() - t_start) >= budgets.time_limit_s:
            return True
        return False

    if incumbent_check is not None and incumbent_check.compatible and incumbent_check.resolved is not None:
        if (
            incumbent_check.resolved.canonical_key != ref_resolved.canonical_key
            and incumbent_check.resolved.canonical_key not in evaluated_by_canon
            and not budget_expired()
        ):
            t_c0 = time.monotonic()
            journal.propose("incumbent", "reference", "incumbent", incumbent_check.resolved.canonical_key)
            inc_cand = score_resolved("incumbent", incumbent_check.resolved)
            journal.complete("incumbent", inc_cand)
            evaluated_by_canon[inc_cand.resolved.canonical_key] = inc_cand
            search_order_log.append("incumbent")
            _save_search_checkpoint()
            _log(
                f"[search {len(evaluated_by_canon)}/{budgets.max_candidates}] incumbent "
                f"dt={time.monotonic() - t_c0:.1f}s"
            )

    def target_priority(
        cand: EvaluatedSearchCandidate,
        saturated: set[str],
    ) -> list[str]:
        active_targets = [w_id for w_id in eligible_workloads if w_id not in saturated]
        active_targets.sort(
            key=lambda w_id: (
                lm.QUALIFICATION_LIMIT_US
                - float(cand.layout.workload_evaluations[w_id].predicted_peak_u_us or 0.0),
                -floors[w_id].recoverable_us,
                w_id,
            )
        )
        return active_targets

    def focus_keys_for_target(
        target_id: str,
        cand: EvaluatedSearchCandidate,
        reopen_all: bool,
    ) -> frozenset[SectionKey]:
        # Prefer actually executed trace selectors so we focus on real runtime code.
        exec_sels = trace_selectors_by_wl.get(target_id, frozenset())
        sels = (
            set(exec_sels)
            if exec_sels
            else {s for s, users in dependencies.section_workloads.items() if target_id in users}
        )
        expanded = set(sels)
        for s in sels:
            expanded.update(dependencies.shared_line_neighbors.get(s, ()))
        if reopen_all:
            return frozenset(
                ref_state.key_by_selector[s]
                for s in expanded
                if s in ref_state.key_by_selector
                and (allow_gated or ref_state.key_by_selector[s] not in ref_state.gated)
            )
        conflicting_sets: set[int] = set(cand.conflicting_sets_by_workload.get(target_id, ()))
        if not conflicting_sets:
            for (w_id, _), st in cand.frame_replays.items():
                if w_id == target_id:
                    for set_idx, rf in enumerate(st.refills_by_set):
                        if rf > st.first_touches_by_set[set_idx] or st.first_touches_by_set[set_idx] > lm.CACHE_WAYS:
                            conflicting_sets.add(set_idx)
        if not conflicting_sets:
            return frozenset(
                ref_state.key_by_selector[s]
                for s in expanded
                if s in ref_state.key_by_selector
                and (allow_gated or ref_state.key_by_selector[s] not in ref_state.gated)
            )
        focused: set[SectionKey] = set()
        for s in expanded:
            key = ref_state.key_by_selector.get(s)
            if key is None or (not allow_gated and key in ref_state.gated):
                continue
            addr, size = cand.resolved.placement[s]
            lines = lm.instruction_flash_lines(addr, size)
            if any((line % lm.CACHE_SETS) in conflicting_sets for line in lines):
                focused.add(key)
        return frozenset(focused) if focused else frozenset(
            ref_state.key_by_selector[s]
            for s in expanded
            if s in ref_state.key_by_selector
            and (allow_gated or ref_state.key_by_selector[s] not in ref_state.gated)
        )

    used_cand_ids: set[str] = {"reference", *(c.candidate_id for c in evaluated_by_canon.values())}
    if solver == "local":
        used_cand_ids.update(journal.proposals)

    def _next_cand_id(seed_val: int) -> str:
        seq = len(evaluated_by_canon) + 1
        while True:
            cid = f"cand_s{seed_val}_{seq:03d}"
            if cid not in used_cand_ids:
                used_cand_ids.add(cid)
                return cid
            seq += 1

    floor_cache = {}

    def exact_layout(layout: lm.CandidateLayout) -> lm.CandidateLayout:
        """Resolve physical OPT only for tied or reported candidates."""
        scored = (ref_eval if layout.candidate_id == "reference"
                  else evaluated_by_canon[layout.canonical_recipe_key])
        placement = scored.resolved.placement
        keys = {}
        jobs = []
        missing = []
        for wid, wl in wl_by_id.items():
            subset = {sel: placement[sel] for sel in trace_selectors_by_wl[wid] if sel in placement}
            if getattr(wl, "warmup_runs", ()) or getattr(wl, "warmup_path", None):
                subset = placement
            key = wid, tuple(sorted(subset.items()))
            keys[wid] = key
            if key not in floor_cache:
                jobs.append((wl, compact_meta_by_id.get(wid), subset, trace_cache_dir))
                missing.append(key)
        results = worker_pool.map(_optimal_counts, jobs) if worker_pool else map(_optimal_counts, jobs)
        floor_cache.update(zip(missing, results, strict=True))
        evaluations = dict(layout.workload_evaluations)
        for wid, key in keys.items():
            ev = evaluations[wid]
            counts = floor_cache[key]
            if len(counts) != len(ev.window_deltas):
                raise ValueError(f"{wid}: incomplete physical replay")
            gaps = tuple(
                max(0, d.candidate_seq_refills + d.candidate_nonseq_refills - counts[d.frame])
                for d in ev.window_deltas
            )
            evaluations[wid] = replace(ev, window_refill_gaps=gaps)
        return replace(layout, workload_evaluations=evaluations)

    def rank_pool(layouts: Sequence[lm.CandidateLayout], *, margin=minimum_margin_us):
        """Resolve exact objective ties before byte and locality costs."""
        options = dict(
            quarantined_workloads=quarantine_set, objective=objective,
            minimum_margin_us=margin, required_assumptions=required_assumptions,
        )
        initial = lm.rank_candidates(layouts, **options)
        groups = defaultdict(list)
        for row in initial.ranked:
            if row.admissible and not row.held_for_direct_measurement:
                groups[row.objective_pair(objective)].append(row.candidate_id)
        tied = {cid for ids in groups.values() if len(ids) > 1 for cid in ids}
        if not tied:
            return initial
        return lm.rank_candidates(
            [exact_layout(c) if c.candidate_id in tied else c for c in layouts], **options
        )

    # Build diverse warm-start states from any retained admissible checkpoint candidates
    # that already beat reference, so resumed/pruned runs stack multi-effect gains on top.
    warm_starts: list[tuple[EvaluatedSearchCandidate, ActiveIntervals]] = []
    if evaluated_by_canon:
        init_rank = rank_pool([ref_eval.layout, *(c.layout for c in evaluated_by_canon.values())])
        init_ids = [item.candidate_id for item in init_rank.ranked]
        ref_pos_init = init_ids.index("reference")
        by_id_init = {c.candidate_id: c for c in evaluated_by_canon.values()}
        warm_covered: set[tuple[str, tuple[str, ...]]] = set()
        warm_deferred: list[tuple[EvaluatedSearchCandidate, ActiveIntervals]] = []
        for idx_r, r_item in enumerate(init_rank.ranked):
            if (
                idx_r >= ref_pos_init
                or r_item.candidate_id == "reference"
                or not r_item.admissible
                or r_item.held_for_direct_measurement
            ):
                continue
            cand_obj = by_id_init[r_item.candidate_id]
            if cand_obj.resolved.recipe.get("departure"):
                continue
            act_rec = _active_intervals_from_recipe(ref_state, cand_obj.resolved.recipe)
            if act_rec is None or not act_rec:
                continue
            if not (cand_obj.changed_interval_signature <= warm_covered):
                warm_starts.append((cand_obj, act_rec))
                warm_covered.update(cand_obj.changed_interval_signature)
            else:
                warm_deferred.append((cand_obj, act_rec))
        warm_starts.extend(warm_deferred)

    max_warm_seeds = (
        1
        if len(seeds) == 1 and warm_starts
        else min(len(warm_starts), max(0, len(seeds) - 1))
    )

    active_selectors = set(ref_state.key_by_selector).intersection(
        {ref_state.selector_by_key[key] for key in ref_state.gated}.union(*trace_selectors_by_wl.values())
    )

    def global_search(temp: Path) -> None:
        """Generate, pack and exactly replay candidates on the measured timing anchor."""
        nonlocal budget_hit, pending_colors
        import layout_cpsat
        import layout_pack
        import layout_polish
        import layout_trg
        import layout_population as population

        edges = [
            (ref_state.selector_by_key[a], ref_state.selector_by_key[b], weight)
            for (a, b), weight in combined_edges.items()
        ]

        def pack(coloring: dict[str, int]) -> ResolvedRecipe:
            recipe = layout_pack.pack_colored_zones(
                ref_state, coloring, max_added_padding_bytes=max_added_padding_bytes,
                flash_bytes=flash_bytes, edges=edges,
            )
            return resolve_recipe_against_reference(ref_state, recipe)

        random_seed = seeds[0] if seeds else 1
        adaptive = search_variant.startswith("population")
        if pending_colors is not None:
            _log("[search] resuming exact replay")
            if not pending_colors or (adaptive and pending_colors.get("finished")):
                return
        traces = {
            wl.workload_id: compact_meta_by_id.get(wl.workload_id) or _compact_raw(wl, temp)
            for wl in modeled_wls
        }
        before_graph = time.monotonic()
        windows, colors = layout_trg.build_trg(
            ref_state, traces, workers=workers, max_episodes_per_window=max_episodes_per_window,
            cache=cache, hex_sha256=hex_sha256, manifest_sha256=manifest_sha256,
        )
        journal.event("graph", duration_s=time.monotonic() - before_graph,
                      active=len(colors), unmodeled_reuses=sum(w.unmodeled_reuses for w in windows))
        active_selectors.clear()
        active_selectors.update(colors)
        if not colors:
            return
        _log(f"[search] TRG windows={len(windows)} active={len(colors)} "
             f"unmodeled_reuses={sum(w.unmodeled_reuses for w in windows)}")
        colors = layout_polish.repair_seed(ref_state, colors, random_seed)
        try:
            seed_recipe = layout_pack.pack_colored_zones(
                ref_state, colors, max_added_padding_bytes=2_031_616, edges=edges,
            )
            seed_placement = resolve_recipe_against_reference(ref_state, seed_recipe).placement
        except (hl.LayoutError, hl.RecipeDrift) as exc:
            _log(f"[search] cannot place aligned seed: {exc}")
            return
        jobs = [(meta, wl_by_id[wid], active_policy, seed_placement, seed_placement, trace_cache_dir)
                for wid, meta in traces.items()]
        results = worker_pool.map(_baseline_worker, jobs) if worker_pool else map(_baseline_worker, jobs)
        anchors = {}
        limits = {}
        untraced = {}
        for (wid, meta), states in zip(traces.items(), results, strict=True):
            wl = wl_by_id[wid]
            for win, (st, _, _, _) in zip(meta.windows, states, strict=True):
                base = anchor_replays[wid, win.frame]
                delta = lm.FrameRefillDelta(
                    win.frame, _workload_anchor_for_window(wl, win),
                    base.sequential_refills, base.nonsequential_refills,
                    st.sequential_refills, st.nonsequential_refills,
                )
                calibrated = model.calibrated and wl.calibrated is not False
                seq, nonseq = model.sequential_refill_cost_us, model.nonsequential_refill_cost_us
                anchors[wid, win.frame] = lm.predict_workload_headroom(
                    [delta], calibrated=calibrated, seq_cost_us=seq[0] if calibrated else seq,
                    nonseq_cost_us=nonseq[0] if calibrated else nonseq,
                ).predicted_peak_u_us
            peak = ref_eval.layout.workload_evaluations[wid].anchor_peak_us
            assert peak is not None
            limits[wid] = _peak_limit(wl, peak, objective)
            untraced[wid] = wl.untraced_anchor_peak_us or 0.0

        target_frames = {
            (wid, traces[wid].windows[i].frame)
            for wid, prediction in reference_predictions.items()
            for i in prediction.target_indices
        }
        parameters = dict(cost=model.nonsequential_refill_cost_us[0], calibrated=model.calibrated,
                          objective=objective, target_frames=target_frames)
        options = dict(**parameters, random_seed=random_seed, telemetry=journal)
        ordered = sorted(colors)
        active_digest = lc.digest(ordered)
        frames = {wid: [w.frame for w in meta.windows] for wid, meta in traces.items()}
        remaining = cpsat_time_limit_s
        if budgets.time_limit_s is not None:
            remaining = min(remaining, max(0.0, budgets.time_limit_s - (time.monotonic() - t_start)))
        starts = [colors]
        if pending_colors is None and cp_enabled and not budget_expired():
            starts = layout_cpsat.solve(
                ref_state, windows, colors, anchors, limits, untraced, set(eligible_workloads),
                workers=workers, time_limit_s=remaining,
                lns=search_variant not in ("global", "global-lahc"),
                diversify=search_variant == "population-global-exact", **options,
            )
        if budget_expired():
            budget_hit = True
            return

        replay_s = pending_colors.get("replay_s", 0.0) if adaptive and pending_colors else 0.0

        def expired(carried=0.0):
            """Reserve measured throughput for a final replay of the full shortlist."""
            return budget_expired() or (budgets.time_limit_s is not None and
                                        carried + time.monotonic() - t_start
                                        + (1 + shortlist_size) * replay_s >= budgets.time_limit_s)

        def evaluate(item, batch, attempt, revision):
            """Log raw and corrected estimates before independent ordered replay."""
            nonlocal replay_s
            coloring = item["colors"]
            parent, operator = item["parent"], item["operator"]
            raw = layout_polish.estimate(
                windows, colors, coloring, anchors, limits, untraced, **parameters)
            estimate = item.get("estimate", raw)
            details = dict(estimated=estimate, raw_estimated=raw, start_id=item["start"],
                           trajectory=item["start"], sampling=item["sampling"],
                           random_draw=item["sampling"] == "random", batch=batch,
                           surrogate_revision=revision, origin=item.get("origin", operator),
                           active_colors=[coloring[name] for name in ordered],
                           active_keys_digest=active_digest)
            start = time.monotonic()
            try:
                candidate = pack(coloring)
            except (hl.LayoutError, hl.RecipeDrift) as exc:
                cid = journal.proposal_id(coloring, parent, operator, attempt)
                journal.propose(cid, parent, operator, None, **details)
                journal.reject(cid, "packing", error=str(exc), packing_s=time.monotonic() - start)
                _log(f"[search] rejected packing: {exc}")
                return None
            details["packing_s"] = time.monotonic() - start
            if candidate.canonical_key in evaluated_by_canon:
                cid = journal.proposal_id(coloring, parent, operator, attempt)
                journal.propose(cid, parent, operator, candidate.canonical_key, **details)
                journal.reject(cid, "duplicate")
                return None
            cid = _next_cand_id(random_seed)
            journal.propose(cid, parent, operator, candidate.canonical_key, **details)
            exact = {}
            replay_start = time.monotonic()
            scored = score_resolved(cid, candidate, exact)
            duration = time.monotonic() - replay_start
            replay_s = 0.75 * replay_s + 0.25 * duration if replay_s else duration
            evaluated_by_canon[candidate.canonical_key] = scored
            search_order_log.append(cid)
            for wid in traces.keys() - exact.keys():
                exact[wid] = reference_predictions[wid]
            journal.complete(cid, scored, predictions=exact, windows=frames, limits=limits)
            _log(f"[search] {cid} padding={candidate.padding_bytes} "
                 f"elapsed={time.monotonic() - t_start:.1f}s")
            observed = {}
            for wid, prediction in exact.items():
                observed[wid] = {str(frame): value for frame, value in
                                 zip(frames[wid], prediction.frame_predictions_us, strict=True)}
            return dict(**item, observed=observed, raw=raw["windows"], id=cid)

        def archive_ranking():
            """Rank exact replays including the incumbent independently of surrogate order."""
            return rank_pool([ref_eval.layout, *(c.layout for c in evaluated_by_canon.values())])

        def correction(repairs, anchor, repaired):
            """Refresh only windows whose residuals justify sampling the reuse tail."""
            if not anchor:
                return windows, colors, anchors
            revised = []
            for window in windows:
                wid, frame = window.workload_id, window.frame
                if window.unmodeled_reuses and [wid, frame] in repairs:
                    key = wid, frame
                    if key not in repaired:
                        meta = traces[wid]
                        win = next(w for w in meta.windows if w.frame == frame)
                        repaired[key] = layout_trg.repair_window(
                            ref_state, meta, win, max_episodes_per_window)
                    window = repaired[key]
                revised.append(window)
            adjusted = {(wid, frame): anchor["windows"].get(wid, {}).get(str(frame), value)
                        for (wid, frame), value in anchors.items()}
            return revised, anchor["colors"], adjusted

        if not adaptive:
            repaired = pending_colors is not None
            if pending_colors is None:
                finalists = starts
                if search_variant not in ("seed", "global"):
                    _log(f"[search] polishing {len(starts)} coloring(s)")
                    finalists = layout_polish.polish(
                        ref_state, windows, colors, anchors, limits, untraced, starts, **options,
                    )
                pending_colors = [
                    dict(colors=c, start=0, parent="reference", operator=search_variant,
                         sampling="leader") for c in finalists
                ]
                _save_search_checkpoint()
            while pending_colors:
                if expired():
                    budget_hit = True
                    break
                observation = evaluate(pending_colors.pop(0), 1, len(pending_colors), int(repaired))
                _save_search_checkpoint()
                if (not observation or search_variant != "legacy" or repaired
                        or not pending_colors or budget_expired()):
                    continue
                observed = observation["observed"]
                if observed.keys() != traces.keys():
                    continue
                repaired = True
                repairs = [[wid, int(frame)] for wid, values in observed.items()
                           for frame, value in values.items() if value > limits[wid]]
                if not repairs:
                    continue
                revised, coloring, adjusted = correction(
                    repairs, dict(windows=observed, colors=observation["colors"]), {})
                _log(f"[search] refining {len(repairs)} windows above control limits")
                refined = layout_polish.polish(
                    ref_state, revised, coloring, adjusted, limits, untraced, [coloring],
                    moves=12000, **options,
                )
                new = [dict(colors=c, start=0, parent=observation["id"], operator="repair",
                            estimate=layout_polish.estimate(
                                revised, coloring, c, adjusted, limits, untraced, **parameters),
                            sampling="leader") for c in refined]
                pending_colors = (new + pending_colors)[:len(pending_colors)]
                _save_search_checkpoint()
            return

        def placement_colors(placement):
            """Round incumbent offsets down to a legal ring alignment."""
            result = {}
            for name in ordered:
                stride = max(hl.CACHE_LINE_BYTES, ref_state.alignments[ref_state.key_by_selector[name]])
                result[name] = ((placement[name][0] // stride * stride) // hl.CACHE_LINE_BYTES
                                % hl.CACHE_SETS)
            return result

        if pending_colors is None:
            sources = []
            for document in elite_recipes:
                try:
                    resolved = resolve_recipe_against_reference(ref_state, document)
                    sources.append(("elite", placement_colors(resolved.placement)))
                except (hl.LayoutError, hl.RecipeDrift, KeyError, ValueError) as exc:
                    journal.event("elite_rejected", reason=str(exc))
            sources.append(("incumbent", placement_colors(anchor_placement)))
            sources.extend(("cpsat", c) for c in starts if c != colors)
            trajectories = population.starts(
                ref_state, colors, sources, random_seed,
                prioritize_solver=search_variant == "population-global-exact",
            )
            pending_colors = population.make_state(
                trajectories, random_seed, population.result_values(archive_ranking(), objective))
        state = pending_colors
        carried = state["elapsed_s"]
        sampled = {}

        def save():
            """Persist trajectory state with exactly the candidates that produced it."""
            state["elapsed_s"] = carried + time.monotonic() - t_start
            state["replay_s"] = replay_s
            state["remaining_candidates"] = budgets.max_candidates - len(evaluated_by_canon)
            state["remaining_s"] = (None if budgets.time_limit_s is None
                                    else max(0.0, budgets.time_limit_s - state["elapsed_s"]))
            _save_search_checkpoint()

        if search_variant in ("population-exact", "population-global-exact"):
            import layout_neighborhood

            initial = [t for t in state["trajectories"] if t["origin"] == "elite"]
            if not initial:
                initial = [t for t in state["trajectories"] if t["origin"] in ("incumbent", "seed")]
            if search_variant == "population-global-exact":
                solved = [t for t in state["trajectories"] if t["origin"] == "cpsat"]
                initial = solved + initial
                _log(f"[search] exact starts: {len(solved)} distinct CP-SAT, "
                     f"{len(initial) - len(solved)} comparison")
            while state["attempt"] < len(initial):
                if expired(carried):
                    budget_hit = True
                    save()
                    return
                i = state["attempt"]
                source = initial[i]
                evaluate(dict(colors=source["colors"], operator="exact-start", origin=source["origin"],
                              parent="reference", start=i, sampling="leader"), 0, i, 0)
                state["attempt"] += 1
                save()

            while state["batch"] < budgets.max_steps_per_seed and state["stale"] < 2:
                if expired(carried):
                    budget_hit = True
                    save()
                    return
                packed = {c.candidate_id: c.resolved for c in evaluated_by_canon.values()
                          if c.resolved.recipe.get("schema") == 2
                          and all(c.resolved.placement[n][0] % hl.CACHE_LINE_BYTES == 0 for n in ordered)}
                parent = next((r.candidate_id for r in archive_ranking().ranked
                               if r.candidate_id in packed), None)
                if parent is None:
                    break
                placement = packed[parent].placement
                shared = state["batch"] % 2
                _log(f"[search] exact {'shared' if shared else 'private'} neighbors of {parent}")
                proposals = layout_neighborhood.propose(
                    ref_state, placement_colors(placement), placement, traces, wl_by_id,
                    anchor_replays, limits, model, objective=objective, policy=active_policy,
                    workers=workers, random_seed=random_seed + state["batch"] // 2,
                    expired=lambda: expired(carried), rounds=0 if shared else 4,
                    shared_rounds=shared, telemetry=journal, trace_cache_dir=trace_cache_dir,
                )
                proposal = next(proposals, None)
                if expired(carried):
                    budget_hit = True
                    save()
                    return
                observation = None
                if proposal:
                    state["attempt"] += 1
                    observation = evaluate(
                        dict(**proposal, parent=parent, start=0, sampling="leader"),
                        state["batch"] + 1, state["attempt"], 0)
                state["batch"] += 1
                state["stale"] = 0 if observation else state["stale"] + 1
                save()
            state["finished"] = True
            save()
            return

        while state["stale"] < 2 and state["trajectories"]:
            if expired(carried):
                budget_hit = True
                save()
                return
            if not state["pending"] and not state["observations"]:
                revised, base, adjusted = correction(state["repairs"], state["anchor"], sampled)
                population.propose(
                    state, ref_state, revised, base, adjusted, limits, untraced, parameters, journal)
                save()
            while state["pending"] and len(state["observations"]) < 8:
                if expired(carried):
                    budget_hit = True
                    save()
                    return
                item = state["pending"].pop(0)
                state["attempt"] += 1
                item["origin"] = state["trajectories"][item["start"]]["origin"]
                before = time.monotonic()
                observation = evaluate(item, state["batch"], state["attempt"], state["revision"])
                duration = time.monotonic() - before + item["duration_s"]
                if observation:
                    observation["duration_s"] = duration
                    state["observations"].append(observation)
                else:
                    stats = state["operators"][item["operator"]]
                    stats["reward"] *= 0.75
                    stats["failed_s"] = stats.get("failed_s", 0) + duration
                    population.reserve_alternative(state, item)
                save()
            population.update(state, archive_ranking(), objective, journal)
            save()
        state["finished"] = True
        save()

    try:
        if solver != "local" and eligible_workloads and not budget_expired():
            with tempfile.TemporaryDirectory() as temp:
                global_search(Path(temp))
        for seed_idx, seed in enumerate(seeds if solver == "local" else ()):
            if budget_expired():
                budget_hit = True
                break
            if not eligible_workloads:
                break
            rng = random.Random(seed)
            if seed_idx < max_warm_seeds:
                warm_cand, warm_act = warm_starts[seed_idx]
                current_active: ActiveIntervals = dict(warm_act)
                current_eval = warm_cand
                _log(
                    f"[search] seed={seed} warm-starting from {warm_cand.candidate_id} "
                    f"(intervals={len(current_active)})"
                )
            else:
                current_active = {}
                current_eval = ref_eval
            saturated_workloads: set[str] = set()
            stagnant_steps: Counter[str] = Counter()

            for step in range(budgets.max_steps_per_seed):
                if budget_expired():
                    budget_hit = True
                    break
                targets = target_priority(current_eval, saturated_workloads)
                if not targets:
                    break
                target_id = targets[step % len(targets)]
                reopen_shared = (step % 4 == 3)
                focus = focus_keys_for_target(target_id, current_eval, reopen_shared)
                target_conflicts = current_eval.conflicting_sets_by_workload.get(
                    target_id, frozenset()
                )
                target_free = free_sets_by_wl.get(target_id, frozenset())

                neighbor_actives = propose_neighbor_moves(
                    ref_state,
                    current_active,
                    focus_keys=focus,
                    edge_weights=combined_edges,
                    rng=rng,
                    max_proposals=16 if not reopen_shared else 28,
                    conflicting_sets=target_conflicts,
                    free_sets=target_free,
                    allow_gated=allow_gated,
                )
                if not neighbor_actives:
                    stagnant_steps[target_id] += 1
                    if stagnant_steps[target_id] >= 2:
                        saturated_workloads.add(target_id)
                    continue

                # Resolve proposals up front; deduplicate against already-scored candidates.
                resolved_batch: list[tuple[ActiveIntervals, ResolvedRecipe]] = []
                seen_batch_keys: set[tuple[Any, ...]] = set()
                for prop_active in neighbor_actives:
                    recipe = build_recipe_from_intervals(ref_state, prop_active)
                    if not recipe["intervals"]:
                        continue
                    try:
                        resolved = resolve_recipe_against_reference(ref_state, recipe)
                    except (hl.RecipeDrift, hl.LayoutError):
                        continue
                    if resolved.canonical_key in seen_batch_keys:
                        continue
                    seen_batch_keys.add(resolved.canonical_key)
                    resolved_batch.append((prop_active, resolved))

                if not resolved_batch:
                    stagnant_steps[target_id] += 1
                    if stagnant_steps[target_id] >= 2:
                        saturated_workloads.add(target_id)
                    continue

                # Two-stage target-first screening for multi-workload runs (> 3 modeled workloads):
                # quickly screen all proposals on `target_id` only, then run exact full-corpus
                # scoring only on the top proposals that strictly reduce `target_id` refills.
                to_score = resolved_batch
                if len(modeled_wls) > 3:
                    t_scr = time.monotonic()
                    cur_target_refills = current_eval.total_refills_by_workload[target_id]
                    new_items = [
                        item for item in resolved_batch if item[1].canonical_key not in evaluated_by_canon
                    ]
                    screened_refills = _screen_target_refills(target_id, new_items)
                    min_step_refills = (
                        max(4, int(round(25.0 / max(upper_cost, 1e-6))))
                        if upper_cost > 0
                        else 1
                    )
                    improving: list[tuple[int, ActiveIntervals, ResolvedRecipe]] = []
                    for (pa, res), rf_val in zip(new_items, screened_refills, strict=True):
                        if cur_target_refills - rf_val >= min_step_refills:
                            improving.append((rf_val, pa, res))
                    improving.sort(key=lambda t: t[0])
                    if not improving:
                        stagnant_steps[target_id] += 1
                        best_drop = (
                            max((cur_target_refills - r for r in screened_refills), default=0)
                        )
                        _log(
                            f"[screen] s{seed} step={step} target={target_id} "
                            f"0/{len(new_items)} >= {min_step_refills} refills "
                            f"(best -{best_drop}) in {time.monotonic() - t_scr:.1f}s "
                            f"(stagnant={stagnant_steps[target_id]}/2)"
                        )
                        if stagnant_steps[target_id] >= 2:
                            saturated_workloads.add(target_id)
                        continue
                    _log(
                        f"[screen] s{seed} step={step} target={target_id} "
                        f"{len(improving)}/{len(new_items)} >= {min_step_refills} refills "
                        f"(best -{cur_target_refills - improving[0][0]} refills) "
                        f"in {time.monotonic() - t_scr:.1f}s"
                    )
                    to_score = [(pa, res) for _, pa, res in improving[:3]]

                best_step_cand: EvaluatedSearchCandidate | None = None
                best_step_active: ActiveIntervals | None = None
                best_step_rank_idx: int | None = None

                for prop_active, resolved in to_score:
                    if budget_expired():
                        budget_hit = True
                        break

                    existing = evaluated_by_canon.get(resolved.canonical_key)
                    if existing is not None:
                        trial_eval = existing
                    else:
                        t_c0 = time.monotonic()
                        cand_id = _next_cand_id(seed)
                        journal.propose(cand_id, current_eval.candidate_id, "local", resolved.canonical_key)
                        trial_eval = score_resolved(cand_id, resolved)
                        journal.complete(cand_id, trial_eval)
                        evaluated_by_canon[resolved.canonical_key] = trial_eval
                        search_order_log.append(f"{cand_id}:{target_id}")
                        _save_search_checkpoint()
                        if progress_stream is not None:
                            c_rank = rank_pool([ref_eval.layout, trial_eval.layout])
                            c_item = next(
                                r for r in c_rank.ranked if r.candidate_id == cand_id
                            )
                            touched_n = sum(
                                1
                                for wl in modeled_wls
                                if not resolved.changed_selectors.isdisjoint(
                                    trace_selectors_by_wl[wl.workload_id]
                                )
                            )
                            _log(
                                f"[search {len(evaluated_by_canon)}/{budgets.max_candidates}] "
                                f"{cand_id} target={target_id} touched={touched_n}/{len(modeled_wls)} "
                                f"dt={time.monotonic() - t_c0:.1f}s "
                                f"hval={c_item.headroom_value:.4f} "
                                f"({c_item.headroom_value - ref_hval:+.4f}) "
                                f"min_h={c_item.min_headroom_us:.1f}us adm={c_item.admissible}"
                            )

                    pool = (
                        [ref_eval.layout, trial_eval.layout]
                        if current_eval.candidate_id == "reference"
                        else [ref_eval.layout, current_eval.layout, trial_eval.layout]
                    )
                    step_rank = rank_pool(pool)
                    order_ids = [item.candidate_id for item in step_rank.ranked]
                    trial_pos = order_ids.index(trial_eval.candidate_id)
                    if best_step_rank_idx is None or trial_pos < best_step_rank_idx:
                        best_step_cand = trial_eval
                        best_step_active = prop_active
                        best_step_rank_idx = trial_pos

                if best_step_cand is None or best_step_active is None:
                    continue

                cmp_pool = (
                    [ref_eval.layout, best_step_cand.layout]
                    if current_eval.candidate_id == "reference"
                    else [ref_eval.layout, current_eval.layout, best_step_cand.layout]
                )
                cmp_rank = rank_pool(cmp_pool)
                ranked_by_id = {item.candidate_id: item for item in cmp_rank.ranked}
                cur_r = ranked_by_id[current_eval.candidate_id]
                nxt_r = ranked_by_id[best_step_cand.candidate_id]
                order_ids = [item.candidate_id for item in cmp_rank.ranked]

                accept = False
                if order_ids.index(best_step_cand.candidate_id) < order_ids.index(current_eval.candidate_id):
                    accept = True
                elif nxt_r.admissible and not nxt_r.held_for_direct_measurement and temperature_us > 0:
                    if objective == "headroom_value":
                        scale_us = max(1_000.0, cur_r.min_headroom_us)
                        loss_us = (cur_r.headroom_value - nxt_r.headroom_value) * scale_us
                    else:
                        loss_us = cur_r.min_headroom_us - nxt_r.min_headroom_us
                    if loss_us >= 0 and rng.random() < math.exp(-loss_us / temperature_us):
                        accept = True

                if accept:
                    current_active = best_step_active
                    current_eval = best_step_cand
                    stagnant_steps[target_id] = 0
                    rem_above_floor = max(
                        0,
                        current_eval.total_refills_by_workload[target_id]
                        - floors[target_id].optimal_refills,
                    )
                    if rem_above_floor * upper_cost < min_gain_us:
                        saturated_workloads.add(target_id)
                else:
                    stagnant_steps[target_id] += 1
                    if stagnant_steps[target_id] >= 2:
                        saturated_workloads.add(target_id)
        all_evaluated = tuple(evaluated_by_canon.values())
        layouts = [ref_eval.layout, *(item.layout for item in all_evaluated)]
        unconstrained = rank_pool(layouts, margin=None)
        frontier = layout_frontier.frontier_report(unconstrained, minimum_margin_us=minimum_margin_us)
        final_ranking = unconstrained if minimum_margin_us is None else rank_pool(layouts)
        eval_by_id = {item.candidate_id: item for item in all_evaluated}
        ranked_ids = [item.candidate_id for item in final_ranking.ranked]
        ref_rank_pos = min(ranked_ids.index(name) for name in ("reference", "incumbent") if name in ranked_ids)

        beating_ref = [
            eval_by_id[item.candidate_id]
            for idx, item in enumerate(final_ranking.ranked)
            if idx < ref_rank_pos
            and item.candidate_id != "reference"
            and item.admissible
            and not item.held_for_direct_measurement
        ]
        held_evals = tuple(
            eval_by_id[item.candidate_id]
            for item in final_ranking.ranked
            if item.candidate_id != "reference" and item.held_for_direct_measurement
        )

        shortlist_list: list[EvaluatedSearchCandidate] = []
        covered_intervals: set[tuple[str, tuple[str, ...]]] = set()
        deferred: list[EvaluatedSearchCandidate] = []
        for cand in beating_ref:
            if len(shortlist_list) >= shortlist_size:
                break
            if cand.resolved.recipe.get("schema") == 2:
                if _is_diverse(cand.resolved, shortlist_list, active_selectors):
                    shortlist_list.append(cand)
            elif not (cand.changed_interval_signature <= covered_intervals):
                shortlist_list.append(cand)
                covered_intervals.update(cand.changed_interval_signature)
            else:
                deferred.append(cand)
        for cand in deferred:
            if len(shortlist_list) >= shortlist_size:
                break
            shortlist_list.append(cand)

        verified_windows = 0
        for candidate in shortlist_list:
            checks = [
                (wl, compact_meta_by_id.get(wid), candidate.resolved.placement, active_policy,
                 candidate.layout.workload_evaluations[wid].window_deltas, trace_cache_dir)
                for wid, wl in wl_by_id.items()
            ]
            dispatch = worker_pool.map if worker_pool else map
            verified_windows += sum(dispatch(_verify_window_counts, checks))
        journal.event("independent_replay", layouts=len(shortlist_list), windows=verified_windows)
        opportunities = {}
        baselines = [ref_eval] + ([eval_by_id["incumbent"]] if "incumbent" in eval_by_id else [])
        for candidate in [*baselines, *shortlist_list]:
            exact = exact_layout(candidate.layout)
            opportunities[candidate.candidate_id] = {
                wid: layout_frontier.opportunity(
                    exact.workload_evaluations[wid], wl.untraced_anchor_peak_us, model
                ) for wid, wl in wl_by_id.items()
            }
        frontier["opportunities"] = opportunities
        frontier["required_assumptions"] = list(required_assumptions)
        frontier["residual_weights"] = {
            wid: lm.residual_weight(ref_eval.layout.workload_evaluations[wid].anchor_peak_us)
            for wid in wl_by_id
        }
    finally:
        if worker_pool is not None:
            worker_pool.shutdown(wait=True)
    # Compute §6 Wider moves diagnostic across reference and admissible Schema 1 candidates.
    admissible_pool = [
        ref_eval,
        *(
            eval_by_id[item.candidate_id]
            for item in final_ranking.ranked
            if item.candidate_id != "reference" and item.admissible
        ),
    ]
    wider_moves: list[WiderMoveDiagnostic] = []
    for wl in modeled_wls:
        w_id = wl.workload_id
        best_refills = min(c.total_refills_by_workload[w_id] for c in admissible_pool)
        opt_refills = floors[w_id].optimal_refills
        rem_refills = max(0, best_refills - opt_refills)
        rem_us = rem_refills * upper_cost
        if rem_us > min_gain_us:
            wider_moves.append(
                WiderMoveDiagnostic(
                    workload_id=w_id,
                    optimal_refills=opt_refills,
                    best_schema1_refills=best_refills,
                    remaining_refills_above_floor=rem_refills,
                    remaining_recoverable_us=rem_us,
                )
            )

    if not any(c.candidate_id != "incumbent" for c in all_evaluated) and (
        budget_hit or budget_expired() or budgets.max_steps_per_seed == 0
    ):
        status = "unresolved"
        decision = "unresolved_budget_exhausted"
        preserve_baseline = True
    elif shortlist_list:
        status = "shortlisted"
        decision = "evaluate_shortlist_on_device"
        preserve_baseline = True
    elif held_evals:
        status = "held_for_direct_measurement"
        decision = "measure_unknown_workloads_before_selection"
        preserve_baseline = True
    else:
        status = "no_gain"
        decision = "retain_incumbent"
        preserve_baseline = True

    best_recipe = shortlist_list[0].resolved.recipe if shortlist_list else {}
    top_intervals = tuple(best_recipe.get("intervals", ()))
    if best_recipe.get("schema") == 2:
        top_intervals = tuple(
            {"zone": name, "entry": entry}
            for name, entries in best_recipe["zones"].items() for entry in entries
        )
    ranked_map = {item.candidate_id: item for item in final_ranking.ranked}
    ref_ranked = ranked_map["reference"]
    best_ranked = ranked_map[shortlist_list[0].candidate_id] if shortlist_list else ref_ranked

    workload_scores_summary = {
        w_id: {
            "reference_headroom_us": ref_ranked.workload_headrooms_us[w_id],
            "best_headroom_us": best_ranked.workload_headrooms_us[w_id],
            "reference_u_us": ref_ranked.workload_u_us[w_id],
            "best_u_us": best_ranked.workload_u_us[w_id],
        }
        for w_id in final_ranking.modeled_workloads
    }
    workload_floors_summary = {
        w_id: {
            "two_way_refills": fl.two_way_refills,
            "optimal_refills": fl.optimal_refills,
            "fa_lru_refills": fl.fa_lru_refills,
            "beats_fa_lru": fl.beats_fa_lru,
            "refills_above_floor": fl.refills_above_floor,
            "recoverable_us": fl.recoverable_us,
        }
        for w_id, fl in floors.items()
    }
    unknown_tags = tuple(
        sorted(
            {f"unknown_workload:{w}" for w in final_ranking.unknown_workloads}
            | {f"downgraded:{w}" for w in final_ranking.downgraded_to_sampled_workloads}
            | {f"quarantined:{w}" for w in final_ranking.quarantined_workloads}
            | {f"scheduled_direct:{w}" for w in final_ranking.scheduled_measurements}
        )
    )
    journal.event("shortlist", proposal_ids=[candidate.candidate_id for candidate in shortlist_list])
    trial_record = lr.TrialRecord(
        candidate_log=str(candidate_log_path) if candidate_log_path else None,
        coverage_revision=coverage_revision,
        policy_version=policy_version,
        model=model,
        seeds=tuple(seeds),
        budgets={**budgets.to_dict(), "max_added_padding_bytes": max_added_padding_bytes,
                     "max_episodes_per_window": max_episodes_per_window,
                     "cpsat_time_limit_s": cpsat_time_limit_s},
        parent_layout_sha256=ref_state.parent_layout_sha256,
        proposed_intervals=top_intervals,
        search_order=tuple(search_order_log),
        solver_version=version,
        solver_status=status,
        static_checks={
            "frontier": frontier,
            "checked_candidates": len(all_evaluated),
            "search_variant": search_variant,
            "cp_sat_enabled": cp_enabled,
            "indexed_replay": indexed_replay,
            "verified_windows": verified_windows,
            "minimum_margin_us": minimum_margin_us,
            "native_backend": layout_native.build_digest(),
            "trg_hits": cache.hits.get("trg", 0) if cache else 0,
            "trg_misses": cache.misses.get("trg", 0) if cache else 0,
            "shortlisted_candidates": len(shortlist_list),
            "held_candidates": len(held_evals),
            "skipped_below_floor": list(skipped_below_floor),
            "wider_moves_workloads": [item.workload_id for item in wider_moves],
        },
        workload_scores=workload_scores_summary,
        workload_floors=workload_floors_summary,
        unknowns=unknown_tags,
        timings={"elapsed_s": round(time.monotonic() - t_start, 6)},
        evidence_refs=tuple(evidence_refs),
        decision=decision,
    )

    return SearchResult(
        status=status,
        decision=decision,
        preserve_baseline=preserve_baseline,
        reference_candidate=ref_eval,
        evaluated_candidates=all_evaluated,
        ranking=final_ranking,
        shortlist=tuple(shortlist_list),
        held_candidates=held_evals,
        workload_floors=floors,
        skipped_below_floor_workloads=skipped_below_floor,
        wider_moves_candidates=tuple(wider_moves),
        incumbent_check=incumbent_check,
        trial_record=trial_record,
    )


@dataclass(frozen=True)
class FinalistRelinkVerification:
    """Verification of a relinked finalist image against predicted boundaries and gates."""

    passed: bool
    candidate_id: str
    reasons: tuple[str, ...]
    audit_diff: dict[str, Any]
    transferred_traces: Mapping[str, lr.TransferredTrace]
    recomputed_floors: Mapping[str, lm.WorkloadFloor]
    recomputed_ranking: lm.RankingReport | None
    shortlist_finalist: lq.ShortlistFinalist | None


def relink_qualification(
    relinked: Mapping[str, Mapping[str, Any]],
    manifest: Mapping[str, Any],
    workloads: Sequence[SearchWorkload],
    *,
    expected_finalists: int = 4,
) -> dict[str, Any]:
    """Grade the full-roster replay benchmark separately from static relinking."""
    roster_reasons = []
    gates = set(manifest.get("gates", ()))
    effects = set(manifest.get("playlist", ()))
    ids = {wl.workload_id for wl in workloads}
    expected_gates = effects | ({"Knotwork.columns"} if "Knotwork" in effects else set())
    if not effects or gates != expected_gates:
        roster_reasons.append("expected an incumbent gate for every playlist effect and Knotwork column path")
    if not ids or len(ids) != len(workloads) or {wl.effect for wl in workloads} != effects:
        roster_reasons.append("incomplete or ambiguous protected workload roster")
    if any(wl.is_transition and not wl.warmup_runs and wl.warmup_path is None for wl in workloads):
        roster_reasons.append("missing predecessor warmup for a protected transition")
    reasons = list(roster_reasons)
    verified_ids = []
    images = set()
    failed = False
    for candidate_id, rec in relinked.items():
        floors = rec.get("recomputed_floors", {})
        finalist = rec.get("shortlist_finalist") or {}
        if not rec.get("completed"):
            reasons.append(f"{candidate_id}: incomplete relink")
        elif not rec.get("passed"):
            failed = True
            reasons.append(f"{candidate_id}: relink verification failed")
        elif (not ids or set(floors) != ids or any(
            not floor or not 0 <= floor.get("optimal_refills", -1) <= floor.get("two_way_refills", -1)
            or floor.get("accesses", 0) <= 0 for floor in floors.values()
        )):
            reasons.append(f"{candidate_id}: missing certified replay or floors")
        elif (finalist.get("candidate_id") != candidate_id or not rec.get("finalist_hex_sha256")
              or finalist.get("hex_sha256") != rec["finalist_hex_sha256"]):
            reasons.append(f"{candidate_id}: missing finalist identity")
        elif rec["finalist_hex_sha256"] in images:
            reasons.append(f"{candidate_id}: duplicate finalist image")
        else:
            images.add(rec["finalist_hex_sha256"])
            verified_ids.append(candidate_id)
    if not expected_finalists or len(relinked) != expected_finalists or len(images) != expected_finalists:
        reasons.append(f"expected {expected_finalists or 'at least one'} distinct verified finalists")
    return {
        "schema": 1, "gates": len(gates), "workloads": len(ids), "checked": len(verified_ids),
        "status": "fail" if failed else "unverified" if reasons else "pass",
        "reasons": reasons, "roster_reasons": roster_reasons, "verified_finalist_ids": verified_ids,
    }


def _relink_manifest_issues(manifest: Mapping[str, Any], placement: lm.Placement) -> list[str]:
    """Check actual gate occupancy and the identity of each relocated stub."""
    issues = []
    for gate, selectors in manifest.get("gates", {}).items():
        if not set(selectors).issubset(manifest["inputs"]):
            issues.append(f"{gate}: missing gated input")
            continue
        lines = {line for sel in selectors for line in hl.lines_of(*placement[sel])}
        counts = Counter(line % hl.CACHE_SETS for line in lines)
        if any(count > hl.MAX_LINES_PER_SET for count in counts.values()):
            issues.append(f"{gate}: relink exceeded gated set limit")
    for name, entry in manifest.get("veneers", {}).items():
        selector = name if name.startswith("veneer:") else f"veneer:{name}"
        address, size = placement[selector]
        if (not entry.get("sha256")
                or address % 2 or region_for_address(address) != "FLASH"
                or region_for_address(address + size - 1) != "FLASH"):
            issues.append(f"invalid relinked veneer {selector!r}")
    return issues


def _physical_warmup(
    wl: SearchWorkload, placement: lm.Placement, trace_cache_dir: Path | None = None,
) -> tuple[int, ...]:
    """Resolve predecessor instructions in the same image as the live trace."""
    if wl.warmup_path is not None:
        cache = trace_cache_dir or wl.warmup_path.parent / ".compact_traces"
        meta = _ensure_compact_trace(wl.warmup_path, cache)
        windows = [w for w in meta.windows if w.frame == wl.warmup_frame]
        if (len(windows) != 1 or not meta.device_validated or not meta.has_device_observation
                or not meta.control_flow_matched or not meta.render_output_matched
                or meta.simulator_self_check_only or meta.unknowns or wl.warmup_runs
                or lm.classify_trace_evidence(meta.evidence_level, trace_source=meta.trace_source,
                                              validated=True) != "ordered"):
            raise ValueError(f"{wl.workload_id}: invalid predecessor trace")
        lines = tuple(_compact_lines(meta, windows[0], placement))
    elif wl.warmup_runs:
        lines = tuple(lm.resolve_run_lines(wl.warmup_runs, placement))
    else:
        return wl.warmup_lines
    if not lines:
        raise ValueError(f"{wl.workload_id}: empty predecessor warmup")
    return lines


def verify_relinked_finalist(
    *,
    candidate_id: str,
    reference_image: lr.ImageRecord,
    reference_manifest: Mapping[str, Any],
    finalist_image: lr.ImageRecord,
    finalist_manifest: Mapping[str, Any],
    proposed_recipe: Mapping[str, Any],
    predicted_placement: Mapping[str, tuple[int, int]],
    workloads: Sequence[SearchWorkload],
    model: lr.ModelRecord,
    cold_selectors: Iterable[str] = (),
    schema2_extra_placement: lm.Placement | None = None,
    diagnostic_alignments: dict[str, int] | None = None,
    target_alignments: dict[str, int] | None = None,
    diagnostic_callees: dict[str, tuple[str, ...]] | None = None,
    target_callees: dict[str, tuple[str, ...]] | None = None,
    hot_layout_passed: bool = True,
    memory_gates_passed: bool = True,
    numerical_gates_passed: bool = True,
    quarantined_workloads: Iterable[str] = (),
    trace_cache_dir: Path | None = None,
    objective: str = "max_min",
    minimum_margin_us: float | None = None,
) -> FinalistRelinkVerification:
    """Verify a relinked finalist built from identical objects and recompute scores and floors."""
    reasons: list[str] = []
    if (
        finalist_image.source_tree != reference_image.source_tree
        or finalist_image.source_commit != reference_image.source_commit
        or finalist_image.toolchain != reference_image.toolchain
        or finalist_image.flags != reference_image.flags
        or finalist_image.object_digests != reference_image.object_digests
        or finalist_image.playlist != reference_image.playlist
    ):
        reasons.append("finalist was not relinked from identical objects, flags and playlist")

    if not lr.is_applied_recipe_status(finalist_image.recipe_status):
        reasons.append(f"finalist recipe did not apply cleanly: {finalist_image.recipe_status}")

    if dict(finalist_image.recipe) != dict(proposed_recipe):
        reasons.append("finalist image recipe differs from proposed recipe")

    if not hot_layout_passed:
        reasons.append("finalist failed hot-layout gate")
    if not memory_gates_passed:
        reasons.append("finalist failed memory or size gate")
    if not numerical_gates_passed:
        reasons.append("finalist failed numerical gate")

    if finalist_manifest.get("gates") != reference_manifest.get("gates"):
        reasons.append("finalist gate memberships drifted from same-source reference")

    audit_diff = layout_audit.compare(dict(reference_manifest), dict(finalist_manifest))
    ref_inputs = reference_manifest.get("inputs", {})
    fin_inputs = finalist_manifest.get("inputs", {})
    if set(ref_inputs) != set(fin_inputs):
        reasons.append("finalist flash input set differs from reference manifest")

    global_recipe = proposed_recipe.get("schema") == 2
    cold_set = set() if global_recipe else set(cold_selectors)
    ref_placement = lm.placement_from_manifest(reference_manifest)
    fin_placement = lm.placement_from_manifest(finalist_manifest)
    reasons.extend(_relink_manifest_issues(finalist_manifest, fin_placement))
    if global_recipe:
        extras = schema2_extra_placement or {}
        for sel in sorted(set(fin_placement) | set(predicted_placement) | set(extras)):
            if sel.startswith("itcm:"):
                continue
            actual = fin_placement.get(sel)
            if actual is None or predicted_placement.get(sel) != actual:
                reasons.append(f"Schema 2 input {sel!r} drifted from predicted placement")
            if actual is not None and sel in extras and region_for_address(extras[sel][0]) == "FLASH":
                if (actual[0] - extras[sel][0]) % hl.CACHE_WAY_BYTES:
                    reasons.append(f"fixed flash input {sel!r} changed cache phase")

    for sel in sorted(set(ref_inputs) & set(fin_inputs)):
        r_ent = ref_inputs[sel]
        f_ent = fin_inputs[sel]
        if r_ent.get("size") != f_ent.get("size"):
            reasons.append(f"input {sel!r} changed size on relink")
        elif not global_recipe and sel in predicted_placement and sel not in cold_set:
            pred_addr, pred_size = predicted_placement[sel]
            if int(f_ent["address"]) != pred_addr or int(f_ent["size"]) != pred_size:
                reasons.append(
                    f"non-cold input {sel!r} drifted from predicted address "
                    f"0x{pred_addr:08x} to 0x{int(f_ent['address']):08x}"
                )

    for name, before, after in (
        ("alignment", diagnostic_alignments, target_alignments),
        ("resolved callees", diagnostic_callees, target_callees),
    ):
        if before != after:
            reasons.append(f"finalist {name} changed or could not be verified")

    compact = {}
    transferred: dict[str, lr.TransferredTrace] = {}
    for wl in workloads:
        if wl.workload_id in compact or wl.workload_id in transferred:
            reasons.append(f"{wl.workload_id}: duplicate trace identity")
            continue
        if wl.is_transition and not wl.warmup_runs and wl.warmup_path is None:
            reasons.append(f"{wl.workload_id}: missing predecessor-specific warmup")
        for run in wl.warmup_runs:
            if run.selector.startswith("itcm:"):
                continue
            if any(run.selector not in pl or run.offset + run.length > pl[run.selector][1]
                   for pl in (ref_placement, fin_placement)):
                reasons.append(f"{wl.workload_id}: invalid warmup selector {run.selector!r}")
                break
        if wl.trace is None:
            if wl.trace_path is not None and wl.trace_path.is_file():
                cdir = trace_cache_dir or wl.trace_path.parent / ".compact_traces"
                meta = _ensure_compact_trace(wl.trace_path, cdir)
                compact[wl.workload_id] = meta
                for sel in meta.selectors:
                    if sel.startswith("itcm:"):
                        continue
                    if sel not in ref_placement or sel not in fin_placement:
                        reasons.append(f"{wl.workload_id}: missing trace selector {sel!r}")
                    elif ref_placement[sel][1] != fin_placement[sel][1]:
                        reasons.append(f"{wl.workload_id}: trace selector {sel!r} changed size")
            continue
        try:
            transferred[wl.workload_id] = lr.transfer_trace(
                wl.trace,
                dict(reference_manifest),
                dict(finalist_manifest),
                diagnostic_alignments=diagnostic_alignments,
                target_alignments=target_alignments,
                diagnostic_callees=diagnostic_callees,
                target_callees=target_callees,
                recipe_status=finalist_image.recipe_status,
                target_image_sha256=finalist_image.elf_sha256,
                relinked_finalist=True,
            )
        except lr.TraceTransferError as exc:
            reasons.append(f"{wl.workload_id}: trace transfer failed ({exc})")

    if reasons:
        return FinalistRelinkVerification(
            passed=False,
            candidate_id=candidate_id,
            reasons=tuple(reasons),
            audit_diff=audit_diff,
            transferred_traces=transferred,
            recomputed_floors={},
            recomputed_ranking=None,
            shortlist_finalist=None,
        )

    active_policy = model.replacement_policy if model.policy_measured else "lru"
    upper_cost = model.upper_refill_cost_us()
    quarantine_set = {str(w) for w in quarantined_workloads}

    quarantine_set.update((model.calibration_report or {}).get("quarantined_workloads", ()))
    minimum_margin_us = effective_margin(model, minimum_margin_us)
    ref_evals: dict[str, lm.WorkloadEvaluation] = {}
    fin_evals: dict[str, lm.WorkloadEvaluation] = {}
    qualification_headrooms: dict[str, float] = {}
    alternative_predictions = defaultdict(dict)
    protected = {}
    reference_jobs = {}
    recomputed_floors: dict[str, lm.WorkloadFloor] = {}
    affected_effects = set(audit_diff.get("affected", ()))
    full_roster_required = lq.audit_requires_full_roster(audit_diff)

    affected_wl_ids: list[str] = []
    unknown_required_ids: list[str] = []

    for wl in workloads:
        wl_affected = full_roster_required or (wl.effect in affected_effects)
        if wl_affected:
            affected_wl_ids.append(wl.workload_id)

        cmeta = compact.get(wl.workload_id)
        if wl.trace is None and cmeta is None:
            ref_evals[wl.workload_id] = lm.WorkloadEvaluation(
                evidence_level="missing", validated=False
            )
            fin_evals[wl.workload_id] = lm.WorkloadEvaluation(
                evidence_level="missing",
                validated=False,
                affected=wl_affected,
            )
            if wl_affected:
                unknown_required_ids.append(wl.workload_id)
            continue

        if wl.trace is not None:
            is_valid = (
                wl.trace.device_validated
                and wl.trace.has_device_observation
                and not wl.trace.simulator_self_check_only
                and wl.trace.control_flow_matched
                and wl.trace.render_output_matched
            )
            ev_level = wl.trace.evidence_level
            tr_src = wl.trace.trace_source
            has_wins = bool(wl.trace.windows)
        else:
            assert cmeta is not None
            is_valid = (
                cmeta.device_validated
                and cmeta.has_device_observation
                and not cmeta.simulator_self_check_only
                and cmeta.control_flow_matched
                and cmeta.render_output_matched
            )
            ev_level = cmeta.evidence_level
            tr_src = cmeta.trace_source
            has_wins = bool(cmeta.windows)

        eff_class = lm.classify_trace_evidence(
            ev_level,
            trace_source=tr_src,
            validated=is_valid,
            prediction_falsified=(wl.workload_id in quarantine_set),
        )
        if eff_class != "ordered" or not has_wins:
            ref_evals[wl.workload_id] = lm.WorkloadEvaluation(
                evidence_level=ev_level,
                validated=is_valid,
                trace_source=tr_src,
                prediction_falsified=(wl.workload_id in quarantine_set),
            )
            fin_evals[wl.workload_id] = lm.WorkloadEvaluation(
                evidence_level=ev_level,
                validated=is_valid,
                trace_source=tr_src,
                prediction_falsified=(wl.workload_id in quarantine_set),
                affected=wl_affected,
            )
            if wl_affected:
                unknown_required_ids.append(wl.workload_id)
            continue

        calibrated = model.calibrated and wl.calibrated is not False
        seq_cost: float | tuple[float, float] = (
            model.sequential_refill_cost_us[0] if calibrated else model.sequential_refill_cost_us
        )
        nonseq_cost: float | tuple[float, float] = (
            model.nonsequential_refill_cost_us[0]
            if calibrated
            else model.nonsequential_refill_cost_us
        )

        ref_deltas: list[lm.FrameRefillDelta] = []
        fin_deltas: list[lm.FrameRefillDelta] = []
        window_floors = []
        distinct = set()
        try:
            ref_warmup = _physical_warmup(wl, ref_placement, trace_cache_dir)
            fin_warmup = _physical_warmup(wl, fin_placement, trace_cache_dir)
        except (OSError, KeyError, ValueError) as exc:
            return FinalistRelinkVerification(
                False, candidate_id, (f"{wl.workload_id}: invalid predecessor ({exc})",),
                audit_diff, transferred, recomputed_floors, None, None,
            )
        for win in (cmeta or wl.trace).windows:
            if cmeta:
                runs = _load_compact_window_runs(cmeta, win)
                r_st, f_st = (
                    layout_replay.replay(runs, cmeta.selectors, pl, compute_locality=False,
                                         policy=active_policy, warmup_lines=warmup)[0]
                    for pl, warmup in ((ref_placement, ref_warmup), (fin_placement, fin_warmup))
                )
                del runs
                lines = _compact_lines(cmeta, win, fin_placement)
            else:
                r_st = lm.full_replay_two_way(win.runs, ref_placement, policy=active_policy, warmup_lines=ref_warmup)
                f_st = lm.full_replay_two_way(win.runs, fin_placement, policy=active_policy, warmup_lines=fin_warmup)
                lines = lm.resolve_run_lines(win.runs, fin_placement)
            distinct.update(lines)
            window_floors.append(lm.compute_workload_floor(
                lines, two_way_policy=active_policy, warmup_lines=fin_warmup,
                upper_refill_cost_us=upper_cost,
            ))
            del lines
            for deltas, state in ((ref_deltas, r_st), (fin_deltas, f_st)):
                deltas.append(lm.FrameRefillDelta(
                    frame=win.frame, anchor_us=_workload_anchor_for_window(wl, win),
                    anchor_seq_refills=r_st.sequential_refills,
                    anchor_nonseq_refills=r_st.nonsequential_refills,
                    candidate_seq_refills=state.sequential_refills,
                    candidate_nonseq_refills=state.nonsequential_refills,
                ))
        recomputed_floors[wl.workload_id] = _combine_floors(window_floors, len(distinct))

        r_pred = lm.predict_workload_headroom(
            ref_deltas,
            calibrated=calibrated,
            seq_cost_us=seq_cost,
            nonseq_cost_us=nonseq_cost,
            untraced_anchor_peak_us=wl.untraced_anchor_peak_us,
        )
        f_pred = lm.predict_workload_headroom(
            fin_deltas,
            calibrated=calibrated,
            seq_cost_us=seq_cost,
            nonseq_cost_us=nonseq_cost,
            untraced_anchor_peak_us=wl.untraced_anchor_peak_us,
        )
        ref_evals[wl.workload_id] = lm.WorkloadEvaluation.from_prediction(
            r_pred.targeted_frames(),
            allowances_us=wl.allowances_us,
            control_peaks_us=wl.control_peaks_us,
            trace_source=tr_src,
        )
        fin_evals[wl.workload_id] = lm.WorkloadEvaluation.from_prediction(
            f_pred.targeted_frames(),
            allowances_us=wl.allowances_us,
            control_peaks_us=wl.control_peaks_us,
            trace_source=tr_src,
            affected=wl_affected,
        )
        qualification_headrooms[wl.workload_id] = f_pred.predicted_headroom_us
        protected[wl.workload_id] = wl
        reference_jobs[wl.workload_id] = (wl, cmeta, ref_placement, trace_cache_dir)
        alternatives, _ = _assumption_worker((
            wl, cmeta, ref_placement, fin_placement, model, f_pred, {}, {}, trace_cache_dir,
        ))
        for key, pred in alternatives.items():
            alternative_predictions[key][wl.workload_id] = pred
        ref_evals[wl.workload_id] = replace(
            ref_evals[wl.workload_id],
            window_deltas=tuple(ref_deltas),
            assumption_peaks_us=dict.fromkeys(_required_assumptions(model), r_pred.anchor_peak_us),
        )
        fin_evals[wl.workload_id] = replace(
            fin_evals[wl.workload_id],
            window_deltas=tuple(fin_deltas),
            window_refill_gaps=tuple(fl.refills_above_floor for fl in window_floors),
            assumption_peaks_us={
                f"{p}/{state}": pred.predicted_peak_u_us
                for (p, state), pred in alternatives.items()
            },
        )

    if alternative_predictions:
        report = lm.check_assumption_predictions(alternative_predictions, protected, objective=objective)
        reasons.extend(report.failing_assumptions)
        if not report.holds:
            for wid in protected:
                fin_evals[wid] = replace(fin_evals[wid], holds_under_alternatives=False)

    moved_bytes = sum(
        int(fin_inputs[sel]["size"])
        for sel in fin_inputs
        if fin_inputs[sel].get("address") != ref_inputs[sel].get("address")
    )
    def relink_ranking() -> lm.RankingReport:
        return lm.rank_candidates(
            [
                lm.CandidateLayout("reference", ref_evals),
                lm.CandidateLayout(
                    candidate_id,
                    fin_evals,
                    moved_bytes=moved_bytes,
                    moved_unknown_workloads=tuple(sorted(unknown_required_ids)),
                ),
            ],
            quarantined_workloads=quarantine_set,
            objective=objective,
            minimum_margin_us=minimum_margin_us,
            required_assumptions=_required_assumptions(model),
        )

    ranking = relink_ranking()
    if (len(ranking.ranked) == 2
            and all(r.admissible and not r.held_for_direct_measurement for r in ranking.ranked)
            and len({r.objective_pair(objective) for r in ranking.ranked}) == 1):
        for wid, job in reference_jobs.items():
            counts = _optimal_counts(job)
            ev = ref_evals[wid]
            ref_evals[wid] = replace(ev, window_refill_gaps=tuple(
                max(0, d.anchor_seq_refills + d.anchor_nonseq_refills - counts[d.frame])
                for d in ev.window_deltas
            ))
        ranking = relink_ranking()

    fin_ranked = next(
        (item for item in ranking.ranked if item.candidate_id == candidate_id),
        None,
    )
    if fin_ranked is not None and not fin_ranked.admissible:
        reasons.extend(fin_ranked.inadmissible_reasons)

    if reasons:
        return FinalistRelinkVerification(
            passed=False,
            candidate_id=candidate_id,
            reasons=tuple(reasons),
            audit_diff=audit_diff,
            transferred_traces=transferred,
            recomputed_floors=recomputed_floors,
            recomputed_ranking=ranking,
            shortlist_finalist=None,
        )

    headrooms_map: dict[str, float | None] = (
        {wid: qualification_headrooms[wid] for wid in fin_ranked.workload_headrooms_us}
        if fin_ranked is not None else {}
    )
    for u_id in unknown_required_ids:
        headrooms_map[u_id] = None

    shortlist_finalist = lq.ShortlistFinalist(
        candidate_id=candidate_id,
        hex_sha256=finalist_image.hex_sha256,
        affected_workloads=tuple(affected_wl_ids),
        predicted_headroom_us=headrooms_map,
        required_unknown_workloads=tuple(unknown_required_ids),
        recipe=proposed_recipe,
    )
    return FinalistRelinkVerification(
        passed=True,
        candidate_id=candidate_id,
        reasons=(),
        audit_diff=audit_diff,
        transferred_traces=transferred,
        recomputed_floors=recomputed_floors,
        recomputed_ranking=ranking,
        shortlist_finalist=shortlist_finalist,
    )


# ---------------------------------------------------------------------------
# Optional regularized residual timing model & constrained Bayesian shortlist
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class ResidualTrainingSample:
    """Independent observation of `(features, predicted_delta_us, measured_delta_us)`."""

    features: tuple[float, ...]
    predicted_delta_us: float
    measured_delta_us: float


@dataclass(frozen=True)
class RidgeResidualModel:
    """L2-regularized linear residual timing model with predictive uncertainty."""

    weights: tuple[float, ...]
    inv_gram: tuple[tuple[float, ...], ...]
    noise_variance_us2: float
    l2_alpha: float

    def predict_residual(self, features: Sequence[float]) -> tuple[float, float]:
        """Return `(mean_residual_us, std_residual_us)` for `features` (bias appended)."""
        x = [*map(float, features), 1.0]
        if len(x) != len(self.weights):
            raise ValueError(f"expected {len(self.weights) - 1} features, got {len(features)}")
        mean = sum(w * xi for w, xi in zip(self.weights, x))
        quad = 0.0
        for i, row in enumerate(self.inv_gram):
            quad += x[i] * sum(row[j] * x[j] for j in range(len(x)))
        variance = max(1e-6, self.noise_variance_us2 * (1.0 + max(0.0, quad)))
        return mean, math.sqrt(variance)


def _invert_matrix(matrix: Sequence[Sequence[float]]) -> list[list[float]]:
    n = len(matrix)
    aug = [
        [float(matrix[i][j]) for j in range(n)] + [1.0 if i == j else 0.0 for j in range(n)]
        for i in range(n)
    ]
    for col in range(n):
        pivot = max(range(col, n), key=lambda r: abs(aug[r][col]))
        if abs(aug[pivot][col]) < 1e-15:
            raise ValueError("singular matrix in ridge regression")
        aug[col], aug[pivot] = aug[pivot], aug[col]
        div = aug[col][col]
        for j in range(2 * n):
            aug[col][j] /= div
        for r in range(n):
            if r == col:
                continue
            factor = aug[r][col]
            if factor != 0.0:
                for j in range(2 * n):
                    aug[r][j] -= factor * aug[col][j]
    return [row[n:] for row in aug]


def fit_residual_model(
    samples: Sequence[ResidualTrainingSample],
    *,
    l2_alpha: float = 1.0,
    min_std_us: float = 25.0,
) -> RidgeResidualModel:
    """Fit an L2-regularized residual timing model on independent device pairs."""
    if not samples:
        raise ValueError("at least one ResidualTrainingSample is required")
    if not math.isfinite(l2_alpha) or l2_alpha <= 0:
        raise ValueError("l2_alpha must be finite and positive")
    dim = len(samples[0].features) + 1
    x_rows: list[list[float]] = []
    y_vals: list[float] = []
    for sample in samples:
        if len(sample.features) + 1 != dim:
            raise ValueError("inconsistent feature dimension in ResidualTrainingSample")
        x_rows.append([*map(float, sample.features), 1.0])
        y_vals.append(float(sample.measured_delta_us) - float(sample.predicted_delta_us))

    gram = [[0.0] * dim for _ in range(dim)]
    xty = [0.0] * dim
    for x, y in zip(x_rows, y_vals):
        for i in range(dim):
            xty[i] += x[i] * y
            for j in range(dim):
                gram[i][j] += x[i] * x[j]
    for i in range(dim - 1):
        gram[i][i] += l2_alpha
    gram[dim - 1][dim - 1] += 1e-6 * l2_alpha

    inv_gram = _invert_matrix(gram)
    weights = [sum(inv_gram[i][j] * xty[j] for j in range(dim)) for i in range(dim)]

    rss = 0.0
    for x, y in zip(x_rows, y_vals):
        pred = sum(w * xi for w, xi in zip(weights, x))
        rss += (y - pred) ** 2
    dof = max(1, len(samples) - dim + 1)
    noise_var = max(min_std_us ** 2, rss / dof)
    return RidgeResidualModel(
        weights=tuple(weights),
        inv_gram=tuple(tuple(row) for row in inv_gram),
        noise_variance_us2=noise_var,
        l2_alpha=l2_alpha,
    )


def _norm_cdf(z: float) -> float:
    return 0.5 * (1.0 + math.erf(z / math.sqrt(2.0)))


def _norm_pdf(z: float) -> float:
    return math.exp(-0.5 * z * z) / math.sqrt(2.0 * math.pi)


@dataclass(frozen=True)
class BayesianShortlistCandidate:
    """Shortlist candidate annotated with workload features and estimated board cost."""

    candidate_id: str
    predicted_u_by_workload: Mapping[str, float]
    max_allowed_u_by_workload: Mapping[str, float]
    features_by_workload: Mapping[str, tuple[float, ...]]
    board_minutes: float


@dataclass(frozen=True)
class ShortlistPolicyComparison:
    """Equal-budget comparison between simple headroom ranking and optional Bayesian cEI."""

    budget_minutes: float
    simple_selected: tuple[str, ...]
    simple_minutes_spent: float
    simple_best_safe_headroom_us: float | None
    simple_safe_gains: int
    simple_harmful: int
    bayesian_selected: tuple[str, ...]
    bayesian_minutes_spent: float
    bayesian_best_safe_headroom_us: float | None
    bayesian_safe_gains: int
    bayesian_harmful: int


def select_bayesian_shortlist(
    candidates: Sequence[BayesianShortlistCandidate],
    residual_model: RidgeResidualModel,
    *,
    incumbent_min_headroom_us: float,
    max_shortlist: int | None = None,
) -> list[tuple[str, float]]:
    """Order shortlist candidates by constrained Expected Improvement per board minute."""
    scored: list[tuple[float, str]] = []
    for cand in candidates:
        p_feas = 1.0
        bottleneck_mean_h = math.inf
        bottleneck_std_h = 1.0
        for w_id, pred_u in cand.predicted_u_by_workload.items():
            feats = cand.features_by_workload[w_id]
            res_mean, res_std = residual_model.predict_residual(feats)
            adj_u = float(pred_u) + res_mean
            limit_u = min(
                lm.QUALIFICATION_LIMIT_US,
                float(cand.max_allowed_u_by_workload.get(w_id, lm.QUALIFICATION_LIMIT_US)),
            )
            z_feas = (limit_u - adj_u) / max(1e-6, res_std)
            p_feas *= _norm_cdf(z_feas)
            mean_h = lm.QUALIFICATION_LIMIT_US - adj_u
            if mean_h < bottleneck_mean_h:
                bottleneck_mean_h = mean_h
                bottleneck_std_h = max(1e-6, res_std)

        diff = bottleneck_mean_h - incumbent_min_headroom_us
        z_ei = diff / bottleneck_std_h
        ei = diff * _norm_cdf(z_ei) + bottleneck_std_h * _norm_pdf(z_ei)
        minutes = max(0.05, float(cand.board_minutes))
        cei_per_min = (p_feas * max(0.0, ei)) / minutes
        scored.append((cei_per_min, cand.candidate_id))

    scored.sort(key=lambda pair: (-pair[0], pair[1]))
    ordered = [(cand_id, score) for score, cand_id in scored]
    return ordered[:max_shortlist] if max_shortlist is not None else ordered


def compare_shortlist_policies(
    candidates: Sequence[BayesianShortlistCandidate],
    *,
    residual_model: RidgeResidualModel,
    incumbent_min_headroom_us: float,
    measured_min_headrooms_us: Mapping[str, float],
    measured_feasible: Mapping[str, bool],
    budget_minutes: float,
) -> ShortlistPolicyComparison:
    """Compare optional Bayesian cEI shortlist ordering against simple headroom ranking."""
    if not math.isfinite(budget_minutes) or budget_minutes <= 0:
        raise ValueError("budget_minutes must be finite and positive")
    by_id = {c.candidate_id: c for c in candidates}

    simple_order = [
        c.candidate_id
        for c in sorted(
            candidates,
            key=lambda item: (
                -(
                    lm.QUALIFICATION_LIMIT_US
                    - max(item.predicted_u_by_workload.values())
                ),
                item.candidate_id,
            ),
        )
    ]
    bayes_order = [
        cand_id
        for cand_id, _ in select_bayesian_shortlist(
            candidates,
            residual_model,
            incumbent_min_headroom_us=incumbent_min_headroom_us,
        )
    ]

    def simulate(order: Sequence[str]) -> tuple[tuple[str, ...], float, float | None, int, int]:
        spent = 0.0
        selected: list[str] = []
        best_h: float | None = None
        safe_gains = 0
        harmful = 0
        for cid in order:
            cost = float(by_id[cid].board_minutes)
            if spent + cost > budget_minutes + 1e-12:
                continue
            spent += cost
            selected.append(cid)
            h_val = float(measured_min_headrooms_us[cid])
            is_ok = bool(measured_feasible[cid]) and h_val > 0.0
            if is_ok:
                if h_val > incumbent_min_headroom_us:
                    safe_gains += 1
                if best_h is None or h_val > best_h:
                    best_h = h_val
            else:
                harmful += 1
        return tuple(selected), spent, best_h, safe_gains, harmful

    s_sel, s_min, s_best, s_gains, s_harm = simulate(simple_order)
    b_sel, b_min, b_best, b_gains, b_harm = simulate(bayes_order)
    return ShortlistPolicyComparison(
        budget_minutes=budget_minutes,
        simple_selected=s_sel,
        simple_minutes_spent=s_min,
        simple_best_safe_headroom_us=s_best,
        simple_safe_gains=s_gains,
        simple_harmful=s_harm,
        bayesian_selected=b_sel,
        bayesian_minutes_spent=b_min,
        bayesian_best_safe_headroom_us=b_best,
        bayesian_safe_gains=b_gains,
        bayesian_harmful=b_harm,
    )
