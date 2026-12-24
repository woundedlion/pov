# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Global flash coloring and local interval search."""

from __future__ import annotations

from array import array
from collections import Counter, defaultdict
from collections.abc import Callable, Collection, Iterable, Mapping, Sequence
from concurrent.futures import ProcessPoolExecutor
import copy
from dataclasses import dataclass, field, replace
from functools import cached_property, lru_cache, partial
import hashlib
from importlib import metadata
import json
import math
from pathlib import Path
import random
import re
import struct
import tempfile
import time
from typing import Any

import hot_layout as hl
import layout_cache as lc
import layout_compact as compact
import layout_frontier
import layout_calibration
import layout_index
import layout_native
import layout_polish
import layout_population
from layout_population import VARIANTS as SEARCH_VARIANTS
import layout_replay
import layout_model as lm
import layout_records as lr
from layout_telemetry import CandidateLog
from teensy_memory import region_for_address

ZONE_NAMES = ("hot", "warm", "cold")
ZONE_RANK = {"hot": 0, "warm": 1, "cold": 2}
SOLVER_VERSION = "seeded-local-search-1.0"
SCHEMA2_SOLVER_VERSION = "trg-cpsat-2.0"
DEFAULT_POLICY_VERSION = "schema1-headroom-v1"

SEARCH_CODE: tuple[str, ...] = (
    "layout_search.py", "layout_compact.py", "layout_model.py", "layout_records.py", "hot_layout.py",
    "layout_trg.py", "layout_cpsat.py", "layout_pack.py", "layout_polish.py", "layout_replay.py",
    "layout_population.py", "layout_telemetry.py", "layout_calibration.py", "layout_frontier.py",
    "layout_native.py", "layout_index.py", "layout_neighborhood.py", "layout_alias.py",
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


@dataclass(frozen=True)
class SyntheticProgram:
    """Minimal `hot_layout.Program` stand-in for offline recipe resolution and tests."""

    sections: tuple[hl.Section, ...]
    by_key: Mapping[SectionKey, hl.Section]


@dataclass(frozen=True)
class LinkedBlocks:
    """Fixed linker islands observed with a particular partition and stub policy."""

    bounds: tuple[int, int, int]
    stub_group_bytes: int
    extras: lm.Placement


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

    linked_blocks: LinkedBlocks | None = None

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
            aligned = hl._align(cursor, alignments[entry])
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
        aligned = hl._align(cursor, alignments[entry])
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


def _reference_extras(program, incumbent, movable, alignments, start, probe_inter, warm_end, cold_end,
                      *, reference=None):
    """Rebase the incumbent's fixed blocks to un-reciped boundaries, honoring input alignment."""
    extras = {sel: span for sel, span in incumbent.items() if sel not in movable}
    # The linker can split stubs across islands. Keep the measured locations when
    # the entire ordered input placement already matches the linked image.
    if reference and all(incumbent.get(sel) == span for sel, span in reference.items()):
        return extras
    inter = set(probe_inter)
    middle, tail = warm_end, cold_end
    for sec in sorted(program.sections, key=lambda section: section.address):
        if sec.output != hl.FLASH_OUTPUT or sec.address < start:
            continue
        sel = hl.input_name(sec.key)
        if sel not in extras:
            continue
        if sec.key in inter:
            at = hl._align(middle, alignments[sec.key])
            middle = at + sec.size
        else:
            if sec.name == ".init":
                tail = hl._align(tail, 4)
            at = hl._align(tail, alignments[sec.key])
            tail = at + sec.size
        extras[sel] = (at, sec.size)

    # The trailing stub island follows .fini, ahead of preinit/init arrays.
    fini = [addr + size for sel, (addr, size) in extras.items() if sel.endswith("|.fini")]
    if fini:
        shift = hl._align(max(fini), 8) - hl._align(max(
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

    owners = hl.section_owners(hot_sets, warm_sets)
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
    placement, _ = compute_zones_placement(
        program,
        zones,
        align_dict,
        start,
        selector_by_key=selector_by_key,
        cold_offset=cold_offset,
        extra_placement=extra_placement if incumbent_placement is None else None,
    )
    if incumbent_placement is not None:
        extra_placement = _reference_extras(
            program, incumbent_placement, key_by_selector, align_dict, start, probe_inter, warm_end, cold_end,
            reference=placement,
        )
        placement.update(extra_placement)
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


def _with_linked_blocks(ref: ReferenceState, plan: ResolvedRecipe, measured: lm.Placement) -> ReferenceState:
    """Only trust the partition when the recipe reproduces every ordered input."""
    if plan.recipe.get("schema") != 2 or any(
        measured.get(name) != plan.placement[name] for name in ref.selector_by_key.values()
    ):
        return ref
    bounds = hl.layout_bounds(ref.program, plan.zones, ref.alignments, ref.start, ref.probe_inter)
    extras = {s: span for s, span in measured.items() if s not in ref.key_by_selector}
    return replace(ref, linked_blocks=LinkedBlocks(bounds, hl.stub_group_bytes(plan.recipe), extras))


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
    # Reconstructing fixed blocks from the probe loses split veneer islands.
    # At identical boundaries use the measured addresses, including on resume.
    linked = ref_state.linked_blocks
    if (linked and recipe["schema"] == 2 and hl.stub_group_bytes(recipe) == linked.stub_group_bytes
            and hl.layout_bounds(ref_state.program, resolved_zones, ref_state.alignments,
                                 ref_state.start, ref_state.probe_inter) == linked.bounds):
        placement.update(linked.extras)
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
        hl.check_gate_lines(affected, addresses, ref_state.program)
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
        if recipe.get("schema", 1) == 1 and phase:
            if ref_state.hot_sets is None or phase["effect"] not in ref_state.hot_sets:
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
    """Section ownership and neighbors sharing a physical flash line."""

    section_workloads: dict[str, frozenset[str]]
    unowned_selectors: frozenset[str]
    shared_line_neighbors: dict[str, frozenset[str]]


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
            if sel.startswith("itcm:"):
                continue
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

    if not dirty_sets and not compute_locality:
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
    compact_meta_by_id: Mapping[str, compact.CompactTraceMeta] | None = None,
) -> LayoutDependencies:
    """Map sections to consumer workloads and track their shared flash lines."""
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
            if not sel.startswith(("veneer:", "itcm:")):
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

    neighbors: dict[str, set[str]] = defaultdict(set)
    for sels in line_map.values():
        if len(sels) < 2:
            continue
        for s1 in sels:
            for s2 in sels:
                if s1 != s2:
                    neighbors[s1].add(s2)

    return LayoutDependencies(
        section_workloads={sel: frozenset(users) for sel, users in sec_users.items()},
        unowned_selectors=frozenset(unowned),
        shared_line_neighbors={sel: frozenset(n) for sel, n in neighbors.items()},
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
        gap = hl._align(at, ref_state.alignments[old_keys[0]]) - at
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
            cur = hl._align(cur, alignments[k]) + sizes[k]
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
            nxt = hl._align(cursor, raw_aligns[idx]) + raw_sizes[idx]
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


def _slots_overlap(a: IntervalSlot, b: IntervalSlot) -> bool:
    """Return whether two half-open slots share an entry of one zone."""
    return a[0] == b[0] and a[1] < b[2] and b[1] < a[2]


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
            addr = hl._align(cursor, aligns[key])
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
                if cur_keys is None or len(cur_keys) < 2:
                    continue
                if focus_keys and not (set(cur_keys) & focus_keys):
                    continue
                old_keys = tuple(
                    ref_state.zones[span.zone][slot[1] : slot[2]]  # type: ignore[misc]
                )
                candidate_orders: list[tuple[SectionKey, ...]] = []
                if len(cur_keys) == 2:
                    candidate_orders.append((cur_keys[1], cur_keys[0]))
                else:
                    cut = rng.randint(1, len(cur_keys) - 1)
                    candidate_orders.append(cur_keys[cut:] + cur_keys[:cut])
                    candidate_orders.append(cur_keys[-1:] + cur_keys[:-1])
                    if len(cur_keys) >= 4:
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
            if not _slots_overlap(slot1, s)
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
        old_t = tuple(ref_state.zones[slot_t[0]][slot_t[1] : slot_t[2]])  # type: ignore[misc]
        at_t = _zone_cursor_at(ref_state, slot_t[0], slot_t[1])
        end_t = hl.planned_end(ref_state.program, old_t, aligns, at_t)

        # 3a. 1 <-> k contiguous block hole fill (e.g. process_event <-> 3 smaller inputs).
        for span in span_list:
            m = len(span.keys)
            for rel_start in range(m):
                for rel_end in range(rel_start + 2, min(m, rel_start + 14) + 1):
                    donor_slot: IntervalSlot = (
                        span.zone,
                        span.start_index + rel_start,
                        span.start_index + rel_end,
                    )
                    if _slots_overlap(donor_slot, slot_t):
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
                            hl._align(at_t, aligns[old_t[0]]) - at_t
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
                            old_t,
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
            if _slots_overlap(slot_t2, slot_t):
                continue
            t2_keys = _extract_slot_keys(ref_state, active, slot_t2, allow_gated=allow_gated)
            if t2_keys is None or len(t2_keys) != 1:
                continue
            t2_key = t2_keys[0]
            pair_size = t_size + sizes[t2_key]
            old_t2 = tuple(ref_state.zones[slot_t2[0]][slot_t2[1] : slot_t2[2]])  # type: ignore[misc]
            at_t2 = _zone_cursor_at(ref_state, slot_t2[0], slot_t2[1])
            end_t2 = hl.planned_end(ref_state.program, old_t2, aligns, at_t2)

            for span in span_list:
                m = len(span.keys)
                for rel_start in range(m):
                    for rel_end in range(rel_start + 2, min(m, rel_start + 16) + 1):
                        donor_slot = (
                            span.zone,
                            span.start_index + rel_start,
                            span.start_index + rel_end,
                        )
                        if _slots_overlap(donor_slot, slot_t) or _slots_overlap(donor_slot, slot_t2):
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
                                hl._align(at_t, aligns[old_t[0]]) - at_t
                                if a1 == "first_input"
                                else 0
                            )
                            for a2 in ("previous_end", "first_input"):
                                gap2 = (
                                    hl._align(at_t2, aligns[old_t2[0]]) - at_t2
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
                                    old_t,
                                    sub1,
                                    a1,
                                    allow_gated=allow_gated,
                                ) and _interval_fits(
                                    ref_state,
                                    slot_t2[0],
                                    slot_t2[1],
                                    old_t2,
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
    """Candidate, step and wall-clock limits for bounded local search."""

    max_candidates: int = 64
    max_steps_per_seed: int = 32
    time_limit_s: float | None = None

    def __post_init__(self) -> None:
        if self.max_candidates < 0 or self.max_steps_per_seed < 0:
            raise ValueError("search integer budgets must be non-negative")
        if self.time_limit_s is not None and (
            not math.isfinite(self.time_limit_s) or self.time_limit_s < 0
        ):
            raise ValueError("time_limit_s must be finite and non-negative")

    def to_dict(self) -> dict[str, int | float]:
        out: dict[str, int | float] = {
            "max_candidates": self.max_candidates,
            "max_steps_per_seed": self.max_steps_per_seed,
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
    compact_meta_by_id: Mapping[str, compact.CompactTraceMeta] | None = None,
) -> dict[tuple[SectionKey, SectionKey], float]:
    weights: Counter[tuple[SectionKey, SectionKey]] = Counter()
    for wl in workloads:
        if wl.trace is not None:
            for win in wl.trace.windows:
                prev_key: SectionKey | None = None
                for run in win.runs:
                    cur_key = ref_state.key_by_selector.get(run.selector)
                    if cur_key is not None and prev_key is not None and cur_key != prev_key:
                        weights[(prev_key, cur_key)] += 1.0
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
    window: lr.FrameTraceWindow | compact.CompactWindowMeta,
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


@lru_cache(maxsize=1)
def _workload_indexes(
    path: str, selectors: tuple[str, ...], spans: tuple[tuple[str, tuple[int, int]], ...],
    policy: str, initial_state: str, warmup: tuple[int, ...], backend: str,
) -> dict[tuple[int, int], layout_index.ReplayIndex | None]:
    """Hold one workload's window indexes per worker, releasing them for the next workload."""
    return {}


def _window_index(
    path: str, offset: int, count: int, selectors: tuple[str, ...], reference: lm.TwoWayReplayState,
) -> layout_index.ReplayIndex | None:
    """Return the immutable `reference` index of one window of a content-addressed compact trace.

    The first request returns None: an index costs several replays, so it is
    built only for a workload that is scored again before the next one.
    """
    indexes = _workload_indexes(
        path, selectors, tuple(sorted(reference.placement.items())), reference.policy,
        reference.initial_state, reference.warmup_lines, layout_native.build_digest(),
    )
    if (offset, count) not in indexes:
        indexes[offset, count] = None
        return None
    index = indexes[offset, count]
    if index is None:
        runs = array("I")
        with Path(path).open("rb") as source:
            source.seek(offset)
            runs.fromfile(source, count * 4)
        index = indexes[offset, count] = layout_index.ReplayIndex(
            runs, selectors, reference.placement, policy=reference.policy,
            warmup_lines=reference.warmup_lines, initial_state=reference.initial_state,
        )
    return index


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
        index = None
        if use_index and ref_st.placement is not None and len(changed_sub) * 2 < len(selectors):
            index = _window_index(runs_bin_str, byte_offset, n_runs, selectors, ref_st)
        arr = array("I")
        if n_runs > 0 and index is None:
            with runs_path.open("rb") as handle:
                handle.seek(byte_offset)
                arr.fromfile(handle, n_runs * 4)
        if index is not None:
            cand_st, w_lc, w_jd = index.fork().apply(sub_placement)
            if not compute_locality:
                w_lc = w_jd = 0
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


def _compact_lines(
    meta: compact.CompactTraceMeta, window: compact.CompactWindowMeta, placement: lm.Placement,
) -> array:
    """Expand compact byte runs to physical line numbers for Belady replay."""
    runs = compact.load_compact_window_runs(meta, window)
    lines = array("I")
    bases = lm.flash_bases(meta.selectors, placement)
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
    """Compute per-frame Belady floors over reachable incoming states for one placement."""
    wl, meta, placement, *cache = args
    warm = _physical_warmup(wl, placement, *cache)
    counts = {}
    for win in (meta or wl.trace).windows:
        lines = (_compact_lines(meta, win, placement) if meta
                 else lm.resolve_run_lines(win.runs, placement))
        distinct = set(lines)
        if len(distinct) <= lm.FULL_CACHE_LINES:
            counts[win.frame] = len(distinct.difference(warm))
            continue
        incoming = lm.ideal_incoming_lines(warm, lines)
        if layout_native.enabled():
            counts[win.frame] = layout_native.belady(lines, incoming)
        else:
            counts[win.frame] = lm._replay_belady_single_set(
                lm.FULL_CACHE_LINES, incoming, lines
            ).count(False)
    return counts


_FETCH_EXTENSIONS = (hl.CACHE_LINE_BYTES, 2 * hl.CACHE_LINE_BYTES)


def _protected_policies(model: lr.ModelRecord) -> tuple[str, ...]:
    return (model.replacement_policy,) if model.policy_measured else ("lru", "round_robin", "plru")


def _required_assumptions(model: lr.ModelRecord) -> tuple[str, ...]:
    """Enumerate every protected policy and incoming cache state."""
    states = tuple(f"{p}/{s}" for p in _protected_policies(model) for s in lm.INITIAL_CACHE_STATES)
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
                compact.load_compact_window_runs(meta, window), meta.selectors, placement,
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
        runs = compact.load_compact_window_runs(meta, win)
        baseline = layout_replay.replay(runs, meta.selectors, ref, policy=policy, warmup_lines=warmup)
        anchor = baseline if ref == inc and warmup == incoming else layout_replay.replay(
            runs, meta.selectors, inc, policy=policy, warmup_lines=incoming
        )
        results.append((baseline, anchor))
    return results


def _assumption_worker(args):
    """Compare all windows under each replacement policy and initial state."""
    wl, meta, anchor, candidate, model, primary, cached, alternates, *cache = args
    anchor_warm = _physical_warmup(wl, anchor, *cache)
    candidate_warm = _physical_warmup(wl, candidate, *cache)
    has_warmup = bool(anchor_warm or candidate_warm)
    calibrated = model.calibrated and wl.calibrated is not False
    policies = _protected_policies(model)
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
                        runs = compact.load_compact_window_runs(meta, win) if meta else win.runs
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
                packed = runs if runs is not None else compact.load_compact_window_runs(meta, win)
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
    result = dict(predictions)
    for key, frames in deltas.items():
        # The wider fetch scenarios are sensitivity checks, never calibrated timings.
        use_fit = calibrated and not key[1].startswith("fetch+")
        result[key] = lm.predict_workload_headroom(
            frames, calibrated=use_fit,
            seq_cost_us=model.sequential_refill_cost_us,
            nonseq_cost_us=model.nonsequential_refill_cost_us,
            untraced_anchor_peak_us=wl.untraced_anchor_peak_us,
        )
    return result, cached


def _compact_raw(wl: SearchWorkload, directory: Path) -> compact.CompactTraceMeta:
    """Provide the same binary run stream for in-memory CLI traces."""
    assert wl.trace is not None
    trace = wl.trace
    selectors: dict[str, int] = {}
    windows = []
    path = directory / (hashlib.sha256(wl.workload_id.encode()).hexdigest() + ".runs.bin")
    with path.open("wb") as handle:
        for win in trace.windows:
            windows.append(compact.CompactWindowMeta(win.frame, win.anchor_us, handle.tell(), len(win.runs)))
            runs = array("I")
            for r in win.runs:
                runs.extend((selectors.setdefault(r.selector, len(selectors)), r.offset, r.length, r.repeat))
            runs.tofile(handle)
    return compact.CompactTraceMeta(
        wl.workload_id, trace.evidence_level, trace.trace_source, trace.device_validated,
        trace.has_device_observation, trace.control_flow_matched, trace.render_output_matched,
        trace.simulator_self_check_only, trace.unknowns, tuple(selectors), tuple(windows), (), path,
    )


def _peak_limit(wl: SearchWorkload, anchor: float, objective: str) -> float:
    """Strictest control ceiling in microseconds, including the live limit."""
    controls = {"reference": anchor, **wl.control_peaks_us}
    limits = [lm.QUALIFICATION_LIMIT_US - 0.1] if anchor < lm.QUALIFICATION_LIMIT_US else []
    for name, peak in controls.items():
        allowance = lm.control_allowance_us(name, peak, wl.allowances_us, objective)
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


def _select_shortlist(
    beating_ref: Sequence[EvaluatedSearchCandidate],
    shortlist_size: int,
    active_selectors: set[str],
) -> list[EvaluatedSearchCandidate]:
    """Prefer new interval coverage and distinct global placements in rank order."""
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
    return shortlist_list


def _candidate_to_checkpoint(cand: EvaluatedSearchCandidate) -> dict[str, Any]:
    """Encode the durable fields of a scored candidate."""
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


def _candidate_from_checkpoint(
    entry: Mapping[str, Any], resolved: ResolvedRecipe,
) -> EvaluatedSearchCandidate:
    """Restore a scored candidate after its recipe has been resolved."""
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
        moved_bytes=int(entry.get("moved_bytes", resolved.moved_bytes)),
        padding_bytes=int(entry.get("padding_bytes", resolved.padding_bytes)),
        locality_cost=int(entry.get("locality_cost", 0)),
        canonical_recipe_key=resolved.canonical_key,
        moved_unknown_workloads=tuple(
            str(w) for w in entry.get("moved_unknown_workloads", ())
        ),
    )
    return EvaluatedSearchCandidate(
        candidate_id=str(entry["candidate_id"]),
        resolved=resolved,
        layout=lay,
        total_refills_by_workload={
            str(k): int(v)
            for k, v in dict(entry.get("total_refills_by_workload", {})).items()
        },
        changed_interval_signature=_interval_signature(resolved.recipe),
        conflicting_sets_by_workload={
            str(k): frozenset(int(s) for s in v)
            for k, v in dict(
                entry.get("conflicting_sets_by_workload", {})
            ).items()
        },
    )


def _trace_locality(trace: lr.TraceRecord, placement: lm.Placement) -> tuple[int, int]:
    """Sum line crossings and jump distance over independently replayed windows."""
    scores = [lm.score_ordered_workload(window, placement) for window in trace.windows]
    return sum(s.line_crossings for s in scores), sum(s.jump_distance for s in scores)


@dataclass(frozen=True)
class _SearchBaseline:
    """Reference and measured-image replay results for the modeled workloads."""

    ref_frame_replays: dict[tuple[str, int], lm.TwoWayReplayState] = field(default_factory=dict)
    ref_locality: dict[str, tuple[int, int]] = field(default_factory=dict)
    anchor_locality: dict[str, tuple[int, int]] = field(default_factory=dict)
    ref_total_refills: dict[str, int] = field(default_factory=dict)
    floors: dict[str, lm.WorkloadFloor] = field(default_factory=dict)
    trace_selectors_by_wl: dict[str, frozenset[str]] = field(default_factory=dict)
    anchor_replays: dict[tuple[str, int], lm.TwoWayReplayState] = field(default_factory=dict)
    free_sets_by_wl: dict[str, frozenset[int]] = field(default_factory=dict)


def _prepare_search_baseline(
    ref_state: ReferenceState,
    modeled_wls: Sequence[SearchWorkload],
    compact_meta_by_id: Mapping[str, compact.CompactTraceMeta],
    anchor_placement: lm.Placement,
    *,
    active_policy: str,
    upper_cost: float,
    precomputed_floors: Mapping[str, Mapping[str, Any]] | None,
    trace_cache_dir: Path | None,
    worker_pool: ProcessPoolExecutor | None,
) -> _SearchBaseline:
    """Replay the probe and anchor, compute floors and identify spare cache sets."""
    result = _SearchBaseline()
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
            warm_selectors |= frozenset(compact.ensure_compact_trace(
                wl.warmup_path, trace_cache_dir or wl.warmup_path.parent / ".compact_traces"
            ).selectors)
        if warm_selectors:
            pre_fl = None
        if cmeta is not None:
            result.trace_selectors_by_wl[wl.workload_id] = frozenset(cmeta.selectors) | warm_selectors
            win_floors: list[lm.WorkloadFloor] = []
            distinct_all: set[int] = set()
            anchor_lc = anchor_jd = 0
            for cwin, (baseline, measured) in zip(cmeta.windows, next(baselines), strict=True):
                st, w_lc, w_jd = baseline
                anchor, crossings, distance = measured
                anchor_lc += crossings
                anchor_jd += distance
                result.anchor_replays[wl.workload_id, cwin.frame] = anchor
                result.ref_frame_replays[(wl.workload_id, cwin.frame)] = st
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
            result.ref_total_refills[wl.workload_id] = tot_refills
            result.ref_locality[wl.workload_id] = (tot_lc, tot_jd)
            result.anchor_locality[wl.workload_id] = (anchor_lc, anchor_jd)
            if pre_fl is not None:
                result.floors[wl.workload_id] = _floor_from_precomputed_dict(
                    pre_fl, upper_cost=upper_cost
                )
                continue
        else:
            assert wl.trace is not None
            result.trace_selectors_by_wl[wl.workload_id] = frozenset(
                run.selector for win in wl.trace.windows for run in win.runs
            ) | warm_selectors
            win_floors = []
            distinct_all = set()
            same_placement = anchor_placement == ref_state.reference_placement
            ref_warmup = incoming if same_placement else _physical_warmup(
                wl, ref_state.reference_placement, trace_cache_dir
            )
            for win in wl.trace.windows:
                st = lm.full_replay_two_way(
                    win.runs,
                    ref_state.reference_placement,
                    policy=active_policy,
                    warmup_lines=ref_warmup,
                )
                result.ref_frame_replays[(wl.workload_id, win.frame)] = st
                result.anchor_replays[wl.workload_id, win.frame] = (
                    st if same_placement else lm.full_replay_two_way(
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
            result.ref_total_refills[wl.workload_id] = tot_refills
            result.ref_locality[wl.workload_id] = _trace_locality(wl.trace, ref_state.reference_placement)
            if pre_fl is not None:
                result.floors[wl.workload_id] = _floor_from_precomputed_dict(
                    pre_fl, upper_cost=upper_cost
                )
                continue

        result.floors[wl.workload_id] = lm.combine_floors(win_floors, len(distinct_all))

    for wl in modeled_wls:
        max_ft = [0] * lm.CACHE_SETS
        wins_seq = (
            compact_meta_by_id[wl.workload_id].windows
            if wl.workload_id in compact_meta_by_id
            else wl.trace.windows  # type: ignore[union-attr]
        )
        for w_obj in wins_seq:
            st = result.ref_frame_replays[(wl.workload_id, w_obj.frame)]
            for s_idx, ft in enumerate(st.first_touches_by_set):
                if ft > max_ft[s_idx]:
                    max_ft[s_idx] = ft
        result.free_sets_by_wl[wl.workload_id] = frozenset(
            s_idx for s_idx, ft in enumerate(max_ft) if ft <= 1
        )
    return result


def _wider_move_diagnostics(
    admissible_pool: Sequence[EvaluatedSearchCandidate],
    modeled_wls: Sequence[SearchWorkload],
    floors: Mapping[str, lm.WorkloadFloor],
    upper_cost: float,
    min_gain_us: float,
) -> tuple[WiderMoveDiagnostic, ...]:
    """Report opportunities above the gain threshold after admissible Schema 1 moves."""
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
    return tuple(wider_moves)


def _search_outcome(
    budget_exhausted_without_trial: bool,
    shortlist: Sequence[EvaluatedSearchCandidate],
    held_candidates: Sequence[EvaluatedSearchCandidate],
) -> tuple[str, str]:
    """Return the solver status and next action."""
    if budget_exhausted_without_trial:
        return "unresolved", "unresolved_budget_exhausted"
    if shortlist:
        return "shortlisted", "evaluate_shortlist_on_device"
    if held_candidates:
        return "held_for_direct_measurement", "measure_unknown_workloads_before_selection"
    return "no_gain", "retain_incumbent"


def _trial_record(
    ranking: lm.RankingReport,
    *,
    started_at: float,
    budgets: SearchBudgets,
    max_added_padding_bytes: int,
    max_episodes_per_window: int,
    cpsat_time_limit_s: float,
    **fields: Any,
) -> lr.TrialRecord:
    """Complete a trial's remaining `fields` with its budgets, unknown workloads and elapsed time."""
    unknowns = (
        {f"unknown_workload:{w}" for w in ranking.unknown_workloads}
        | {f"downgraded:{w}" for w in ranking.downgraded_to_sampled_workloads}
        | {f"quarantined:{w}" for w in ranking.quarantined_workloads}
        | {f"scheduled_direct:{w}" for w in ranking.scheduled_measurements}
    )
    return lr.TrialRecord(
        budgets={**budgets.to_dict(), "max_added_padding_bytes": max_added_padding_bytes,
                 "max_episodes_per_window": max_episodes_per_window,
                 "cpsat_time_limit_s": cpsat_time_limit_s},
        unknowns=tuple(sorted(unknowns)),
        timings={"elapsed_s": round(time.monotonic() - started_at, 6)},
        **fields,
    )


def _shortlist_trial(
    record_trial: Callable[..., lr.TrialRecord],
    ranking: lm.RankingReport,
    shortlist: Sequence[EvaluatedSearchCandidate],
    floors: Mapping[str, lm.WorkloadFloor],
    **fields: Any,
) -> lr.TrialRecord:
    """Record the leading shortlisted recipe, its headrooms against the reference and the floors."""
    best_recipe = shortlist[0].resolved.recipe if shortlist else {}
    top_intervals = tuple(best_recipe.get("intervals", ()))
    if best_recipe.get("schema") == 2:
        top_intervals = tuple(
            {"zone": name, "entry": entry}
            for name, entries in best_recipe["zones"].items() for entry in entries
        )
    ranked_map = {item.candidate_id: item for item in ranking.ranked}
    ref_ranked = ranked_map["reference"]
    best_ranked = ranked_map[shortlist[0].candidate_id] if shortlist else ref_ranked

    workload_scores_summary = {
        w_id: {
            "reference_headroom_us": ref_ranked.workload_headrooms_us[w_id],
            "best_headroom_us": best_ranked.workload_headrooms_us[w_id],
            "reference_u_us": ref_ranked.workload_u_us[w_id],
            "best_u_us": best_ranked.workload_u_us[w_id],
        }
        for w_id in ranking.modeled_workloads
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
    return record_trial(
        ranking,
        proposed_intervals=top_intervals,
        workload_scores=workload_scores_summary,
        workload_floors=workload_floors_summary,
        **fields,
    )


@dataclass(frozen=True)
class _SearchOptions:
    """Caller-selected strategy, limits and acceptance thresholds of one search."""

    model: lr.ModelRecord
    objective: str
    min_gain_us: float
    minimum_margin_us: float | None
    shortlist_size: int
    temperature_us: float
    seeds: Sequence[int]
    budgets: SearchBudgets
    solver: str
    variant: str
    incumbent_recipe: Mapping[str, Any] | None
    elite_recipes: Sequence[Mapping[str, Any]]
    allow_gated: bool
    workers: int
    indexed_replay: bool
    max_added_padding_bytes: int
    flash_bytes: int
    cpsat_time_limit_s: float
    max_episodes_per_window: int

    @property
    def version(self) -> str:
        return SOLVER_VERSION if self.solver == "local" else SCHEMA2_SOLVER_VERSION

    @property
    def uses_cpsat(self) -> bool:
        return self.solver == "cpsat" and self.variant not in (
            "seed", "lahc", "population", "population-exact",
        )

    @property
    def is_population(self) -> bool:
        return self.variant.startswith("population")

    @property
    def random_seed(self) -> int:
        return self.seeds[0] if self.seeds else 1

    def validated(self) -> _SearchOptions:
        """Reject unusable options and tighten the margin to the calibrated one."""
        if not math.isfinite(self.min_gain_us) or self.min_gain_us < 0:
            raise ValueError("min_gain_us must be finite and non-negative")
        if self.shortlist_size <= 0:
            raise ValueError("shortlist_size must be positive")
        if self.objective not in lm.OBJECTIVES:
            raise ValueError(f"unsupported objective {self.objective!r}; expected one of {lm.OBJECTIVES}")
        if self.workers < 1:
            raise ValueError("workers must be positive")
        if self.solver not in ("local", "cpsat", "local-trg"):
            raise ValueError(f"unsupported solver {self.solver!r}")
        if self.variant not in SEARCH_VARIANTS or (self.solver == "local" and self.variant != "legacy"):
            raise ValueError("unsupported solver and search variant combination")
        if self.elite_recipes and not self.is_population:
            raise ValueError("elite recipes require population search")
        margin = effective_margin(self.model, self.minimum_margin_us)
        if self.model.calibrated and (self.model.calibration_report or {}).get("objective") != self.objective:
            raise ValueError("calibration objective does not match search objective")
        if (self.max_added_padding_bytes < 0 or self.max_episodes_per_window <= 0
                or not math.isfinite(self.cpsat_time_limit_s) or self.cpsat_time_limit_s < 0):
            raise ValueError("invalid global solver budget")
        return replace(self, minimum_margin_us=margin)

    def identity(self) -> dict[str, Any]:
        """Return the options that a resumed search must share; budgets may grow."""
        return {
            **solver_identity(self.solver), "version": self.version, "solver": self.solver,
            "variant": self.variant, "model": self.model, "objective": self.objective,
            "minimum_margin_us": self.minimum_margin_us, "floor": self.min_gain_us,
            "seeds": self.seeds if self.solver != "local" else None, "workers": self.workers,
            "incumbent": self.incumbent_recipe, "elite_recipes": self.elite_recipes,
            "gated": self.allow_gated, "indexed_replay": self.indexed_replay,
            "flash_bytes": self.flash_bytes, "padding": self.max_added_padding_bytes,
            "time": self.cpsat_time_limit_s, "episodes": self.max_episodes_per_window,
        }


@dataclass(frozen=True)
class _RankingRules:
    """Objective, quarantine and evidence demands shared by every ranking of one search."""

    objective: str
    quarantined: Collection[str]
    minimum_margin_us: float | None
    required_assumptions: tuple[str, ...]

    def rank(self, layouts: Sequence[lm.CandidateLayout]) -> lm.RankingReport:
        return lm.rank_candidates(
            layouts, quarantined_workloads=self.quarantined, objective=self.objective,
            minimum_margin_us=self.minimum_margin_us, required_assumptions=self.required_assumptions,
        )


@dataclass(frozen=True)
class _SearchCorpus:
    """Workloads split by whether an ordered trace can score them."""

    modeled: Sequence[SearchWorkload]
    unknown: Sequence[SearchWorkload]
    compact_traces: Mapping[str, compact.CompactTraceMeta]
    dependencies: LayoutDependencies

    @cached_property
    def by_id(self) -> dict[str, SearchWorkload]:
        """Modeled workloads by ID."""
        return {wl.workload_id: wl for wl in self.modeled}


def _compact_workload_traces(
    workloads: Sequence[SearchWorkload], trace_cache_dir: Path | None,
) -> dict[str, compact.CompactTraceMeta]:
    """Compact every trace supplied as a file instead of in memory."""
    return {
        wl.workload_id: compact.ensure_compact_trace(
            wl.trace_path,
            trace_cache_dir if trace_cache_dir is not None else wl.trace_path.parent / ".compact_traces",
        )
        for wl in workloads
        if wl.trace is None and wl.trace_path is not None and wl.trace_path.is_file()
    }


def _split_by_evidence(
    workloads: Sequence[SearchWorkload],
    compact_traces: Mapping[str, compact.CompactTraceMeta],
    quarantined: Collection[str],
) -> tuple[list[SearchWorkload], list[SearchWorkload]]:
    """Separate workloads with validated ordered windows from those needing direct measurement."""
    modeled: list[SearchWorkload] = []
    unknown: list[SearchWorkload] = []
    for wl in workloads:
        source = wl.trace or compact_traces.get(wl.workload_id)
        ordered = source is not None and lm.classify_trace_evidence(
            source.evidence_level,
            trace_source=source.trace_source,
            validated=lm.trace_device_validated(source),
            prediction_falsified=(wl.workload_id in quarantined),
        ) == "ordered"
        (modeled if ordered and source.windows else unknown).append(wl)
    return modeled, unknown


def _measured_anchor(
    ref_state: ReferenceState,
    incumbent: IncumbentCheckResult | None,
    incumbent_placement: lm.Placement | None,
    manifest: Mapping[str, Any] | None,
) -> tuple[ReferenceState, IncumbentCheckResult | None, lm.Placement]:
    """Locate the measured image and pin the incumbent and its linked blocks to it."""
    anchor = dict(ref_state.reference_placement)
    if incumbent_placement is None and manifest and manifest.get("inputs"):
        incumbent_placement = lm.placement_from_manifest(manifest)
    plan = incumbent.resolved if incumbent else None
    if incumbent_placement:
        anchor.update(incumbent_placement)
    elif plan:
        anchor = plan.placement
    if plan and incumbent_placement:
        ref_state = _with_linked_blocks(ref_state, plan, incumbent_placement)
        changed = frozenset(
            sel for sel, span in anchor.items() if ref_state.reference_placement.get(sel) != span
        )
        incumbent = replace(incumbent, resolved=replace(
            plan, placement=anchor, changed_selectors=changed,
            moved_bytes=sum(anchor[sel][1] for sel in changed),
            canonical_key=(0, plan.canonical_key),
        ))
    return ref_state, incumbent, anchor


@dataclass(frozen=True)
class _WorkloadReplay:
    """One workload's refills under one plan, paired per window with the measured image."""

    deltas: tuple[lm.FrameRefillDelta, ...]
    refills: int
    conflicts: frozenset[int]
    line_crossings: int
    jump_distance: int


class _CandidateScorer:
    """Replays plans over the corpus; owns the worker pool, the baseline and the replay caches."""

    def __init__(
        self,
        ref_state: ReferenceState,
        corpus: _SearchCorpus,
        options: _SearchOptions,
        rules: _RankingRules,
        anchor_placement: lm.Placement,
        *,
        precomputed_floors: Mapping[str, Mapping[str, Any]] | None = None,
        trace_cache_dir: Path | None = None,
    ) -> None:
        self.ref_state = ref_state
        self.corpus = corpus
        self.options = options
        self.model = options.model
        self.rules = rules
        self.anchor_placement = anchor_placement
        self.trace_cache_dir = trace_cache_dir
        self.policy = self.model.active_policy
        self.upper_cost = self.model.upper_refill_cost_us()
        self.calibrated = self.model.calibrated
        self.pool = (
            ProcessPoolExecutor(max_workers=options.workers)
            if corpus.compact_traces and options.workers > 1 else None
        )
        self.baseline = _prepare_search_baseline(
            ref_state, corpus.modeled, corpus.compact_traces, anchor_placement,
            active_policy=self.policy, upper_cost=self.upper_cost,
            precomputed_floors=precomputed_floors, trace_cache_dir=trace_cache_dir,
            worker_pool=self.pool,
        )
        self.reference: EvaluatedSearchCandidate | None = None
        self.reference_predictions: dict[str, lm.WorkloadHeadroomPrediction] = {}
        self._reference_assumptions: dict[str, Any] = {}
        self._assumption_anchors: dict[str, dict] = defaultdict(dict)
        self._refill_floors: dict[tuple, dict[int, int]] = {}

    def close(self) -> None:
        if self.pool is not None:
            self.pool.shutdown(wait=True)

    def run_jobs(self, worker: Callable[[Any], Any], jobs: Sequence[Any]) -> Iterable[Any]:
        """Yield results in job order, across the pool when there is one."""
        return self.pool.map(worker, jobs) if self.pool else map(worker, jobs)

    def resolve(self, recipe: dict[str, Any]) -> ResolvedRecipe:
        """Resolve a proposal under the stub grouping and order the incumbent was linked with."""
        incumbent = self.options.incumbent_recipe
        if incumbent and "stub_group_bytes" in incumbent:
            recipe["stub_group_bytes"] = hl.stub_group_bytes(incumbent)
        if incumbent and "stub_order" in incumbent:
            recipe["stub_order"] = incumbent["stub_order"]
        return resolve_recipe_against_reference(self.ref_state, recipe)

    def score_reference(self, resolved: ResolvedRecipe) -> EvaluatedSearchCandidate:
        """Score the probe layout, which untouched workloads of later plans reuse."""
        self.reference = self.score("reference", resolved, self.reference_predictions)
        return self.reference

    def score(
        self,
        candidate_id: str,
        resolved: ResolvedRecipe,
        predictions: dict[str, lm.WorkloadHeadroomPrediction] | None = None,
    ) -> EvaluatedSearchCandidate:
        """Replay every touched workload, filling `predictions` with their primary estimates."""
        predictions = {} if predictions is None else predictions
        is_trial = candidate_id not in ("reference", "incumbent")
        touched = [
            wl for wl in self.corpus.modeled
            if not is_trial or self.touches(resolved, wl.workload_id)
        ]
        compact_replays = self._replay_compact(resolved, touched) if is_trial else {}
        replays = {}
        for wl in touched:
            wid = wl.workload_id
            replays[wid] = (self._pair_with_anchor(wl, *compact_replays[wid][:4]) if wid in compact_replays
                            else self._replay_states(candidate_id, resolved, wl))
            predictions[wid] = lm.predict_workload_headroom(
                replays[wid].deltas,
                calibrated=self.calibrated and wl.calibrated is not False,
                seq_cost_us=self.model.sequential_refill_cost_us,
                nonseq_cost_us=self.model.nonsequential_refill_cost_us,
                untraced_anchor_peak_us=wl.untraced_anchor_peak_us,
            )

        evaluations: dict[str, lm.WorkloadEvaluation] = {}
        refills: dict[str, int] = {}
        conflicts: dict[str, frozenset[int]] = {}
        for wl in self.corpus.modeled:
            wid = wl.workload_id
            if wid in replays:
                evaluations[wid] = self._modeled_evaluation(resolved, wl, replays[wid], predictions[wid])
                refills[wid] = replays[wid].refills
                conflicts[wid] = replays[wid].conflicts
            else:
                evaluations[wid] = replace(
                    self.reference.layout.workload_evaluations[wid], holds_under_alternatives=True,
                )
                refills[wid] = self.baseline.ref_total_refills[wid]
                conflicts[wid] = self.reference.conflicting_sets_by_workload[wid]
        alternates = {wid: result[4] for wid, result in compact_replays.items()}
        self._check_assumptions(candidate_id, resolved, touched, predictions, alternates, evaluations)
        unknown = self._unknown_evaluations(candidate_id, resolved)
        evaluations.update(unknown)

        layout = lm.CandidateLayout(
            candidate_id=candidate_id,
            workload_evaluations=evaluations,
            moved_bytes=resolved.moved_bytes,
            padding_bytes=resolved.padding_bytes,
            locality_cost=int(sum(ev.line_crossings + ev.jump_distance for ev in evaluations.values())),
            canonical_recipe_key=resolved.canonical_key,
            moved_unknown_workloads=tuple(sorted(
                wid for wid, ev in unknown.items() if ev.affected or ev.touches_shared_line
            )),
        )
        return EvaluatedSearchCandidate(
            candidate_id=candidate_id,
            resolved=resolved,
            layout=layout,
            total_refills_by_workload=refills,
            changed_interval_signature=_interval_signature(resolved.recipe),
            conflicting_sets_by_workload=conflicts,
        )

    def touches(self, resolved: ResolvedRecipe, workload_id: str) -> bool:
        """Whether the plan moves a section that the workload executes."""
        return not resolved.changed_selectors.isdisjoint(self.baseline.trace_selectors_by_wl[workload_id])

    def target_refills(self, target_id: str, plans: Sequence[ResolvedRecipe]) -> list[int]:
        """Replay only one workload under each plan."""
        totals = [self.baseline.ref_total_refills[target_id]] * len(plans)
        touched = [i for i, plan in enumerate(plans) if self.touches(plan, target_id)]
        if target_id in self.corpus.compact_traces:
            jobs = [self._compact_job(target_id, plans[i], compute_locality=False) for i in touched]
            dispatch = self.run_jobs if len(jobs) >= 2 else map
            for i, (_, windows, *_) in zip(touched, dispatch(_score_compact_wl_worker, jobs), strict=True):
                totals[i] = sum(refills for _, refills, _, _ in windows)
        else:
            for i in touched:
                totals[i] = sum(st.refills for st in self._replay_trace(self.corpus.by_id[target_id], plans[i]))
        return totals

    def _compact_job(self, workload_id: str, resolved: ResolvedRecipe, *, compute_locality: bool) -> tuple:
        """Build the arguments that `_score_compact_wl_worker` needs for one workload."""
        meta = self.corpus.compact_traces[workload_id]
        states = {w.frame: self.baseline.ref_frame_replays[workload_id, w.frame] for w in meta.windows}
        changed = frozenset(resolved.changed_selectors & set(meta.selectors))
        incoming = _physical_warmup(self.corpus.by_id[workload_id], resolved.placement, self.trace_cache_dir)
        if any(st.warmup_lines != incoming for st in states.values()):
            changed = frozenset(meta.selectors)
            states = {f: replace(st, warmup_lines=incoming) for f, st in states.items()}
        if len(changed) * 2 >= len(meta.selectors):
            # A full replay only needs the policy and initial state. Avoid copying
            # every reference miss through the process queue for every proposal.
            states = {f: replace(st, refill_events_by_set=(), placement=None) for f, st in states.items()}
        return (
            workload_id,
            str(meta.runs_bin_path),
            tuple((w.frame, w.byte_offset, w.n_runs) for w in meta.windows),
            meta.selectors,
            states,
            {sel: resolved.placement[sel] for sel in meta.selectors if sel in resolved.placement},
            changed,
            compute_locality,
            compute_locality and self.model.policy_measured,
            self.options.indexed_replay,
        )

    def _replay_compact(
        self, resolved: ResolvedRecipe, touched: Sequence[SearchWorkload],
    ) -> dict[str, tuple]:
        """Replay the touched compact workloads together, longest first."""
        jobs = [
            self._compact_job(wl.workload_id, resolved, compute_locality=True)
            for wl in touched if wl.workload_id in self.corpus.compact_traces
        ]
        if not jobs:
            return {}
        jobs.sort(key=lambda job: -sum(spec[2] for spec in job[2]))
        return {wid: tuple(result) for wid, *result in self.run_jobs(_score_compact_wl_worker, jobs)}

    def _replay_trace(self, wl: SearchWorkload, resolved: ResolvedRecipe) -> list[lm.TwoWayReplayState]:
        """Replay an in-memory trace, reusing the reference while its incoming lines match."""
        assert wl.trace is not None
        incoming = _physical_warmup(wl, resolved.placement, self.trace_cache_dir)
        states = []
        for win in wl.trace.windows:
            reference = self.baseline.ref_frame_replays[wl.workload_id, win.frame]
            states.append(
                lm.incremental_replay_two_way(
                    reference, win.runs, resolved.placement, changed_selectors=resolved.changed_selectors,
                ) if incoming == reference.warmup_lines else lm.full_replay_two_way(
                    win.runs, resolved.placement, policy=self.policy, warmup_lines=incoming,
                )
            )
        return states

    def _replay_states(
        self, candidate_id: str, resolved: ResolvedRecipe, wl: SearchWorkload,
    ) -> _WorkloadReplay:
        """Replay an in-memory trace, or reuse the baseline of the reference and measured images."""
        wid = wl.workload_id
        baseline = self.baseline
        is_ref = candidate_id == "reference"
        windows = (self.corpus.compact_traces.get(wid) or wl.trace).windows
        if is_ref or wid in self.corpus.compact_traces:
            replays = baseline.ref_frame_replays if is_ref else baseline.anchor_replays
            states = [replays[wid, win.frame] for win in windows]
            locality = (baseline.ref_locality if is_ref else baseline.anchor_locality)[wid]
        else:
            states = self._replay_trace(wl, resolved)
            locality = _trace_locality(wl.trace, resolved.placement)
        return self._pair_with_anchor(
            wl,
            [(win.frame, st.refills, st.sequential_refills, st.nonsequential_refills)
             for win, st in zip(windows, states, strict=True)],
            frozenset().union(*map(_conflicting_sets_from_replay, states)),
            *locality,
        )

    def _pair_with_anchor(
        self,
        wl: SearchWorkload,
        rows: Sequence[tuple[int, int, int, int]],
        conflicts: frozenset[int],
        line_crossings: int,
        jump_distance: int,
    ) -> _WorkloadReplay:
        """Pair each window's (frame, refills, sequential, nonsequential) row with the measured image."""
        windows = (self.corpus.compact_traces.get(wl.workload_id) or wl.trace).windows
        deltas = []
        for window, (frame, _, sequential, nonsequential) in zip(windows, rows, strict=True):
            anchor = self.baseline.anchor_replays[wl.workload_id, frame]
            deltas.append(lm.FrameRefillDelta(
                frame=frame,
                anchor_us=_workload_anchor_for_window(wl, window),
                anchor_seq_refills=anchor.sequential_refills,
                anchor_nonseq_refills=anchor.nonsequential_refills,
                candidate_seq_refills=sequential,
                candidate_nonseq_refills=nonsequential,
            ))
        return _WorkloadReplay(
            tuple(deltas), sum(row[1] for row in rows), conflicts, line_crossings, jump_distance,
        )

    def _modeled_evaluation(
        self,
        resolved: ResolvedRecipe,
        wl: SearchWorkload,
        replay: _WorkloadReplay,
        prediction: lm.WorkloadHeadroomPrediction,
    ) -> lm.WorkloadEvaluation:
        """Describe a replayed workload before the alternative assumptions are checked."""
        dependencies = self.corpus.dependencies
        changed = resolved.changed_selectors
        source = self.corpus.compact_traces.get(wl.workload_id) or wl.trace
        prediction = prediction.targeted_frames()
        used = {s for s, users in dependencies.section_workloads.items() if wl.workload_id in users}
        return lm.WorkloadEvaluation(
            evidence_level="ordered",
            validated=True,
            predicted_peak_u_us=prediction.predicted_peak_u_us,
            anchor_peak_us=prediction.anchor_peak_us,
            allowances_us=wl.allowances_us,
            control_peaks_us=wl.control_peaks_us,
            trace_source=source.trace_source,
            prediction_falsified=False,
            provisional=prediction.provisional,
            affected=bool(changed & dependencies.unowned_selectors) or bool(changed & used),
            touches_shared_line=any(
                neighbor in used
                for sel in changed for neighbor in dependencies.shared_line_neighbors.get(sel, ())
            ),
            holds_under_alternatives=True,
            untraced_frames_unverified=prediction.untraced_frames_unverified,
            line_crossings=replay.line_crossings,
            jump_distance=replay.jump_distance,
            unknowns=source.unknowns,
            window_deltas=replay.deltas,
            frame_predictions_us=prediction.frame_predictions_us,
        )

    def _check_assumptions(
        self,
        candidate_id: str,
        resolved: ResolvedRecipe,
        touched: Sequence[SearchWorkload],
        predictions: Mapping[str, lm.WorkloadHeadroomPrediction],
        alternates: Mapping[str, dict],
        evaluations: dict[str, lm.WorkloadEvaluation],
    ) -> None:
        """Record the peaks under every protected assumption and flag plans that fail one.

        A plan that already exceeds a control allowance is left unchecked.
        """
        objective = self.rules.objective
        is_ref = candidate_id == "reference"
        if not self.corpus.modeled or not (is_ref or all(
            not lm._check_control_allowances(wid, ev, ev.anchor_peak_us, objective)
            for wid, ev in evaluations.items()
        )):
            return
        jobs = [
            (wl, self.corpus.compact_traces.get(wl.workload_id), self.anchor_placement,
             resolved.placement, self.model, predictions[wl.workload_id],
             self._assumption_anchors[wl.workload_id], alternates.get(wl.workload_id, {}),
             self.trace_cache_dir)
            for wl in touched
        ]
        by_workload = dict(self._reference_assumptions)
        for wl, (predicted, cached) in zip(touched, self.run_jobs(_assumption_worker, jobs), strict=True):
            self._assumption_anchors[wl.workload_id] = cached
            by_workload[wl.workload_id] = predicted
        if is_ref:
            self._reference_assumptions = by_workload
        by_assumption = defaultdict(dict)
        for wid, alternatives in by_workload.items():
            for key, value in alternatives.items():
                by_assumption[key][wid] = value
            evaluations[wid] = replace(evaluations[wid], assumption_peaks_us={
                f"{policy}/{state}": prediction.predicted_peak_u_us
                for (policy, state), prediction in alternatives.items()
            })
        if not lm.check_assumption_predictions(by_assumption, self.corpus.by_id, objective=objective).holds:
            for wid, ev in evaluations.items():
                evaluations[wid] = replace(ev, holds_under_alternatives=False)

    def _unknown_evaluations(
        self, candidate_id: str, resolved: ResolvedRecipe,
    ) -> dict[str, lm.WorkloadEvaluation]:
        """Mark the unmodeled workloads whose sections or flash lines the plan disturbs."""
        dependencies = self.corpus.dependencies
        changed = resolved.changed_selectors
        is_ref = candidate_id == "reference"
        changed_lines = _flash_lines(self.ref_state.reference_placement, changed)
        changed_lines |= _flash_lines(resolved.placement, changed)
        evaluations = {}
        for wl in self.corpus.unknown:
            used = {
                s for s, users in dependencies.section_workloads.items()
                if wl.workload_id in users or wl.effect in users
            }
            affected = not is_ref and bool(changed & dependencies.unowned_selectors or changed & used)
            shared = not is_ref and bool(_flash_lines(resolved.placement, used - changed) & changed_lines)
            source = wl.trace or self.corpus.compact_traces.get(wl.workload_id)
            evaluations[wl.workload_id] = lm.WorkloadEvaluation(
                evidence_level="missing", validated=False, affected=affected, touches_shared_line=shared,
            ) if source is None else lm.WorkloadEvaluation(
                evidence_level=source.evidence_level,
                validated=lm.trace_device_validated(source) and bool(source.windows),
                trace_source=source.trace_source,
                prediction_falsified=(wl.workload_id in self.rules.quarantined),
                affected=affected,
                touches_shared_line=shared,
                unknowns=source.unknowns,
            )
        return evaluations

    def exact_layout(self, scored: EvaluatedSearchCandidate) -> lm.CandidateLayout:
        """Attach each window's refills above the optimum of the candidate's own placement."""
        placement = scored.resolved.placement
        keys = {}
        jobs = []
        missing = []
        for wid, wl in self.corpus.by_id.items():
            subset = placement if wl.warmup_runs or wl.warmup_path else {
                sel: placement[sel] for sel in self.baseline.trace_selectors_by_wl[wid] if sel in placement
            }
            keys[wid] = key = wid, tuple(sorted(subset.items()))
            if key not in self._refill_floors:
                jobs.append((wl, self.corpus.compact_traces.get(wid), subset, self.trace_cache_dir))
                missing.append(key)
        self._refill_floors.update(zip(missing, self.run_jobs(_optimal_counts, jobs), strict=True))
        evaluations = dict(scored.layout.workload_evaluations)
        for wid, key in keys.items():
            ev = evaluations[wid]
            counts = self._refill_floors[key]
            if len(counts) != len(ev.window_deltas):
                raise ValueError(f"{wid}: incomplete physical replay")
            evaluations[wid] = replace(ev, window_refill_gaps=tuple(
                max(0, d.candidate_seq_refills + d.candidate_nonseq_refills - counts[d.frame])
                for d in ev.window_deltas
            ))
        return replace(scored.layout, workload_evaluations=evaluations)

    def rank(
        self, candidates: Iterable[EvaluatedSearchCandidate], rules: _RankingRules | None = None,
    ) -> lm.RankingReport:
        """Rank the reference and `candidates`, resolving objective ties by exact refill gaps."""
        rules = rules or self.rules
        pool = [self.reference, *candidates]
        initial = rules.rank([c.layout for c in pool])
        groups = defaultdict(list)
        for row in initial.ranked:
            if row.admissible and not row.held_for_direct_measurement:
                groups[row.objective_pair(rules.objective)].append(row.candidate_id)
        tied = {cid for ids in groups.values() if len(ids) > 1 for cid in ids}
        if not tied:
            return initial
        return rules.rank([self.exact_layout(c) if c.candidate_id in tied else c.layout for c in pool])

    def verify(self, candidates: Iterable[EvaluatedSearchCandidate]) -> int:
        """Check candidates against an independent replay and return the windows covered."""
        windows = 0
        for candidate in candidates:
            jobs = [
                (wl, self.corpus.compact_traces.get(wid), candidate.resolved.placement, self.policy,
                 candidate.layout.workload_evaluations[wid].window_deltas, self.trace_cache_dir)
                for wid, wl in self.corpus.by_id.items()
            ]
            windows += sum(self.run_jobs(_verify_window_counts, jobs))
        return windows


def _flash_lines(placement: lm.Placement, selectors: Iterable[str]) -> set[int]:
    """Return the physical flash lines that the placed `selectors` cover."""
    lines: set[int] = set()
    for sel in selectors:
        if sel in placement and not sel.startswith("itcm:"):
            lines.update(lm.instruction_flash_lines(*placement[sel]))
    return lines


@dataclass(frozen=True)
class _SearchCheckpoint:
    """Saved search progress, readable only by a search with the same `identity`."""

    path: Path | None
    identity: Mapping[str, Any]

    def save(self, **progress: Any) -> None:
        if self.path is not None:
            lc.write_json_atomic(self.path, {"schema": 1, **self.identity, **progress})

    def load(self) -> dict[str, Any] | None:
        """Return the saved progress, or None when it is absent or belongs to another search."""
        if self.path is None or not self.path.is_file():
            return None
        saved = json.loads(self.path.read_text(encoding="utf-8"))
        expected = {"schema": 1, **self.identity}
        return saved if all(saved.get(k) == v for k, v in expected.items()) else None


class _SearchSession:
    """Scored candidates, pending work and budget shared by every search strategy."""

    def __init__(
        self,
        options: _SearchOptions,
        scorer: _CandidateScorer,
        journal: CandidateLog,
        checkpoint: _SearchCheckpoint,
        incumbent: IncumbentCheckResult | None = None,
        *,
        started_at: float,
        progress_stream: Any = None,
    ) -> None:
        self.options = options
        self.scorer = scorer
        self.journal = journal
        self.checkpoint = checkpoint
        self.incumbent = incumbent
        self.started_at = started_at
        self.progress_stream = progress_stream
        self.reference_headroom = 0.0
        self.evaluated: dict[tuple[Any, ...], EvaluatedSearchCandidate] = {}
        self.order: list[str] = []
        self.pending: list[dict[str, Any]] | dict[str, Any] | None = None
        self.budget_hit = False
        ref_state = scorer.ref_state
        self.active_selectors = set(ref_state.key_by_selector).intersection(
            {ref_state.selector_by_key[key] for key in ref_state.gated}.union(
                *scorer.baseline.trace_selectors_by_wl.values()))

    def log(self, msg: str) -> None:
        if self.progress_stream is not None:
            print(msg, file=self.progress_stream, flush=True)

    def elapsed(self) -> float:
        return time.monotonic() - self.started_at

    def expired(self) -> bool:
        """Whether the candidate or wall-clock budget is spent."""
        budgets = self.options.budgets
        return len(self.evaluated) >= budgets.max_candidates or (
            budgets.time_limit_s is not None and self.elapsed() >= budgets.time_limit_s
        )

    def out_of_budget(self) -> bool:
        """Check the budget and record that it stopped the search."""
        if self.expired():
            self.budget_hit = True
            return True
        return False

    def candidate_id(self, seed: int, key: tuple[Any, ...], parent: str, operator: str) -> str:
        """Resume an interrupted replay's proposal or allocate an unused ID."""
        interrupted = self.journal.unfinished_id(parent, operator, key)
        if interrupted is not None:
            return interrupted
        used = {c.candidate_id for c in self.evaluated.values()}.union(self.journal.proposals)
        seq = len(self.evaluated) + 1
        while (cid := f"cand_s{seed}_{seq:03d}") in used:
            seq += 1
        return cid

    def score_reference(self, resolved: ResolvedRecipe) -> EvaluatedSearchCandidate:
        """Journal and score the probe layout that every candidate is compared with."""
        self.journal.propose("reference", None, "reference", resolved.canonical_key)
        reference = self.scorer.score_reference(resolved)
        self.journal.complete("reference", reference)
        ranked = self.scorer.rules.rank([reference.layout]).ranked
        self.reference_headroom = ranked[0].headroom_value if ranked else 0.0
        self.log(
            f"[search] reference scored in {self.elapsed():.1f}s: "
            f"modeled={len(self.scorer.corpus.modeled)} hval={self.reference_headroom:.4f} "
            f"min_h={ranked[0].min_headroom_us if ranked else 0.0:.1f}us "
            f"objective={self.options.objective}"
        )
        return reference

    def replay(
        self,
        cid: str,
        parent: str,
        operator: str,
        resolved: ResolvedRecipe,
        *,
        order_entry: str | None = None,
        predictions: dict[str, lm.WorkloadHeadroomPrediction] | None = None,
        **metrics: Any,
    ) -> EvaluatedSearchCandidate:
        """Journal, score and keep one proposal."""
        self.journal.propose(cid, parent, operator, resolved.canonical_key, **metrics)
        scored = self.scorer.score(cid, resolved, predictions)
        self.journal.complete(cid, scored, predictions=predictions)
        self.keep(scored, order_entry)
        return scored

    def keep(self, scored: EvaluatedSearchCandidate, order_entry: str | None = None) -> None:
        self.evaluated[scored.resolved.canonical_key] = scored
        self.order.append(order_entry or scored.candidate_id)

    def rank_evaluated(self) -> lm.RankingReport:
        return self.scorer.rank(self.evaluated.values())

    def save(self) -> None:
        self.checkpoint.save(
            max_candidates=self.options.budgets.max_candidates,
            search_order=list(self.order),
            pending_colors=self.pending,
            candidates=[_candidate_to_checkpoint(c) for c in self.evaluated.values()],
        )

    def restore(self) -> None:
        """Adopt the checkpoint, or start empty when it is unreadable."""
        try:
            saved = self.checkpoint.load()
            if saved is not None:
                self._adopt(saved)
        except (OSError, ValueError, TypeError, KeyError, AttributeError) as exc:
            self.log(f"[search] ignoring incomplete checkpoint: {exc}")
            self.evaluated.clear()
            self.order.clear()
            self.pending = None

    def _adopt(self, saved: Mapping[str, Any]) -> None:
        """Restore the candidates that still resolve; keep pending work only if all of them do."""
        entries = saved.get("candidates", ())
        for entry in entries:
            if (self.journal.path is not None
                    and self.journal.results.get(entry["candidate_id"], {}).get("event") != "complete"):
                raise ValueError("checkpoint candidate has no complete journal entry")
            try:
                if entry["candidate_id"] == "incumbent":
                    if not self.incumbent or not self.incumbent.resolved:
                        continue
                    resolved = self.incumbent.resolved
                else:
                    resolved = resolve_recipe_against_reference(self.scorer.ref_state, entry["recipe"])
            except (hl.RecipeDrift, hl.LayoutError, KeyError, ValueError):
                continue
            self.evaluated[resolved.canonical_key] = _candidate_from_checkpoint(entry, resolved)
        self.order.extend(str(x) for x in saved.get("search_order", ()))
        if len(self.evaluated) == len(entries):
            self.pending = saved.get("pending_colors")
        if self.evaluated:
            self.log(
                f"[search] resumed {len(self.evaluated)}/{self.options.budgets.max_candidates} "
                f"candidates from {self.checkpoint.path.name}"
            )

    def replay_incumbent(self) -> None:
        """Score a compatible incumbent that differs from the reference."""
        plan = self.incumbent.resolved if self.incumbent and self.incumbent.compatible else None
        if (plan is None or plan.canonical_key == self.scorer.reference.resolved.canonical_key
                or plan.canonical_key in self.evaluated or self.expired()):
            return
        started = time.monotonic()
        self.replay("incumbent", "reference", "incumbent", plan)
        self.save()
        self.log(
            f"[search {len(self.evaluated)}/{self.options.budgets.max_candidates}] incumbent "
            f"dt={time.monotonic() - started:.1f}s"
        )


ScoredPlan = tuple[EvaluatedSearchCandidate, ActiveIntervals]
LocalMove = tuple[ActiveIntervals, ResolvedRecipe]


def _warm_starts(session: _SearchSession) -> list[ScoredPlan]:
    """Pick kept candidates that beat the reference, those with new intervals first.

    With several seeds, the last one always starts from the reference.
    """
    if not session.evaluated:
        return []
    by_id = {c.candidate_id: c for c in session.evaluated.values()}
    starts: list[ScoredPlan] = []
    deferred: list[ScoredPlan] = []
    covered: set[tuple[str, tuple[str, ...]]] = set()
    for row in session.rank_evaluated().ranked:
        if row.candidate_id == "reference":
            break
        if not row.admissible or row.held_for_direct_measurement:
            continue
        candidate = by_id[row.candidate_id]
        if candidate.resolved.recipe.get("departure"):
            continue
        active = _active_intervals_from_recipe(session.scorer.ref_state, candidate.resolved.recipe)
        if not active:
            continue
        if candidate.changed_interval_signature <= covered:
            deferred.append((candidate, active))
        else:
            starts.append((candidate, active))
            covered.update(candidate.changed_interval_signature)
    seeds = len(session.options.seeds)
    return [*starts, *deferred][:1 if seeds == 1 else max(0, seeds - 1)]


@dataclass
class _LocalWalk:
    """One seed's current plan and the workloads that stopped improving."""

    rng: random.Random
    current: EvaluatedSearchCandidate
    active: ActiveIntervals
    saturated: set[str] = field(default_factory=set)
    stagnant: Counter[str] = field(default_factory=Counter)

    def stall(self, target_id: str) -> None:
        """Count a step without progress; the second one in a row saturates the workload."""
        self.stagnant[target_id] += 1
        if self.stagnant[target_id] >= 2:
            self.saturated.add(target_id)

    def move(self, candidate: EvaluatedSearchCandidate, active: ActiveIntervals, target_id: str) -> None:
        self.current = candidate
        self.active = active
        self.stagnant[target_id] = 0


def _accepts_loss(
    rng: random.Random,
    current: lm.RankedCandidate,
    proposed: lm.RankedCandidate,
    objective: str,
    temperature_us: float,
) -> bool:
    """Anneal: accept an admissible plan ranked below the current one with probability exp(-loss/T)."""
    if not proposed.admissible or proposed.held_for_direct_measurement or temperature_us <= 0:
        return False
    if objective == "headroom_value":
        scale_us = max(1_000.0, current.min_headroom_us)
        loss_us = (current.headroom_value - proposed.headroom_value) * scale_us
    else:
        loss_us = current.min_headroom_us - proposed.min_headroom_us
    return loss_us >= 0 and rng.random() < math.exp(-loss_us / temperature_us)


class _LocalSearch:
    """Walks over section intervals, improving the tightest workloads in turn."""

    def __init__(
        self,
        session: _SearchSession,
        eligible: Sequence[str],
        edges: Mapping[tuple[SectionKey, SectionKey], float],
    ) -> None:
        self.session = session
        self.scorer = session.scorer
        self.options = session.options
        self.eligible = eligible
        self.edges = edges

    def run(self, warm_starts: Sequence[ScoredPlan]) -> None:
        """Walk once per seed, taking the warm starts in order before the reference."""
        for index, seed in enumerate(self.options.seeds):
            if self.session.out_of_budget() or not self.eligible:
                break
            candidate, active = self.scorer.reference, {}
            if index < len(warm_starts):
                candidate, active = warm_starts[index]
                self.session.log(
                    f"[search] seed={seed} warm-starting from {candidate.candidate_id} "
                    f"(intervals={len(active)})"
                )
            walk = _LocalWalk(random.Random(seed), candidate, dict(active))
            for step in range(self.options.budgets.max_steps_per_seed):
                if self.session.out_of_budget():
                    break
                targets = self.targets(walk)
                if not targets:
                    break
                self.step(walk, seed, step, targets[step % len(targets)])

    def step(self, walk: _LocalWalk, seed: int, step: int, target_id: str) -> None:
        """Propose, screen and replay moves for one workload, then accept or reject the best."""
        moves = self.propose(walk, target_id, reopen=step % 4 == 3)
        if not moves:
            walk.stall(target_id)
            return
        if len(self.scorer.corpus.modeled) > 3:
            moves = self.screen(walk, seed, step, target_id, moves)
        trials = self.replay(walk, seed, target_id, moves)
        if trials:
            self.advance(walk, target_id, trials)

    def targets(self, walk: _LocalWalk) -> list[str]:
        """Order the unsaturated workloads by headroom, then by recoverable time."""
        evaluations = walk.current.layout.workload_evaluations
        return sorted(
            (wid for wid in self.eligible if wid not in walk.saturated),
            key=lambda wid: (
                lm.QUALIFICATION_LIMIT_US - float(evaluations[wid].predicted_peak_u_us or 0.0),
                -self.scorer.baseline.floors[wid].recoverable_us,
                wid,
            ),
        )

    def focus_keys(
        self, candidate: EvaluatedSearchCandidate, target_id: str, *, reopen: bool,
    ) -> frozenset[SectionKey]:
        """Return the workload's movable sections, narrowed to its conflicting sets unless reopened."""
        ref_state = self.scorer.ref_state
        dependencies = self.scorer.corpus.dependencies
        used = set(self.scorer.baseline.trace_selectors_by_wl.get(target_id, ())) or {
            s for s, users in dependencies.section_workloads.items() if target_id in users
        }
        nearby = used.union(*(dependencies.shared_line_neighbors.get(s, ()) for s in used))
        movable = frozenset(
            key for s in nearby
            if (key := ref_state.key_by_selector.get(s)) is not None
            and (self.options.allow_gated or key not in ref_state.gated)
        )
        conflicts = candidate.conflicting_sets_by_workload.get(target_id, frozenset())
        if reopen or not conflicts:
            return movable
        focused = frozenset(
            key for key in movable
            if any(line % lm.CACHE_SETS in conflicts for line in lm.instruction_flash_lines(
                *candidate.resolved.placement[ref_state.selector_by_key[key]]))
        )
        return focused or movable

    def propose(
        self, walk: _LocalWalk, target_id: str, *, reopen: bool,
    ) -> list[LocalMove]:
        """Resolve distinct neighbor moves, dropping those that no longer fit."""
        ref_state = self.scorer.ref_state
        neighbors = propose_neighbor_moves(
            ref_state,
            walk.active,
            focus_keys=self.focus_keys(walk.current, target_id, reopen=reopen),
            edge_weights=self.edges,
            rng=walk.rng,
            max_proposals=28 if reopen else 16,
            conflicting_sets=walk.current.conflicting_sets_by_workload.get(target_id, frozenset()),
            free_sets=self.scorer.baseline.free_sets_by_wl.get(target_id, frozenset()),
            allow_gated=self.options.allow_gated,
        )
        moves: dict[tuple[Any, ...], LocalMove] = {}
        for active in neighbors:
            recipe = build_recipe_from_intervals(ref_state, active)
            if not recipe["intervals"]:
                continue
            try:
                resolved = self.scorer.resolve(recipe)
            except (hl.RecipeDrift, hl.LayoutError):
                continue
            moves.setdefault(resolved.canonical_key, (active, resolved))
        return list(moves.values())

    def screen(
        self,
        walk: _LocalWalk,
        seed: int,
        step: int,
        target_id: str,
        moves: Sequence[LocalMove],
    ) -> list[LocalMove]:
        """Keep the three new moves that most reduce the target's refills, replaying only that workload."""
        started = time.monotonic()
        upper_cost = self.scorer.upper_cost
        current = walk.current.total_refills_by_workload[target_id]
        fresh = [move for move in moves if move[1].canonical_key not in self.session.evaluated]
        refills = self.scorer.target_refills(target_id, [resolved for _, resolved in fresh])
        threshold = max(4, int(round(25.0 / max(upper_cost, 1e-6)))) if upper_cost > 0 else 1
        improving = sorted(
            ((count, move) for move, count in zip(fresh, refills, strict=True) if current - count >= threshold),
            key=lambda item: item[0],
        )
        label = (f"[screen] s{seed} step={step} target={target_id} "
                 f"{len(improving)}/{len(fresh)} >= {threshold} refills")
        if not improving:
            walk.stall(target_id)
            best_drop = max((current - count for count in refills), default=0)
            self.session.log(f"{label} (best -{best_drop}) in {time.monotonic() - started:.1f}s "
                             f"(stagnant={walk.stagnant[target_id]}/2)")
            return []
        self.session.log(f"{label} (best -{current - improving[0][0]} refills) "
                         f"in {time.monotonic() - started:.1f}s")
        return [move for _, move in improving[:3]]

    def replay(
        self,
        walk: _LocalWalk,
        seed: int,
        target_id: str,
        moves: Sequence[LocalMove],
    ) -> dict[str, ScoredPlan]:
        """Score moves until the budget runs out, reusing candidates already scored."""
        session = self.session
        parent = walk.current.candidate_id
        trials: dict[str, ScoredPlan] = {}
        for active, resolved in moves:
            if session.out_of_budget():
                break
            scored = session.evaluated.get(resolved.canonical_key)
            if scored is None:
                started = time.monotonic()
                cid = session.candidate_id(seed, resolved.canonical_key, parent, "local")
                scored = session.replay(cid, parent, "local", resolved, order_entry=f"{cid}:{target_id}")
                session.save()
                if session.progress_stream is not None:
                    self._log_candidate(scored, target_id, started)
            if scored.candidate_id != parent:
                trials[scored.candidate_id] = (scored, active)
        return trials

    def _log_candidate(self, scored: EvaluatedSearchCandidate, target_id: str, started: float) -> None:
        session = self.session
        modeled = self.scorer.corpus.modeled
        row = next(r for r in self.scorer.rank([scored]).ranked if r.candidate_id == scored.candidate_id)
        touched = sum(self.scorer.touches(scored.resolved, wl.workload_id) for wl in modeled)
        session.log(
            f"[search {len(session.evaluated)}/{self.options.budgets.max_candidates}] "
            f"{scored.candidate_id} target={target_id} touched={touched}/{len(modeled)} "
            f"dt={time.monotonic() - started:.1f}s "
            f"hval={row.headroom_value:.4f} "
            f"({row.headroom_value - session.reference_headroom:+.4f}) "
            f"min_h={row.min_headroom_us:.1f}us adm={row.admissible}"
        )

    def advance(self, walk: _LocalWalk, target_id: str, trials: Mapping[str, ScoredPlan]) -> None:
        """Move to the best trial if it ranks higher or its loss is accepted."""
        current = walk.current
        pool = [] if current is self.scorer.reference else [current]
        ranked = {row.candidate_id: row for row in self.scorer.rank(
            [*pool, *(scored for scored, _ in trials.values())]).ranked}
        order = list(ranked)
        best_id = next(cid for cid in order if cid in trials)
        improves = order.index(best_id) < order.index(current.candidate_id)
        if not improves and not _accepts_loss(
            walk.rng, ranked[current.candidate_id], ranked[best_id],
            self.options.objective, self.options.temperature_us,
        ):
            walk.stall(target_id)
            return
        walk.move(*trials[best_id], target_id)
        above_floor = max(
            0,
            walk.current.total_refills_by_workload[target_id]
            - self.scorer.baseline.floors[target_id].optimal_refills,
        )
        if above_floor * self.scorer.upper_cost < self.options.min_gain_us:
            walk.saturated.add(target_id)


def _repair_aliases(session: _SearchSession) -> None:
    """Use spare global search budget on the actual byte-aligned incumbent."""
    import layout_alias

    scorer = session.scorer
    incumbent = session.incumbent.resolved if session.incumbent else None
    if not incumbent or incumbent.recipe.get("schema") != 2 or not scorer.corpus.compact_traces:
        return
    traces = {
        wid: meta for wid, meta in scorer.corpus.compact_traces.items() if wid in scorer.corpus.by_id
    }
    executed = set().union(*scorer.baseline.trace_selectors_by_wl.values())
    parent = "incumbent" if "incumbent" in session.order else "reference"

    def evaluate(candidate: ResolvedRecipe, **metrics: Any) -> bool:
        """Replay an exchange and continue from it when it is admissible."""
        nonlocal parent
        scored = session.evaluated.get(candidate.canonical_key)
        if scored is None:
            cid = session.candidate_id(
                session.options.random_seed, candidate.canonical_key, parent, "alias-exchange")
            scored = session.replay(cid, parent, "alias-exchange", candidate, predictions={}, **metrics)
            session.log(f"[search] {cid} {metrics['workload']} alias switches "
                        f"{metrics['switches_before']} -> {metrics['switches_after']}")
            session.save()
        ranking = scorer.rules.rank([scorer.reference.layout, scored.layout])
        if not any(row.candidate_id == scored.candidate_id and row.admissible
                   and not row.held_for_direct_measurement for row in ranking.ranked):
            return False
        parent = scored.candidate_id
        return True

    layout_alias.repair(scorer.ref_state, incumbent, traces, scorer.corpus.by_id, executed,
                        session.expired, evaluate, policy=scorer.policy,
                        allow_gated=session.options.allow_gated)


@dataclass(frozen=True)
class _ColoringModel:
    """Conflict graph and measured limits that estimate a ring coloring before replay."""

    windows: Sequence[Any]
    colors: dict[str, int]
    anchors: dict[tuple[str, int], float]
    limits: dict[str, float]
    untraced: dict[str, float]
    parameters: Mapping[str, Any]

    def estimate(self, coloring: Mapping[str, int]) -> dict[str, Any]:
        return layout_polish.estimate(
            self.windows, self.colors, coloring, self.anchors, self.limits, self.untraced,
            **self.parameters,
        )

    def polish(
        self, ref_state: ReferenceState, starts: Sequence[dict[str, int]], **options: Any,
    ) -> list[dict[str, int]]:
        return layout_polish.polish(
            ref_state, self.windows, self.colors, self.anchors, self.limits, self.untraced, starts,
            **self.parameters, **options,
        )


def _build_ring_graph(
    session: _SearchSession,
    traces: Mapping[str, compact.CompactTraceMeta],
    edges: Sequence[tuple[str, str, float]],
    graph_inputs: Mapping[str, Any],
) -> tuple[Sequence[Any], dict[str, int], lm.Placement] | None:
    """Build the conflict windows, a repaired seed coloring and the seed's placement."""
    import layout_pack
    import layout_trg

    options = session.options
    ref_state = session.scorer.ref_state
    started = time.monotonic()
    windows, colors = layout_trg.build_trg(
        ref_state, traces, workers=options.workers,
        max_episodes_per_window=options.max_episodes_per_window, **graph_inputs,
    )
    unmodeled = sum(w.unmodeled_reuses for w in windows)
    session.journal.event("graph", duration_s=time.monotonic() - started,
                          active=len(colors), unmodeled_reuses=unmodeled)
    session.active_selectors = set(colors)
    if not colors:
        return None
    session.log(f"[search] TRG windows={len(windows)} active={len(colors)} unmodeled_reuses={unmodeled}")
    colors = layout_polish.repair_seed(ref_state, colors, options.random_seed)
    try:
        recipe = layout_pack.pack_colored_zones(
            ref_state, colors, max_added_padding_bytes=2_031_616, edges=edges,
        )
        return windows, colors, resolve_recipe_against_reference(ref_state, recipe).placement
    except (hl.LayoutError, hl.RecipeDrift) as exc:
        session.log(f"[search] cannot place aligned seed: {exc}")
        return None


def _coloring_model(
    scorer: _CandidateScorer,
    traces: Mapping[str, compact.CompactTraceMeta],
    windows: Sequence[Any],
    colors: dict[str, int],
    seed_placement: lm.Placement,
) -> _ColoringModel:
    """Predict every window under the seed and set each workload's peak limit."""
    model = scorer.model
    by_id = scorer.corpus.by_id
    objective = scorer.rules.objective
    anchors = {}
    limits = {}
    untraced = {}
    jobs = [(meta, by_id[wid], scorer.policy, seed_placement, seed_placement, scorer.trace_cache_dir)
            for wid, meta in traces.items()]
    for (wid, meta), states in zip(traces.items(), scorer.run_jobs(_baseline_worker, jobs), strict=True):
        wl = by_id[wid]
        for win, ((state, _, _), _) in zip(meta.windows, states, strict=True):
            measured = scorer.baseline.anchor_replays[wid, win.frame]
            delta = lm.FrameRefillDelta(
                win.frame, _workload_anchor_for_window(wl, win),
                measured.sequential_refills, measured.nonsequential_refills,
                state.sequential_refills, state.nonsequential_refills,
            )
            anchors[wid, win.frame] = lm.predict_workload_headroom(
                [delta], calibrated=scorer.calibrated and wl.calibrated is not False,
                seq_cost_us=model.sequential_refill_cost_us,
                nonseq_cost_us=model.nonsequential_refill_cost_us,
            ).predicted_peak_u_us
        peak = scorer.reference.layout.workload_evaluations[wid].anchor_peak_us
        assert peak is not None
        limits[wid] = _peak_limit(wl, peak, objective)
        untraced[wid] = wl.untraced_anchor_peak_us or 0.0
    target_frames = {
        (wid, traces[wid].windows[i].frame)
        for wid, prediction in scorer.reference_predictions.items() for i in prediction.target_indices
    }
    return _ColoringModel(windows, colors, anchors, limits, untraced, dict(
        cost=model.nonsequential_refill_cost_us[0], calibrated=scorer.calibrated,
        objective=objective, target_frames=target_frames,
    ))


class _RingReplay:
    """Packs ring colorings and replays them exactly, pacing replays against the deadline."""

    def __init__(
        self,
        session: _SearchSession,
        coloring: _ColoringModel,
        traces: Mapping[str, compact.CompactTraceMeta],
        edges: Sequence[tuple[str, str, float]],
        *,
        replay_s: float = 0.0,
    ) -> None:
        self.session = session
        self.scorer = session.scorer
        self.options = session.options
        self.coloring = coloring
        self.traces = traces
        self.edges = edges
        self.replay_s = replay_s
        self.active = sorted(coloring.colors)
        self._active_digest = lc.digest(self.active)
        self._frames = {wid: [w.frame for w in meta.windows] for wid, meta in traces.items()}

    def pack(self, coloring: Mapping[str, int]) -> ResolvedRecipe:
        import layout_pack

        return self.scorer.resolve(layout_pack.pack_colored_zones(
            self.scorer.ref_state, coloring,
            max_added_padding_bytes=self.options.max_added_padding_bytes,
            flash_bytes=self.options.flash_bytes, edges=self.edges,
        ))

    def expired(self, carried_s: float = 0.0) -> bool:
        """Whether the time left only covers a final replay of the shortlist at the measured rate.

        `carried_s` is the time that earlier interrupted runs already spent.
        """
        limit = self.options.budgets.time_limit_s
        return self.session.expired() or (
            limit is not None and carried_s + time.monotonic() - self.session.started_at
            + (1 + self.options.shortlist_size) * self.replay_s >= limit
        )

    def replay(
        self, item: Mapping[str, Any], batch: int, attempt: int, revision: int,
    ) -> dict[str, Any] | None:
        """Log raw and corrected estimates, then replay a coloring that packs into a new recipe."""
        session = self.session
        journal = session.journal
        coloring, parent, operator = item["colors"], item["parent"], item["operator"]
        raw = self.coloring.estimate(coloring)
        details = dict(estimated=item.get("estimate", raw), raw_estimated=raw, start_id=item["start"],
                       trajectory=item["start"], sampling=item["sampling"],
                       random_draw=item["sampling"] == "random", batch=batch,
                       surrogate_revision=revision, origin=item.get("origin", operator),
                       active_colors=[coloring[name] for name in self.active],
                       active_keys_digest=self._active_digest)
        started = time.monotonic()
        try:
            candidate = self.pack(coloring)
        except (hl.LayoutError, hl.RecipeDrift) as exc:
            cid = journal.proposal_id(coloring, parent, operator, attempt)
            journal.propose(cid, parent, operator, None, **details)
            journal.reject(cid, "packing", error=str(exc), packing_s=time.monotonic() - started)
            session.log(f"[search] rejected packing: {exc}")
            return None
        details["packing_s"] = time.monotonic() - started
        if candidate.canonical_key in session.evaluated:
            cid = journal.proposal_id(coloring, parent, operator, attempt)
            journal.propose(cid, parent, operator, candidate.canonical_key, **details)
            journal.reject(cid, "duplicate")
            return None
        cid = session.candidate_id(self.options.random_seed, candidate.canonical_key, parent, operator)
        journal.propose(cid, parent, operator, candidate.canonical_key, **details)
        predictions = {}
        started = time.monotonic()
        scored = self.scorer.score(cid, candidate, predictions)
        duration = time.monotonic() - started
        self.replay_s = 0.75 * self.replay_s + 0.25 * duration if self.replay_s else duration
        session.keep(scored)
        for wid in self.traces.keys() - predictions.keys():
            predictions[wid] = self.scorer.reference_predictions[wid]
        journal.complete(cid, scored, predictions=predictions, windows=self._frames,
                         limits=self.coloring.limits)
        session.log(f"[search] {cid} padding={candidate.padding_bytes} elapsed={session.elapsed():.1f}s")
        observed = {
            wid: {str(frame): value for frame, value in
                  zip(self._frames[wid], prediction.frame_predictions_us, strict=True)}
            for wid, prediction in predictions.items()
        }
        return dict(**item, observed=observed, raw=raw["windows"], id=cid)

    def corrected(
        self,
        repairs: Sequence[Sequence[Any]],
        anchor: Mapping[str, Any] | None,
        sampled: dict[tuple[str, int], Any],
    ) -> _ColoringModel:
        """Re-anchor the estimates on an exact replay, resampling the reuse tail of `repairs`.

        `sampled` keeps resampled windows between calls.
        """
        import layout_trg

        if not anchor:
            return self.coloring
        windows = []
        for window in self.coloring.windows:
            wid, frame = key = window.workload_id, window.frame
            if window.unmodeled_reuses and [wid, frame] in repairs:
                if key not in sampled:
                    meta = self.traces[wid]
                    sampled[key] = layout_trg.repair_window(
                        self.scorer.ref_state, meta, next(w for w in meta.windows if w.frame == frame),
                        self.options.max_episodes_per_window)
                window = sampled[key]
            windows.append(window)
        anchors = {(wid, frame): anchor["windows"].get(wid, {}).get(str(frame), value)
                   for (wid, frame), value in self.coloring.anchors.items()}
        return replace(self.coloring, windows=windows, colors=anchor["colors"], anchors=anchors)


def _replay_finalists(ring: _RingReplay, starts: Sequence[dict[str, int]]) -> None:
    """Polish the starting colorings and replay them in order, refining once on exact feedback."""
    session = ring.session
    options = session.options
    ref_state = session.scorer.ref_state
    polish_options = dict(random_seed=options.random_seed, telemetry=session.journal)
    if session.pending is None:
        finalists = starts
        if options.variant not in ("seed", "global"):
            session.log(f"[search] polishing {len(starts)} coloring(s)")
            finalists = ring.coloring.polish(ref_state, starts, **polish_options)
        session.pending = [
            dict(colors=c, start=0, parent="reference", operator=options.variant, sampling="leader",
                 refined=False)
            for c in finalists
        ]
        session.save()
    while session.pending:
        if ring.expired():
            session.budget_hit = True
            break
        item = session.pending.pop(0)
        observation = ring.replay(item, 1, len(session.pending), int(item["refined"]))
        session.save()
        if (not observation or options.variant != "legacy" or item["refined"]
                or not session.pending or session.expired()):
            continue
        observed = observation["observed"]
        if observed.keys() != ring.traces.keys():
            continue
        for remaining in session.pending:
            remaining["refined"] = True
        repairs = [[wid, int(frame)] for wid, values in observed.items()
                   for frame, value in values.items() if value > ring.coloring.limits[wid]]
        if not repairs:
            session.save()
            continue
        model = ring.corrected(repairs, dict(windows=observed, colors=observation["colors"]), {})
        session.log(f"[search] refining {len(repairs)} windows above control limits")
        repaired = [
            dict(colors=c, start=0, parent=observation["id"], operator="repair",
                 estimate=model.estimate(c), sampling="leader", refined=True)
            for c in model.polish(ref_state, [model.colors], moves=12000, **polish_options)
        ]
        session.pending = (repaired + session.pending)[:len(session.pending)]
        session.save()


class _PopulationSearch:
    """Improves several ring trajectories from the exact replays of their proposals."""

    def __init__(self, ring: _RingReplay, starts: Sequence[dict[str, int]]) -> None:
        """Resume the pending trajectories, or found them on the elites, incumbent and `starts`."""
        self.ring = ring
        self.session = ring.session
        self.scorer = ring.scorer
        self.options = ring.options
        if self.session.pending is None:
            self.session.pending = self._found(starts)
        self.state = self.session.pending
        self.carried_s = self.state["elapsed_s"]

    def _found(self, starts: Sequence[dict[str, int]]) -> dict[str, Any]:
        """Create the population state from distinct feasible starts."""
        ref_state = self.scorer.ref_state
        journal = self.session.journal
        colors = self.ring.coloring.colors
        sources = []
        for document in self.options.elite_recipes:
            try:
                checked = check_incumbent_recipe(ref_state, document)
                if checked.resolved is None:
                    journal.event("elite_rejected", reason=checked.reason)
                    continue
                sources.append(("elite", self.placement_colors(checked.resolved.placement)))
            except (hl.LayoutError, hl.RecipeDrift, KeyError, ValueError) as exc:
                journal.event("elite_rejected", reason=str(exc))
        sources.append(("incumbent", self.placement_colors(self.scorer.anchor_placement)))
        sources.extend(("cpsat", c) for c in starts if c != colors)
        trajectories = layout_population.starts(
            ref_state, colors, sources, self.options.random_seed,
            prioritize_solver=self.options.variant == "population-global-exact",
        )
        archive = layout_population.result_values(self.session.rank_evaluated(), self.options.objective)
        return layout_population.make_state(trajectories, self.options.random_seed, archive)

    def placement_colors(self, placement: lm.Placement) -> dict[str, int]:
        """Round placed offsets down to a legal ring alignment."""
        ref_state = self.scorer.ref_state
        colors = {}
        for name in self.ring.active:
            stride = max(hl.CACHE_LINE_BYTES, ref_state.alignments[ref_state.key_by_selector[name]])
            colors[name] = ((placement[name][0] // stride * stride) // hl.CACHE_LINE_BYTES
                            % hl.CACHE_SETS)
        return colors

    def save(self) -> None:
        """Persist trajectory state with exactly the candidates that produced it."""
        state = self.state
        budgets = self.options.budgets
        state["elapsed_s"] = self.carried_s + time.monotonic() - self.session.started_at
        state["replay_s"] = self.ring.replay_s
        state["remaining_candidates"] = budgets.max_candidates - len(self.session.evaluated)
        state["remaining_s"] = (None if budgets.time_limit_s is None
                                else max(0.0, budgets.time_limit_s - state["elapsed_s"]))
        self.session.save()

    def out_of_budget(self) -> bool:
        """Check the budget, recording and saving where it stopped the search."""
        if self.ring.expired(self.carried_s):
            self.session.budget_hit = True
            self.save()
            return True
        return False

    def run(self) -> None:
        """Improve until the budget runs out or two consecutive batches gain nothing."""
        finished = (self.replay_starts() and self.improve_exactly()
                    if self.options.variant in ("population-exact", "population-global-exact")
                    else self.evolve())
        if finished:
            self.state["finished"] = True
            self.save()

    def replay_starts(self) -> bool:
        """Replay the elites, or the incumbent and seed, after any CP-SAT solutions.

        Returns False when the budget ran out.
        """
        state = self.state
        trajectories = state["trajectories"]
        initial = ([t for t in trajectories if t["origin"] == "elite"]
                   or [t for t in trajectories if t["origin"] in ("incumbent", "seed")])
        if self.options.variant == "population-global-exact":
            solved = [t for t in trajectories if t["origin"] == "cpsat"]
            self.session.log(f"[search] exact starts: {len(solved)} distinct CP-SAT, "
                             f"{len(initial)} comparison")
            initial = solved + initial
        while state["attempt"] < len(initial):
            if self.out_of_budget():
                return False
            i = state["attempt"]
            source = initial[i]
            self.ring.replay(dict(colors=source["colors"], operator="exact-start", origin=source["origin"],
                                  parent="reference", start=i, sampling="leader"), 0, i, 0)
            state["attempt"] += 1
            self.save()
        return True

    def improve_exactly(self) -> bool:
        """Alternate private and shared exact neighbors of the best line-aligned ring plan.

        Returns False when the budget ran out.
        """
        state = self.state
        while state["batch"] < self.options.budgets.max_steps_per_seed and state["stale"] < 2:
            if self.out_of_budget():
                return False
            parent = self._best_aligned()
            if parent is None:
                break
            proposal = self._exact_neighbor(parent)
            if self.out_of_budget():
                return False
            observation = None
            if proposal:
                state["attempt"] += 1
                observation = self.ring.replay(
                    dict(**proposal, parent=parent.candidate_id, start=0, sampling="leader"),
                    state["batch"] + 1, state["attempt"], 0)
            state["batch"] += 1
            state["stale"] = 0 if observation else state["stale"] + 1
            self.save()
        return True

    def _best_aligned(self) -> EvaluatedSearchCandidate | None:
        """Return the top-ranked ring plan whose active sections all start on a cache line."""
        aligned = {
            c.candidate_id: c for c in self.session.evaluated.values()
            if c.resolved.recipe.get("schema") == 2
            and all(c.resolved.placement[n][0] % hl.CACHE_LINE_BYTES == 0 for n in self.ring.active)
        }
        return next((aligned[row.candidate_id] for row in self.session.rank_evaluated().ranked
                     if row.candidate_id in aligned), None)

    def _exact_neighbor(self, parent: EvaluatedSearchCandidate) -> dict[str, Any] | None:
        """Propose one private or shared recoloring of `parent`, alternating by batch."""
        import layout_neighborhood

        scorer = self.scorer
        batch = self.state["batch"]
        shared = bool(batch % 2)
        placement = parent.resolved.placement
        self.session.log(
            f"[search] exact {'shared' if shared else 'private'} neighbors of {parent.candidate_id}")
        return next(layout_neighborhood.propose(
            scorer.ref_state, self.placement_colors(placement), placement, self.ring.traces,
            scorer.corpus.by_id, scorer.baseline.anchor_replays, self.ring.coloring.limits, scorer.model,
            objective=self.options.objective, policy=scorer.policy, workers=self.options.workers,
            random_seed=self.options.random_seed + batch // 2,
            expired=lambda: self.ring.expired(self.carried_s), rounds=0 if shared else 4,
            shared_step=shared, telemetry=self.session.journal, trace_cache_dir=scorer.trace_cache_dir,
        ), None)

    def evolve(self) -> bool:
        """Propose batches from corrected estimates and credit the operators by exact gain.

        Returns False when the budget ran out.
        """
        state = self.state
        journal = self.session.journal
        sampled = {}
        while state["stale"] < 2 and state["trajectories"]:
            if self.out_of_budget():
                return False
            if not state["pending"] and not state["observations"]:
                model = self.ring.corrected(state["repairs"], state["anchor"], sampled)
                layout_population.propose(
                    state, self.scorer.ref_state, model.windows, model.colors, model.anchors,
                    model.limits, model.untraced, model.parameters, journal)
                self.save()
            while state["pending"] and len(state["observations"]) < 8:
                if self.out_of_budget():
                    return False
                self._replay_pending()
                self.save()
            layout_population.update(
                state, self.session.rank_evaluated(), self.options.objective, journal)
            self.save()
        return True

    def _replay_pending(self) -> None:
        """Replay the next proposal, charging its cost to its operator when it is unusable."""
        state = self.state
        item = state["pending"].pop(0)
        state["attempt"] += 1
        item["origin"] = state["trajectories"][item["start"]]["origin"]
        started = time.monotonic()
        observation = self.ring.replay(item, state["batch"], state["attempt"], state["revision"])
        duration = time.monotonic() - started + item["duration_s"]
        if observation:
            observation["duration_s"] = duration
            state["observations"].append(observation)
        else:
            stats = state["operators"][item["operator"]]
            stats["reward"] *= 0.75
            stats["failed_s"] = stats.get("failed_s", 0) + duration
            layout_population.reserve_alternative(state, item)


def _search_ring_colorings(
    session: _SearchSession,
    eligible: Sequence[str],
    edges: Mapping[tuple[SectionKey, SectionKey], float],
    graph_inputs: Mapping[str, Any],
    temp: Path,
) -> None:
    """Generate, pack and exactly replay ring colorings on the measured timing anchor."""
    import layout_cpsat

    options = session.options
    scorer = session.scorer
    label = scorer.ref_state.selector_by_key
    labelled_edges = [(label[a], label[b], weight) for (a, b), weight in edges.items()]
    if session.pending is not None:
        session.log("[search] resuming exact replay")
        if not session.pending or (options.is_population and session.pending.get("finished")):
            return
    traces = {
        wl.workload_id: scorer.corpus.compact_traces.get(wl.workload_id) or _compact_raw(wl, temp)
        for wl in scorer.corpus.modeled
    }
    graph = _build_ring_graph(session, traces, labelled_edges, graph_inputs)
    if graph is None:
        return
    coloring = _coloring_model(scorer, traces, *graph)
    solver_time_s = options.cpsat_time_limit_s
    if options.budgets.time_limit_s is not None:
        solver_time_s = min(solver_time_s, max(0.0, options.budgets.time_limit_s - session.elapsed()))
    starts = [coloring.colors]
    if session.pending is None and options.uses_cpsat and not session.expired():
        starts = layout_cpsat.solve(
            scorer.ref_state, coloring.windows, coloring.colors, coloring.anchors, coloring.limits,
            coloring.untraced, set(eligible), workers=options.workers, time_limit_s=solver_time_s,
            lns=options.variant not in ("global", "global-lahc"),
            diversify=options.variant == "population-global-exact",
            random_seed=options.random_seed, telemetry=session.journal, **coloring.parameters,
        )
    if session.out_of_budget():
        return
    if options.is_population:
        replay_s = session.pending.get("replay_s", 0.0) if session.pending else 0.0
        ring = _RingReplay(session, coloring, traces, labelled_edges, replay_s=replay_s)
        _PopulationSearch(ring, starts).run()
    else:
        _replay_finalists(_RingReplay(session, coloring, traces, labelled_edges), starts)


def _explore(
    session: _SearchSession,
    eligible: Sequence[str],
    edges: Mapping[tuple[SectionKey, SectionKey], float],
    warm_starts: Sequence[ScoredPlan],
    graph_inputs: Mapping[str, Any],
) -> None:
    """Run the selected solver, trying local moves when legacy CP-SAT replays no ring plan."""
    options = session.options
    use_local = options.solver == "local"
    legacy_cpsat = options.solver == "cpsat" and options.variant == "legacy"
    if not use_local and eligible and not session.expired():
        with tempfile.TemporaryDirectory() as temp:
            _search_ring_colorings(session, eligible, edges, graph_inputs, Path(temp))
    if (legacy_cpsat and eligible and not session.expired() and not any(
            c.resolved.recipe.get("schema") == 2 and c.candidate_id != "incumbent"
            for c in session.evaluated.values())):
        session.log("[search] no global candidate reached replay, trying local interval moves")
        use_local = True
    if legacy_cpsat and not session.expired():
        _repair_aliases(session)
    if use_local:
        _LocalSearch(session, eligible, edges).run(warm_starts)


@dataclass(frozen=True)
class _VerifiedShortlist:
    """Final ranking with an independently replayed shortlist."""

    ranking: lm.RankingReport
    candidates: tuple[EvaluatedSearchCandidate, ...]
    held: tuple[EvaluatedSearchCandidate, ...]
    frontier: dict[str, Any]
    verified_windows: int


def _verify_shortlist(session: _SearchSession) -> _VerifiedShortlist:
    """Shortlist admissible candidates above the reference and incumbent and replay them independently."""
    scorer = session.scorer
    rules = scorer.rules
    unconstrained = scorer.rank(session.evaluated.values(), replace(rules, minimum_margin_us=None))
    frontier = layout_frontier.frontier_report(unconstrained, minimum_margin_us=rules.minimum_margin_us)
    ranking = unconstrained if rules.minimum_margin_us is None else session.rank_evaluated()
    by_id = {c.candidate_id: c for c in session.evaluated.values()}
    baselines = [scorer.reference, *(c for cid, c in by_id.items() if cid == "incumbent")]
    first_baseline = min(
        i for i, row in enumerate(ranking.ranked) if row.candidate_id in ("reference", "incumbent")
    )
    beating = [
        by_id[row.candidate_id] for row in ranking.ranked[:first_baseline]
        if row.admissible and not row.held_for_direct_measurement
    ]
    held = tuple(
        by_id[row.candidate_id] for row in ranking.ranked
        if row.candidate_id != "reference" and row.held_for_direct_measurement
    )
    shortlist = _select_shortlist(beating, session.options.shortlist_size, session.active_selectors)

    verified_windows = scorer.verify(shortlist)
    session.journal.event("independent_replay", layouts=len(shortlist), windows=verified_windows)
    opportunities = {}
    for candidate in [*baselines, *shortlist]:
        exact = scorer.exact_layout(candidate)
        opportunities[candidate.candidate_id] = {
            wid: layout_frontier.opportunity(
                exact.workload_evaluations[wid], wl.untraced_anchor_peak_us, scorer.model
            ) for wid, wl in scorer.corpus.by_id.items()
        }
    frontier["opportunities"] = opportunities
    frontier["required_assumptions"] = list(rules.required_assumptions)
    frontier["residual_weights"] = {
        wid: lm.residual_weight(scorer.reference.layout.workload_evaluations[wid].anchor_peak_us)
        for wid in scorer.corpus.by_id
    }
    return _VerifiedShortlist(ranking, tuple(shortlist), held, frontier, verified_windows)


def _insufficient_evidence_result(
    session: _SearchSession, record_trial: Callable[..., lr.TrialRecord],
) -> SearchResult:
    """Keep the incumbent when no workload has an ordered trace to score."""
    scorer = session.scorer
    ranking = lm.rank_candidates(
        [scorer.reference.layout], quarantined_workloads=scorer.rules.quarantined,
        objective=scorer.rules.objective,
    )
    trial = record_trial(
        ranking,
        proposed_intervals=(),
        search_order=(),
        solver_status="insufficient_evidence",
        static_checks={"reference_valid": True, "checked_candidates": 0},
        workload_scores={},
        workload_floors={},
        decision="retain_incumbent",
    )
    return SearchResult(
        status="insufficient_evidence",
        decision="retain_incumbent",
        reference_candidate=scorer.reference,
        evaluated_candidates=(),
        ranking=ranking,
        shortlist=(),
        held_candidates=(),
        workload_floors=scorer.baseline.floors,
        skipped_below_floor_workloads=(),
        wider_moves_candidates=(),
        incumbent_check=session.incumbent,
        trial_record=trial,
    )


def _search_result(
    session: _SearchSession,
    verified: _VerifiedShortlist,
    skipped: tuple[str, ...],
    record_trial: Callable[..., lr.TrialRecord],
    cache: lc.StageCache | None,
) -> SearchResult:
    """Decide the outcome and record the trial."""
    options = session.options
    scorer = session.scorer
    floors = scorer.baseline.floors
    evaluated = tuple(session.evaluated.values())
    by_id = {c.candidate_id: c for c in evaluated}
    schema1_pool = [scorer.reference, *(
        by_id[row.candidate_id] for row in verified.ranking.ranked
        if row.candidate_id != "reference" and row.admissible
        and by_id[row.candidate_id].resolved.recipe.get("schema", 1) == 1
    )]
    wider_moves = _wider_move_diagnostics(
        schema1_pool, scorer.corpus.modeled, floors, scorer.upper_cost, options.min_gain_us
    )
    exhausted_without_trial = not any(cid != "incumbent" for cid in by_id) and (
        session.budget_hit or session.expired() or options.budgets.max_steps_per_seed == 0
    )
    status, decision = _search_outcome(exhausted_without_trial, verified.candidates, verified.held)
    session.journal.event("shortlist", proposal_ids=[c.candidate_id for c in verified.candidates])
    trial = _shortlist_trial(
        record_trial, verified.ranking, verified.candidates, floors,
        search_order=tuple(session.order),
        solver_status=status,
        static_checks={
            "frontier": verified.frontier,
            "checked_candidates": len(evaluated),
            "search_variant": options.variant,
            "cp_sat_enabled": options.uses_cpsat,
            "indexed_replay": options.indexed_replay,
            "verified_windows": verified.verified_windows,
            "minimum_margin_us": options.minimum_margin_us,
            "native_backend": layout_native.build_digest(),
            "trg_hits": cache.hits.get("trg", 0) if cache else 0,
            "trg_misses": cache.misses.get("trg", 0) if cache else 0,
            "shortlisted_candidates": len(verified.candidates),
            "held_candidates": len(verified.held),
            "skipped_below_floor": list(skipped),
            "wider_moves_workloads": [item.workload_id for item in wider_moves],
        },
        decision=decision,
    )
    return SearchResult(
        status=status,
        decision=decision,
        reference_candidate=scorer.reference,
        evaluated_candidates=evaluated,
        ranking=verified.ranking,
        shortlist=verified.candidates,
        held_candidates=verified.held,
        workload_floors=floors,
        skipped_below_floor_workloads=skipped,
        wider_moves_candidates=wider_moves,
        incumbent_check=session.incumbent,
        trial_record=trial,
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
    options = _SearchOptions(
        model=model, objective=objective, min_gain_us=min_gain_us, minimum_margin_us=minimum_margin_us,
        shortlist_size=shortlist_size, temperature_us=temperature_us, seeds=seeds, budgets=budgets,
        solver=solver, variant=search_variant, incumbent_recipe=incumbent_recipe,
        elite_recipes=elite_recipes, allow_gated=allow_gated, workers=workers,
        indexed_replay=indexed_replay, max_added_padding_bytes=max_added_padding_bytes,
        flash_bytes=flash_bytes, cpsat_time_limit_s=cpsat_time_limit_s,
        max_episodes_per_window=max_episodes_per_window,
    ).validated()
    started_at = time.monotonic()

    quarantined = {str(w) for w in quarantined_workloads}
    quarantined.update((model.calibration_report or {}).get("quarantined_workloads", ()))
    compact_traces = _compact_workload_traces(workloads, trace_cache_dir)
    dependencies = build_dependencies(
        ref_state, workloads=workloads, manifest=manifest, compact_meta_by_id=compact_traces,
    )
    incumbent = check_incumbent_recipe(ref_state, incumbent_recipe) if incumbent_recipe is not None else None
    ref_state, incumbent, anchor_placement = _measured_anchor(
        ref_state, incumbent, incumbent_placement, manifest)
    modeled, unknown = _split_by_evidence(workloads, compact_traces, quarantined)
    corpus = _SearchCorpus(modeled, unknown, compact_traces, dependencies)
    rules = _RankingRules(objective, quarantined, options.minimum_margin_us, _required_assumptions(model))
    ref_resolved = resolve_recipe_against_reference(ref_state, {"schema": 1, "inputs": {}, "intervals": []})
    scorer = _CandidateScorer(
        ref_state, corpus, options, rules, anchor_placement,
        precomputed_floors=precomputed_floors, trace_cache_dir=trace_cache_dir,
    )

    search_key = lc.digest({
        **options.identity(), "workloads": workloads, "quarantine": quarantined,
        "anchor": anchor_placement, "floors": precomputed_floors,
        "traces": {wid: meta.runs_bin_path.name for wid, meta in compact_traces.items()},
        "warmup_digests": {w.workload_id: lc.file_digest(w.warmup_path) for w in workloads if w.warmup_path},
        "manifest": manifest_sha256, "hex": hex_sha256,
        "journal": str(candidate_log_path), "coverage_revision": coverage_revision,
    })
    checkpoint = _SearchCheckpoint(checkpoint_path, {
        "parent_layout_sha256": ref_state.parent_layout_sha256, "objective": objective,
        "model_policy": model.active_policy, "search_key": search_key,
    })
    bypassed = cache is not None and not cache.bypass.isdisjoint({"trg", "search"})
    journal = CandidateLog(
        candidate_log_path, search_key, options.random_seed, coverage_revision,
        rebuild=bypassed or checkpoint_path is None or not checkpoint_path.is_file(),
        objective=objective, started_at=started_at, quarantined_workloads=quarantined,
        minimum_margin_us=options.minimum_margin_us, required_assumptions=rules.required_assumptions,
    )
    resumable = not bypassed and (candidate_log_path is None or "reference" in journal.results)
    session = _SearchSession(
        options, scorer, journal, checkpoint, incumbent,
        started_at=started_at, progress_stream=progress_stream,
    )
    session.score_reference(ref_resolved)
    record_trial = partial(
        _trial_record, started_at=started_at, budgets=budgets,
        max_added_padding_bytes=max_added_padding_bytes,
        max_episodes_per_window=max_episodes_per_window, cpsat_time_limit_s=cpsat_time_limit_s,
        candidate_log=str(candidate_log_path) if candidate_log_path else None,
        coverage_revision=coverage_revision, policy_version=policy_version, model=model,
        seeds=tuple(seeds), parent_layout_sha256=ref_state.parent_layout_sha256,
        solver_version=options.version, evidence_refs=tuple(evidence_refs),
    )
    if not modeled:
        scorer.close()
        return _insufficient_evidence_result(session, record_trial)

    edges = dict(_extract_trace_edges(ref_state, modeled, compact_meta_by_id=compact_traces))
    for pair, weight in (edge_weights or {}).items():
        edges[pair] = edges.get(pair, 0.0) + float(weight)
    skipped = {wid for wid, fl in scorer.baseline.floors.items() if fl.skip_below_min_gain(min_gain_us)}
    eligible = [wl.workload_id for wl in modeled if wl.workload_id not in skipped]
    if resumable:
        session.restore()
    session.replay_incumbent()
    warm_starts = _warm_starts(session)
    try:
        _explore(session, eligible, edges, warm_starts, dict(
            cache=cache, hex_sha256=hex_sha256, manifest_sha256=manifest_sha256))
        verified = _verify_shortlist(session)
    finally:
        scorer.close()
    return _search_result(session, verified, tuple(sorted(skipped)), record_trial, cache)


def _physical_warmup(
    wl: SearchWorkload, placement: lm.Placement, trace_cache_dir: Path | None = None,
) -> tuple[int, ...]:
    """Resolve predecessor instructions in the same image as the live trace."""
    if wl.warmup_path is not None:
        cache = trace_cache_dir or wl.warmup_path.parent / ".compact_traces"
        meta = compact.ensure_compact_trace(wl.warmup_path, cache)
        windows = [w for w in meta.windows if w.frame == wl.warmup_frame]
        if (len(windows) != 1 or not lm.trace_device_validated(meta)
                or meta.unknowns or wl.warmup_runs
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
