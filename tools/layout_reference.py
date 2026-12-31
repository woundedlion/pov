# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Reference layout state and recipe resolution against it."""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Iterable, Mapping, Sequence
import copy
from dataclasses import dataclass, replace
from functools import cached_property
import re
from typing import Any

import hot_layout as hl
import layout_cache as lc
from layout_intervals import SectionKey, ZONE_RANK, ZoneEntry, empty_recipe
import layout_model as lm
from layout_records import VENEER_PREFIX, check_keys, is_itcm, json_digest
from teensy_memory import region_for_address

SCHEMA2_SOLVER_VERSION = "trg-cpsat-2.0"
# Hot code start for zone specs that give none.
DEFAULT_HOT_START = 0x60010000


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
    stub_order: list[list[str]] | None = None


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
    probe_inter: tuple[SectionKey, ...]
    hot_sets: dict[str, hl.EffectHotSet] | None = None
    warm: list[SectionKey] | None = None
    warm_sets: dict[str, hl.EffectHotSet] | None = None

    linked_blocks: LinkedBlocks | None = None

    @cached_property
    def relocation_index(self) -> dict[str, SectionKey | None]:
        return hl.input_index(self.program, self.alignments)

    @cached_property
    def zone_cursors(self) -> dict[str, tuple[int, ...]]:
        """Cursor after each hot and warm zone prefix, including the empty prefix."""
        cursors = {}
        at = self.start
        for zone in ("hot", "warm"):
            addresses = [at]
            for entry in self.zones[zone]:
                at = hl.planned_end(self.program, [entry], self.alignments, at)
                addresses.append(at)
            cursors[zone] = tuple(addresses)
        return cursors

    def input_record(self, key: SectionKey) -> list[Any]:
        """Digest, size, alignment and owners a recipe stores to recognize `key`."""
        return [self.digest_by_key[key], int(self.program.by_key[key].size),
                int(self.alignments[key]), sorted(self.owners.get(key, ()))]

    def gates_of(self, effect: str) -> dict[str, frozenset[SectionKey]]:
        """Gated sections of `effect`'s own hot sets by gate name."""
        return {name: group for name, group in self.gated_by_effect.items()
                if hl.gate_effect(name) == effect}

    def changes(self, placement: lm.Placement) -> tuple[frozenset[str], int]:
        """Return the selectors whose span differs from the reference and their total bytes in `placement`."""
        changed = frozenset(lm.changed_selectors(self.reference_placement, placement))
        return changed, lm.moved_bytes(changed, placement)

    def reproduces(self, plan: ResolvedRecipe, placement: lm.Placement) -> bool:
        """Report whether `plan` puts every ordered input on its `placement` span."""
        return all(placement.get(sel) == plan.placement[sel] for sel in self.selector_by_key.values())


def _assign_unique_labels(selector_by_key: Mapping[SectionKey, str]) -> dict[SectionKey, str]:
    used: set[str] = set()
    labels: dict[SectionKey, str] = {}
    for key, sel in selector_by_key.items():
        if re.fullmatch(r"[A-Za-z0-9_]+", sel):
            base = sel
        else:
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

    def place(entries: Iterable[ZoneEntry]) -> None:
        nonlocal cursor, padding_bytes
        for entry in entries:
            if isinstance(entry, int):
                padding_bytes += entry
                cursor += entry
                continue
            aligned = hl.align_up(cursor, alignments[entry])
            padding_bytes += aligned - cursor
            size = int(program.by_key[entry].size)
            sel = selector_by_key[entry]
            if sel in placement:
                raise hl.LayoutError(f"duplicate physical placement for {sel!r}")
            placement[sel] = (aligned, size)
            cursor = aligned + size

    place(zones.get("hot", ()))
    place(zones.get("warm", ()))
    warm_end = cursor
    cursor += cold_offset
    place(zones.get("cold", ()))
    if reference_cold is not None and cold_consumed_in_ref is not None:
        place(reference_cold[cold_consumed_in_ref:])

    if ref_warm_end is not None and ref_cold_end is not None:
        for sel, (addr, size) in (extra_placement or {}).items():
            if is_itcm(sel) or region_for_address(addr) != "FLASH" or addr < ref_warm_end:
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
    return json_digest(payload)


def _reference_extras(program, incumbent, movable, alignments, start, probe_inter, warm_end, cold_end,
                      *, reference=None):
    """Rebase the fixed blocks to the given zone boundaries, honoring input alignment."""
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
            at = hl.align_up(middle, alignments[sec.key])
            middle = at + sec.size
        else:
            if sec.name == ".init":
                tail = hl.align_up(tail, 4)
            at = hl.align_up(tail, alignments[sec.key])
            tail = at + sec.size
        extras[sel] = (at, sec.size)

    # The trailing stub island follows .fini, ahead of preinit/init arrays.
    fini = [addr + size for sel, (addr, size) in extras.items() if sel.endswith("|.fini")]
    if fini:
        shift = hl.align_up(max(fini), 8) - hl.align_up(max(
            addr + size for sel, (addr, size) in incumbent.items() if sel.endswith("|.fini")), 8)
        for sel, (addr, size) in incumbent.items():
            if sel.startswith(VENEER_PREFIX) or sel.endswith(("|.preinit_array", "|.init_array")):
                extras[sel] = (addr + shift, size)
    return extras


def _assemble_reference_state(
    program: Any,
    zones: dict[str, list[ZoneEntry]],
    alignments: dict[SectionKey, int],
    start: int,
    *,
    selector_by_key: dict[SectionKey, str],
    owners: dict[SectionKey, set[str]],
    gated_by_effect: dict[str, frozenset[SectionKey]],
    probe_inter: tuple[SectionKey, ...] = (),
    cold_offset: int | None = None,
    extra_placement: Mapping[str, tuple[int, int]] | None = None,
    incumbent_placement: lm.Placement | None = None,
    **probe_sets: Any,
) -> ReferenceState:
    """Derive the names, digests, bounds and placement of ordered `zones`.

    An `incumbent_placement` supplies the fixed blocks in place of `extra_placement`.
    `probe_sets` fills the hot and warm set fields of the state.
    """
    key_by_selector = {sel: key for key, sel in selector_by_key.items()}
    for key in selector_by_key:
        key_by_selector.setdefault(hl.input_name(key), key)
    warm_end, cold_start, cold_end = hl.layout_bounds(
        program, zones, alignments, start, probe_inter, cold_offset)
    placement, _ = compute_zones_placement(
        program, zones, alignments, start, selector_by_key=selector_by_key,
        cold_offset=cold_start - warm_end, extra_placement=extra_placement,
    )
    if incumbent_placement is not None:
        extra_placement = _reference_extras(
            program, incumbent_placement, key_by_selector, alignments, start, probe_inter, warm_end, cold_end,
            reference=placement,
        )
        placement.update(extra_placement)
    return ReferenceState(
        program=program,
        zones=zones,
        alignments=alignments,
        owners=owners,
        gated=frozenset(key for group in gated_by_effect.values() for key in group),
        gated_by_effect=gated_by_effect,
        ref_warm_end=warm_end,
        ref_cold_end=cold_end,
        probe_inter=probe_inter,
        start=start,
        cold_offset=cold_start - warm_end,
        selector_by_key=selector_by_key,
        key_by_selector=key_by_selector,
        label_by_key=_assign_unique_labels(selector_by_key),
        digest_by_key={
            key: hl.input_digest(hl.input_name(key))
            for key in selector_by_key
        },
        extra_placement=dict(extra_placement or {}),
        reference_placement=placement,
        parent_layout_sha256=_placement_digest(zones, placement, selector_by_key),
        **probe_sets,
    )


def build_reference_state(
    program: hl.Program,
    symbols: Mapping[str, int],
    effects: list[str],
    alignments: Mapping[SectionKey, int],
    *,
    incumbent_placement: lm.Placement | None,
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

    used = {entry for entry in (*order, *warm_order) if not isinstance(entry, int)}
    zones: dict[str, list[ZoneEntry]] = {
        "hot": list(order),
        "warm": list(warm_order),
        "cold": hl.cold_sections(program, used),
    }
    return _assemble_reference_state(
        program, zones, align_dict, start,
        selector_by_key={
            entry: hl.input_name(entry)
            for zone_name in hl.ZONES for entry in zones[zone_name] if not isinstance(entry, int)
        },
        owners=hl.section_owners(hot_sets, warm_sets),
        gated_by_effect={name: frozenset(hs.gated) for name, hs in hot_sets.items()},
        probe_inter=hl.probe_intermediate(program, start),
        incumbent_placement=incumbent_placement,
        hot_sets=hot_sets, warm=warm, warm_sets=warm_sets,
    )


def _parse_selector_to_key(selector: str) -> SectionKey:
    if selector.count("|") == 2:
        path, member, sec_name = selector.split("|")
        return (hl.Origin(path, member), sec_name)
    return (hl.Origin(f"src/{hl.PHANTASM_OBJECT}", ""), selector)


def build_reference_zones(
    zones: Mapping[str, Sequence[str | SectionKey | int]],
    sizes: Mapping[str | SectionKey, int],
    alignments: Mapping[str | SectionKey, int],
    *,
    owners: Mapping[str | SectionKey, Iterable[str]] | None = None,
    gated: Iterable[str | SectionKey] = (),
    gated_by_effect: Mapping[str, Iterable[str | SectionKey]] | None = None,
    start: int = DEFAULT_HOT_START,
    cold_offset: int = 0,
    extra_placement: Mapping[str, tuple[int, int]] | None = None,
) -> ReferenceState:
    """Construct a `ReferenceState` directly from zone lists without invoking binutils."""
    check_keys(zones, hl.ZONES, "reference zones")
    if gated and gated_by_effect is not None:
        raise ValueError("gated and gated_by_effect exclude each other")
    norm_zones: dict[str, list[ZoneEntry]] = {"hot": [], "warm": [], "cold": []}
    selector_by_key: dict[SectionKey, str] = {}
    key_by_raw: dict[str | SectionKey, SectionKey] = {}
    ordered_keys: list[SectionKey] = []

    for zone_name in hl.ZONES:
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

    for raw in (*sizes, *alignments):
        resolve_key(raw)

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

    program = SyntheticProgram(
        sections=tuple(sections),
        by_key={sec.key: sec for sec in sections},
    )
    owners_dict: dict[SectionKey, set[str]] = {}
    if owners:
        for raw_k, effs in owners.items():
            owners_dict[resolve_key(raw_k)] = {str(e) for e in effs}

    gated_keys = {resolve_key(raw_g) for raw_g in gated}
    if gated_by_effect is not None:
        gates = {name: frozenset(map(resolve_key, keys)) for name, keys in gated_by_effect.items()}
    else:
        grouped = defaultdict(set)
        for key in gated_keys:
            for name in owners_dict.get(key) or ("unowned",):
                grouped[name].add(key)
        gates = {name: frozenset(group) for name, group in grouped.items()}
    return _assemble_reference_state(
        program, norm_zones, align_dict, start, selector_by_key=selector_by_key,
        owners=owners_dict, gated_by_effect=gates, cold_offset=cold_offset,
        extra_placement=extra_placement,
    )


def reference_state_material(ref_state: ReferenceState) -> dict[str, Any]:
    """Checkout-independent identity of `ref_state`, naming sections by selector."""

    def sel(key: Any) -> Any:
        if isinstance(key, tuple) and len(key) == 2:
            return ref_state.selector_by_key.get(key) or hl.input_name(key)
        return key

    return {
        "zones": {zone: [sel(e) for e in entries] for zone, entries in ref_state.zones.items()},
        "alignments": {sel(k): v for k, v in ref_state.alignments.items()},
        "owners": {sel(k): sorted(v) for k, v in ref_state.owners.items()},
        "gated": sorted(str(sel(k)) for k in ref_state.gated),
        "probe_inter": [sel(k) for k in ref_state.probe_inter],
        "gated_by_effect": {
            effect: sorted(sel(k) for k in keys)
            for effect, keys in ref_state.gated_by_effect.items()
        },
        "start": ref_state.start,
        "cold_offset": ref_state.cold_offset,
        "labels": {sel(k): v for k, v in ref_state.label_by_key.items()},
        "digests": {sel(k): v for k, v in ref_state.digest_by_key.items()},
        "extra_placement": ref_state.extra_placement,
        "reference_placement": ref_state.reference_placement,
        "parent_layout_sha256": ref_state.parent_layout_sha256,
    }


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


def _bounds(ref, zones):
    return hl.layout_bounds(ref.program, zones, ref.alignments, ref.start, ref.probe_inter,
                            None if ref.probe_inter else ref.cold_offset)


def _fixed_blocks(ref, measured):
    if any(name not in measured or measured[name][1] != size for name, (_, size) in ref.extra_placement.items()):
        raise hl.RecipeDrift("missing or resized measured fixed blocks")
    return {s: span for s, span in measured.items() if s not in ref.key_by_selector}


def with_linked_blocks(ref: ReferenceState, plan: ResolvedRecipe, measured: lm.Placement) -> ReferenceState:
    """Only trust the partition when the recipe reproduces every ordered input."""
    if plan.recipe.get("schema") != 2 or not ref.reproduces(plan, measured):
        return ref
    extras = _fixed_blocks(ref, measured)
    blocks = LinkedBlocks(_bounds(ref, plan.zones), hl.stub_group_bytes(plan.recipe), extras,
                          copy.deepcopy(plan.recipe.get("stub_order")))
    return replace(ref, linked_blocks=blocks)


def _place_recipe(ref, recipe, zones, cold_consumed, measured):
    """Use linked islands only at the measured partition's exact boundaries and stub policy."""
    linked = ref.linked_blocks
    if recipe["schema"] == 2 and measured is not None:
        warm_end, cold_start, _ = _bounds(ref, zones)
        placement, padding = compute_zones_placement(
            ref.program, zones, ref.alignments, ref.start,
            selector_by_key=ref.selector_by_key, cold_offset=cold_start - warm_end,
        )
        if any(measured.get(s) != span for s, span in placement.items()):
            raise hl.RecipeDrift("incumbent recipe does not reproduce the measured inputs")
        placement.update(_fixed_blocks(ref, measured))
        return placement, padding
    if (recipe["schema"] == 2 and linked and hl.stub_group_bytes(recipe) == linked.stub_group_bytes
            and recipe.get("stub_order") == linked.stub_order and _bounds(ref, zones) == linked.bounds):
        warm_end, cold_start, _ = linked.bounds
        return compute_zones_placement(
            ref.program, zones, ref.alignments, ref.start, selector_by_key=ref.selector_by_key,
            cold_offset=cold_start - warm_end, extra_placement=linked.extras,
        )
    return compute_zones_placement(
        ref.program, zones, ref.alignments, ref.start, selector_by_key=ref.selector_by_key,
        reference_cold=ref.zones["cold"], cold_consumed_in_ref=cold_consumed,
        ref_warm_end=ref.ref_warm_end, ref_cold_end=ref.ref_cold_end,
        cold_offset=ref.cold_offset, extra_placement=ref.extra_placement,
    )


def gates_hold(
    ref: ReferenceState,
    gates: Mapping[str, Iterable[SectionKey]],
    placement: lm.Placement,
    moved: lm.Placement,
) -> bool:
    """Report whether `moved` leaves every gate within its lines per cache set."""
    addresses = {key: moved.get(name, placement[name])[0]
                 for gate in gates.values() for key in gate for name in [ref.selector_by_key[key]]}
    try:
        hl.check_gate_lines(gates, addresses, ref.program)
    except hl.RecipeDrift:
        return False
    return True


def resolve_recipe_against_reference(
    ref_state: ReferenceState,
    recipe: Mapping[str, Any],
    *,
    measured: lm.Placement | None = None,
) -> ResolvedRecipe:
    """Resolve a partial or complete recipe against the probe-derived reference."""
    if (type(recipe.get("schema", 1)) is int and recipe.get("schema", 1) == 1
            and not recipe.get("intervals") and not recipe.get("inputs")):
        hl.check_recipe_keys({"schema": 1, **recipe})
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
            recipe=empty_recipe(),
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
        ) for name in hl.ZONES)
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

    placement, padding_bytes = _place_recipe(
        ref_state, recipe, resolved_zones, cold_consumed, measured,
    )
    changed, moved_bytes = ref_state.changes(placement)
    if recipe["schema"] == 1 and recipe.get("allow_gated") and ref_state.gated:
        moved = {ref_state.key_by_selector.get(sel) for sel in changed}
        affected = {name: gate for name, gate in ref_state.gated_by_effect.items()
                    if not moved.isdisjoint(gate)}
        addresses = {k: placement[ref_state.selector_by_key[k]][0] for k in ref_state.gated}
        hl.check_gate_lines(affected, addresses, ref_state.program)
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

    status: str
    resolved: ResolvedRecipe | None
    reason: str | None


def check_incumbent_recipe(
    ref_state: ReferenceState,
    recipe: Mapping[str, Any],
    *,
    measured: lm.Placement | None = None,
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
            changed, moved_bytes = ref_state.changes(placement)
            resolved = ResolvedRecipe(
                dict(recipe), zones, placement, padding, moved_bytes, changed,
                (1, ("departure", lc.digest(recipe))),
            )
        else:
            resolved = resolve_recipe_against_reference(ref_state, recipe, measured=measured)
    except hl.RecipeDrift as exc:
        return IncumbentCheckResult(
            status=f"reference layout, requalify: {exc}",
            resolved=None,
            reason=str(exc),
        )
    return IncumbentCheckResult(
        status="applied",
        resolved=resolved,
        reason=None,
    )
