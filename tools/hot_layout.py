#!/usr/bin/env python3
"""Instruction-cache layout of Phantasm's flash-resident hot code; stdlib only.

The Teensy 4.0 instruction cache is 32 KiB, 2-way, with 32-byte lines: 512 sets
of two lines, one 16 KiB way. Code outside ITCM runs from flash through it, so
an effect slows when its hot flash code maps more lines to one set than the
cache has ways.

`write_plan` reads a probe link (ELF, linker map and object section tables), derives
each effect's hot set and writes the linker-script fragments that
tools/phantasm.ld INCLUDEs: the hot fragment places every hot set, and the warm
fragment follows it with the column-rate code outside every hot set and the
cold fragment places selected cold code after libraries and factories. `check`
measures the per-set occupancy of every effect's hot set in a linked image and
fails when any effect exceeds `MAX_LINES_PER_SET`.

An effect's roots are the ITCM, startup, hot and cold functions whose
mangled names contain its class or `<Class>Spec`, plus the POVSegmented
driver. The effect's hot set is the transitive
closure over direct branches and code-address literals, through ITCM, startup,
hot, cold and toolchain-library code and linker veneers, and through the flash
objects a function references that are at least half function pointers,
restricted to flash `.text.hot*` sections, toolchain-library sections and
cold sections that hot, ITCM or startup code calls. Explicit linker startup
ranges retain roots and traversal without placing the startup code. Members
rank by call depth from the roots, then by depth-first call order; the gated
set takes them in rank order, skipping any that would exceed `GATED_BYTES`.
Knotwork.columns separately gates the repeated pixel path in `COLUMN_CALLEES`,
including callees beyond the per-effect byte budget.

Warm traversal starts at code defined in or instantiated over a `draw_frame`
body and at functions named `draw_columns`, `draw_column_times` or
`shade_column_time`. Warm code includes the cold and hot flash code reached
outside every hot set, plus the sections the linker's column range routes.
It is planned after the hot code into the cache
sets each effect's gated hot code leaves free. Hot and warm addresses depend on
the hot and warm section sizes and on the code linked before the hot fragment.
That prefix includes startup, .flashmem (including HS_COLD), static initializers,
and selected solid, mesh-clone and timeline functions. Code linked after the
warm fragment, including init() and HS_FLASH_MEMBER, leaves both addresses intact.

Run:  python tools/hot_layout.py check --elf firmware.elf --map firmware.map
"""

from __future__ import annotations

import argparse
import bisect
import copy
import heapq
import hashlib
import json
import os
import re
import shutil
import struct
import subprocess
import sys
from collections import Counter
from collections.abc import Iterable
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import NamedTuple

from cpp_roster import (PHANTASM_PLAYLIST_SOURCE, macro_body, named_rows,
                        playlist_shows)
from elf32 import ElfFormatError, SHT_PROGBITS, read_sections
from teensy_gate import parse_readelf_symbols, region_for_address, sibling_tool
from teensy_memory import FLASH_PROGRAM_BYTES, ITCM_REGION, REGION_BOUNDS

#: Instruction-cache line size in bytes.
CACHE_LINE_BYTES = 32
#: Right shift from an address to its cache-line index.
CACHE_LINE_SHIFT = CACHE_LINE_BYTES.bit_length() - 1
#: Instruction-cache sets.
CACHE_SETS = 512
#: Mask from a cache-line index to its set.
CACHE_SET_MASK = CACHE_SETS - 1
#: Instruction-cache ways.
CACHE_WAYS = 2
#: Bytes one cache way spans.
CACHE_WAY_BYTES = CACHE_LINE_BYTES * CACHE_SETS
#: Most lines of one effect's gated hot set that may map to one set.
MAX_LINES_PER_SET = CACHE_WAYS
#: Hot bytes per effect the gate covers, highest rank first. It stays well below
#: the cache size so the planner has slack to fit shared blocks between effects.
GATED_BYTES = 20 * 1024

#: Per-effect column occupancy checks, keyed by mangled-name identifier
#: with its defining header relative to core/.
COLUMN_CALLEES = {
    "Knotwork": {
        "sample_impl": "pattern/sphere_knotwork.h",
        "sample_grid": "pattern/sphere_knotwork.h",
        "landings": "render/scan/polar_rows.h",
        "border_value": "pattern/ribbon.h",
        "sample_cross_edge_join": "pattern/sphere_knotwork.h",
        "select_face": "pattern/knotwork_solid.h",
        "shade_column_time": "render/scan/shader.h",
        "shade_final": "render/pullback/color.h",
        "shade_layered_palette": "render/pullback/color_state.h",
        "shade_opaque_pair": "render/pullback/color_state.h",
        "map_layer": "render/pullback/color_state.h",
        "Pipeline": "render/pullback/contract.h",
        "FrameInterval": "render/pullback/composed_interval.h",
        "TemporalRotation": "render/spacetime.h",
    },
}

#: Most planning passes before the plan with fewest lines over the bound wins.
PLAN_ROUNDS = 32

#: Default and maximum linker stub group size in bytes.
STUB_GROUP_BYTES = FLASH_PROGRAM_BYTES

#: File name of the generated hot fragment that tools/phantasm.ld INCLUDEs.
FRAGMENT_NAME = "phantasm_hot_layout.ld"
#: File name of the generated warm fragment, written beside the hot fragment.
WARM_FRAGMENT_NAME = "phantasm_warm_layout.ld"
COLD_FRAGMENT_NAME = "phantasm_cold_layout.ld"
#: Linker symbol tools/phantasm.ld defines where the fragment starts.
START_SYMBOL = "hs_hot_layout_start"
#: Recipe of the shipping Phantasm image.
SHIPPING_RECIPE = Path(__file__).resolve().with_name("phantasm_layout.json")
#: Environment variable naming a recipe that replaces `SHIPPING_RECIPE`.
RECIPE_ENV = "HS_HOT_LAYOUT_RECIPE"
#: Environment variable that, when non-empty, relinks an up-to-date image.
FORCE_PROBE_ENV = "HS_HOT_LAYOUT_FORCE_PROBE"
#: File names of the probe link's ELF and map.
PROBE_ELF_NAME = "probe.elf"
PROBE_MAP_NAME = "probe.map"
#: File name of the recipe status, written beside the hot fragment.
RECIPE_STATUS_NAME = "recipe.txt"
#: Compiler whose sibling binutils read an image when none is named.
DEFAULT_COMPILER = "arm-none-eabi-gcc"
#: Object file whose sections mark a Phantasm link.
PHANTASM_OBJECT = "Phantasm.ino.cpp.o"
#: Linker ranges whose startup code retains its graph role after leaving ITCM.
STARTUP_RANGE_SYMBOLS = (
    ("hs_hot_layout_startup_ctors_start", "hs_hot_layout_startup_ctors_end"),
)
#: Linker range of the column-rate routes whose probe sections go to the warm fragment.
COLUMN_RANGE_SYMBOLS = ("hs_hot_layout_column_start", "hs_hot_layout_column_end")
#: Per-frame entry points: rooted, never warm, never filler, and never a warm
#: traversal step.
FRAME_ENTRY = re.compile(r"10draw_frameEv$")
#: Warm seeds include code defined in or instantiated over a `draw_frame` body
#: and functions named `draw_columns`, `draw_column_times` or `shade_column_time`.
WARM_SEED = re.compile(r"10draw_frameEvE|(?<!\d)(?:12draw_columns|17draw_column_times"
                       r"|17shade_column_time)")
#: Toolchain archives whose code the layout may place: arithmetic, libm, and
#: the libc memory primitives (`libc_a-mem*.o`).
LIBRARY_ARCHIVES = ("libm.a", "libgcc.a")
LIBRARY_MEMBERS = re.compile(r"^(?:libc_a-mem\w*\.o)$")
LIBC_ARCHIVE = "libc_nano.a"
#: Mangled class names of the code every effect runs.
DRIVER_CLASSES = ("POVSegmented",)

FLASH_START = REGION_BOUNDS["FLASH"][0]
FLASH_OUTPUT = ".text.code"
#: Zones of a recipe in link order.
ZONES = ("hot", "warm", "cold")

# Function kinds.
ITCM = "itcm"
HOT = "hot"
COLD = "cold"
LIBRARY = "library"
VENEER = "veneer"
SETUP = "setup"
STARTUP = "startup"
#: Kinds the closure walks through.
TRAVERSED = frozenset({ITCM, HOT, COLD, LIBRARY, VENEER, STARTUP})
#: Kinds the layout places.
PLACED = frozenset({HOT, LIBRARY})
#: Kinds that root an effect when its name names the effect.
ROOTED = frozenset({ITCM, HOT, COLD, STARTUP})


class LayoutError(Exception):
    """Malformed input or a toolchain failure."""


@dataclass(frozen=True, order=True)
class Origin:
    """Input file of a section: object path, or archive path plus member."""

    path: str
    member: str = ""

    @property
    def archive(self) -> str:
        """Archive file name, or empty for a plain object."""
        return _basename(self.path) if self.member else ""

    @property
    def is_stub(self) -> bool:
        """True for the linker's own call stubs."""
        return self.path == "linker stubs"


@dataclass(frozen=True)
class Section:
    """One input section of the linked image."""

    output: str
    name: str
    origin: Origin
    address: int
    size: int

    @property
    def key(self) -> tuple[Origin, str]:
        """Identity of the section across links."""
        return (self.origin, self.name)


@dataclass(frozen=True)
class Function:
    """One FUNC symbol."""

    name: str
    address: int
    size: int


@dataclass
class EffectHotSet:
    """Placed members of one effect's closure, ranked."""

    effect: str
    ranked: list[tuple[int, tuple[Origin, str]]] = field(default_factory=list)
    gated: list[tuple[Origin, str]] = field(default_factory=list)
    overflow: list[tuple[Origin, str]] = field(default_factory=list)
    order: dict[tuple[Origin, str], int] = field(default_factory=dict)


def _basename(path: str) -> str:
    return re.split(r"[\\/]", path)[-1]


# ---------------------------------------------------------------------------
# Parsers
# ---------------------------------------------------------------------------
_OUTPUT_HEADER = re.compile(r"^(\.\S+)(?:\s+0x([0-9a-f]+)\s+0x([0-9a-f]+))?")
_INPUT_HEADER = re.compile(
    r"^ (\.\S+)(?:\s+0x([0-9a-f]+)\s+0x([0-9a-f]+)\s+(.+))?$")
_INPUT_TAIL = re.compile(r"^\s+0x([0-9a-f]+)\s+0x([0-9a-f]+)\s+(.+)$")
_SYMBOL_ASSIGN = re.compile(r"^\s+0x([0-9a-f]+)\s+(\w+) = ")
_ARCHIVE_MEMBER = re.compile(r"^(.*\.a)\((.+)\)$")


def parse_origin(text: str) -> Origin:
    """Origin from a linker-map file column such as `lib.a(member.o)`."""
    text = text.strip()
    member = _ARCHIVE_MEMBER.match(text)
    if member:
        return Origin(member.group(1), member.group(2))
    return Origin(text)


def parse_map(text: str) -> tuple[list[Section], dict[str, int]]:
    """Non-empty code input sections and assigned symbols of a GNU ld map."""
    marker = text.find("Linker script and memory map")
    if marker < 0:
        raise LayoutError("linker map has no 'Linker script and memory map'")
    sections: list[Section] = []
    symbols: dict[str, int] = {}
    output = ""
    pending = ""
    for line in text[marker:].splitlines():
        if pending:
            tail = _INPUT_TAIL.match(line)
            if tail:
                _add_section(sections, output, pending, tail.group(1),
                             tail.group(2), tail.group(3))
            pending = ""
            continue
        if line.startswith(" ."):
            head = _INPUT_HEADER.match(line)
            if head and head.group(2) is None:
                pending = head.group(1)
            elif head:
                _add_section(sections, output, head.group(1), head.group(2),
                             head.group(3), head.group(4))
            continue
        if line.startswith("."):
            head = _OUTPUT_HEADER.match(line)
            if head:
                output = head.group(1)
            continue
        assign = _SYMBOL_ASSIGN.match(line)
        if assign:
            symbols[assign.group(2)] = int(assign.group(1), 16)
    return sections, symbols


def _add_section(sections, output, name, address, size, origin):
    size = int(size, 16)
    if size and output in (FLASH_OUTPUT, ITCM_REGION):
        sections.append(Section(output, name, parse_origin(origin),
                                int(address, 16), size))


_OBJDUMP_MEMBER = re.compile(r"^(\S+):\s+file format ")
_OBJDUMP_SECTION = re.compile(
    r"^\s*\d+\s+(\S+)\s+[0-9a-f]+\s+[0-9a-f]+\s+[0-9a-f]+\s+[0-9a-f]+\s+2\*\*(\d+)\s")


def parse_section_alignments(text: str, path: str) -> dict[tuple[Origin, str], int]:
    """Section alignments from `objdump -h -w` of one object or archive.

    readelf truncates long section names, so the alignments come from objdump.
    """
    alignments: dict[tuple[Origin, str], int] = {}
    archive = text.lstrip().startswith("In archive ")
    origin = Origin(path)
    for line in text.splitlines():
        header = _OBJDUMP_MEMBER.match(line)
        if header:
            origin = Origin(path, header.group(1)) if archive else Origin(path)
            continue
        row = _OBJDUMP_SECTION.match(line)
        if row:
            alignments[(origin, row.group(1))] = 1 << int(row.group(2))
    return alignments


def parse_functions(text: str) -> list[Function]:
    """FUNC symbols from `readelf -sW`, one per address (largest size)."""
    by_address: dict[int, Function] = {}
    for symbol in parse_readelf_symbols(text):
        if symbol.type != "FUNC":
            continue
        address = symbol.value & ~1
        known = by_address.get(address)
        if known is None or symbol.size > known.size or (
                symbol.size == known.size and symbol.name < known.name):
            by_address[address] = Function(symbol.name, address, symbol.size)
    return sorted(by_address.values(), key=lambda f: f.address)


_INSN = re.compile(r"^\s*([0-9a-f]+):\s+(\S+)\s*(.*)$")
_BRANCH_TARGET = re.compile(r"^(?:[^,]*,\s*)?([0-9a-f]+) <")
_WORD = re.compile(r"^0x([0-9a-f]+)")
_MOVE = re.compile(r"^(\w+), #(\d+)\b")


def parse_references(text: str, function_starts: set[int] | None = None
                     ) -> tuple[list[tuple[int, int]], list[tuple[int, int]]]:
    """(site, target) code and data references in `objdump -d` output.

    Branch targets and odd literal-pool words or movw/movt pairs are code
    references; even ones are data references. With `function_starts`, an odd
    value that is not a function start is ignored. Targets are raw values,
    resolved against functions and data objects by the caller.
    """
    references: list[tuple[int, int]] = []
    data: list[tuple[int, int]] = []
    low_halves: dict[str, int] = {}

    def record(site: int, value: int) -> None:
        if not value & 1:
            data.append((site, value))
        elif function_starts is None or (value & ~1) in function_starts:
            references.append((site, value & ~1))

    for line in text.splitlines():
        insn = _INSN.match(line)
        if not insn:
            if line.endswith(">:"):
                low_halves.clear()
            continue
        site = int(insn.group(1), 16)
        mnemonic, operands = insn.group(2), insn.group(3)
        if mnemonic == ".word":
            word = _WORD.match(operands)
            if word:
                record(site, int(word.group(1), 16))
        elif mnemonic.startswith(("b", "cb")):
            target = _BRANCH_TARGET.match(operands)
            if target:
                references.append((site, int(target.group(1), 16)))
        elif mnemonic in ("movw", "movt"):
            move = _MOVE.match(operands)
            if move:
                register, value = move.group(1), int(move.group(2))
                if mnemonic == "movw":
                    low_halves[register] = value
                elif register in low_halves:
                    record(site, (value << 16) | low_halves.pop(register))
    return references, data


def parse_objects(text: str) -> list[tuple[int, int]]:
    """(address, size) of every sized flash OBJECT symbol in `readelf -sW`."""
    return sorted({(symbol.value, symbol.size) for symbol in parse_readelf_symbols(text)
                   if symbol.type == "OBJECT" and symbol.size >= 4
                   and symbol.value >= FLASH_START})


def read_words(elf: bytes, ranges: list[tuple[int, int]]) -> dict[int, list[int]]:
    """Aligned 32-bit words of each (address, size) range of a little-endian ELF32."""
    loaded = []
    for section in read_sections(elf):
        if section.kind != SHT_PROGBITS or not section.address:
            continue
        if section.offset + section.size > len(elf):
            raise ElfFormatError(f"{section.name} section runs past end of file")
        loaded.append(section)
    words: dict[int, list[int]] = {}
    for start, size in ranges:
        for section in loaded:
            if section.address <= start and start + size <= section.address + section.size:
                first = (start + 3) & ~3
                count = max(0, (start + size - first) // 4)
                base = section.offset + first - section.address
                words[start] = list(struct.unpack_from(f"<{count}I", elf, base)) if count else []
                break
    return words


_IDENTIFIER = re.compile(r"[A-Za-z_][A-Za-z0-9_]*")


def mangled_identifiers(name: str) -> set[str]:
    """Length-prefixed source identifiers embedded in an Itanium-mangled name."""
    found: set[str] = set()
    for number in re.finditer(r"(?<![0-9])([1-9][0-9]*)", name):
        length = int(number.group(1))
        word = name[number.end():number.end() + length]
        if len(word) == length and _IDENTIFIER.fullmatch(word):
            found.add(word)
    return found


def effect_identifiers(effect: str) -> tuple[str, str]:
    """Source identifiers that root `effect`: its class and `<Class>Spec`."""
    return effect, effect + "Spec"


def gate_effect(name: str) -> str:
    """Effect that owns the hot set `name`, such as `Knotwork.columns`."""
    return name.partition(".")[0]


def gate_names(gates, key) -> list[str]:
    """Sorted names of the gates that hold `key`, as recipes store them."""
    return sorted(name for name, group in gates.items() if key in group)


def parse_effect_list(text: str) -> list[str]:
    """Class names in the body of `#define HS_EFFECT_IDENTITY_LIST(X)`."""
    macro = "HS_EFFECT_IDENTITY_LIST"
    body = macro_body(text, macro)
    if body is None:
        raise LayoutError(f"no #define {macro}(X)")
    return named_rows(body)


# ---------------------------------------------------------------------------
# Program model
# ---------------------------------------------------------------------------
class Program:
    """Functions, sections and the code-reference graph of one linked image."""

    def __init__(self, functions: list[Function], sections: list[Section],
                 references: list[tuple[int, int]],
                 data: list[tuple[int, int]] = (),
                 objects: dict[int, tuple[int, list[int]]] | None = None,
                 startup_ranges: tuple[tuple[int, int], ...] = ()):
        self.functions = sorted(functions, key=lambda f: f.address)
        self.starts = [f.address for f in self.functions]
        self.by_address = {f.address: f for f in functions}
        self.sections = sorted(sections, key=lambda s: s.address)
        self.section_starts = [s.address for s in self.sections]
        self.by_key = {s.key: s for s in self.sections}
        self.section_of = {f.address: self._containing_section(f.address)
                           for f in self.functions}
        self.startup_ranges = startup_ranges
        self.kind = {f.address: self._classify(f) for f in self.functions}
        objects = objects or {}
        object_starts = sorted(objects)
        targets = list(references)
        for site, address in data:
            index = bisect.bisect_right(object_starts, address) - 1
            if index < 0:
                continue
            start = object_starts[index]
            size, words = objects[start]
            pointers = [word & ~1 for word in words
                        if word & 1 and (word & ~1) in self.by_address]
            if address < start + size and 2 * len(pointers) >= len(words):
                targets.extend((site, pointer) for pointer in pointers)
        self.edges: dict[int, set[int]] = {}
        self.calls: dict[int, list[int]] = {}
        for site, target in sorted(targets, key=lambda reference: reference[0]):
            caller = self.function_at(site)
            callee = self.function_at(target)
            if caller is not None and callee is not None and caller != callee:
                callees = self.edges.setdefault(caller, set())
                if callee not in callees:
                    callees.add(callee)
                    self.calls.setdefault(caller, []).append(callee)
        self.hot_called = self._hot_called()
        self.identifiers = {f.address: mangled_identifiers(f.name)
                            for f in self.functions}

    def function_at(self, address: int) -> int | None:
        """Start address of the function containing `address`."""
        index = bisect.bisect_right(self.starts, address) - 1
        if index < 0:
            return None
        start = self.starts[index]
        if address < start + max(self.by_address[start].size, 2):
            return start
        return None

    def _containing_section(self, address: int) -> Section | None:
        index = bisect.bisect_right(self.section_starts, address) - 1
        if index < 0:
            return None
        section = self.sections[index]
        return section if address < section.address + section.size else None

    def _classify(self, function: Function) -> str:
        if function.name.endswith("_veneer"):
            return VENEER
        if region_for_address(function.address) == "ITCM":
            return ITCM
        section = self.section_of[function.address]
        if section is None or section.output != FLASH_OUTPUT:
            return SETUP
        if any(start <= function.address < end for start, end in self.startup_ranges):
            return STARTUP
        if section.origin.is_stub:
            return VENEER
        if section.name.startswith(".text.hot"):
            return HOT
        origin = section.origin
        if origin.archive in LIBRARY_ARCHIVES or (
                origin.archive == LIBC_ARCHIVE and LIBRARY_MEMBERS.match(origin.member)):
            return LIBRARY
        if section.name.startswith(".text.unlikely"):
            return COLD
        return SETUP

    def _hot_called(self) -> set[int]:
        """Cold functions called by hot, ITCM or startup code, including through veneers."""
        found: set[int] = set()
        for caller, callees in self.edges.items():
            if self.kind[caller] not in (HOT, ITCM, STARTUP):
                continue
            for callee in callees:
                if self.kind[callee] == VENEER:
                    found.update(c for c in self.edges.get(callee, ()) if self.kind[c] == COLD)
                elif self.kind[callee] == COLD:
                    found.add(callee)
        return found

    def placeable(self, function: int) -> bool:
        """True for hot and library code and for cold code that hot code calls."""
        return self.kind[function] in PLACED or function in self.hot_called

    def roots(self, classes: tuple[str, ...]) -> list[int]:
        """ITCM, startup, hot and cold functions whose mangled names match `classes`."""
        names = set(classes)
        return [f.address for f in self.functions
                if self.kind[f.address] in ROOTED
                and self.identifiers[f.address] & names]

    def depths(self, roots: list[int], also: frozenset[int] = frozenset()) -> dict[int, int]:
        """Call depth of every function reachable from `roots`; veneers are free.

        The walk enters the traversed kinds and the functions in `also`.
        """
        depth: dict[int, int] = {}
        queue = [(0, root) for root in roots]
        heapq.heapify(queue)
        while queue:
            level, function = heapq.heappop(queue)
            if function in depth:
                continue
            depth[function] = level
            for callee in self.edges.get(function, ()):
                if callee not in depth and (self.kind[callee] in TRAVERSED or callee in also):
                    step = 0 if self.kind[callee] == VENEER else 1
                    heapq.heappush(queue, (level + step, callee))
        return depth

    def call_order(self, roots: list[int], also: frozenset[int] = frozenset()) -> dict[int, int]:
        """Depth-first preorder from `roots`, callees in call-site order.

        Roots that no reached function calls go first, by name. The walk enters
        what `depths` enters.
        """
        reached = set(self.depths(roots, also))
        called = {callee for caller in reached for callee in self.edges.get(caller, ())}
        index: dict[int, int] = {}
        for root in sorted(roots, key=lambda r: (r in called, self.by_address[r].name)):
            if root in index:
                continue
            index[root] = len(index)
            stack = [iter(self.calls.get(root, ()))]
            while stack:
                callee = next(stack[-1], None)
                if callee is None:
                    stack.pop()
                elif callee not in index and (self.kind[callee] in TRAVERSED or callee in also):
                    index[callee] = len(index)
                    stack.append(iter(self.calls.get(callee, ())))
        return index

    def veneer_sets(self, addresses) -> set[int]:
        """Cache sets of the flash veneers called directly from `addresses`."""
        return {cache_set(a) for caller in addresses
                for a in self.calls.get(caller, ())
                if self.kind[a] == VENEER and region_for_address(a) == "FLASH"}

    def count_budget(self, group: EffectHotSet) -> None:
        """Gate members in rank order, sending each that would exceed `GATED_BYTES` to overflow."""
        total = 0
        group.gated = []
        group.overflow = []
        for _, key in group.ranked:
            size = self.by_key[key].size
            if total + size <= GATED_BYTES:
                group.gated.append(key)
                total += size
            else:
                group.overflow.append(key)

    def hot_set(self, effect: str, driver: list[int]) -> EffectHotSet:
        """Placed members reachable from `effect`'s roots and `driver`."""
        result = EffectHotSet(effect)
        roots = self.roots(effect_identifiers(effect))
        if not roots:
            return result
        depth = self.depths(roots + driver)
        visit = self.call_order(roots + driver)
        rank: dict[tuple[Origin, str], int] = {}
        for function, level in depth.items():
            section = self.section_of[function]
            if not self.placeable(function) or section is None:
                continue
            key = section.key
            rank[key] = min(level, rank.get(key, level))
            result.order[key] = min(visit[function], result.order.get(key, visit[function]))
        result.ranked = sorted(((level, key) for key, level in rank.items()),
                               key=lambda item: (item[0], result.order[item[1]]))
        self.count_budget(result)
        return result

    def warm(self, hot_sets: dict[str, EffectHotSet],
             column_range: tuple[int, int] | None = None) -> list[tuple[Origin, str]]:
        """Warm sections outside every hot set, in link order.

        The closure from `WARM_SEED` functions walks the traversed kinds and stops
        at `FRAME_ENTRY` functions; it contributes their hot and cold flash
        sections. `column_range` adds every flash section it encloses.
        """
        members = {key for hot in hot_sets.values() for _, key in hot.ranked}
        stack = [f.address for f in self.functions
                 if WARM_SEED.search(f.name) and not FRAME_ENTRY.search(f.name)]
        reached: set[int] = set()
        while stack:
            function = stack.pop()
            if function in reached:
                continue
            reached.add(function)
            stack.extend(callee for callee in self.edges.get(function, ())
                         if self.kind[callee] in TRAVERSED
                         and not FRAME_ENTRY.search(self.by_address[callee].name))
        keys = {self.section_of[f].key for f in reached
                if self.kind[f] in (HOT, COLD)}
        if column_range:
            low, high = column_range
            keys.update(s.key for s in flash_sections(self.sections) if low <= s.address < high)
        return sorted(keys - members, key=lambda key: self.by_key[key].address)

    def warm_sets(self, effects: list[str], warm: list[tuple[Origin, str]],
                  hot_sets: dict[str, EffectHotSet]) -> dict[str, EffectHotSet]:
        """Each effect's `warm` sections, all gated, its hot set's callees first.

        Walks from the effect's roots and the driver, and from its hot-set
        members, also enter warm code of any kind. Sections the member walk
        reaches and `WARM_SEED` sections rank ahead of the rest, `.text.hot`
        sections first within each group, then by depth from the members or
        else the roots; call order breaks ties.
        """
        keys = set(warm)
        also = frozenset(f.address for f in self.functions
                         if self.section_of[f.address] is not None
                         and self.section_of[f.address].key in keys)
        seeded = {self.section_of[f.address].key for f in self.functions
                  if f.address in also and WARM_SEED.search(f.name)}
        driver = self.roots(DRIVER_CLASSES)
        sets = {}
        for effect in effects:
            roots = self.roots(effect_identifiers(effect))
            if not roots:
                continue
            hot = hot_sets.get(effect, EffectHotSet(effect))
            members = {key for _, key in hot.ranked}
            sources = [f.address for f in self.functions
                       if self.section_of[f.address] is not None
                       and self.section_of[f.address].key in members]
            from_hot = self._section_depths(self.depths(sources, also), keys)
            from_roots = self._section_depths(self.depths(roots + driver, also), keys)
            visit = self.call_order(roots + driver, also)
            first = self._section_depths(visit, from_roots.keys())
            ranked = sorted(from_roots, key=lambda key: (
                key not in from_hot and key not in seeded, not key[1].startswith(".text.hot"),
                from_hot.get(key, from_roots[key]), first.get(key, len(visit)), key[1], key[0]))
            if not ranked:
                continue
            result = EffectHotSet(effect)
            result.ranked = [(from_roots[key], key) for key in ranked]
            result.gated = ranked
            result.order = {key: index for index, key in enumerate(ranked)}
            sets[effect] = result
        for effect in COLUMN_CALLEES:
            column = f"{effect}.columns"
            if column in hot_sets and effect in sets:
                sets[column] = sets[effect]
        return sets

    def _section_depths(self, depth: dict[int, int],
                        keys: set[tuple[Origin, str]]) -> dict[tuple[Origin, str], int]:
        """Least `depth` value per section of `keys`."""
        found: dict[tuple[Origin, str], int] = {}
        for function, level in depth.items():
            section = self.section_of[function]
            if section is not None and section.key in keys:
                found[section.key] = min(level, found.get(section.key, level))
        return found

    def hot_sets(self, effects: list[str]) -> dict[str, EffectHotSet]:
        """Per-effect hot sets and separate column checks for `COLUMN_CALLEES`.

        In both sets, placement orders `sample_impl` local functions after
        other members without changing their rank for gating.
        """
        driver = self.roots(DRIVER_CLASSES)
        sets = {}
        for effect in effects:
            hot = self.hot_set(effect, driver)
            if hot.ranked:
                sets[effect] = hot
        for effect, callees in COLUMN_CALLEES.items():
            if effect not in sets:
                continue
            hot = sets[effect]
            column = EffectHotSet(f"{effect}.columns")
            for depth, key in hot.ranked:
                names = mangled_identifiers(key[1])
                if names & callees.keys():
                    if "._ZZ" in key[1] and "sample_impl" in names:
                        hot.order[key] += len(self.functions)
                    column.ranked.append((depth, key))
                    column.gated.append(key)
                    column.order[key] = hot.order[key]
            if column.gated:
                sets[column.effect] = column
        return sets


# ---------------------------------------------------------------------------
# Occupancy and the gate
# ---------------------------------------------------------------------------
def lines_of(address: int, size: int) -> range:
    """Cache-line indices a byte range touches."""
    return range(address // CACHE_LINE_BYTES,
                 (address + max(size, 1) - 1) // CACHE_LINE_BYTES + 1)


def cache_set(address):
    """Cache set of an address, or of each address in a NumPy array."""
    return address // CACHE_LINE_BYTES % CACHE_SETS


def lines_by_set(spans: Iterable[tuple[int, int]]) -> dict[int, list[int]]:
    """Group distinct physical lines of (address, size) spans by cache set."""
    lines = {line for address, size in spans for line in lines_of(address, size)}
    per_set: dict[int, list[int]] = {}
    for line in sorted(lines):
        per_set.setdefault(line % CACHE_SETS, []).append(line)
    return per_set


def occupancy(sections: list[Section]) -> dict[int, list[int]]:
    """Distinct lines per cache set, keyed by set index."""
    return lines_by_set((section.address, section.size) for section in sections)


@dataclass
class EffectReport:
    """Gate result for one effect."""

    effect: str
    gated_bytes: int
    overflow_bytes: int
    worst: int
    full_worst: int
    over_sets: int
    offenders: list[str]

    @property
    def passed(self) -> bool:
        """True when no set holds more than `MAX_LINES_PER_SET` gated lines."""
        return self.worst <= MAX_LINES_PER_SET


def evaluate(program: Program, hot_sets: dict[str, EffectHotSet]) -> list[EffectReport]:
    """Per-effect occupancy of the gated and full hot sets in `program`."""
    reports = []
    for effect, hot in hot_sets.items():
        gated = [program.by_key[key] for key in hot.gated]
        full = gated + [program.by_key[key] for key in hot.overflow]
        per_set = occupancy(gated)
        worst = max((len(lines) for lines in per_set.values()), default=0)
        over = [s for s, lines in per_set.items() if len(lines) > MAX_LINES_PER_SET]
        offenders: list[str] = []
        if over:
            worst_set = min(s for s, lines in per_set.items() if len(lines) == worst)
            touched = set(per_set[worst_set])
            for section in gated:
                if touched & set(lines_of(section.address, section.size)):
                    offenders.append(_function_label(section))
        reports.append(EffectReport(
            effect, sum(s.size for s in gated),
            sum(program.by_key[k].size for k in hot.overflow), worst,
            max((len(v) for v in occupancy(full).values()), default=0),
            len(over), offenders))
    return reports


def _function_label(section: Section) -> str:
    name = section.name
    for prefix in (".text.hot.", ".text."):
        if name.startswith(prefix):
            name = name[len(prefix):]
            break
    if section.origin.member:
        return f"{section.origin.archive}:{section.origin.member}({name})"
    return name


def format_reports(env: str, reports: list[EffectReport], missing: list[str]) -> list[str]:
    """Gate lines for effects and column checks, with offenders under failures."""
    failed = [r for r in reports if not r.passed]
    verdict = "FAIL" if failed or missing or not reports else "PASS"
    columns = sum(r.effect.endswith(".columns") for r in reports)
    lines = [f"[hot-layout] {env}: {verdict} - at most {MAX_LINES_PER_SET} lines "
             f"per instruction-cache set, effects={len(reports) - columns} "
             f"(first {GATED_BYTES // 1024} KiB of hot code each), "
             f"column checks={columns} (all matching callees)"]
    for effect in missing:
        reason = "no matching column callees" if effect.endswith(".columns") else "no code in the image names this effect"
        lines.append(f"  FAIL {effect}: {reason}")
    if not reports:
        lines.append("  FAIL: no effects measured")
    for report in sorted(reports, key=lambda r: (r.passed, -r.worst, r.effect)):
        status = "ok  " if report.passed else "FAIL"
        lines.append(
            f"  {status} {report.effect:<24} worst {report.worst} lines/set "
            f"({report.over_sets} sets over)  gated {report.gated_bytes:>6,} B  "
            f"overflow {report.overflow_bytes:>6,} B  full-set worst {report.full_worst}")
        for offender in report.offenders:
            lines.append(f"         {offender}")
    return lines


# ---------------------------------------------------------------------------
# Planner
# ---------------------------------------------------------------------------
def align_up(address: int, alignment: int) -> int:
    """`address` rounded up to a multiple of `alignment`."""
    return (address + alignment - 1) // alignment * alignment


class _Unit(NamedTuple):
    users: frozenset[str]
    serial: int
    keys: list[tuple[Origin, str]]


class _Planner:
    """One placement pass: hot units at cache phases where their gated code fits."""

    def __init__(self, program: Program, hot_sets: dict[str, EffectHotSet],
                 alignments: dict[tuple[Origin, str], int], start: int,
                 promoted: dict[tuple[Origin, str], int],
                 reserved: frozenset[tuple[Origin, str]] = frozenset()):
        self.program = program
        self.alignments = alignments
        self.hot_sets = hot_sets
        self.placed: dict[tuple[Origin, str], tuple[int, int]] = {}
        self.address = start
        self.order: list[tuple[Origin, str] | int] = []
        members: dict[tuple[Origin, str], set[str]] = {}
        self.gates = gate_owners(hot_sets)
        for effect, hot in hot_sets.items():
            for _, key in hot.ranked:
                members.setdefault(key, set()).add(effect)
        grouped: dict[frozenset[str], list[tuple[Origin, str]]] = {}
        for key, effects in members.items():
            grouped.setdefault(frozenset(effects), []).append(key)
        self.units: list[_Unit] = []
        for effects, keys in grouped.items():
            lead = hot_sets[min(effects)].order
            keys.sort(key=lambda k: (lead[k], k[1], k[0]))
            chunk: list[tuple[Origin, str]] = []
            size = 0
            for key in keys:
                section_size = program.by_key[key].size
                if chunk and size + section_size > CACHE_WAY_BYTES:
                    self.units.append(_Unit(effects, len(self.units), chunk))
                    chunk, size = [], 0
                chunk.append(key)
                size += section_size
            self.units.append(_Unit(effects, len(self.units), chunk))
        self.units.sort(key=lambda unit: (-promoted.get(unit.keys[0], 0), -len(unit.users),
                                          -self._gated_size(unit.keys), sorted(unit.users),
                                          unit.serial))
        self.unit_of = {key: unit.keys[0] for unit in self.units for key in unit.keys}
        self.filler = sorted(
            (s.key for s in flash_sections(program.sections)
             if s.key not in members and s.key not in reserved and not FRAME_ENTRY.search(s.name)
             and s.name.startswith((".text.hot", ".text.unlikely"))),
            key=lambda k: (-program.by_key[k].size, k[1], k[0]))
        self.lines = {effect: [0] * CACHE_SETS for effect in hot_sets}
        self.last = {effect: -1 for effect in hot_sets}

    def _span(self, key: tuple[Origin, str], at: int) -> tuple[int, int]:
        begin = align_up(at, self.alignments[key])
        return begin, begin + self.program.by_key[key].size

    def _gated_size(self, keys: list[tuple[Origin, str]]) -> int:
        return sum(self.program.by_key[key].size for key in keys if key in self.gates)

    def _gated_lines(self, keys, at: int) -> tuple[list[tuple[int, frozenset[str]]], int]:
        """(line, gating effects) of every gated section of `keys` placed from `at`."""
        lines: list[tuple[int, frozenset[str]]] = []
        for key in keys:
            begin, at = self._span(key, at)
            effects = self.gates.get(key)
            if effects:
                lines.extend((line, effects) for line in lines_of(begin, at - begin))
        return lines, at

    def _fits(self, keys, at: int) -> bool:
        lines, _ = self._gated_lines(keys, at)
        added: dict[tuple[str, int], int] = {}
        counted: dict[str, int] = {}
        for line, effects in lines:
            for effect in effects:
                if line == self.last[effect] or counted.get(effect) == line:
                    continue
                counted[effect] = line
                index = line % CACHE_SETS
                total = added.get((effect, index), 0) + 1
                added[(effect, index)] = total
                if self.lines[effect][index] + total > MAX_LINES_PER_SET:
                    return False
        return True

    def _shift_phases(self, keys) -> int:
        """Bit mask of positive shifts that can fit line-aligned translations."""
        phases = (1 << CACHE_SETS) - 2
        if any(CACHE_LINE_BYTES % self.alignments[key] for key in keys):
            return phases
        lines, _ = self._gated_lines(keys, self.address)
        gated: dict[str, set[int]] = {}
        for line, effects in lines:
            for effect in effects:
                gated.setdefault(effect, set()).add(line)
        for effect, effect_lines in gated.items():
            need = Counter(line % CACHE_SETS for line in effect_lines)
            blocked = {
                count: sum(1 << index for index, used in enumerate(self.lines[effect])
                           if used + count > MAX_LINES_PER_SET)
                for count in set(need.values())
            }
            for index, count in need.items():
                mask = blocked[count]
                phases &= ~((mask >> index) | (mask << (CACHE_SETS - index)))
                if not phases:
                    return 0
        return phases

    def _shift(self, keys) -> int | None:
        """Fewest whole lines to advance before the gated code of `keys` fits."""
        if self._fits(keys, self.address):
            return 0
        phases = self._shift_phases(keys)
        while phases:
            bit = phases & -phases
            shift = bit.bit_length() - 1
            if self._fits(keys, self.address + shift * CACHE_LINE_BYTES):
                return shift
            phases ^= bit
        return None

    def _place(self, keys) -> None:
        at = self.address
        for key in keys:
            self.placed[key] = self._span(key, at)
            at = self.placed[key][1]
        lines, end = self._gated_lines(keys, self.address)
        for line, effects in lines:
            for effect in effects:
                if line != self.last[effect]:
                    self.lines[effect][line % CACHE_SETS] += 1
                    self.last[effect] = line
        self.order.extend(keys)
        self.address = end

    def violations(self) -> tuple[int, set[tuple[Origin, str]]]:
        """Lines over the bound across effects, and the units holding them."""
        over = 0
        units: set[tuple[Origin, str]] = set()
        for effect, counts in self.lines.items():
            full = {index for index, count in enumerate(counts)
                    if count > MAX_LINES_PER_SET}
            over += sum(counts[index] - MAX_LINES_PER_SET for index in full)
            for key in self.hot_sets[effect].gated if full else ():
                begin, end = self.placed[key]
                if any(line % CACHE_SETS in full for line in lines_of(begin, end - begin)):
                    units.add(self.unit_of[key])
        return over, units

    def _gap_unit(self, users: frozenset[str], gap: int) -> int | None:
        """Largest other unit that fits here within `gap` bytes, sharers first."""
        best = None
        for index in range(1, len(self.units)):
            unit = self.units[index]
            keys = unit.keys
            end = self.address
            for key in keys:
                end = self._span(key, end)[1]
            if end - self.address > gap or not self._fits(keys, self.address):
                continue
            rank = (-len(unit.users & users), -(end - self.address), index)
            if best is None or rank < best[0]:
                best = (rank, index)
        return None if best is None else best[1]

    def _gap_filler(self, gap: int) -> tuple[Origin, str] | None:
        for key in self.filler:
            if self._span(key, self.address)[1] - self.address <= gap:
                return key
        return None

    def _fill(self, end: int) -> None:
        """Filler sections up to `end`, then padding bytes to reach it."""
        while (filler := self._gap_filler(end - self.address)) is not None:
            self.filler.remove(filler)
            self._place([filler])
        if end > self.address:
            self.order.append(end - self.address)
            self.address = end

    def _prefer_nearer(self, shift: int) -> bool:
        """Retry the gap with single sections, then prefer the nearest fitting one."""
        if any(len(unit.keys) > 1 for unit in self.units):
            self.units = [_Unit(unit.users, unit.serial, [key])
                          for unit in self.units for key in unit.keys]
            return True
        best = 0
        for index in range(1, len(self.units)):
            distance = self._shift(self.units[index].keys)
            if distance is not None and distance < shift:
                best, shift = index, distance
                if not shift:
                    break
        if not best:
            return False
        self.units.insert(0, self.units.pop(best))
        return True

    def run(self, *, compact: bool = False) -> list[tuple[Origin, str] | int]:
        while self.units:
            unit = self.units[0]
            keys = unit.keys
            shift = self._shift(keys)
            if shift is None and len(keys) > 1:
                half = len(keys) // 2
                self.units[0:1] = [
                    _Unit(unit.users, unit.serial, keys[:half]),
                    _Unit(unit.users, unit.serial, keys[half:]),
                ]
                continue
            if not shift:
                self._place(keys)
                self.units.pop(0)
                continue
            gap = shift * CACHE_LINE_BYTES
            index = self._gap_unit(unit.users, gap)
            if index is not None:
                self._place(self.units.pop(index).keys)
                continue
            if compact and self._prefer_nearer(shift):
                continue
            self._fill(self.address + gap)
        return self.order


def _plan_hot(program: Program, hot_sets: dict[str, EffectHotSet],
              alignments: dict[tuple[Origin, str], int], start: int,
              reserved: frozenset[tuple[Origin, str]]) -> _Planner:
    """Planner holding the gated sections, filler and padding byte counts from `start`.

    Every hot-set member groups into units by the set of effects whose hot sets
    hold it, in the first such effect's depth-first call order, split at one
    cache way, so each call subtree stays contiguous. Units go most-shared first,
    then largest gated code first: a unit whose gated code fits at the current
    address is placed there; otherwise the gap to the nearest address where it
    fits is filled with another unit that fits, sharers first, else with hot or
    cold flash sections outside every hot set, `reserved` and `FRAME_ENTRY`,
    largest first, and padding to that address, so filler sizes never move a
    hot set. A unit with no fitting address splits in two; a single section
    with none is placed where it is.
    While lines exceed the bound, the plan repeats with the units holding them
    moved ahead, up to `PLAN_ROUNDS` times; the plan with fewest such lines wins.
    """
    promoted: dict[tuple[Origin, str], int] = {}
    best: tuple[int, _Planner] | None = None
    for _ in range(PLAN_ROUNDS):
        planner = _Planner(program, hot_sets, alignments, start, promoted, reserved)
        planner.run()
        over, units = planner.violations()
        if best is None or over < best[0]:
            best = (over, planner)
        if not over:
            break
        for unit in units:
            promoted[unit] = promoted.get(unit, 0) + 1
    return best[1]


def plan_layout(program: Program, hot_sets: dict[str, EffectHotSet],
                warm: list[tuple[Origin, str]], warm_sets: dict[str, EffectHotSet],
                alignments: dict[tuple[Origin, str], int], start: int
                ) -> tuple[list[tuple[Origin, str] | int], list[tuple[Origin, str] | int]]:
    """Hot order from `start` as `_plan_hot` makes it with `warm` reserved, then the warm order.

    The warm order plans `warm_sets` the same way from the end of the hot code,
    against each effect's hot lines and with the remaining filler, so warm code
    takes the cache sets its effects' gated hot code leaves free. Warm sections
    no effect reaches follow in link order. If padding consumes a whole cache way,
    retry with individual warm sections at the nearest available cache phases
    and keep the order that wastes fewer bytes.
    """
    hot = _plan_hot(program, hot_sets, alignments, start, frozenset(warm))

    def warm_order(compact: bool) -> list[tuple[Origin, str] | int]:
        planner = _Planner(program, warm_sets, alignments, hot.address, {})
        planner.filler = list(hot.filler)
        for effect in planner.lines.keys() & hot.lines.keys():
            planner.lines[effect] = list(hot.lines[effect])
            planner.last[effect] = hot.last[effect]
        order = planner.run(compact=compact)
        order.extend(key for key in warm if key not in planner.placed)
        return order

    def padding(order: list[tuple[Origin, str] | int]) -> int:
        return sum(entry for entry in order if isinstance(entry, int))

    order = warm_order(False)
    if padding(order) >= CACHE_WAY_BYTES:
        order = min(order, warm_order(True), key=padding)
    return hot.order, order


def render_fragment(program: Program, order: list[tuple[Origin, str] | int], end: int,
                    subject: str = "hot code layout") -> str:
    """Linker-script statements placing `order`, then an end-address check.

    An integer entry of `order` is that many padding bytes.
    """
    out = ["/* Generated by tools/hot_layout.py from the probe link. */"]
    for key in order:
        if isinstance(key, int):
            out.append(f". += 0x{key:x};")
            continue
        section = program.by_key[key]
        origin = section.origin
        if origin.member:
            out.append(f"*{origin.archive}:{origin.member}({section.name})")
        else:
            out.append(f"*{_basename(origin.path)}({section.name})")
    out.append(f"ASSERT(ABSOLUTE(.) == 0x{end:08x}, "
               f"\"{subject} differs from its plan\");")
    return "\n".join(out) + "\n"


def placed(program: Program, entries: list[tuple[Origin, str] | int],
           alignments: dict[tuple[Origin, str], int], at: int):
    """(section, address) of each section of `entries` placed from `at`."""
    for key in entries:
        if isinstance(key, int):
            at += key
        else:
            at = align_up(at, alignments[key])
            yield key, at
            at += program.by_key[key].size


def planned_end(program: Program, order: list[tuple[Origin, str] | int],
                alignments: dict[tuple[Origin, str], int], start: int) -> int:
    """Address after the last entry of `order` placed from `start`."""
    at = start
    for key in order:
        if isinstance(key, int):
            at += key
        else:
            at = align_up(at, alignments[key]) + program.by_key[key].size
    return at


# ---------------------------------------------------------------------------
# Toolchain driving
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class Toolchain:
    """Paths of the binutils this module runs."""

    objdump: str
    readelf: str

    @classmethod
    def beside(cls, compiler: str, search_path: str | None = None) -> Toolchain:
        """Binutils next to an `arm-none-eabi-gcc`/`g++` named by path or PATH."""
        tools = cls(sibling_tool(compiler, "objdump", search_path),
                    sibling_tool(compiler, "readelf", search_path))
        for tool in (tools.objdump, tools.readelf):
            if not Path(tool).is_file() and not shutil.which(tool, path=search_path):
                raise LayoutError(f"no binutils tool at {tool}")
        return tools

    def run(self, args: list[str]) -> str:
        """Stdout of one tool invocation."""
        result = subprocess.run(args, capture_output=True, text=True,
                                encoding="utf-8", errors="replace", check=False)
        if result.returncode:
            raise LayoutError(f"{' '.join(args[:2])} failed: {result.stderr.strip()}")
        return result.stdout


def _linker_range(symbols: dict[str, int], begin: str, end: str,
                  what: str) -> tuple[int, int] | None:
    if begin not in symbols and end not in symbols:
        return None
    if begin not in symbols or end not in symbols:
        raise LayoutError(f"incomplete {what} range: {begin}, {end}")
    if not FLASH_START <= symbols[begin] <= symbols[end]:
        raise LayoutError(f"invalid {what} range: {begin}, {end}")
    return symbols[begin], symbols[end]


def startup_ranges(symbols: dict[str, int]) -> tuple[tuple[int, int], ...]:
    """Explicit startup graph ranges, or none for links without the metadata."""
    ranges = (_linker_range(symbols, begin, end, "startup")
              for begin, end in STARTUP_RANGE_SYMBOLS)
    return tuple(r for r in ranges if r is not None)


def column_range(symbols: dict[str, int]) -> tuple[int, int] | None:
    """The linker's column-rate route range, or None for links without it."""
    return _linker_range(symbols, *COLUMN_RANGE_SYMBOLS, "column")


def load_program(tools: Toolchain, elf: str, map_path: str) -> tuple[Program, dict[str, int]]:
    """Program model and map symbols of a linked image."""
    sections, symbols = parse_map(Path(map_path).read_text(encoding="utf-8", errors="replace"))
    symbol_table = tools.run([tools.readelf, "-sW", elf])
    functions = parse_functions(symbol_table)
    references, data = parse_references(tools.run(
        [tools.objdump, "-d", "--no-show-raw-insn", "-j", FLASH_OUTPUT,
         "-j", ITCM_REGION, elf]), {f.address for f in functions})
    objects = parse_objects(symbol_table)
    try:
        words = read_words(Path(elf).read_bytes(), objects)
    except ElfFormatError as exc:
        raise LayoutError(f"{elf}: {exc}") from exc
    contents = {start: (size, words[start]) for start, size in objects if start in words}
    return Program(functions, sections, references, data, contents, startup_ranges(symbols)), symbols


def load_alignments(tools: Toolchain, keys: set[tuple[Origin, str]],
                    root: str) -> dict[tuple[Origin, str], int]:
    """Alignment of every section in `keys`, read from its input file."""
    alignments: dict[tuple[Origin, str], int] = {}
    for path in sorted({key[0].path for key in keys}):
        resolved = path if os.path.isabs(path) else os.path.join(root, path)
        alignments.update(parse_section_alignments(
            tools.run([tools.objdump, "-h", "-w", resolved]), path))
    missing = sorted(key[1] for key in keys if key not in alignments)
    if missing:
        raise LayoutError(f"no section alignment for {missing[0]} "
                          f"(+{len(missing) - 1} more)")
    return alignments


def section_owners(*groups):
    """Effects sharing each ranked section, including their column checks."""
    owners = {}
    for sets in groups:
        for effect, group in sets.items():
            for _, key in group.ranked:
                owners.setdefault(key, set()).add(gate_effect(effect))
    return owners


def gate_owners(hot_sets):
    """Gates that measure each gated section."""
    owners = {}
    for gate, group in hot_sets.items():
        for key in group.gated:
            owners[key] = owners.get(key, frozenset()) | {gate}
    return owners


def section_addresses(program, order, alignments, start):
    """Section starts after explicit padding and input alignment."""
    return dict(placed(program, order, alignments, start))


def group_sampling_callbacks(program: Program, hot_sets: dict[str, EffectHotSet],
                             order: list[tuple[Origin, str] | int],
                             alignments: dict[tuple[Origin, str], int], start: int,
                             *, trailing: str = "") -> None:
    """Keep repeated sample callbacks together and move optional work to an edge.

    The caller of Ornament is inactive on unornamented holds. Prefer putting
    that callback over cache indices used by direct flash veneers in the
    remaining column path. This is a probe-link estimate, not a miss count.
    Preserve common callback order, gate membership and total occupied span.
    Leave shared groups or ambiguous optional paths in the original order.
    """
    owners = section_owners(hot_sets)
    for effect, hot in hot_sets.items():
        if effect.endswith(".columns"):
            continue
        callbacks = {key for _, key in hot.ranked
                     if "._ZZ" in key[1] and "sample_impl" in mangled_identifiers(key[1])}
        if len(callbacks) < 2 or any(owners[k] != {effect} for k in callbacks):
            continue
        indices = [i for i, key in enumerate(order) if key in callbacks]
        if len(indices) != len(callbacks) or indices[-1] - indices[0] + 1 != len(indices):
            continue
        if any(0 < len(callbacks.intersection(g.gated)) < len(callbacks)
               for g in hot_sets.values()):
            continue
        left, right = indices[0], indices[-1] + 1
        group = order[left:right]
        optional = [k for k in group if any(
            "Ornament" in program.identifiers[a]
            for a in program.calls.get(program.by_key[k].address, ()))]
        if len(optional) != 1:
            continue
        phase = hot_sets.get(effect + ".columns", hot)
        if not callbacks.issubset(phase.gated):
            continue
        key = optional[0]
        common = [k for k in group if k != key]
        roots = {program.by_key[k].address for k in phase.gated if k != key}
        roots.update(f.address for f in program.functions
                     if "17shade_column_time" in f.name
                     and program.identifiers[f.address].intersection(effect_identifiers(effect)))
        stubs = program.veneer_sets(roots)
        if not stubs:
            continue
        at = planned_end(program, order[:left], alignments, start)
        end = planned_end(program, group, alignments, at)

        def clear_stubs(entries):
            if planned_end(program, entries, alignments, at) != end:
                return -1
            covered = {line % CACHE_SETS
                       for k, begin in section_addresses(program, entries, alignments, at).items()
                       if k != key for line in lines_of(begin, program.by_key[k].size)}
            return len(stubs - covered)

        # A qualified full-image recipe can preserve the measured edge when
        # new departure code changes the probe's veneer locations.
        if effect == trailing and clear_stubs(common + optional) >= 0:
            order[left:right] = common + optional
        else:
            order[left:right] = max((group, common + optional, optional + common), key=clear_stubs)


def group_shared_shaders(program: Program, hot_sets: dict[str, EffectHotSet],
                         order: list[tuple[Origin, str] | int],
                         alignments: dict[tuple[Origin, str], int], start: int,
                         *, measured: str = "") -> None:
    """Keep a private shared shader behind the alternatives it does not execute.

    A gap filled with ungated work can separate two shader specializations.
    Move the second cluster before the gap, keeping fallback callees together.
    Do this only where the repeated shader escapes direct flash veneers and
    no gated section outside the effect moves. Recheck the original bound.
    """
    gates = gate_owners(hot_sets)
    owners = section_owners(hot_sets)
    for effect, hot in hot_sets.items():
        shaders = [k for k in hot.gated if "shade_shared" in mangled_identifiers(k[1])]
        if len(shaders) != 1:
            continue
        shader = shaders[0]
        ordinary = [k for k in hot.gated if "shade" in mangled_identifiers(k[1])]
        if len(ordinary) != 1 or owners.get(shader) != {effect}:
            continue
        index = order.index(shader)
        left, right = index, index + 1
        while left and owners.get(order[left - 1]) == {effect}:
            left -= 1
        while right < len(order) and owners.get(order[right]) == {effect}:
            right += 1
        previous = order.index(ordinary[0])
        if previous >= left or any(gates.get(k, {effect}) != {effect}
                                   for k in order[left:right]):
            continue
        gap = left
        while gap > previous and order[gap - 1] not in gates:
            gap -= 1
        if gap == left or any(isinstance(k, int) for k in order[gap:right]):
            continue
        run = [k for k in order[left:right] if k != shader] + [shader]
        candidate = run + order[gap:left]
        at = planned_end(program, order[:gap], alignments, start)
        end = planned_end(program, candidate, alignments, at)
        if end != planned_end(program, order[gap:right], alignments, at):
            continue
        stubs = program.veneer_sets([program.by_key[shader].address])

        def conflicts(entries):
            begin = section_addresses(program, entries, alignments, at)[shader]
            lines = lines_of(begin, program.by_key[shader].size)
            return len(stubs & {line % CACHE_SETS for line in lines})

        if effect != measured and conflicts(candidate) >= conflicts(order[gap:right]):
            continue
        trial = order[:gap] + candidate + order[right:]
        addresses = section_addresses(program, trial, alignments, start)
        try:
            check_gate_lines({effect: hot.gated}, addresses, program)
        except RecipeDrift:
            continue
        order[gap:right] = candidate


class RecipeDrift(Exception):
    """A measured interval no longer fits the current reference plan."""


def input_name(key) -> str:
    origin, name = key
    path = origin.path.replace("\\", "/")
    package = re.search(r"(?:^|/)lib[0-9a-fA-F]{3}/(.+)$", path)
    if package:
        path = "lib/" + package[1]
    elif origin.member:
        path = origin.archive
    elif "/src/" in path:
        path = "src/" + path.partition("/src/")[2]
    elif path.startswith("/") or re.match(r"^[A-Za-z]:/", path):
        path = "/".join(path.split("/")[-2:])
    return "|".join((path, origin.member, name))


#: Archives consumed before the cold fragment.
COLD_EXCLUDED_LIBRARIES = frozenset({
    "libm.a", "libc_nano.a", "libstdc++_nano.a", "libg_nano.a", "libgcc.a",
})


def input_digest(name: str) -> str:
    """Digest that identifies the input section called `name` in a recipe."""
    return hashlib.sha256(name.encode()).hexdigest()


def flash_sections(sections):
    """Input sections in the flash output, without linker stubs."""
    return (s for s in sections if s.output == FLASH_OUTPUT and not s.origin.is_stub)


def flash_keys(program):
    """Keys of the input sections in the flash output, without linker stubs."""
    return {s.key for s in flash_sections(program.sections)}


def probe_intermediate(program, start):
    """Probe-order library, constructor and init selectors after the warm fragment."""
    return tuple(s.key for s in sorted(flash_sections(program.sections), key=lambda sec: sec.address)
                 if s.address >= start
                 and ((s.origin.archive in COLD_EXCLUDED_LIBRARIES
                       and (s.name == ".text" or s.name.startswith(".text.")))
                      or (s.name.startswith(".text.") and "construct_effect" in s.name)
                      or (s.name.startswith(".text._ZN") and s.name.endswith("4initEv"))))


def cold_sections(program, used):
    """Cold wildcard inputs left after the hot, warm and intermediate blocks."""
    return [s.key for s in sorted(flash_sections(program.sections), key=lambda sec: sec.address)
            if s.key not in used and s.name.startswith(".text.unlikely")
            and "construct_effect" not in s.name and s.origin.archive not in COLD_EXCLUDED_LIBRARIES]


def layout_bounds(program, zones, alignments, start, probe_inter, cold_offset=None):
    """Warm end, cold start and cold end after linker input consumption."""
    hot_end = planned_end(program, zones["hot"], alignments, start)
    warm_end = planned_end(program, zones["warm"], alignments, hot_end)
    used = set(zones["hot"]) | set(zones["warm"])
    remaining = [key for key in probe_inter if key not in used]
    cold_start = (planned_end(program, remaining, alignments, warm_end)
                  if cold_offset is None else warm_end + cold_offset)
    cold_end = planned_end(program, zones["cold"], alignments, cold_start)
    return warm_end, cold_start, cold_end


def stub_group_bytes(recipe, spec=None) -> int:
    """Resolve the linker stub group size, including any search override."""
    group = recipe.get("stub_group_bytes", STUB_GROUP_BYTES)
    if spec is not None:
        group = spec.get("stub_group_bytes", group)
    if type(group) is not int or not 1 <= group <= STUB_GROUP_BYTES:
        raise LayoutError("invalid stub_group_bytes")
    return group


def phase_locks(start: int, warm_end: int, cold_end: int) -> dict[str, int]:
    """Cache phases of the zone boundaries that a Schema 2 recipe fixes."""
    return {
        "hot_start_mod_16k": start % CACHE_WAY_BYTES,
        "warm_end_mod_16k": warm_end % CACHE_WAY_BYTES,
        "cold_end_mod_16k": cold_end % CACHE_WAY_BYTES,
    }


def _validate_complete_recipe(recipe):
    """Validate Schema 2 syntax independently of the current probe."""
    zones = recipe.get("zones")
    inputs = recipe.get("inputs")
    locks = recipe.get("phase_locks")
    if (not isinstance(inputs, dict) or not isinstance(zones, dict)
            or set(zones) != set(ZONES) or not isinstance(locks, dict)):
        raise LayoutError("Schema 2 requires inputs, hot/warm/cold zones and phase_locks")
    names = phase_locks(0, 0, 0)
    _check_keys(locks, names.keys(), "phase lock")
    for name in names:
        if type(locks.get(name)) is not int or not 0 <= locks[name] < CACHE_WAY_BYTES:
            raise LayoutError(f"invalid phase lock {name}")
    labels = []
    for entries in zones.values():
        if not isinstance(entries, list):
            raise LayoutError("zone must be a list")
        for entry in entries:
            if isinstance(entry, str):
                labels.append(entry)
            elif type(entry) is not int or entry <= 0:
                raise LayoutError("zone padding must be a positive integer")
    if len(labels) != len(inputs) or set(labels) != set(inputs):
        raise LayoutError("zones must contain each input exactly once")
    for label, info in inputs.items():
        if (not isinstance(info, (tuple, list)) or len(info) != 4 or not isinstance(info[0], str)
                or type(info[1]) is not int or type(info[2]) is not int or not isinstance(info[3], list)):
            raise LayoutError(f"invalid fingerprint for {label}")


_COMMON_RECIPE_KEYS = frozenset({
    "schema", "inputs", "solver_version", "stub_group_bytes", "stub_order", "placement_sha256",
})
#: Top-level recipe keys by schema, including the metadata that search and qualification write.
RECIPE_KEYS = {
    1: _COMMON_RECIPE_KEYS | {"intervals", "allow_gated", "departure"},
    2: _COMMON_RECIPE_KEYS | {"zones", "phase_locks"},
}
DEPARTURE_KEYS = frozenset({
    "effect", "shared_shader", "inputs", "bundle", "tail", "steady", "intervals", "relocations",
})
STEADY_KEYS = frozenset({"inputs", "blocks", "order"})


def _check_keys(section, known, name) -> None:
    """Raise unless every key of the recipe section called `name` is in `known`."""
    unknown = sorted(section.keys() - known)
    if unknown:
        raise LayoutError(f"unknown {name} keys: {', '.join(unknown)}")


def check_recipe_keys(recipe) -> None:
    """Raise unless the schema of `recipe` is supported and defines every top-level key."""
    schema = recipe.get("schema")
    if type(schema) is not int or schema not in RECIPE_KEYS:
        raise LayoutError("unsupported Phantasm recipe schema")
    _check_keys(recipe, RECIPE_KEYS[schema], "recipe")


def recipe_inputs(recipe, program, alignments, owners, gated):
    check_recipe_keys(recipe)
    if recipe["schema"] == 2:
        _validate_complete_recipe(recipe)
    else:
        for side in ("before", "after"):
            items = [name for group in recipe["intervals"] for name in group[side]]
            if sorted(items) != sorted(recipe["inputs"]):
                raise LayoutError(f"recipe {side} must contain every input exactly once")
    allow_gated = recipe["schema"] == 2 or bool(recipe.get("allow_gated", False))
    return _input_keys(recipe["inputs"], input_index(program, alignments), program, alignments,
                       owners, () if allow_gated else gated)


def input_index(program, alignments):
    found = {}
    for s in program.sections:
        if s.output != FLASH_OUTPUT or s.key not in alignments:
            continue
        digest = input_digest(input_name(s.key))
        found[digest] = s.key if digest not in found else None
    return found


def _input_keys(labels, found, program, alignments, owners, forbidden):
    keys = {}
    for label, (digest, size, alignment, effects) in labels.items():
        key = found.get(digest)
        if not key:
            raise RecipeDrift(f"{label}: missing or ambiguous input")
        if (program.by_key[key].size != size or alignments[key] != alignment or
                sorted(owners.get(key, ())) != effects or key in forbidden):
            raise RecipeDrift(f"{label}: changed extent, alignment, ownership or gate")
        keys[label] = key
    if len(set(keys.values())) != len(labels):
        raise LayoutError("duplicate recipe selector")
    return keys


def check_gate_lines(gated_by_effect, addresses, program):
    """Check distinct physical lines of each gate at the proposed addresses."""
    for name, gated in gated_by_effect.items():
        per_set = lines_by_set((addresses[key], program.by_key[key].size) for key in gated)
        for index, lines in per_set.items():
            if len(lines) > MAX_LINES_PER_SET:
                raise RecipeDrift(f"gated set limit exceeded for {name} on cache set {index}")


def complete_order(recipe, keys, program, alignments, reference, start, gated_by_effect,
                   probe_inter, cold_offset=None):
    """Resolve a complete partition with fixed intermediate membership and cache phases."""
    zones = {name: [keys[item] if isinstance(item, str) else item for item in entries]
             for name, entries in recipe["zones"].items()}
    required = {key for entries in reference.values() for key in entries if not isinstance(key, int)}
    if required != set(keys.values()):
        raise RecipeDrift("reference partition changed")
    hot = set(zones["hot"])
    if any(not hot.issuperset(gate) for gate in gated_by_effect.values()):
        raise RecipeDrift("gated section outside hot zone")
    for key in set(zones["cold"]) - set(reference["cold"]):
        if not isinstance(key, int) and not key[1].startswith(".text.unlikely"):
            raise RecipeDrift("non-cold section placed in cold zone")
    used = hot | set(zones["warm"])
    previous = set(reference["hot"]) | set(reference["warm"])
    if (used ^ previous).intersection(probe_inter):
        raise RecipeDrift("intermediate input membership changed")
    warm_end, _, cold_end = layout_bounds(program, zones, alignments, start, probe_inter, cold_offset)
    if recipe["phase_locks"] != phase_locks(start, warm_end, cold_end):
        raise RecipeDrift("cache phase changed")
    addresses = section_addresses(program, zones["hot"], alignments, start)
    check_gate_lines(gated_by_effect, addresses, program)
    return zones


def interval_entries(program, alignments, zone, anchor, old, new, at):
    """Return the entries that replace `old` at the cursor `at`, or None if the interval's end would move.

    `at` does not count in the cold zone, where the entries must fit at every phase.
    """
    def end(entries, start):
        return planned_end(program, entries, alignments, start)

    if zone == "cold":
        # The probe has not yet consumed the library and factory selectors.
        period = max(alignments[k] for k in (*old, *new))
        fits = anchor == "previous_end" and all(end(old, at) == end(new, at) for at in range(period))
        return new if fits else None
    gap = align_up(at, alignments[old[0]]) - at if anchor == "first_input" else 0
    entries = [gap, *new] if gap else new
    return entries if end(old, at) == end(entries, at) else None


def recipe_order(recipe, keys, program, alignments, zones, start):
    """Apply all intervals or none. The cold prefix follows linker-selected libraries."""
    def end(entries, at):
        return planned_end(program, entries, alignments, at)

    changes = {name: [] for name in zones}
    for group in recipe["intervals"]:
        zone = group["zone"]
        original = zones[zone]
        old = [keys[k] for k in group["before"]]
        new = [keys[k] for k in group["after"]]
        label = group["before"][0]
        if old[0] not in original or original.count(old[0]) != 1:
            raise RecipeDrift(f"{label}: changed zone")
        i = original.index(old[0])
        if original[i:i + len(old)] != old:
            raise RecipeDrift(f"{label}: changed neighborhood")
        anchor = group["anchor"]
        if anchor not in ("first_input", "previous_end"):
            raise LayoutError(f"unknown recipe anchor {anchor}")
        at = 0
        if zone != "cold":
            at = end(original[:i], start if zone == "hot" else end(zones["hot"], start))
        entries = interval_entries(program, alignments, zone, anchor, old, new, at)
        if entries is None:
            reason = "incompatible cold alignment" if zone == "cold" else "changed interval end"
            raise RecipeDrift(f"{label}: {reason}")
        changes[zone].append((i, len(old), entries))
    result = {}
    for zone, original in zones.items():
        trial = original.copy()
        for i, count, new in sorted(changes[zone], reverse=True):
            if zone == "cold" and zone not in result:
                trial = trial[:i + count]
            trial[i:i + count] = new
            result[zone] = trial
        if zone not in result:
            result[zone] = [] if zone == "cold" else trial
    return result


def is_phantasm(sections) -> bool:
    """Whether `sections` include code of the Phantasm sketch."""
    return any(_basename(s.origin.path) == PHANTASM_OBJECT for s in sections)


def recipe_override() -> str | None:
    """Recipe path that the environment substitutes for `SHIPPING_RECIPE`."""
    return os.environ.get(RECIPE_ENV) or None


def _read_recipe(recipe_path: str | Path | None):
    """Parsed recipe at `recipe_path`, or the shipping recipe."""
    path = SHIPPING_RECIPE if recipe_path is None else Path(recipe_path)
    return json.loads(path.read_bytes())


def apply_recipe(program, hot_sets, warm_sets, order, warm_order, alignments, start,
                 recipe_path: str | Path | None = None, *, recipe=None):
    """Return (hot, warm, cold, status). Only "applied" and "applied <detail>" mean full application."""
    if not is_phantasm(program.sections):
        return order, warm_order, [], "not applicable"
    owners = section_owners(hot_sets, warm_sets)
    gated = {key for group in hot_sets.values() for key in group.gated}
    used = set(order) | set(warm_order)
    cold = cold_sections(program, used)
    try:
        if recipe is None:
            recipe = _read_recipe(recipe_path)
        keys = recipe_inputs(recipe, program, alignments, owners, gated)
        zones = {"hot": order, "warm": warm_order, "cold": cold}
        if recipe["schema"] == 2:
            result = complete_order(recipe, keys, program, alignments, zones, start,
                                    {name: hs.gated for name, hs in hot_sets.items()},
                                    probe_intermediate(program, start))
        else:
            result = recipe_order(recipe, keys, program, alignments, zones, start)
    except RecipeDrift as exc:
        return order, warm_order, [], f"reference layout, requalify: {exc}"
    except (OSError, AttributeError, KeyError, TypeError, IndexError, ValueError) as exc:
        raise LayoutError(f"invalid Phantasm recipe: {exc}") from exc
    return result["hot"], result["warm"], result["cold"], "applied"


def phase_intervals(program, groups, order, alignments, start, intervals):
    """Replay private render permutations with fixed extents and unchanged ownership."""
    gates = {name: group.gated for name, group in groups.items()}
    for block in intervals:
        effect = block["effect"]
        roles = block["roles"]
        before, after = block["before"], block["after"]
        if sorted(before) != sorted(roles) or sorted(after) != sorted(roles):
            raise LayoutError("invalid render interval permutation")
        wanted = {key[0] for key in roles.values()}
        candidates = {}
        for i, key in enumerate(order):
            if isinstance(key, int):
                continue
            digest = input_digest(input_name(key))
            if digest in wanted:
                if digest in candidates:
                    raise RecipeDrift(f"{effect}: ambiguous render input")
                candidates[digest] = i
        if len(candidates) != len(roles):
            raise RecipeDrift(f"{effect}: missing render input")
        left = min(candidates.values())
        keys = {}
        for i, role in enumerate(before):
            digest, size, gated = roles[role]
            pos = candidates[digest]
            key = order[pos]
            if pos != left + i or program.by_key[key].size != size:
                raise RecipeDrift(f"{effect}: changed render interval")
            if gate_names(gates, key) != gated:
                raise RecipeDrift(f"{effect}: changed render membership")
            if any(gate_effect(name) != effect and any(k == key for _, k in group.ranked)
                   for name, group in groups.items()):
                raise RecipeDrift(f"{effect}: shared render input")
            keys[role] = key
        at = planned_end(program, order[:left], alignments, start)
        replacement = [keys[role] for role in after]
        if planned_end(program, replacement, alignments, at) != planned_end(
                program, order[left:left + len(before)], alignments, at):
            raise RecipeDrift(f"{effect}: changed render extent")
        order[left:left + len(before)] = replacement


def phase_relocations(program, owners, gates, hot, warm, alignments, start, relocations, *, indexed=None):
    """Replay fixed-extent exchanges after all steady and departure expansions."""
    zones = {"hot": list(hot), "warm": list(warm)}
    bases = {"hot": start, "warm": planned_end(program, hot, alignments, start)}
    gated = {key for group in gates.values() for key in group}
    if indexed is None:
        indexed = input_index(program, alignments)
    for move in relocations:
        inputs = move["inputs"]
        slots = move["slots"]
        if not slots or any(slot["zone"] not in zones for slot in slots):
            raise LayoutError("expected hot or warm relocation slots")
        for side in ("before", "after"):
            names = []
            for slot in slots:
                if not slot[side] or not isinstance(slot["before"][0], str):
                    raise LayoutError("relocation needs an input anchor")
                for entry in slot[side]:
                    if isinstance(entry, str):
                        names.append(entry)
                    elif type(entry) is not int or entry <= 0:
                        raise LayoutError("invalid relocation padding")
            if sorted(names) != sorted(inputs):
                raise LayoutError("relocation must use every input exactly once")
        keys = _input_keys(inputs, indexed, program, alignments, owners, ())
        if move["gates"] != {label: gate_names(gates, k) for label, k in keys.items()}:
            raise RecipeDrift("relocation gate membership changed")
        changes = []
        for slot in slots:
            zone = slot["zone"]
            order = zones[zone]
            before, after = ([keys[e] if isinstance(e, str) else e for e in slot[side]]
                             for side in ("before", "after"))
            if before[0] not in order:
                raise RecipeDrift("relocation anchor changed zone")
            i = order.index(before[0])
            if order[i:i + len(before)] != before:
                raise RecipeDrift("relocation neighborhood changed")
            if any(k in gated and k not in order for k in after):
                raise RecipeDrift("relocation changes gated zone")
            at = planned_end(program, order[:i], alignments, bases[zone])
            if planned_end(program, before, alignments, at) != planned_end(program, after, alignments, at):
                raise RecipeDrift("relocation extent changed")
            changes.append((zone, i, len(before), after))
        for zone, i, count, after in sorted(changes, reverse=True):
            zones[zone][i:i + count] = after
    addresses = section_addresses(program, zones["hot"] + zones["warm"], alignments, start)
    if not gated.issubset(addresses):
        raise RecipeDrift("missing gated relocation input")
    check_gate_lines(gates, addresses, program)
    return zones["hot"], zones["warm"]


def steady_blocks(program, group, alignments, policy, keys):
    """Pack private hot inputs into measured spans without moving adjacent code."""
    spans = {}
    blocks = []
    used = set()
    for block in policy.get("blocks", []):
        members = [keys[label] for label in block["members"]]
        slots = []
        for label, size in block["slots"]:
            key = keys[label]
            if key in spans or type(size) is not int or size <= 0:
                raise LayoutError("invalid steady slot")
            spans[key] = size
            slots.append(key)
        if not slots or not members or len(set(members)) != len(members) or used.intersection(members):
            raise LayoutError("empty or overlapping steady block")
        if not all(key in group.gated for key in members):
            raise RecipeDrift("steady block changed gate membership")
        used.update(members)
        alignment = alignments[slots[0]]
        if (alignments[members[0]] != alignment or any(alignments[key] > alignment for key in members + slots)
                or any(spans[k] % alignment for k in slots[:-1])):
            raise RecipeDrift("steady block changed alignment")
        padding = sum(spans[k] for k in slots) - planned_end(program, members, alignments, 0)
        if padding < 0:
            raise RecipeDrift("steady block exceeds its reserved span")
        blocks.append((slots, members + ([padding] if padding else [])))
    if used != spans.keys():
        raise LayoutError("steady blocks must use every input once")
    return spans, blocks


def order_steady_peers(group, policy, keys):
    """Keep same-depth private callees in measured order on the planning copy."""
    group.order = group.order.copy()
    seen = set()
    for labels in policy.get("order", []):
        peers = [keys[label] for label in labels]
        if not peers or len(set(peers)) != len(peers) or seen.intersection(peers):
            raise LayoutError("empty or overlapping steady order")
        seen.update(peers)
        positions = [i for i, (_, k) in enumerate(group.ranked) if k in peers]
        if (len(positions) != len(peers) or positions[-1] - positions[0] != len(peers) - 1
                or len({group.ranked[i][0] for i in positions}) != 1):
            raise RecipeDrift("steady callees changed neighborhood or depth")
        ranks = sorted(group.order[k] for k in peers)
        for i, key, rank in zip(positions, peers, ranks):
            group.ranked[i] = (group.ranked[i][0], key)
            group.order[key] = rank


def phase_order(program, hot_sets, warm_sets, warm, alignments, start, phase, *, recipe=None):
    """Plan a steady path first and pack measured departure blocks separately."""
    _check_keys(phase, DEPARTURE_KEYS, "departure")
    steady = phase.get("steady", {})
    _check_keys(steady, STEADY_KEYS, "steady")
    owners = section_owners(hot_sets, warm_sets)

    indexed = input_index(program, alignments)
    inputs = steady.get("inputs", {})
    if inputs.keys() & phase["inputs"].keys():
        raise LayoutError("duplicate steady and departure label")
    keys = {}
    for label, (digest, size, alignment) in (phase["inputs"] | inputs).items():
        key = indexed.get(digest)
        if (not key or program.by_key[key].size != size or alignments[key] != alignment
                or owners.get(key, set()) - {phase["effect"]}):
            raise RecipeDrift(f"{label}: changed phase input")
        keys[label] = key
    if (sorted(phase["bundle"] + phase["tail"]) != sorted(phase["inputs"])
            or len(set(keys.values())) != len(keys)):
        raise LayoutError("departure recipe must use each input once")
    bundle = [keys[name] for name in phase["bundle"]]
    tail = [keys[name] for name in phase["tail"]]
    detached = set(bundle + tail)
    if not bundle or not tail:
        raise LayoutError("empty departure placement")
    head = bundle[0]
    private = {label: keys[label] for label in inputs}
    spans, blocks = {}, []
    if steady:
        spans, blocks = steady_blocks(program, hot_sets[phase["effect"]], alignments, steady, private)

    def steady_groups(groups):
        result = {}
        for name, group in groups.items():
            ranked = [(n, k) for n, k in group.ranked if k not in detached]
            retained = [k for k in group.gated if k not in detached]
            result[name] = replace(group, ranked=ranked, gated=retained)
            if name == phase["effect"] and groups is hot_sets:
                order_steady_peers(result[name], steady, private)
                planning.count_budget(result[name])
        return result

    # Leave the actual closures intact. Only the ranking pass uses the steady
    # subset. The final link gate re-walks all paths including departures.
    planning = copy.copy(program)
    align = alignments.copy()
    # The filler search handles a contiguous block as one aligned input.
    align[head] = max(alignments[k] for k in bundle)
    extent = planned_end(program, bundle, alignments, 0)
    planning.by_key = program.by_key.copy()
    planning.by_key[head] = replace(program.by_key[head], size=extent)
    for key, size in spans.items():
        planning.by_key[key] = replace(program.by_key[key], size=size)
    planning.sections = [planning.by_key[s.key] if s.key == head or s.key in spans else s
                         for s in program.sections if s.key not in detached or s.key == head]
    hot = steady_groups(hot_sets)
    timed = steady_groups(warm_sets)
    order, warm_order = plan_layout(planning, hot, [k for k in warm if k not in detached],
                                    timed, align, start)
    group_sampling_callbacks(planning, hot, order, align, start, trailing=phase["effect"])
    group_shared_shaders(planning, hot, order, align, start, measured=phase["shared_shader"])
    order, warm_order, cold, status = apply_recipe(
        planning, hot, timed, order, warm_order, align, start, recipe=recipe)
    if status != "applied" or order.count(head) != 1:
        raise RecipeDrift(f"departure placement unavailable: {status}")
    i = order.index(head)
    previous = planned_end(program, order[:i], alignments, start)
    gap = align_up(previous, align[head]) - previous
    if gap:
        bundle.insert(0, gap)
    if planned_end(program, bundle, alignments, previous) != planned_end(
            planning, [head], align, previous):
        raise RecipeDrift("departure bundle changed extent")
    order[i:i + 1] = bundle
    phase_intervals(program, hot_sets, order, alignments, start, phase.get("intervals", []))
    replacements = []
    for slots, members in blocks:
        if order.count(slots[0]) != 1:
            raise RecipeDrift("steady block missing from hot layout")
        i = order.index(slots[0])
        if order[i:i + len(slots)] != slots:
            raise RecipeDrift("steady block changed neighborhood")
        replacements.append((i, len(slots), members))
    for i, count, members in sorted(replacements, reverse=True):
        order[i:i + count] = members
    warm_order = warm_order + tail
    if phase.get("relocations"):
        order, warm_order = phase_relocations(
            program, owners, {name: group.gated for name, group in hot_sets.items()},
            order, warm_order, alignments, start, phase["relocations"], indexed=indexed)
    return order, warm_order, cold, "applied with separate departure placement"


def measured_order(program, hot_sets, warm_sets, warm, alignments, start, *, recipe_path):
    """Return (hot, warm, cold, status). Only "applied" and "applied <detail>" mean full application."""
    reason = ""
    policy = None
    if is_phantasm(program.sections):
        try:
            policy = _read_recipe(recipe_path)
            if not isinstance(policy, dict):
                raise ValueError("expected a JSON object")
        except (OSError, ValueError) as exc:
            raise LayoutError(f"invalid Phantasm recipe: {exc}") from exc
        try:
            phase = policy.get("departure") if policy.get("schema") == 1 else None
            if phase:
                if phase["effect"] not in hot_sets:
                    raise RecipeDrift("departure effect unavailable")
                return phase_order(program, hot_sets, warm_sets, warm, alignments, start, phase,
                                   recipe=policy)
        except RecipeDrift as exc:
            reason = f", departure not applied, requalify: {exc}"
        except (OSError, AttributeError, KeyError, TypeError, IndexError, ValueError) as exc:
            raise LayoutError(f"invalid departure recipe: {exc}") from exc
    order, warm_order = plan_layout(program, hot_sets, warm, warm_sets, alignments, start)
    group_sampling_callbacks(program, hot_sets, order, alignments, start)
    group_shared_shaders(program, hot_sets, order, alignments, start)
    hot, timed, cold, status = apply_recipe(
        program, hot_sets, warm_sets, order, warm_order, alignments, start, recipe=policy)
    return hot, timed, cold, status + reason


def write_plan(tools: Toolchain, elf: str, map_path: str, effects: list[str],
               fragment: str, root: str, recipe_path: str | Path | None = None) -> str:
    """Write the hot, warm and cold fragments and `RECIPE_STATUS_NAME` from a probe link. Return the status."""
    program, symbols = load_program(tools, elf, map_path)
    if START_SYMBOL not in symbols:
        raise LayoutError(f"probe map defines no {START_SYMBOL}")
    hot_sets = program.hot_sets(effects)
    start = symbols[START_SYMBOL]
    warm = program.warm(hot_sets, column_range(symbols))
    alignments = load_alignments(tools, flash_keys(program), root)
    warm_sets = program.warm_sets(effects, warm, hot_sets)
    order, warm_order, cold, status = measured_order(
        program, hot_sets, warm_sets, warm, alignments, start, recipe_path=recipe_path)
    Path(fragment).with_name(RECIPE_STATUS_NAME).write_text(status + "\n", encoding="utf-8")
    print(f"[hot-layout] Phantasm recipe: {status}")
    end = planned_end(program, order, alignments, start)
    warm_end, _, cold_end = layout_bounds(
        program, {"hot": order, "warm": warm_order, "cold": cold},
        alignments, start, probe_intermediate(program, start))
    Path(fragment).write_text(render_fragment(program, order, end), encoding="utf-8")
    Path(fragment).with_name(WARM_FRAGMENT_NAME).write_text(
        render_fragment(program, warm_order, warm_end, "warm code layout"), encoding="utf-8")
    Path(fragment).with_name(COLD_FRAGMENT_NAME).write_text(
        render_fragment(program, cold, cold_end, "cold code layout"), encoding="utf-8")
    return status


def check(tools: Toolchain, elf: str, map_path: str, effects: list[str],
          expected: list[str], env: str, *, audit=None) -> tuple[list[str], bool]:
    """Gate lines for a linked image and whether it passes."""
    program, symbols = load_program(tools, elf, map_path)
    hot_sets = program.hot_sets(effects)
    missing = [e for e in expected if e not in hot_sets]
    missing.extend(f"{e}.columns" for e in expected if e in COLUMN_CALLEES and f"{e}.columns" not in hot_sets)
    reports = evaluate(program, hot_sets)
    passed = bool(reports) and not missing and all(r.passed for r in reports)
    if audit and passed:
        audit(program, hot_sets, symbols, elf, expected)
    return format_reports(env, reports, missing), passed


def roster(root: str) -> list[str]:
    """Registered effect classes and the stationary bench pattern."""
    text = Path(root, "core/platform/effect_identity.h").read_text(encoding="utf-8")
    return [*parse_effect_list(text), "BenchPattern"]


def phantasm_playlist(root: str) -> list[str]:
    """Effect classes of the Phantasm device playlist."""
    text = Path(root, PHANTASM_PLAYLIST_SOURCE).read_text(encoding="utf-8")
    names = playlist_shows(text)
    if not names:
        raise LayoutError(f"no show rows in {PHANTASM_PLAYLIST_SOURCE}")
    return names


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    commands = parser.add_subparsers(dest="command", required=True)
    check_parser = commands.add_parser("check", help="measure and gate a linked image")
    plan_parser = commands.add_parser("plan", help="write the layout fragments from a probe link")
    for command in (check_parser, plan_parser):
        command.add_argument("--elf", required=True)
        command.add_argument("--map", required=True)
        command.add_argument("--compiler", default=DEFAULT_COMPILER,
                             help="gcc whose sibling binutils to run")
        command.add_argument("--root", default=str(Path(__file__).resolve().parents[1]))
    check_parser.add_argument("--expect", action="append", default=[],
                              help="effect that must have code in the image; "
                                   "'playlist' expands to the Phantasm playlist")
    plan_parser.add_argument("--fragment", required=True, help="fragment path to write")
    plan_parser.add_argument("--recipe", type=Path, help="layout recipe JSON path")
    args = parser.parse_args(argv)
    try:
        tools = Toolchain.beside(args.compiler)
        if args.command == "plan":
            write_plan(tools, args.elf, args.map, roster(args.root), args.fragment, args.root,
                       recipe_path=args.recipe)
            return 0
        expected = []
        for name in args.expect:
            expected.extend(phantasm_playlist(args.root) if name == "playlist" else [name])
        lines, passed = check(tools, args.elf, args.map, roster(args.root), expected,
                              Path(args.elf).stem)
    except (LayoutError, OSError) as exc:
        print(f"hot_layout: {exc}", file=sys.stderr)
        return 2
    print("\n".join(lines))
    return 0 if passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
