#!/usr/bin/env python3
"""Host tests for the hot-code cache layout planner and gate (tools/hot_layout.py).

Run:  python -m unittest discover -s tools/hot_layout_tests
"""

import contextlib
import io
import os
import re
import struct
import subprocess
import sys
import tempfile
import unittest
from dataclasses import replace
from pathlib import Path
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import hot_layout as hl
from elf32 import ElfFormatError
import docs_check as dc
from cpp_roster import PHANTASM_PLAYLIST_SOURCE
from doc_coverage import CPP_LEXEMES

PHANTASM = hl.Origin(r".pio\build\phantasm\src\targets\Phantasm\Phantasm.ino.cpp.o")
LIBM = hl.Origin("C:/toolchain/hard/libm.a", "libm_a-sf_sin.o")
WAY = hl.CACHE_WAY_BYTES


MAP_TEXT = """\
Discarded input sections

 .text.hot._ZN4Cold4goneEv
                0x00000000       0x40 x.o

Linker script and memory map

.text.code      0x60001400    0x9000
 .startup       0x60001400      0x20c .pio\\build\\phantasm\\libFrameworkArduino.a(startup.c.o)
                0x600015e4                ResetHandler
                0x60008000                . = ALIGN (0x20)
                0x60008000                hs_hot_layout_start = .
 .text.hot._ZN8RingSpinILi288ELi144EE10draw_frameEv
                0x60008000      0x120 .pio\\build\\phantasm\\src\\targets\\Phantasm\\Phantasm.ino.cpp.o
                0x60008000                RingSpin<288, 144>::draw_frame()
 .text.sinf     0x60008120       0x80 C:/toolchain/hard\\libm.a(libm_a-sf_sin.o)
 .text.empty    0x600081a0        0x0 x.o
.text.itcm      0x00000000     0x1000 load address 0x601b4124
 .text._ZN6Canvas5flushEv
                0x00000020       0x40 .pio\\build\\phantasm\\src\\targets\\Phantasm\\Phantasm.ino.cpp.o
.text.progmem   0x600f3580       0x10
 .rodata.table  0x600f3580       0x10 x.o
"""


class StubGroup(unittest.TestCase):
    def test_search_overrides_the_recipe_default(self):
        recipe = {"stub_group_bytes": 1}
        self.assertEqual(hl.stub_group_bytes({}), hl.STUB_GROUP_BYTES)
        self.assertEqual(hl.stub_group_bytes(recipe, {}), 1)
        self.assertEqual(hl.stub_group_bytes(recipe, {"stub_group_bytes": 32}), 32)

    def test_recipe_and_override_require_a_bounded_integer(self):
        for value in (None, True, 1.0, 0, hl.STUB_GROUP_BYTES + 1):
            setting = {"stub_group_bytes": value}
            with self.subTest(value=value):
                with self.assertRaises(hl.LayoutError):
                    hl.stub_group_bytes(setting)
                with self.assertRaises(hl.LayoutError):
                    hl.stub_group_bytes({}, setting)


class ParseMap(unittest.TestCase):
    def setUp(self):
        self.sections, self.symbols = hl.parse_map(MAP_TEXT)

    def test_reads_code_sections_after_the_memory_map_marker(self):
        names = [(s.output, s.name) for s in self.sections]
        self.assertEqual(names, [
            (".text.code", ".startup"),
            (".text.code", ".text.hot._ZN8RingSpinILi288ELi144EE10draw_frameEv"),
            (".text.code", ".text.sinf"),
            (".text.itcm", ".text._ZN6Canvas5flushEv")])

    def test_wrapped_line_carries_address_size_and_object(self):
        hot = self.sections[1]
        self.assertEqual((hot.address, hot.size), (0x60008000, 0x120))
        self.assertEqual(hot.origin, hl.Origin(
            r".pio\build\phantasm\src\targets\Phantasm\Phantasm.ino.cpp.o"))

    def test_archive_member_splits_into_archive_and_member(self):
        sinf = self.sections[2]
        self.assertEqual(sinf.origin.member, "libm_a-sf_sin.o")
        self.assertEqual(sinf.origin.archive, "libm.a")

    def test_symbol_assignments(self):
        self.assertEqual(self.symbols["hs_hot_layout_start"], 0x60008000)

    def test_rejects_a_file_without_the_memory_map(self):
        with self.assertRaises(hl.LayoutError):
            hl.parse_map("Discarded input sections\n")


class ParseAlignments(unittest.TestCase):
    def test_object_and_archive_sections(self):
        obj = (
            "x.o:     file format elf32-littlearm\n\nSections:\n"
            "Idx Name          Size      VMA       LMA       File off  Algn  Flags\n"
            "  4 .text.hot._ZN1A1fEv 00000014  00000000  00000000  0000b7dc  2**2"
            "  CONTENTS, ALLOC, LOAD, READONLY, CODE\n"
            "  5 .text.hot._ZN1A1gEv 00000040  00000000  00000000  0000b7f0  2**5"
            "  CONTENTS, ALLOC, LOAD, READONLY, CODE\n")
        self.assertEqual(hl.parse_section_alignments(obj, "x.o"), {
            (hl.Origin("x.o"), ".text.hot._ZN1A1fEv"): 4,
            (hl.Origin("x.o"), ".text.hot._ZN1A1gEv"): 32})
        archive = (
            "In archive libm.a:\n\nlibm_a-sf_sin.o:     file format elf32-littlearm\n\n"
            "Sections:\nIdx Name Size VMA LMA File off Algn Flags\n"
            "  3 .text.sinf    00000190  00000000  00000000  00000034  2**3"
            "  CONTENTS, ALLOC, LOAD, RELOC, READONLY, CODE\n")
        self.assertEqual(hl.parse_section_alignments(archive, "libm.a"),
                         {(hl.Origin("libm.a", "libm_a-sf_sin.o"), ".text.sinf"): 8})


class ParseFunctions(unittest.TestCase):
    def test_clears_the_thumb_bit_and_keeps_the_largest_alias(self):
        text = (
            "   1: 60008001   288 FUNC    GLOBAL DEFAULT    2 _ZN1A4drawEv\n"
            "   2: 60008001     0 FUNC    GLOBAL DEFAULT    2 alias\n"
            "   3: 20000000     4 OBJECT  GLOBAL DEFAULT    3 data\n")
        self.assertEqual(hl.parse_functions(text),
                         [hl.Function("_ZN1A4drawEv", 0x60008000, 288)])


class ParseReferences(unittest.TestCase):
    def test_literals_require_exact_function_starts_but_branches_allow_interiors(self):
        text = ("60008000:\t.word\t0x00000105\n"
                "60008004:\t.word\t0x00000101\n"
                "60008008:\tbl\t104 <callee+0x4>\n")
        code, _ = hl.parse_references(text, {0x100})
        self.assertEqual(code, [(0x60008004, 0x100), (0x60008008, 0x104)])

    def test_branches_literals_and_move_pairs_split_code_from_data(self):
        text = (
            "60008000 <_ZN1A4drawEv>:\n"
            "60008000:\tbl\t60009000 <_ZN1B3runEv>\n"
            "60008004:\tbne.w\t60009100 <_ZN1C3runEv>\n"
            "60008008:\tcbz\tr3, 6000a000 <_ZN1D3runEv>\n"
            "6000800a:\tmovw\tr3, #45057\t@ 0xb001\n"
            "6000800e:\tmovt\tr3, #24576\t@ 0x6000\n"
            "60008012:\tldr\tr0, [pc, #4]\t@ 60008018 <_ZN1A4drawEv+0x18>\n"
            "60008018:\t.word\t0x6000c001\n"
            "6000801c:\t.word\t0x20000ec0\n")
        code, data = hl.parse_references(text)
        self.assertEqual(code, [
            (0x60008000, 0x60009000), (0x60008004, 0x60009100),
            (0x60008008, 0x6000a000), (0x6000800e, 0x6000b000),
            (0x60008018, 0x6000c000)])
        self.assertEqual(data, [(0x6000801c, 0x20000ec0)])


def _elf_with_data_section(size=16):
    elf = bytearray(0xDC)
    elf[:7] = b"\x7fELF\x01\x01\x01"
    struct.pack_into("<I", elf, 0x20, 0x64)
    struct.pack_into("<HHH", elf, 0x2E, 40, 3, 2)
    struct.pack_into("<4I", elf, 0x40, 1, 2, 3, 4)
    names = b"\0.data\0.shstrtab\0"
    elf[0x50:0x50 + len(names)] = names
    struct.pack_into("<IIIIII", elf, 0x64 + 40, 1, 1, 2, 0x60001000, 0x40, size)
    struct.pack_into("<IIIIII", elf, 0x64 + 80, 7, 3, 0, 0, 0x50, len(names))
    return bytes(elf)


class DataObjects(unittest.TestCase):
    def test_read_words_takes_aligned_words_from_the_loaded_section(self):
        self.assertEqual(hl.read_words(_elf_with_data_section(),
                                       [(0x60001004, 8), (0x60002000, 4)]),
                         {0x60001004: [2, 3]})

    def test_read_words_rejects_out_of_file_section_data(self):
        with self.assertRaisesRegex(ElfFormatError, r"\.data section runs past end"):
            hl.read_words(_elf_with_data_section(size=512), [(0x60001004, 8)])

    def test_check_reports_truncated_section_table_as_an_input_error(self):
        tools = mock.Mock(run=mock.Mock(return_value=""))
        with tempfile.TemporaryDirectory() as directory:
            elf, link_map = Path(directory, "image.elf"), Path(directory, "image.map")
            elf.write_bytes(_elf_with_data_section()[:-1])
            link_map.write_text("Linker script and memory map\n", encoding="utf-8")
            with mock.patch.object(hl.Toolchain, "beside", return_value=tools), \
                    contextlib.redirect_stderr(io.StringIO()) as diagnostics:
                self.assertEqual(hl.main(["check", "--elf", str(elf), "--map", str(link_map)]), 2)
        self.assertIn("section header table runs past end", diagnostics.getvalue())

    def _callees(self, words):
        program = _program([
            ("_ZN4Beta4drawEv", 0x60010000, 0x40, ".text.hot._ZN4Beta4drawEv", PHANTASM),
            ("_ZN4Beta6targetEv", 0x60020000, 0x40, ".text.hot._ZN4Beta6targetEv", PHANTASM),
        ], [], data=[(0x60010004, 0x600f0000)], objects={0x600f0000: (4 * len(words), words)})
        return program.edges.get(0x60010000, set())

    def test_pointer_table_reaches_its_functions(self):
        self.assertEqual(self._callees([0x60020001, 0]), {0x60020000})

    def test_function_address_in_a_data_table_is_no_edge(self):
        self.assertEqual(self._callees([0x3F800000, 0x40000000, 0x12345678, 0x60020001]), set())


class EffectNames(unittest.TestCase):
    def test_mangled_identifiers_are_length_prefixed(self):
        found = hl.mangled_identifiers(
            "_ZN4Plot4Mesh16plot_steady_edgeILi288ELi144EZN13HopfFibrationILi288E")
        self.assertTrue({"Plot", "Mesh", "plot_steady_edge", "HopfFibration"} <= found)
        self.assertNotIn("HopfFibrationILi288E", found)

    def test_effect_list_macro_body(self):
        text = ("#define OTHER(X) X(Nope, 1)\n"
                "#define HS_EXAMPLE_LIST(X)  \\\n"
                "  X(LiquidWindows, 60)      \\\n"
                "  X(DreamBalls, cycle<DreamBalls>())\n"
                "  X(After, 1)\n")
        self.assertEqual(hl.parse_effect_list(text, "HS_EXAMPLE_LIST"),
                         ["LiquidWindows", "DreamBalls"])

    def test_playlist_consumers_share_show_rows_in_order(self):
        text = "\n".join([
            "// show(Hidden, 60)",
            "show( Comets , 120) // trailing note",
            "  show(DreamBalls)",
            "exclude(Dynamo)",
            "",
        ])
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, PHANTASM_PLAYLIST_SOURCE)
            path.parent.mkdir(parents=True)
            path.write_text(text, encoding="utf-8")
            self.assertEqual(hl.phantasm_playlist(directory),
                             ["Comets", "DreamBalls"])
        self.assertEqual(dc.phantasm_roster(text), {"Comets", "DreamBalls"})

    def test_missing_macro_raises(self):
        with self.assertRaises(hl.LayoutError):
            hl.parse_effect_list("", "HS_EXAMPLE_LIST")

    def test_playlist_without_show_rows_raises(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, PHANTASM_PLAYLIST_SOURCE)
            path.parent.mkdir(parents=True)
            path.write_text("exclude(Dynamo)\n", encoding="utf-8")
            with self.assertRaises(hl.LayoutError):
                hl.phantasm_playlist(directory)


def _program(functions, references, data=(), objects=None, startup_ranges=()):
    """Program with one input section per function, kind from its section name."""
    sections = []
    for name, address, size, section, origin in functions:
        output = hl.ITCM_OUTPUT if hl.region_for_address(address) == "ITCM" else hl.FLASH_OUTPUT
        sections.append(hl.Section(output, section, origin, address, size))
    return hl.Program([hl.Function(f[0], f[1], f[2]) for f in functions],
                      sections, references, data, objects, startup_ranges)


class StartupRoots(unittest.TestCase):
    def _fixture(self, start, ranges=()):
        return _program([
            ("_ZN5Alpha5startEv", start, 32, ".text._ZN5Alpha5startEv", PHANTASM),
            ("_ZN6Shared5startEv", start + 32, 32, ".text._ZN6Shared5startEv", PHANTASM),
            ("_ZN5Alpha4initEv", 0x60010040, 32, ".text._ZN5Alpha4initEv", PHANTASM),
            ("_ZN6Shared4coldEv", 0x60020000, 64, ".text.unlikely._ZN6Shared4coldEv", PHANTASM),
            ("_ZN6Shared3hotEv", 0x60030000, 96, ".text.hot._ZN6Shared3hotEv", PHANTASM),
            ("_ZN5Alpha4drawEv", 0x60040000, 16, ".text.hot._ZN5Alpha4drawEv", PHANTASM),
        ], [(start + 4, start + 32), (start + 36, 0x60020000),
            (0x60020004, 0x60030000)], startup_ranges=ranges)

    def test_relocation_preserves_descendant_ranking_without_placing_startup(self):
        expected = [(0, ".text.hot._ZN5Alpha4drawEv"),
                    (2, ".text.unlikely._ZN6Shared4coldEv"),
                    (3, ".text.hot._ZN6Shared3hotEv")]
        for start, ranges in ((0x1000, ()), (0x60010000, ((0x60010000, 0x60010040),))):
            with self.subTest(start=start):
                program = self._fixture(start, ranges)
                hot = program.hot_set("Alpha", [])
                self.assertEqual([(level, key[1]) for level, key in hot.ranked], expected)
                self.assertEqual([key[1] for key in hot.gated], [name for _, name in expected])
                self.assertFalse(program.placeable(start))
                self.assertFalse(program.placeable(start + 32))
                self.assertEqual(program.kind[0x60010040], hl.SETUP)
        program = self._fixture(0x60010000)
        self.assertEqual(program.kind[0x60010000], hl.SETUP)
        self.assertEqual([key[1] for key in program.hot_set("Alpha", []).gated],
                         [".text.hot._ZN5Alpha4drawEv"])

    def test_load_program_reads_optional_linker_ranges(self):
        begin, end = hl.STARTUP_RANGE_SYMBOLS[0]
        text = ("Linker script and memory map\n.text.code 0x60010000 0x40\n"
                " .text._ZN5Alpha5startEv 0x60010000 0x20 x.o\n"
                f" 0x60010000 {begin} = .\n 0x60010020 {end} = .\n")
        symbols = "1: 60010001 32 FUNC GLOBAL DEFAULT 2 _ZN5Alpha5startEv\n"
        tools = mock.Mock(run=mock.Mock(side_effect=[symbols, ""]))
        with tempfile.TemporaryDirectory() as directory:
            elf, link_map = Path(directory, "image.elf"), Path(directory, "image.map")
            elf.write_bytes(_elf_with_data_section())
            link_map.write_text(text, encoding="utf-8")
            program, _ = hl.load_program(tools, str(elf), str(link_map))
        self.assertEqual(program.kind[0x60010000], hl.STARTUP)
        self.assertEqual(program.roots(("Alpha",)), [0x60010000])
        self.assertFalse(program.placeable(0x60010000))

    def test_range_metadata_accepts_empty_and_rejects_incomplete_or_reversed_ranges(self):
        begin, end = hl.STARTUP_RANGE_SYMBOLS[0]
        self.assertEqual(hl.startup_ranges({}), ())
        self.assertEqual(hl.startup_ranges({begin: 0x60010000, end: 0x60010000}),
                         ((0x60010000, 0x60010000),))
        with self.assertRaisesRegex(hl.LayoutError, "incomplete startup range"):
            hl.startup_ranges({begin: 0x60010000})
        with self.assertRaisesRegex(hl.LayoutError, "invalid startup range"):
            hl.startup_ranges({begin: 0x60010020, end: 0x60010000})


def synthetic_program(sizes, groups=None, cold_sizes=()):
    functions = [(f"f{i}", 0x60010000 + i * 0x10000, size, f".text.hot.f{i}", PHANTASM)
                 for i, size in enumerate(sizes)]
    functions += [(f"cold{i}", 0x60800000 + i * 0x10000, size,
                   f".text.unlikely.cold{i}", PHANTASM)
                  for i, size in enumerate(cold_sizes)]
    program = _program(functions, [])
    keys = [section.key for section in program.sections[:len(sizes)]]
    groups = groups or [list(range(len(keys)))]
    hot_sets = {}
    for index, members in enumerate(groups):
        selected = [keys[member] for member in members]
        name = str(index)
        hot_sets[name] = hl.EffectHotSet(
            name, list(enumerate(selected)), selected, [],
            {key: order for order, key in enumerate(selected)})
    return program, keys, hot_sets, {section.key: 4 for section in program.sections}


def shared_program():
    functions = []
    address = 0x60010000
    for effect, count in (("Alpha", 9), ("Beta", 9), ("Gamma", 5)):
        for index in range(count):
            name = f"_ZN{len(effect)}{effect}2k{index}Ev"
            functions.append((name, address, 1500, ".text.hot." + name, PHANTASM))
            address += WAY
    shared = "_ZN6Shared4coreEv"
    functions.append((shared, address, 4000, ".text.hot." + shared, PHANTASM))
    references = [(f[1] + 4, address) for f in functions[:-1]]
    return _program(functions, references)


class WarmCode(unittest.TestCase):
    FRAME = "_ZN5Alpha10draw_frameEv"
    LAMBDA = "_ZZN5Alpha10draw_frameEvENKUliE_clEi"

    def _program(self):
        return _program([
            (self.FRAME, 0x60010000, 0x40, ".text.unlikely." + self.FRAME, PHANTASM),
            (self.LAMBDA, 0x60020000, 0x40, ".text.unlikely." + self.LAMBDA, PHANTASM),
            ("_ZN6Shared6columnEv", 0x60030000, 0x40, ".text.unlikely._ZN6Shared6columnEv", PHANTASM),
            ("_ZN6Shared6kernelEv", 0x60040000, 0x40, ".text.hot._ZN6Shared6kernelEv", PHANTASM),
            ("_ZN6Shared8perframeEv", 0x60050000, 0x40, ".text.unlikely._ZN6Shared8perframeEv", PHANTASM),
            ("_ZN6Shared5setupEv", 0x60060000, 0x40, ".text._ZN6Shared5setupEv", PHANTASM),
            ("_ZN4Beta10draw_frameEv", 0x60070000, 0x40, ".text.unlikely._ZN4Beta10draw_frameEv", PHANTASM),
            ("_ZN6Shared4tailEv", 0x60080000, 0x40, ".text.unlikely._ZN6Shared4tailEv", PHANTASM),
        ], [
            (0x60010004, 0x60020000),   # draw_frame -> lambda
            (0x60010008, 0x60050000),   # draw_frame -> per-frame helper
            (0x60020004, 0x60030000),   # lambda -> column helper
            (0x60020008, 0x60060000),   # lambda -> setup code
            (0x60030004, 0x60040000),   # column helper -> hot kernel
            (0x60030008, 0x60070000),   # column helper -> another draw_frame
            (0x60070004, 0x60080000),   # draw_frame -> its own helper
        ])

    def test_draw_path_closure_is_warm_and_stops_at_draw_frames(self):
        program = self._program()
        hot_sets = program.hot_sets(["Alpha"])
        warm = [key[1] for key in program.warm(hot_sets)]
        self.assertEqual(warm, [".text.unlikely." + self.LAMBDA,
                                ".text.unlikely._ZN6Shared6columnEv"])
        self.assertIn(".text.hot._ZN6Shared6kernelEv",
                      {key[1] for _, key in hot_sets["Alpha"].ranked})

    def test_column_range_adds_its_sections_except_hot_set_members_and_stubs(self):
        program = _program([
            ("_ZN5Alpha4drawEv", 0x60010000, 0x40, ".text.hot._ZN5Alpha4drawEv", PHANTASM),
            ("_ZN6Shared4leafEv", 0x60010040, 0x40, ".text.hot._ZN6Shared4leafEv", PHANTASM),
            ("___veneer", 0x60010080, 0x8, ".fini.__stub", hl.Origin("linker stubs")),
            ("_ZN6Shared5routeEv", 0x60010088, 0x40, ".text._ZN6Shared5routeEv", PHANTASM),
            ("_ZN6Shared5afterEv", 0x600100c8, 0x40, ".text._ZN6Shared5afterEv", PHANTASM),
        ], [])
        warm = program.warm(program.hot_sets(["Alpha"]), (0x60010000, 0x600100c8))
        self.assertEqual([key[1] for key in warm],
                         [".text.hot._ZN6Shared4leafEv", ".text._ZN6Shared5routeEv"])

    def test_column_range_metadata(self):
        begin, end = hl.COLUMN_RANGE_SYMBOLS
        self.assertIsNone(hl.column_range({}))
        self.assertEqual(hl.column_range({begin: 0x60010000, end: 0x60010040}),
                         (0x60010000, 0x60010040))
        with self.assertRaisesRegex(hl.LayoutError, "incomplete column range"):
            hl.column_range({end: 0x60010000})

    def test_warm_sets_rank_hot_set_callees_and_seeds_first_hot_sections_leading(self):
        program = _program([
            (self.FRAME, 0x60010000, 0x40, ".text.unlikely." + self.FRAME, PHANTASM),
            (self.LAMBDA, 0x60020000, 0x40, ".text.unlikely." + self.LAMBDA, PHANTASM),
            ("_ZN6Shared6kernelEv", 0x60030000, 0x40, ".text.hot._ZN6Shared6kernelEv", PHANTASM),
            ("_ZN6Shared4rootEv", 0x60040000, 0x40, ".text.unlikely._ZN6Shared4rootEv", PHANTASM),
            ("_ZN6Shared5routeEv", 0x60050000, 0x40, ".text._ZN6Shared5routeEv", PHANTASM),
            ("_ZN6Shared4deepEv", 0x60050040, 0x40, ".text.unlikely._ZN6Shared4deepEv", PHANTASM),
            ("_ZN6Shared4leafEv", 0x60050080, 0x40, ".text.hot._ZN6Shared4leafEv", PHANTASM),
        ], [
            (0x60010004, 0x60030000),   # draw_frame -> hot kernel
            (0x60010008, 0x60020000),   # draw_frame -> lambda
            (0x60020004, 0x60040000),   # lambda -> root-only warm code
            (0x60030004, 0x60050000),   # hot kernel -> routed warm code
            (0x60050004, 0x60050040),   # routed -> cold warm code
            (0x60050008, 0x60050080),   # routed -> hot-section warm code
        ])
        hot_sets = program.hot_sets(["Alpha"])
        warm = program.warm(hot_sets, (0x60050000, 0x600500c0))
        ranked = program.warm_sets(["Alpha"], warm, hot_sets)["Alpha"].gated
        self.assertEqual([key[1] for key in ranked], [
            ".text.hot._ZN6Shared4leafEv", ".text.unlikely." + self.LAMBDA,
            ".text._ZN6Shared5routeEv", ".text.unlikely._ZN6Shared4deepEv",
            ".text.unlikely._ZN6Shared4rootEv"])

    def test_warm_code_takes_the_sets_hot_code_leaves_free(self):
        program, keys, hot_sets, alignments = synthetic_program([32, 32])
        hot = hl._Planner(program, {}, alignments, 0x60008000, {})
        hot.lines = {"0": [hl.MAX_LINES_PER_SET] * hl.CACHE_SETS}
        hot.last = {"0": -1}
        hot.lines["0"][5] = 1
        hot.filler = []
        warm_sets = {"0": hl.EffectHotSet("0", [(0, keys[0])], [keys[0]], [], {keys[0]: 0})}
        with mock.patch.object(hl, "_plan_hot", return_value=hot):
            _, order = hl.plan_layout(program, {}, keys, warm_sets, alignments, 0x60008000)
        self.assertEqual(order, [5 * hl.CACHE_LINE_BYTES, keys[0], keys[1]])

    def test_warm_retry_avoids_repeated_wraps_without_moving_hot_code(self):
        program, keys, warm_sets, alignments = synthetic_program([32] * 4, [[0, 1], [2, 3]])
        hot = hl._Planner(program, {}, alignments, 0x60008000, {})
        hot.filler = []
        for effect, start in (("0", 510), ("1", 508)):
            hot.lines[effect] = [hl.MAX_LINES_PER_SET] * hl.CACHE_SETS
            hot.lines[effect][start:start + 2] = [1, 1]
            hot.last[effect] = -1
        with mock.patch.object(hl, "_plan_hot", return_value=hot):
            prefix, order = hl.plan_layout(program, {}, keys, warm_sets, alignments, hot.address)
        self.assertEqual(prefix, [])
        self.assertEqual(order, [508 * hl.CACHE_LINE_BYTES, keys[2], keys[3], keys[0], keys[1]])

    def test_write_plan_writes_the_warm_fragment_beside_the_hot_one(self):
        program = self._program()
        alignments = {s.key: 4 for s in program.sections}
        symbols = {hl.START_SYMBOL: 0x60008000}
        with tempfile.TemporaryDirectory() as directory, \
                mock.patch.object(hl, "load_program", return_value=(program, symbols)), \
                mock.patch.object(hl, "load_alignments", return_value=alignments):
            fragment = Path(directory, hl.FRAGMENT_NAME)
            hl.write_plan(mock.Mock(), "probe.elf", "probe.map", ["Alpha"], str(fragment), ".")
            hot = fragment.read_text(encoding="utf-8")
            warm = Path(directory, hl.WARM_FRAGMENT_NAME).read_text(encoding="utf-8")
        self.assertIn("(.text.hot._ZN6Shared6kernelEv)", hot)
        self.assertNotIn(self.LAMBDA, hot)
        self.assertEqual(
            [line for line in warm.splitlines() if line.startswith("*")],
            [f"*Phantasm.ino.cpp.o(.text.unlikely.{self.LAMBDA})",
             "*Phantasm.ino.cpp.o(.text.unlikely._ZN6Shared6columnEv)"])
        self.assertIn('ASSERT(ABSOLUTE(.) == 0x600080c0, "warm code layout differs', warm)


class HotSets(unittest.TestCase):
    def setUp(self):
        self.program = _program([
            ("_ZN5Alpha4drawEv", 0x60010000, 0x100, ".text.hot._ZN5Alpha4drawEv", PHANTASM),
            ("___ZN6Shared4walkEv_veneer", 0x60020000, 8, ".text.stub", PHANTASM),
            ("_ZN6Shared4walkEv", 0x00001000, 0x200, ".text._ZN6Shared4walkEv", PHANTASM),
            ("_ZN6Shared6kernelEv", 0x60030000, 0x400, ".text.hot._ZN6Shared6kernelEv", PHANTASM),
            ("_ZN6Shared4coldEv", 0x60040000, 0x80, ".text.unlikely._ZN6Shared4coldEv", PHANTASM),
            ("_ZN6Shared4deepEv", 0x60050000, 0x40, ".text.hot._ZN6Shared4deepEv", PHANTASM),
            ("_ZN6Shared5colderEv", 0x60058000, 0x40, ".text.unlikely._ZN6Shared5colderEv", PHANTASM),
            ("_ZN6Shared5tableEv", 0x60090000, 0x40, ".text.hot._ZN6Shared5tableEv", PHANTASM),
            ("_ZN5Alpha4initEv", 0x60060000, 0x40, ".text._ZN5Alpha4initEv", PHANTASM),
            ("_ZN5Setup4onlyEv", 0x60070000, 0x40, ".text.hot._ZN5Setup4onlyEv", PHANTASM),
            ("sinf", 0x60080000, 0x80, ".text.sinf", LIBM),
        ], [
            (0x60010004, 0x60020000),   # draw -> veneer
            (0x60020004, 0x00001000),   # veneer literal -> walk in ITCM
            (0x00001004, 0x60030000),   # walk -> kernel
            (0x60030004, 0x60040000),   # kernel -> cold
            (0x60040004, 0x60050000),   # cold -> deep
            (0x60040008, 0x60058000),   # cold -> colder
            (0x60030008, 0x60080000),   # kernel -> sinf
            (0x60060004, 0x60070000),   # init -> setup-only hot code
        ], data=[(0x6003000c, 0x600f0004)],   # kernel -> inside a pointer table
           objects={0x600f0000: (8, [0x20000000, 0x60090001])})

    def test_kinds(self):
        kinds = {self.program.by_address[a].name: k for a, k in self.program.kind.items()}
        self.assertEqual(kinds["_ZN5Alpha4drawEv"], hl.HOT)
        self.assertEqual(kinds["___ZN6Shared4walkEv_veneer"], hl.VENEER)
        self.assertEqual(kinds["_ZN6Shared4walkEv"], hl.ITCM)
        self.assertEqual(kinds["_ZN6Shared4coldEv"], hl.COLD)
        self.assertEqual(kinds["_ZN5Alpha4initEv"], hl.SETUP)
        self.assertEqual(kinds["sinf"], hl.LIBRARY)

    def test_closure_ranks_by_depth_then_call_order_and_skips_setup_code(self):
        hot = self.program.hot_set("Alpha", [])
        ranked = [(level, key[1]) for level, key in hot.ranked]
        self.assertEqual(ranked, [
            (0, ".text.hot._ZN5Alpha4drawEv"),
            (2, ".text.hot._ZN6Shared6kernelEv"),
            (3, ".text.unlikely._ZN6Shared4coldEv"),
            (3, ".text.sinf"),
            (3, ".text.hot._ZN6Shared5tableEv"),
            (4, ".text.hot._ZN6Shared4deepEv")])

    def test_gated_set_skips_members_that_would_overflow_the_budget(self):
        budget = hl.GATED_BYTES
        try:
            hl.GATED_BYTES = 0x100 + 0x400 + 0x7f
            hot = self.program.hot_set("Alpha", [])
        finally:
            hl.GATED_BYTES = budget
        self.assertEqual([key[1] for key in hot.gated], [
            ".text.hot._ZN5Alpha4drawEv", ".text.hot._ZN6Shared6kernelEv",
            ".text.hot._ZN6Shared5tableEv"])
        self.assertEqual([key[1] for key in hot.overflow], [
            ".text.unlikely._ZN6Shared4coldEv", ".text.sinf", ".text.hot._ZN6Shared4deepEv"])

    def test_column_callees_match_their_defining_headers(self):
        core = Path(__file__).resolve().parents[2] / "core"
        self.assertLessEqual(hl.COLUMN_CALLEES.keys(), set(hl.roster(str(core.parent))))
        for effect, callees in hl.COLUMN_CALLEES.items():
            for name, header in callees.items():
                with self.subTest(effect=effect, name=name, header=header):
                    source = (core / header).read_text(encoding="utf-8")
                    code = CPP_LEXEMES.sub(" ", source)
                    self.assertIsNotNone(re.search(rf"\b{re.escape(name)}\b", code))

    def test_knotwork_columns_also_gate_deep_shader_callees(self):
        names = ["_ZN8Knotwork17shade_column_timeEv", "_ZN7Pattern11sample_implEv",
                 "_ZN8Pullback21shade_layered_paletteEv",
                 "_ZZN7Pattern11sample_implEvENKUlvE_clEv", "_ZN6Shared4coldEv"]
        kinds = ["hot", "unlikely", "hot", "hot", "unlikely"]
        program = _program([
            (name, 0x60010000 + i * WAY, 0x100, f".text.{kinds[i]}.{name}", PHANTASM)
            for i, name in enumerate(names)
        ], [(0x60010004, 0x6001C000), (0x60010008, 0x60014000),
            (0x60014004, 0x60018000), (0x6001000C, 0x60020000)])
        with mock.patch.object(hl, "GATED_BYTES", 0x100):
            sets = program.hot_sets(["Knotwork"])
        self.assertEqual(len(sets["Knotwork"].gated), 1)
        column = sets["Knotwork.columns"]
        self.assertEqual({key[1] for key in column.gated},
                         {f".text.{kinds[i]}.{names[i]}" for i in range(4)})
        for hot in (sets["Knotwork"], column):
            self.assertEqual(max(hot.order, key=hot.order.get)[1], f".text.hot.{names[3]}")
        self.assertFalse(hl.evaluate(program, {column.effect: column})[0].passed)
        headline = hl.format_reports("phantasm", hl.evaluate(program, sets), [])[0]
        self.assertIn("effects=1 ", headline)
        self.assertIn("column checks=1 ", headline)

    def test_cold_code_is_placed_only_when_hot_code_calls_it(self):
        names = {self.program.by_key[key].name for _, key in self.program.hot_set("Alpha", []).ranked}
        self.assertIn(".text.unlikely._ZN6Shared4coldEv", names)
        self.assertNotIn(".text.unlikely._ZN6Shared5colderEv", names)

    def test_effect_without_code_has_no_hot_set(self):
        self.assertEqual(self.program.hot_sets(["Alpha", "Missing"]).keys(), {"Alpha"})


class Gate(unittest.TestCase):
    def test_three_lines_in_one_set_fail_and_name_the_functions(self):
        program = _program([
            (f"_ZN4Beta{len(n)}{n}Ev", 0x60010000 + i * WAY, 64, f".text.hot._ZN4Beta{len(n)}{n}Ev",
             PHANTASM) for i, n in enumerate(("aa", "bb", "cc"))], [])
        hot_sets = program.hot_sets(["Beta"])
        report, = hl.evaluate(program, hot_sets)
        self.assertEqual((report.worst, report.over_sets, report.passed), (3, 2, False))
        self.assertEqual(report.offenders, ["_ZN4Beta2aaEv", "_ZN4Beta2bbEv", "_ZN4Beta2ccEv"])
        lines = hl.format_reports("phantasm", [report], [])
        self.assertIn("FAIL", lines[0])
        self.assertTrue(any("_ZN4Beta2ccEv" in line for line in lines))

    def test_two_lines_per_set_pass(self):
        program = _program([
            (f"_ZN4Beta{len(n)}{n}Ev", 0x60010000 + i * WAY, 64, f".text.hot._ZN4Beta{len(n)}{n}Ev",
             PHANTASM) for i, n in enumerate(("aa", "bb"))], [])
        report, = hl.evaluate(program, program.hot_sets(["Beta"]))
        self.assertTrue(report.passed)
        self.assertEqual(report.worst, 2)

    def test_missing_expected_effect_fails(self):
        lines = hl.format_reports("profile", [], ["HopfFibration"])
        self.assertIn("FAIL", lines[0])
        self.assertIn("HopfFibration", lines[1])


def _worst(program, keys):
    """Most distinct lines of `keys` mapping to one cache set."""
    per_set = {}
    for key in keys:
        section = program.by_key[key]
        for line in hl.lines_of(section.address, section.size):
            per_set.setdefault(line % hl.CACHE_SETS, set()).add(line)
    return max(len(lines) for lines in per_set.values())


class SamplingGroups(unittest.TestCase):
    def _plan(self, stub_line, shared=False, optional=True, hole=False):
        start = 0x60008000
        functions = []
        for i in range(3):
            name = f"_ZZN5Alpha11sample_implEvENKUliE{i}_clEi"
            functions.append((name, start + 64 * i, 64, ".text.hot." + name, PHANTASM))
        stub = start + WAY + stub_line * hl.CACHE_LINE_BYTES
        functions += [
            ("_ZN8Ornament7nearestEv", start + 192, 32, ".text.hot.lookup", PHANTASM),
            ("__shader_veneer", stub, 8, ".fini.__stub", hl.Origin("linker stubs")),
        ]
        refs = [(start, stub)]
        if optional:
            refs.append((start + 64, start + 192))
        program = _program(functions, refs)
        order = [s.key for s in program.sections[:3]]
        alignments = {k: 4 for k in order}
        hot = hl.EffectHotSet("Alpha", [(0, k) for k in order], list(order))
        sets = {"Alpha": hot}
        if shared:
            sets["Beta"] = hl.EffectHotSet("Beta", [(0, order[0])], [order[0]])
        if hole:
            order.insert(1, 32)
        original = list(order)
        hl.group_sampling_callbacks(program, sets, order, alignments, start)
        return [original.index(k) for k in order]

    def test_prefers_edge_that_keeps_common_callbacks_off_the_veneer(self):
        self.assertEqual(self._plan(0), [1, 0, 2])
        self.assertEqual(self._plan(5), [0, 2, 1])

    def test_preserves_unaffected_or_ambiguous_groups(self):
        self.assertEqual(self._plan(8), [0, 1, 2])
        self.assertEqual(self._plan(5, shared=True), [0, 1, 2])
        self.assertEqual(self._plan(5, optional=False), [0, 1, 2])
        self.assertEqual(self._plan(5, hole=True), [0, 1, 2, 3])


class SharedShaders(unittest.TestCase):
    START = 0x60008000
    ORIGINAL = ["shade", "gap", "fallback", "shade_shared"]
    MOVED = ["shade", "fallback", "shade_shared", "gap"]

    def _plan(self, stub_line, gap_size=64, beta=()):
        """(section names, stub conflicts, planned end) before and after the pass."""
        functions = []
        for i, name in enumerate(self.ORIGINAL):
            mangled = f"_ZN5Alpha{len(name)}{name}Ev"
            size = gap_size if name == "gap" else 64
            functions.append((mangled, self.START + 64 * i, size, ".text.hot." + mangled, PHANTASM))
        stub = self.START + WAY + stub_line * hl.CACHE_LINE_BYTES
        functions.append(("__shader_veneer", stub, 8, ".fini.__stub", hl.Origin("linker stubs")))
        program = _program(functions, [(functions[3][1], stub)])
        order = [s.key for s in program.sections[:4]]
        keys = dict(zip(self.ORIGINAL, order))
        names = {key: name for name, key in keys.items()}
        alignments = {k: hl.CACHE_LINE_BYTES for k in order}
        sets = {}
        for effect, members in (("Alpha", ("shade", "fallback", "shade_shared")), ("Beta", beta)):
            gated = [keys[name] for name in members]
            sets[effect] = hl.EffectHotSet(effect, [(0, k) for k in gated], gated)

        def state():
            at = hl.section_addresses(program, order, alignments, self.START)[keys["shade_shared"]]
            conflicts = sum((line - stub // hl.CACHE_LINE_BYTES) % hl.CACHE_SETS == 0
                            for line in hl.lines_of(at, 64))
            return ([names[k] for k in order], conflicts,
                    hl.planned_end(program, order, alignments, self.START))

        before = state()
        hl.group_shared_shaders(program, sets, order, alignments, self.START)
        return before, state()

    def test_moves_only_to_reduce_stub_conflicts_within_the_same_span(self):
        for stub_line in range(9):
            with self.subTest(stub_line=stub_line):
                (_, conflicts, end), (names, planned, planned_end) = self._plan(stub_line)
                self.assertEqual(names, self.MOVED if conflicts else self.ORIGINAL)
                self.assertLessEqual(planned, conflicts)
                self.assertEqual(planned_end, end)

    def test_escapes_the_conflicting_stub(self):
        before, after = self._plan(6)
        self.assertEqual((before[1], after[1]), (1, 0))

    def test_keeps_the_order_when_the_move_would_change_the_end(self):
        before, after = self._plan(6, gap_size=36)
        self.assertEqual(before[1], 1)
        self.assertEqual(after, before)

    def test_sections_gated_by_another_effect_do_not_move(self):
        for name in ("gap", "fallback", "shade_shared"):
            with self.subTest(name=name):
                before, after = self._plan(6, beta=(name,))
                self.assertEqual(before[1], 1)
                self.assertEqual(after, before)


class Planner(unittest.TestCase):
    def _relocated(self, program, order, start):
        at = start
        for key in order:
            at = (at + 3) // 4 * 4
            program.by_key[key] = replace(program.by_key[key], address=at)
            at += program.by_key[key].size
        return program

    def test_shared_and_private_code_fit_two_lines_per_set(self):
        program = shared_program()
        hot_sets = program.hot_sets(["Alpha", "Beta", "Gamma"])
        self.assertGreater(max(_worst(program, h.gated) for h in hot_sets.values()), 2)
        alignments = {s.key: 4 for s in program.sections}
        order = hl._plan_hot(program, hot_sets, alignments, 0x60008010, frozenset()).order
        self.assertLessEqual({k for h in hot_sets.values() for k in h.gated}, set(order))
        relocated = self._relocated(program, order, 0x60008010)
        self.assertEqual({e: _worst(relocated, h.gated) <= 2 for e, h in hot_sets.items()},
                         {"Alpha": True, "Beta": True, "Gamma": True})

    def test_plan_is_deterministic(self):
        script = (
            "from test_hot_layout import hl, shared_program\n"
            "program = shared_program()\n"
            "hot_sets = program.hot_sets(['Alpha', 'Beta', 'Gamma'])\n"
            "alignments = {s.key: 4 for s in program.sections}\n"
            "print(hl._plan_hot(program, hot_sets, alignments, 0x60008010, frozenset()).order)\n"
        )
        orders = []
        for seed in ("1", "2"):
            result = subprocess.run(
                [sys.executable, "-c", script], cwd=Path(__file__).parent,
                env=dict(os.environ, PYTHONHASHSEED=seed),
                capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            orders.append(result.stdout)
        self.assertEqual(orders[0], orders[1])

    def test_fragment_names_archive_members_and_checks_the_end(self):
        program = _program([
            ("_ZN5Alpha4drawEv", 0x60010000, 0x100, ".text.hot._ZN5Alpha4drawEv", PHANTASM),
            ("sinf", 0x60080000, 0x80, ".text.sinf", LIBM)], [])
        order = [s.key for s in program.sections]
        fragment = hl.render_fragment(program, order, 0x60008180)
        self.assertIn("\n*Phantasm.ino.cpp.o(.text.hot._ZN5Alpha4drawEv)\n", fragment)
        self.assertIn("\n*libm.a:libm_a-sf_sin.o(.text.sinf)\n", fragment)
        self.assertIn('ASSERT(ABSOLUTE(.) == 0x60008180, "hot code layout differs from its plan");',
                      fragment)
        self.assertEqual(hl.planned_end(program, order, {k: 4 for k in order}, 0x60008000),
                         0x60008180)

    def test_padding_entries_advance_the_fragment_and_its_end(self):
        program = _program([
            ("_ZN5Alpha4drawEv", 0x60010000, 0x100, ".text.hot._ZN5Alpha4drawEv", PHANTASM)], [])
        key = program.sections[0].key
        fragment = hl.render_fragment(program, [0x20, key], 0x60008120, "warm code layout")
        self.assertIn("\n. += 0x20;\n*Phantasm.ino.cpp.o(.text.hot._ZN5Alpha4drawEv)\n", fragment)
        self.assertIn('"warm code layout differs from its plan"', fragment)
        self.assertEqual(hl.planned_end(program, [0x20, key], {key: 4}, 0x60008000), 0x60008120)


class PlannerFallbacks(unittest.TestCase):
    def test_cold_filler_fits_the_gap_without_overrunning_it(self):
        program, keys, hot_sets, alignments = synthetic_program([32, 32], cold_sizes=[64, 32])
        planner = hl._Planner(program, hot_sets, alignments, 0x60008000, {})
        planner.lines["0"][0] = 2
        order = planner.run()
        cold = [section.key for section in program.sections if section.name.startswith(".text.unlikely")]
        self.assertEqual(order, [cold[1], *keys])
        self.assertNotIn(cold[0], order)
        self.assertEqual(planner.placed[cold[1]], (0x60008000, 0x60008020))
        self.assertEqual(planner.placed[keys[0]][0], 0x60008020)

    def test_filler_sizes_never_move_hot_sections(self):
        placements = []
        for cold_size in (32, 24, 8):
            program, keys, hot_sets, alignments = synthetic_program(
                [32, 32], cold_sizes=[cold_size])
            planner = hl._Planner(program, hot_sets, alignments, 0x60008000, {})
            planner.lines["0"][0] = 2
            order = planner.run()
            cold = program.sections[-1].key
            padding = [32 - cold_size] if cold_size < 32 else []
            self.assertEqual(order, [cold, *padding, *keys])
            placements.append([planner.placed[key] for key in keys])
        self.assertEqual(placements[0], placements[1])
        self.assertEqual(placements[0], placements[2])

    def test_reserved_sections_are_never_filler(self):
        program, keys, hot_sets, alignments = synthetic_program([32, 32], cold_sizes=[32])
        cold = program.sections[-1].key
        planner = hl._Planner(program, hot_sets, alignments, 0x60008000, {},
                              frozenset({cold}))
        planner.lines["0"][0] = 2
        self.assertEqual(planner.run(), [32, *keys])
        self.assertNotIn(cold, planner.placed)

    def test_draw_frames_are_never_filler(self):
        program, keys, hot_sets, alignments = synthetic_program([32, 32])
        frame = "_ZN5Alpha10draw_frameEv"
        program = _program(
            [(s.name[len(".text.hot."):], s.address, s.size, s.name, s.origin)
             for s in program.sections]
            + [(frame, 0x60800000, 32, ".text.unlikely." + frame, PHANTASM)], [])
        planner = hl._Planner(program, hot_sets, alignments | {program.sections[-1].key: 4},
                              0x60008000, {})
        planner.lines["0"][0] = 2
        self.assertEqual(planner.run(), [32, *keys])

    def test_shared_final_line_keeps_the_current_placement(self):
        program, keys, hot_sets, alignments = synthetic_program([16], cold_sizes=[16])
        start = 0x60008010
        planner = hl._Planner(program, hot_sets, alignments, start, {})
        line = start // hl.CACHE_LINE_BYTES
        index = line % hl.CACHE_SETS
        planner.lines["0"][index] = hl.MAX_LINES_PER_SET
        planner.last["0"] = line
        self.assertTrue(planner._fits(keys, start))
        self.assertEqual(planner._shift(keys), 0)
        self.assertEqual(planner.run(), keys)
        self.assertEqual(planner.placed[keys[0]], (start, start + 16))
        self.assertEqual(planner.lines["0"][index], hl.MAX_LINES_PER_SET)

    def test_shift_counts_only_the_lines_gated_by_each_effect(self):
        start = 0x60008000
        line_size = hl.CACHE_LINE_BYTES
        program, keys, hot_sets, alignments = synthetic_program([line_size] * 2, [[0, 1]] * 2)
        hot_sets["1"] = replace(hot_sets["1"], gated=keys[:1], overflow=keys[1:])
        planner = hl._Planner(program, hot_sets, alignments, start, {})
        self.assertEqual(len(planner.units), 1)
        planner.lines["1"] = [hl.MAX_LINES_PER_SET] * hl.CACHE_SETS
        planner.lines["1"][5] = hl.MAX_LINES_PER_SET - 1

        first_fit = next(shift for shift in range(hl.CACHE_SETS)
                         if planner._fits(keys, start + shift * line_size))
        self.assertEqual(first_fit, 5)
        self.assertEqual(planner._shift(keys), first_fit)

    def test_shift_uses_actual_addresses_for_overaligned_sections(self):
        start = 0x60008000
        line_size = hl.CACHE_LINE_BYTES
        program, keys, hot_sets, alignments = synthetic_program([line_size])
        alignments[keys[0]] = 2 * line_size
        planner = hl._Planner(program, hot_sets, alignments, start, {})
        planner.lines["0"] = [hl.MAX_LINES_PER_SET] * hl.CACHE_SETS
        planner.lines["0"][2] = hl.MAX_LINES_PER_SET - 1

        self.assertFalse(planner._fits(keys, start))
        self.assertTrue(planner._fits(keys, start + line_size))
        self.assertEqual(planner._shift(keys), 1)

    def test_constrained_unit_splits_into_single_section_placements(self):
        program, keys, hot_sets, alignments = synthetic_program([32, 32])
        planner = hl._Planner(program, hot_sets, alignments, 0x60008000, {})
        planner.lines["0"] = [2] * hl.CACHE_SETS
        planner.lines["0"][1] = 0
        self.assertIsNone(planner._shift(keys))
        with mock.patch.object(planner, "_place", wraps=planner._place) as place:
            order = planner.run()
        self.assertEqual([key for key in order if not isinstance(key, int)], keys)
        self.assertEqual([len(call.args[0]) for call in place.call_args_list], [1, 1])
        self.assertEqual({planner.placed[key][0] // hl.CACHE_LINE_BYTES % hl.CACHE_SETS
                          for key in keys}, {1})

    def test_overconstrained_plan_retains_the_lowest_violation_order(self):
        sizes = [7924, 7972, 4392, 3452, 4980, 4040, 1316, 7284, 6440, 3640, 1104, 7192]
        groups = [[0, 1, 11, 5, 6, 4, 3, 8], [2, 0, 7, 11, 3, 10, 9],
                  [1, 8, 10, 2, 6], [9, 1, 3, 8, 2]]
        program, _, hot_sets, alignments = synthetic_program(sizes, groups)
        rounds = []
        base = hl._Planner

        class RecordingPlanner(base):
            def violations(self):
                over, units = super().violations()
                rounds.append((over, list(self.order)))
                return over, units

        with mock.patch.object(hl, "_Planner", RecordingPlanner):
            order = hl._plan_hot(program, hot_sets, alignments, 0x60008010, frozenset()).order
        self.assertGreater(min(over for over, _ in rounds), 0)
        self.assertGreater(rounds[-1][0], rounds[0][0])
        self.assertEqual(order, min(rounds, key=lambda result: result[0])[1])

    def test_missing_input_section_alignment_is_reported(self):
        program, keys, _, _ = synthetic_program([32])
        tools = mock.Mock(objdump="objdump")
        tools.run.return_value = ""
        with self.assertRaisesRegex(hl.LayoutError, "no section alignment for .text.hot.f0"):
            hl.load_alignments(tools, set(keys), ".")
        tools.run.assert_called_once()

    def test_write_plan_requires_the_probe_start_symbol(self):
        program, _, _, _ = synthetic_program([32])
        with mock.patch.object(hl, "load_program", return_value=(program, {})):
            with self.assertRaisesRegex(hl.LayoutError, "probe map defines no"):
                hl.write_plan(mock.Mock(), "fixture.elf", "fixture.map", [], "unused.ld", ".")

    def test_write_plan_reports_an_unwritable_fragment(self):
        program, _, _, alignments = synthetic_program([32])
        with tempfile.TemporaryDirectory() as directory, \
                mock.patch.object(hl, "load_program", return_value=(program, {hl.START_SYMBOL: 0x60008000})), \
                mock.patch.object(hl, "load_alignments", return_value=alignments):
            with self.assertRaises(OSError):
                hl.write_plan(mock.Mock(), "fixture.elf", "fixture.map", [], directory, ".")


class LinkerScript(unittest.TestCase):
    def test_cold_exclusions_match_the_archives_linked_before_cold_code(self):
        script = Path(hl.__file__).with_name("phantasm.ld").read_text(encoding="utf-8")
        block = re.search(rf"INCLUDE {hl.WARM_FRAGMENT_NAME}\n(.*?)INCLUDE {hl.COLD_FRAGMENT_NAME}\n",
                          script, re.DOTALL)
        archives = re.findall(r"^\s*\*(lib[^:\s]*\.a):\*\(\.text \.text\.\*\)", block[1], re.MULTILINE)
        self.assertEqual(set(archives), hl.COLD_EXCLUDED_LIBRARIES)


class CheckVerdict(unittest.TestCase):
    def test_commands_refuse_each_others_options(self):
        image = ["--elf", "unused.elf", "--map", "unused.map"]
        for argv in (["check", *image, "--fragment", "f.ld"], ["check", *image, "--recipe", "r.json"],
                     ["plan", *image, "--fragment", "f.ld", "--expect", "playlist"], ["plan", *image]):
            with self.subTest(argv=argv), mock.patch.object(hl.Toolchain, "beside") as tools, \
                    contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit) as stop:
                hl.main(argv)
            self.assertEqual(stop.exception.code, 2)
            tools.assert_not_called()

    def test_unreadable_map_is_a_tooling_error(self):
        with tempfile.TemporaryDirectory() as directory, \
                mock.patch.object(hl.Toolchain, "beside", return_value=None), \
                contextlib.redirect_stderr(io.StringIO()) as error:
            path = str(Path(directory) / "missing.map")
            result = hl.main(["check", "--elf", "unused.elf", "--map", path])
        self.assertEqual(result, 2)
        self.assertIn("missing.map", error.getvalue())

    def test_check_fails_with_no_effects_and_no_expected_roster(self):
        with mock.patch.object(hl, "load_program", return_value=(_program([], []), {})):
            lines, passed = hl.check(None, "firmware.elf", "firmware.map",
                                     ["Alpha"], [], "fixture")
        self.assertFalse(passed)
        self.assertIn("FAIL", lines[0])
        self.assertIn("  FAIL: no effects measured", lines)

    def test_expected_column_gate_requires_a_matched_callee(self):
        for symbol, accepted in (("17shade_column_time", True), ("4draw", False)):
            name = f"_ZN8Knotwork{symbol}Ev"
            image = _program([(name, 0x60010000, 32, f".text.hot.{name}", PHANTASM)], [])
            with self.subTest(symbol=symbol), mock.patch.object(hl, "load_program", return_value=(image, {})):
                lines, passed = hl.check(None, "firmware.elf", "firmware.map", ["Knotwork"], ["Knotwork"], "fixture")
                self.assertEqual(passed, accepted)
                self.assertIn("Knotwork.columns", "\n".join(lines))

    def test_missing_and_overbound_effects_fail_with_a_valid_companion(self):
        def program(count):
            return _program([(f"_ZN5Alpha2f{i}Ev", 0x60010000 + i * WAY, 32,
                              f".text.hot._ZN5Alpha2f{i}Ev", PHANTASM)
                             for i in range(count)], [])
        for image, expected, accepted in ((program(1), ["Alpha"], True),
                                           (program(1), ["Missing"], False),
                                           (program(3), ["Alpha"], False)):
            with self.subTest(expected=expected, accepted=accepted), \
                    mock.patch.object(hl, "load_program", return_value=(image, {})):
                lines, passed = hl.check(None, "firmware.elf", "firmware.map", ["Alpha"], expected, "fixture")
                self.assertEqual(passed, accepted)
                self.assertIn("PASS" if accepted else "FAIL", lines[0])


if __name__ == "__main__":
    unittest.main()
