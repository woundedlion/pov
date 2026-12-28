"""Recipe ordering of the linker's flash call stubs."""

from contextlib import redirect_stderr, redirect_stdout
import io
import json
from pathlib import Path
import struct
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import armv7m_trace as at
import elf32
from fixtures import TempDirCase
import stub_order as so

BASE = 0x60001400
BL, B_W = 0xD000, 0x9000
STUBS = {0x1000: ("__a_veneer", 0x101), 0x1008: ("__b_veneer", 0x201),
         0x1010: ("__c_veneer", 0x301), 0x3000: ("__a_veneer", 0x101)}
CALLS = [(0x10, 0x1000, BL), (0x20, 0x1008, B_W), (0x2000, 0x1010, BL),
         (0x2004, 0x1000, B_W), (0x3100, 0x3000, BL)]


def _image():
    """ELF with 8-byte `STUBS` {offset: (name, target)} and `CALLS` [(offset, stub offset, kind)]."""
    code = bytearray(0x4000)
    for offset, (_, target) in STUBS.items():
        struct.pack_into("<HHI", code, offset, 0xF8DF, 0xF000, target)
    lines = []
    for site, stub, kind in CALLS:
        struct.pack_into("<HH", code, site, *so.encode_branch(BASE + site, BASE + stub, kind))
        lines.append(f"{BASE + site:x}:\t{'bl' if kind == BL else 'b.w'}\t{BASE + stub:x} <x>")
    strings, symbols = bytearray(b"\0"), bytearray(16)
    for offset, (name, _) in STUBS.items():
        symbols += struct.pack("<IIIBBH", len(strings), BASE + offset | 1, 8, 2, 0, 1)
        strings += name.encode() + b"\0"
    names = b"\0.text.code\0.symtab\0.strtab\0"
    blobs = [bytes(code), bytes(symbols), bytes(strings), names]
    offsets, cursor = [], 52
    for blob in blobs:
        offsets.append(cursor)
        cursor += len(blob)
    header = b"\x7fELF\x01\x01\x01" + bytes(9) + struct.pack(
        "<HHIIIIIHHHHHH", 2, 40, 1, BASE, 0, cursor, 0, 52, 32, 0, 40, 5, 4)
    table = bytes(40)
    for name, kind, address, link, entry, blob, offset in (
            (1, 1, BASE, 0, 0, blobs[0], offsets[0]), (12, 2, 0, 3, 16, blobs[1], offsets[1]),
            (20, 3, 0, 0, 0, blobs[2], offsets[2]), (0, 3, 0, 0, 0, blobs[3], offsets[3])):
        table += struct.pack("<IIIIIIIIII", name, kind, 0, address, offset, len(blob), link, 0, 4, entry)
    return header + b"".join(blobs) + table, "\n".join(lines)


def _calls(image):
    """Final target of each call, followed through its stub."""
    base = so._flash_section(image).offset - BASE
    result = []
    for site, _, _ in CALLS:
        address = BASE + site
        stub = so.decode_branch(address, *struct.unpack_from("<HH", image, base + address))
        result.append(struct.unpack_from("<I", image, base + stub + 4)[0])
    return result


class BranchEncoding(unittest.TestCase):
    def test_round_trip_over_the_reach(self):
        site = 0x60800000
        for offset in (-(1 << 24), -(1 << 23), -4098, -2, 0, 2, 4096, 1 << 22, 1 << 23, (1 << 24) - 2):
            for kind in (BL, B_W):
                first, second = so.encode_branch(site, site + 4 + offset, kind)
                self.assertEqual(so.decode_branch(site, first, second), site + 4 + offset)
                self.assertEqual(second & 0xD000, kind)

    def test_known_encoding(self):
        self.assertEqual(so.encode_branch(0x1000, 0x1000, BL), (0xF7FF, 0xFFFE))

    def test_out_of_reach_or_odd_target_is_refused(self):
        for target in (0x60000004 + (1 << 24), 0x60000005):
            with self.assertRaises(so.StubOrderError):
                so.encode_branch(0x60000000, target, BL)


class SymbolTable(unittest.TestCase):
    def setUp(self):
        self.image, _ = _image()
        self.symbols, self.strings = elf32.read_sections(self.image)[2:4]

    def test_trace_keeps_the_largest_definition(self):
        first = self.symbols.offset + self.symbols.entsize
        last = self.symbols.offset + self.symbols.size - self.symbols.entsize
        for entry, expected in ((first, 0x1000), (last, 0x3000)):
            with self.subTest(entry=entry):
                image = bytearray(self.image)
                struct.pack_into("<I", image, entry + 8, 12)
                self.assertEqual(at.read_elf_symbols(image)["__a_veneer"], (BASE + expected | 1, 12))

    def test_stubs_require_the_named_table_and_keep_entry_offsets(self):
        last = self.symbols.offset + self.symbols.size - self.symbols.entsize
        self.assertEqual(so.read_stubs(self.image)[-1], (BASE + 0x3000, "__a_veneer", last))
        renamed = self.image.replace(b".symtab", b".custom")
        self.assertEqual(at.read_elf_symbols(renamed), at.read_elf_symbols(self.image))
        with self.assertRaisesRegex(elf32.ElfFormatError, "no symbol table"):
            so.read_stubs(renamed)

    def test_readers_reject_malformed_symbol_tables(self):
        headers, = struct.unpack_from("<I", self.image, 32)
        symbols = headers + 2 * 40
        strings = headers + 3 * 40
        for offset, value, message in (
            (symbols + 36, 0, "entry size"),
            (symbols + 20, self.symbols.size - 1, "entry size"),
            (symbols + 16, len(self.image), "symbol table runs past"),
            (symbols + 24, 5, "string table index"),
            (symbols + 24, 1, "not a string table"),
            (strings + 16, len(self.image), "string table runs past"),
            (self.symbols.offset + self.symbols.entsize, self.strings.size, "symbol name offset"),
            (strings + 20, self.strings.size - 1, "unterminated symbol name"),
        ):
            image = bytearray(self.image)
            struct.pack_into("<I", image, offset, value)
            for reader in (so.read_stubs, at.read_elf_symbols):
                with self.subTest(reader=reader, message=message), self.assertRaisesRegex(elf32.ElfFormatError, message):
                    reader(image)


class Command(TempDirCase):
    def test_bad_images_report_one_error_without_printing_an_order(self):
        path = self.root / "firmware.elf"
        image, _ = _image()
        for data, message in (
            (None, path.name),
            (b"bad", "ELF32 header"),
            (image.replace(b".text.code", b".text.data"), "no .text.code section"),
        ):
            if data is not None:
                path.write_bytes(data)
            with (
                self.subTest(message=message),
                redirect_stderr(io.StringIO()) as err,
                redirect_stdout(io.StringIO()) as out,
            ):
                self.assertEqual(so.main([str(path)]), 2)
                self.assertEqual(out.getvalue(), "")
                self.assertEqual(len(err.getvalue().splitlines()), 1)
                self.assertTrue(err.getvalue().startswith("stub_order: "))
                self.assertIn(message, err.getvalue())

    def test_image_prints_the_recorded_order(self):
        path = self.root / "firmware.elf"
        image, _ = _image()
        path.write_bytes(image)
        with redirect_stdout(io.StringIO()) as out:
            self.assertEqual(so.main([str(path)]), 0)
        self.assertEqual(json.loads(out.getvalue()), so.recorded_order(image))


class Reorder(unittest.TestCase):
    def setUp(self):
        self.image, self.text = _image()

    @staticmethod
    def order(*groups):
        return [[so.label(f"__{name}_veneer") for name in group] for group in groups]

    def test_stubs_take_recorded_slots_and_calls_keep_their_targets(self):
        order = self.order("cab", "a")
        image, moved = so.reorder(self.image, self.text, order)
        self.assertEqual(moved, 3)
        self.assertEqual(so.recorded_order(image), order)
        self.assertEqual(_calls(image), _calls(self.image))

    def test_recorded_order_leaves_the_image_unchanged(self):
        order = so.recorded_order(self.image)
        self.assertEqual(so.reorder(self.image, self.text, order), (self.image, 0))

    def test_removed_and_new_stubs_leave_the_other_slots_alone(self):
        image, _ = so.reorder(self.image, self.text, self.order("bxa"))
        self.assertEqual(so.recorded_order(image), self.order("bca", "a"))
        self.assertEqual(_calls(image), _calls(self.image))

    def test_a_stub_reached_by_another_branch_kind_stays_in_place(self):
        text = self.text + f"\n{BASE + 0x30:x}:\tbeq.w\t{BASE + 0x1000:x} <x>"
        image, _ = so.reorder(self.image, text, self.order("cba"))
        self.assertEqual(so.recorded_order(image)[0][0], self.order("a")[0][0])
        self.assertEqual(_calls(image), _calls(self.image))

    def test_malformed_order_is_refused(self):
        for order in ({}, ["a"], [[1]]):
            with self.assertRaises(so.StubOrderError):
                so.reorder(self.image, self.text, order)


if __name__ == "__main__":
    unittest.main()
