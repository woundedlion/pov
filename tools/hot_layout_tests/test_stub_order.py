"""Recipe ordering of the linker's flash call stubs."""

from pathlib import Path
import struct
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import stub_order as so

BASE = 0x60001400
BL, B_W = 0xD000, 0x9000


def _image(stubs, calls, size=0x4000):
    """ELF with 8-byte stubs {offset: (name, target)} and calls [(offset, stub offset, kind)]."""
    code = bytearray(size)
    for offset, (_, target) in stubs.items():
        struct.pack_into("<HHI", code, offset, 0xF8DF, 0xF000, target)
    lines = []
    for site, stub, kind in calls:
        struct.pack_into("<HH", code, site, *so.encode_branch(BASE + site, BASE + stub, kind))
        lines.append(f"{BASE + site:x}:\t{'bl' if kind == BL else 'b.w'}\t{BASE + stub:x} <x>")
    strings, symbols = bytearray(b"\0"), bytearray(16)
    for offset, (name, _) in stubs.items():
        symbols += struct.pack("<IIIBBH", len(strings), BASE + offset | 1, 8, 2, 0, 1)
        strings += name.encode() + b"\0"
    names = b"\0.text.code\0.symtab\0.strtab\0"
    blobs = [bytes(code), bytes(symbols), bytes(strings), names]
    offsets, at = [], 52
    for blob in blobs:
        offsets.append(at)
        at += len(blob)
    header = b"\x7fELF\x01\x01\x01" + bytes(9) + struct.pack(
        "<HHIIIIIHHHHHH", 2, 40, 1, BASE, 0, at, 0, 52, 32, 0, 40, 5, 4)
    table = bytes(40)
    for name, kind, address, link, entry, blob, offset in (
            (1, 1, BASE, 0, 0, blobs[0], offsets[0]), (12, 2, 0, 3, 16, blobs[1], offsets[1]),
            (20, 3, 0, 0, 0, blobs[2], offsets[2]), (0, 3, 0, 0, 0, blobs[3], offsets[3])):
        table += struct.pack("<IIIIIIIIII", name, kind, 0, address, offset, len(blob), link, 0, 4, entry)
    return header + b"".join(blobs) + table, "\n".join(lines)


def _calls(image, calls):
    """Final target of each call, followed through its stub."""
    base = so._flash_section(image).offset - BASE
    result = []
    for site, _, _ in calls:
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


class Reorder(unittest.TestCase):
    STUBS = {0x1000: ("__a_veneer", 0x101), 0x1008: ("__b_veneer", 0x201),
             0x1010: ("__c_veneer", 0x301), 0x3000: ("__a_veneer", 0x101)}
    CALLS = [(0x10, 0x1000, BL), (0x20, 0x1008, B_W), (0x2000, 0x1010, BL),
             (0x2004, 0x1000, B_W), (0x3100, 0x3000, BL)]

    def setUp(self):
        self.image, self.text = _image(self.STUBS, self.CALLS)

    @staticmethod
    def order(*groups):
        return [[so.label(f"__{name}_veneer") for name in group] for group in groups]

    def test_stubs_take_recorded_slots_and_calls_keep_their_targets(self):
        order = self.order("cab", "a")
        image, moved = so.reorder(self.image, self.text, order)
        self.assertEqual(moved, 3)
        self.assertEqual(so.recorded_order(image), order)
        self.assertEqual(_calls(image, self.CALLS), _calls(self.image, self.CALLS))

    def test_recorded_order_leaves_the_image_unchanged(self):
        order = so.recorded_order(self.image)
        self.assertEqual(so.reorder(self.image, self.text, order), (self.image, 0))

    def test_removed_and_new_stubs_leave_the_other_slots_alone(self):
        image, _ = so.reorder(self.image, self.text, self.order("bxa"))
        self.assertEqual(so.recorded_order(image), self.order("bca", "a"))
        self.assertEqual(_calls(image, self.CALLS), _calls(self.image, self.CALLS))

    def test_a_stub_reached_by_another_branch_kind_stays_in_place(self):
        text = self.text + f"\n{BASE + 0x30:x}:\tbeq.w\t{BASE + 0x1000:x} <x>"
        image, _ = so.reorder(self.image, text, self.order("cba"))
        self.assertEqual(so.recorded_order(image)[0][0], self.order("a")[0][0])
        self.assertEqual(_calls(image, self.CALLS), _calls(self.image, self.CALLS))

    def test_malformed_order_is_refused(self):
        for order in ({}, ["a"], [[1]]):
            with self.assertRaises(so.StubOrderError):
                so.reorder(self.image, self.text, order)


if __name__ == "__main__":
    unittest.main()
