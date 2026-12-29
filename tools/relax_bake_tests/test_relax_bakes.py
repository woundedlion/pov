#!/usr/bin/env python3
"""Host tests for the relax-bake header generator (tools/relax_bakes.py)."""

import argparse
import contextlib
import io
import struct
import sys
import tempfile
import unittest
import unittest.mock
from pathlib import Path


TOOLS = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(TOOLS))

import relax_bakes  # noqa: E402


def float_bits(value: float) -> int:
    return struct.unpack("!I", struct.pack("!f", value))[0]


def make_dump(name, iterations, verts, topology_hash, source_hash=0x1234ABCD,
              source_margin=2.0e-5):
    """Build a RELAX_BAKE block whose declared output hash matches its bits."""
    words = []
    for x, y, z in verts:
        words.extend((x, y, z))
    out = relax_bakes.vertex_hash(words)
    lines = [
        f"RELAX_BAKE_BEGIN {name} {iterations} {len(verts)} 2 6 "
        f"{topology_hash:08x} {source_hash:08x} {out:08x} "
        "2013 3f3c7774 3727c5ac "
        f"{float_bits(source_margin):08x}"
    ]
    for x, y, z in verts:
        lines.append(f"RELAX_BAKE_DATA {x:08x} {y:08x} {z:08x}")
    lines.extend(("RELAX_BAKE_END", "RELAX_BAKE_COMPLETE"))
    return "\n".join(lines), out


class ParseDump(unittest.TestCase):
    def test_parses_block_fields_and_bits(self):
        dump, out = make_dump("foo", 100, [(1, 2, 3), (4, 5, 6)], 0xABCD1234)
        bakes = relax_bakes.parse_dump(dump)
        self.assertEqual(len(bakes), 1)
        b = bakes[0]
        self.assertEqual(b["name"], "foo")
        self.assertEqual(b["iterations"], 100)
        self.assertEqual(b["vertices"], 2)
        self.assertEqual(b["topology_hash"], 0xABCD1234)
        self.assertEqual(b["source_hash"], 0x1234ABCD)
        self.assertEqual(b["output_hash"], out)
        self.assertEqual(b["source_margin"], relax_bakes.float_from_bits(float_bits(2.0e-5)))
        self.assertEqual((b["faces"], b["indices"]), (2, 6))
        self.assertEqual(b["source_grid"], (2013, 0x3f3c7774, 0x3727c5ac))
        self.assertEqual(b["bits"], [1, 2, 3, 4, 5, 6])

    def test_dedupes_identical_repeat(self):
        dump, _ = make_dump("foo", 100, [(1, 2, 3)], 0x1)
        bakes = relax_bakes.parse_dump(dump + "\n" + dump)
        self.assertEqual(len(bakes), 1)

    def test_preserves_first_seen_order(self):
        a, _ = make_dump("a", 8, [(1, 1, 1)], 0x1)
        b, _ = make_dump("b", 8, [(2, 2, 2)], 0x2)
        bakes = relax_bakes.parse_dump(b + "\n" + a)
        self.assertEqual([x["name"] for x in bakes], ["b", "a"])

    def test_rejects_output_hash_mismatch(self):
        dump, _ = make_dump("foo", 100, [(1, 2, 3)], 0x1)
        dump = dump.replace(
            "RELAX_BAKE_DATA 00000001 00000002 00000003",
            "RELAX_BAKE_DATA deadbeef 00000002 00000003",
        )
        with self.assertRaises(ValueError):
            relax_bakes.parse_dump(dump)

    def test_rejects_nondeterministic_duplicate(self):
        a, _ = make_dump("foo", 8, [(1, 1, 1)], 0x1)
        b, _ = make_dump("foo", 8, [(9, 9, 9)], 0x1)
        with self.assertRaises(ValueError):
            relax_bakes.parse_dump(a + "\n" + b)

    def test_rejects_source_identity_grid_drift(self):
        dump, _ = make_dump("foo", 8, [(1, 1, 1)], 0x1)
        other, _ = make_dump("bar", 8, [(2, 2, 2)], 0x2)
        other = other.replace(" 2013 ", " 2014 ")
        with self.assertRaises(ValueError):
            relax_bakes.parse_dump(dump + "\n" + other)

    def test_emits_grid_from_dump(self):
        dump, _ = make_dump("foo", 8, [(1, 1, 1)], 0x1)
        dump = dump.replace("2013 3f3c7774 3727c5ac", "2014 3f000000 00000000")
        header = relax_bakes.emit_header(relax_bakes.parse_dump(dump))
        self.assertIn("RELAX_SOURCE_SCALE == 2014.0f", header)
        self.assertIn("RELAX_SOURCE_BIAS) == 0x3f000000u", header)
        self.assertIn("RELAX_SOURCE_MIN_MARGIN) == 0x00000000u", header)

    def test_rejects_insufficient_source_margin(self):
        dump, _ = make_dump("foo", 8, [(1, 1, 1)], 0x1,
                            source_margin=5.0e-6)
        with self.assertRaises(ValueError):
            relax_bakes.parse_dump(dump)

    def test_rejects_peer_source_hash_collision(self):
        a, _ = make_dump("a", 8, [(1, 1, 1)], 0x1, source_hash=0xA5)
        b, _ = make_dump("b", 8, [(2, 2, 2)], 0x1, source_hash=0xA5)
        with self.assertRaises(ValueError):
            relax_bakes.parse_dump(a + "\n" + b)

    def test_empty_dump_raises(self):
        with self.assertRaises(ValueError):
            relax_bakes.parse_dump("no blocks here\n")

    def test_rejects_dump_truncated_after_complete_block(self):
        dump, _ = make_dump("foo", 8, [(1, 1, 1)], 0x1)
        with self.assertRaisesRegex(ValueError, "missing RELAX_BAKE_COMPLETE"):
            relax_bakes.parse_dump(dump.rsplit("\n", 1)[0])

    def test_rejects_later_sweep_without_completion(self):
        first, _ = make_dump("foo", 8, [(1, 1, 1)], 0x1)
        second, _ = make_dump("bar", 8, [(2, 2, 2)], 0x2)
        with self.assertRaisesRegex(ValueError, "missing RELAX_BAKE_COMPLETE"):
            relax_bakes.parse_dump(first + "\n" + second.rsplit("\n", 1)[0])

    def test_rejects_unterminated_block(self):
        # Harness died mid-block: the partial bake must not be dropped.
        dump, _ = make_dump("foo", 8, [(1, 1, 1), (2, 2, 2)], 0x1)
        truncated = dump.split("RELAX_BAKE_DATA 00000002")[0].rstrip()
        with self.assertRaisesRegex(ValueError, "unterminated block"):
            relax_bakes.parse_dump(truncated)

    def test_rejects_unterminated_block_after_a_complete_one(self):
        good, _ = make_dump("a", 8, [(1, 1, 1)], 0x1)
        bad, _ = make_dump("b", 8, [(2, 2, 2)], 0x2)
        head = bad.split("RELAX_BAKE_END")[0].rstrip()
        with self.assertRaisesRegex(ValueError, "unterminated block"):
            relax_bakes.parse_dump(good + "\n" + head)

    def test_rejects_unterminated_block_before_the_next_begin(self):
        a, _ = make_dump("a", 8, [(1, 1, 1)], 0x1)
        b, _ = make_dump("b", 8, [(2, 2, 2)], 0x2)
        head = a.split("RELAX_BAKE_END")[0].rstrip()
        with self.assertRaises(ValueError):
            relax_bakes.parse_dump(head + "\n" + b)

    def test_rejects_long_begin_line_with_its_location(self):
        dump, _ = make_dump("foo", 8, [(1, 1, 1)], 0x1)
        dump = dump.replace("\n", " unexpected\n", 1)
        with self.assertRaisesRegex(ValueError, "line 1: RELAX_BAKE_BEGIN"):
            relax_bakes.parse_dump(dump)

    def test_rejects_short_begin_line_with_its_location(self):
        dump, _ = make_dump("foo", 8, [(1, 1, 1)], 0x1)
        head, rest = dump.split("\n", 1)
        with self.assertRaisesRegex(ValueError, "line 1: RELAX_BAKE_BEGIN"):
            relax_bakes.parse_dump(" ".join(head.split()[:5]) + "\n" + rest)

    def test_rejects_dump_starting_mid_block(self):
        dump, _ = make_dump("foo", 8, [(1, 1, 1)], 0x1)
        with self.assertRaisesRegex(ValueError, "outside a block"):
            relax_bakes.parse_dump(dump.split("\n", 1)[1])


class CommandLine(unittest.TestCase):
    def test_bad_dumps_use_the_cli_diagnostic(self):
        dump, _ = make_dump("foo", 8, [(1, 1, 1)], 0x1)
        with tempfile.TemporaryDirectory() as directory:
            missing = Path(directory) / "missing.txt"
            for args, message in ((["--dump", str(missing)], missing.name),
                                  (["--stdin"], "missing RELAX_BAKE_COMPLETE")):
                with (
                    self.subTest(args=args),
                    unittest.mock.patch.object(sys, "argv", ["relax_bakes.py", "emit", *args]),
                    unittest.mock.patch.object(sys, "stdin", io.StringIO(dump.rsplit("\n", 1)[0])),
                    unittest.mock.patch.object(relax_bakes, "ASSET") as asset,
                    contextlib.redirect_stderr(io.StringIO()) as err,
                ):
                    with self.assertRaises(SystemExit) as raised:
                        relax_bakes.main()
                    self.assertEqual(raised.exception.code, 2)
                    self.assertIn(message, err.getvalue())
                    asset.write_text.assert_not_called()


class EmitHeader(unittest.TestCase):
    def test_closes_extraction_guard(self):
        dump, _ = make_dump("foo", 8, [(1, 1, 1)], 0x1)
        header = relax_bakes.emit_header(relax_bakes.parse_dump(dump))
        directives = [line for line in header.splitlines()
                      if line.startswith(("#if", "#else", "#endif"))]
        self.assertEqual(directives, [
            "#if defined(HS_RELAX_BAKE_EXTRACT)", "#else", "#endif",
        ])
        self.assertEqual(header.splitlines()[-1], "#endif")

    def test_emits_named_struct_and_bits(self):
        dump, out = make_dump("foo_bar", 100, [(0x11, 0x22, 0x33)], 0xC0FFEE)
        bakes = relax_bakes.parse_dump(dump)
        header = relax_bakes.emit_header(bakes)
        self.assertIn("namespace Solids {\nnamespace RelaxBakes {", header)
        includes = [line for line in header.splitlines()
                    if line.startswith('#include "')]
        self.assertEqual(includes, [
            '#include "core/mesh/relax_bake.h"',
            '#include "core/mesh/relax_bake_specs.h"',
        ])
        self.assertIn(
            "inline const uint32_t foo_bar_bits[] "
            "HS_PROGMEM_UNIQUE(foo_bar_bits) = {",
            header,
        )
        self.assertIn("Source identity grid: scale 2013", header)
        self.assertIn('.name = RelaxBakeSpecs::foo_bar.name, .vertex_bits = foo_bar_bits,', header)
        self.assertIn(
            ".vertex_count = 1, .face_count = 2, .index_count = 6, "
            ".iterations = RelaxBakeSpecs::foo_bar.iterations,",
            header,
        )
        self.assertIn(f".topology_hash = 0x{0xC0FFEE:08x}u,", header)
        self.assertIn(f".source_hash = 0x{0x1234ABCD:08x}u,", header)
        self.assertIn(f".output_hash = 0x{out:08x}u}};", header)
        self.assertIn(
            "static_assert(std::size(foo_bar_bits) == "
            "3u * foo_bar.vertex_count);",
            header,
        )


class Check(unittest.TestCase):
    """The `emit` and `check` subcommands against an on-disk asset."""

    def setUp(self):
        self.dump, _ = make_dump("foo", 100, [(1, 2, 3), (4, 5, 6)], 0xABCD1234)
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.asset = Path(self.tmp.name) / "relax_bakes_generated.h"
        for name, value in (("ROOT", Path(self.tmp.name)), ("ASSET", self.asset)):
            patcher = unittest.mock.patch.object(relax_bakes, name, value)
            patcher.start()
            self.addCleanup(patcher.stop)
        self.args = argparse.Namespace(stdin=False, dump=None)

    def write_asset(self, text):
        self.asset.write_text(text, encoding="utf-8", newline="\n")
        self.args.dump = str(Path(self.tmp.name) / "dump.txt")
        Path(self.args.dump).write_text(self.dump, encoding="utf-8")

    def test_emit_preserves_asset_on_invalid_vertex_words(self):
        self.write_asset("existing asset\n")
        for replacement in ("100000001", "-1", "00000001 00000002", ""):
            with self.subTest(replacement=replacement):
                dump = self.dump.replace("RELAX_BAKE_DATA 00000001",
                                         "RELAX_BAKE_DATA " + replacement)
                Path(self.args.dump).write_text(dump, encoding="utf-8")
                with self.assertRaisesRegex(ValueError, "line 2: RELAX_BAKE_DATA"):
                    relax_bakes.emit(self.args)
                self.assertEqual(self.asset.read_bytes(), b"existing asset\n")

    def test_emit_preserves_asset_when_dump_ends_between_blocks(self):
        self.write_asset("existing asset\n")
        self.dump = self.dump.rsplit("\n", 1)[0]
        with unittest.mock.patch.object(relax_bakes, "read_dump", return_value=self.dump):
            with self.assertRaisesRegex(ValueError, "missing RELAX_BAKE_COMPLETE"):
                relax_bakes.emit(self.args)
        self.assertEqual(self.asset.read_text(encoding="utf-8"), "existing asset\n")

    def test_accepts_a_matching_asset(self):
        self.write_asset(relax_bakes.emit_header(relax_bakes.parse_dump(self.dump)))
        relax_bakes.check(self.args)

    def test_accepts_a_crlf_checkout(self):
        header = relax_bakes.emit_header(relax_bakes.parse_dump(self.dump))
        self.write_asset(header)
        self.asset.write_bytes(header.replace("\n", "\r\n").encode("utf-8"))
        relax_bakes.check(self.args)

    def test_rejects_a_drifted_form(self):
        header = relax_bakes.emit_header(relax_bakes.parse_dump(self.dump))
        self.write_asset(header.replace("// clang-format off\n", ""))
        with self.assertRaises(SystemExit) as raised:
            relax_bakes.check(self.args)
        self.assertNotIn(raised.exception.code, (0, None))

    def test_rejects_drifted_bits(self):
        header = relax_bakes.emit_header(relax_bakes.parse_dump(self.dump))
        self.write_asset(header.replace("0x00000001u", "0x00000009u"))
        with self.assertRaises(SystemExit) as raised:
            relax_bakes.check(self.args)
        self.assertNotIn(raised.exception.code, (0, None))


if __name__ == "__main__":
    unittest.main()
