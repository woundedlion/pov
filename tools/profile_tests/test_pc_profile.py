#!/usr/bin/env python3
"""Host tests for the PC-sampler dump symbolizer (tools/pc_profile.py)."""

import contextlib
import hashlib
import io
import os
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

TOOLS = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(TOOLS))

import pc_profile as pc  # noqa: E402
from teensy_memory import MEMORY_MAP  # noqa: E402

HEADER = ("pc profile: version=1 hz=10000 bin_bytes=16 capacity=4096 "
          "defer_counts=48 counts_per_us=24 elapsed_ms=1000")
COUNTERS = ("pc profile: ticks=1000 idle=500 deferred=60 missed=5 handler=3 "
            "recorded=430 dropped=5 bins=6 service_avg=110 service_max=300")
LATENCY = "pc profile latency: 400 300 200 50 20 10 5 5 5 3 1 1"
BINS = {0x00001000: 50, 0x00001010: 30, 0x00001020: 40, 0x60002000: 200,
        0x60002040: 100, 0x20000100: 10}

NM = """\
00000000 A __absolute
00001000 00000020 T fast_fn()
00001028 00000010 t helper(int)
00001028 00000010 W folded_alias()
00001040 W no_size_fn
00001060 00000020 T last_itcm
20001000 00000004 B g_var
60002000 00000040 W Plot::PlanarChords<288, 144>::rasterize_run<Sink, Lambda>(Sink&)
60002041 00000010 T thumb_bit_symbol
6000cbc0 00000100 R some_rodata
"""


def dump_lines(bins=BINS, header=HEADER, counters=COUNTERS, end=True):
    lines = ["profile harness: effect=Fx config=ship", "f 1 w=100 r=90",
             header, counters, LATENCY]
    lines += [f"pc {address:08x} {count}" for address, count in bins.items()]
    if end:
        lines.append("pc profile end")
    lines.append("=== profile Fx [288x144] frames 1-32 window=100 us ===")
    return lines


def rows_by_name(rows):
    return {row.name: row for row in rows}


class ParseDump(unittest.TestCase):
    def test_reads_header_counters_latency_and_bins(self):
        dump = pc.parse_dump(dump_lines())
        self.assertEqual(dump.header["bin_bytes"], 16)
        self.assertEqual(dump.header["elapsed_ms"], 1000)
        self.assertEqual(dump.counters["recorded"], 430)
        self.assertEqual(dump.latency[:3], [400, 300, 200])
        self.assertEqual(dump.bins, BINS)
        self.assertEqual(dump.render, 500)

    def test_bin_width_matches_the_sampler_range_and_alignment(self):
        for width in (0, 1, 3, 131072):
            with self.subTest(width=width), self.assertRaisesRegex(pc.DumpError, "bin_bytes"):
                pc.parse_dump(dump_lines(header=HEADER.replace("bin_bytes=16", f"bin_bytes={width}")))
        for width in (2, 65536):
            pc.parse_dump(dump_lines(header=HEADER.replace("bin_bytes=16", f"bin_bytes={width}")))

    def test_rejects_incomplete_or_inconsistent_dumps(self):
        cases = {
            "no pc profile dump": [line for line in dump_lines()
                                   if not line.startswith("pc ")],
            "no end line": dump_lines(end=False),
            "more than one": dump_lines() + dump_lines(),
            "bins sum to 400": dump_lines(bins={**BINS, 0x1000: 20}),
            "5 pc bins listed": dump_lines(
                bins={k: v for k, v in BINS.items() if k != 0x20000100},
                counters=COUNTERS.replace("recorded=430", "recorded=420")),
            "fields": dump_lines(counters=COUNTERS + " extra=1"),
            "malformed": dump_lines(header=HEADER + " elapsed_ms"),
            "malformed pc profile fields": dump_lines(
                header=HEADER.replace("elapsed_ms=1000", "elapsed_ms=bad")),
            "unsupported pc profile version": dump_lines(
                header=HEADER.replace("version=1", "version=2")),
        }
        for message, lines in cases.items():
            with self.subTest(message=message):
                with self.assertRaisesRegex(pc.DumpError, message):
                    pc.parse_dump(lines)

    def test_rejects_a_duplicate_bin(self):
        lines = dump_lines()
        lines.insert(lines.index("pc profile end"), "pc 00001000 1")
        with self.assertRaisesRegex(pc.DumpError, "duplicate pc bin 00001000"):
            pc.parse_dump(lines)


class Symbols(unittest.TestCase):
    def test_addr2line_reads_addresses_in_order_from_stdin(self):
        with mock.patch.object(pc.subprocess, "run") as run:
            run.return_value.stdout = "fx.h:4\n??:0\nfx.h:8\n"
            locations = pc.run_addr2line("addr2line", "fx.elf", [0x60000010, 0x10, 0x60000020])
        self.assertEqual(run.call_args.args[0], ["addr2line", "-e", "fx.elf"])
        self.assertEqual(run.call_args.kwargs["input"], "0x60000010\n0x10\n0x60000020\n")
        self.assertEqual(locations, {0x60000010: "fx.h:4", 0x60000020: "fx.h:8"})

    def test_parse_nm_keeps_text_symbols_and_clears_thumb_bit(self):
        symbols = pc.parse_nm(NM)
        self.assertEqual([s[3] for s in symbols], [
            "fast_fn()", "helper(int)", "folded_alias()", "no_size_fn",
            "last_itcm",
            "Plot::PlanarChords<288, 144>::rasterize_run<Sink, Lambda>(Sink&)",
            "thumb_bit_symbol"])
        self.assertEqual(symbols[3], (0x1040, None, "W", "no_size_fn"))
        self.assertEqual(symbols[6], (0x60002040, 0x10, "T", "thumb_bit_symbol"))

    def test_build_functions_folds_aliases_and_infers_sizes(self):
        functions = {f.address: f for f in pc.build_functions(pc.parse_nm(NM))}
        self.assertEqual(sorted(functions), [0x1000, 0x1028, 0x1040, 0x1060,
                                             0x60002000, 0x60002040])
        folded = functions[0x1028]
        self.assertEqual((folded.name, folded.aliases, folded.size),
                         ("folded_alias()", 1, 0x10))
        self.assertEqual(functions[0x1040].size, 0x20)
        self.assertEqual(functions[0x1000].aliases, 0)

    def test_regions_split_at_the_itcm_and_flexspi_bounds(self):
        for name, lo, hi in MEMORY_MAP:
            for address in (lo, hi - 1):
                with self.subTest(address=hex(address)):
                    self.assertEqual(pc.region_of(address),
                                     {"ITCM": "ITCM", "FLASH": "flash"}.get(name, "other"))
        for address in (-1, max(hi for _, _, hi in MEMORY_MAP)):
            with self.subTest(address=address):
                self.assertEqual(pc.region_of(address), "other")


class Attribution(unittest.TestCase):
    def rows(self):
        dump = pc.parse_dump(dump_lines())
        functions = pc.build_functions(pc.parse_nm(NM))
        return dump, pc.attribute(dump, pc.Symbolizer(functions))

    def test_straddling_bins_split_by_bytes(self):
        _, rows = self.rows()
        named = rows_by_name(rows)
        self.assertEqual(named["fast_fn()"].samples, 80)
        self.assertEqual(named["folded_alias()"].samples, 20)
        self.assertEqual(named["<no symbol: ITCM>"].samples, 20)
        self.assertEqual(named["<no symbol: other>"].samples, 10)
        self.assertEqual(named["thumb_bit_symbol"].samples, 100)
        self.assertEqual(sum(row.samples for row in rows), 430)

    def test_report_marks_rows_fed_only_by_shared_bins(self):
        dump, rows = self.rows()
        text = pc.report(dump, rows, top=8, ranges=0, range_rows=0,
                         name_width=30)
        self.assertIn("  4.0%       20 ITCM       16  folded_alias() [+1 folded]"
                      " [shared bins only]", text)
        self.assertIn(" 16.0%       80 ITCM       32  fast_fn()", text)
        self.assertIn(" 20.0%      100 flash      16  thumb_bit_symbol", text)

    def test_one_unshared_bin_clears_the_shared_mark(self):
        counters = ("pc profile: ticks=100 idle=74 deferred=0 missed=0 "
                    "handler=0 recorded=26 dropped=0 bins=2 service_avg=110 "
                    "service_max=300")
        dump = pc.parse_dump(dump_lines(bins={0x1000: 10, 0x1010: 16},
                                        counters=counters))
        functions = pc.build_functions(pc.parse_nm(
            "00001000 00000018 T whole()\n00001018 00000008 T tail()\n"))
        rows = pc.attribute(dump, pc.Symbolizer(functions))
        text = pc.report(dump, rows, top=2, ranges=0, range_rows=0,
                         name_width=30)
        self.assertIn(" 69.2%       18 ITCM       24  whole()", text)
        self.assertIn(" 30.8%        8 ITCM        8  tail() [shared bins only]",
                      text)

    def test_rows_rank_by_samples_with_regions(self):
        _, rows = self.rows()
        self.assertEqual([(r.name[:22], r.region, r.samples) for r in rows[:3]], [
            ("Plot::PlanarChords<288", "flash", 200),
            ("thumb_bit_symbol", "flash", 100),
            ("fast_fn()", "ITCM", 80)])
        self.assertEqual(pc.region_totals(rows),
                         {"ITCM": 120, "flash": 300, "other": 10})

    def test_hot_ranges_rank_bins_clipped_to_the_function(self):
        _, rows = self.rows()
        named = rows_by_name(rows)
        self.assertEqual(pc.hot_ranges(named["fast_fn()"], 16, 4),
                         [(0x1000, 0x1010, 50), (0x1010, 0x1020, 30)])
        self.assertEqual(pc.hot_ranges(named["fast_fn()"], 16, 1),
                         [(0x1000, 0x1010, 50)])
        self.assertEqual(pc.hot_ranges(named["folded_alias()"], 16, 4),
                         [(0x1028, 0x1030, 20)])

    def test_report_states_shares_regions_and_ranges(self):
        dump, rows = self.rows()
        text = pc.report(dump, rows, top=8, ranges=1, range_rows=2,
                         name_width=30, lines={0x60002000: "chords.h:491"})
        self.assertIn("render samples 500 (50.0% of all): binned 430, "
                      "deferred 60, missed 5, dropped 5, handler-mode 3", text)
        self.assertIn("regions (% of render): ITCM 24.0%  flash 60.0%  "
                      "other 2.0%  deferred 13.0%  dropped 1.0%", text)
        self.assertIn("regions (% of binned): ITCM 27.9%  flash 69.8%  "
                      "other 2.3%", text)
        table = text[text.index("   pct  samples region   size  function") + 1:]
        self.assertEqual(table[:3], [
            " 40.0%      200 flash      64  Plot::PlanarChords<288, 144...",
            " 20.0%      100 flash      16  thumb_bit_symbol",
            " 16.0%       80 ITCM       32  fast_fn()"])
        self.assertIn(" 13.0%       65 -           0  "
                      "<deferred: higher-priority ...", text)
        self.assertIn("  1.0%        5 -           0  <dropped: histogram full>",
                      text)
        self.assertIn("    +0x0000..+0x000f      200  40.0%  chords.h:491", text)
        self.assertTrue(any(line.startswith("WARNING: 5 samples") for line in text))

    def test_no_symbol_rows_do_not_displace_functions_from_ranges(self):
        counters = COUNTERS.replace("recorded=430", "recorded=75").replace(
            "bins=6", "bins=3")
        dump = pc.parse_dump(dump_lines(
            bins={0x1000: 10, 0x1020: 60, 0x1030: 5}, counters=counters))
        functions = pc.build_functions(pc.parse_nm(
            "00001000 00000010 T first_fn()\n00001030 00000010 T second_fn()\n"))
        rows = pc.attribute(dump, pc.Symbolizer(functions))
        self.assertEqual(rows[0].name, "<no symbol: ITCM>")
        self.assertEqual([row.name for row in pc.named_rows(rows)],
                         ["first_fn()", "second_fn()"])
        text = pc.report(dump, rows, top=8, ranges=2, range_rows=1, name_width=30)
        hot = text[text.index("hot bins (function offset range, samples, % of render):"):]
        self.assertIn("  first_fn()", hot)
        self.assertIn("  second_fn()", hot)

    def test_report_labels_nonempty_latency_buckets_and_threshold(self):
        dump, rows = self.rows()
        dump.latency = [3, 4, 6, 0, 1]
        report = pc.report(dump, rows, top=0, ranges=0, range_rows=0,
                           name_width=0)
        self.assertIn("timer latency (counts=ticks, defer above 48 counts "
                      "(2 us)): 0=3  1=4  2-3=6  8+=1", report)


class CommandLine(unittest.TestCase):
    def run_main(self, lines, *extra, provenance=None):
        with tempfile.TemporaryDirectory() as directory:
            log = Path(directory) / "capture.log"
            log.write_text("\n".join(lines) + "\n", encoding="utf-8")
            if provenance is not None:
                log.with_suffix(".provenance").write_text(provenance, encoding="utf-8")
            nm = Path(directory) / "nm.txt"
            nm.write_text(NM, encoding="utf-8")
            out, err = io.StringIO(), io.StringIO()
            with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
                code = pc.main([str(log), "--nm-file", str(nm), *extra])
            return code, out.getvalue(), err.getvalue()

    def test_symbolizes_a_capture_from_an_nm_listing(self):
        code, out, err = self.run_main(dump_lines(), "--top", "2")
        self.assertEqual(code, 0, err)
        self.assertIn("elf: None\n", out)
        table = out.split("hot bins")[0]
        self.assertIn("thumb_bit_symbol", table)
        self.assertNotIn("fast_fn()", table)

    def test_a_capture_without_a_dump_fails(self):
        code, out, err = self.run_main(dump_lines()[:2])
        self.assertEqual(code, 1)
        self.assertIn("no pc profile dump", err)

    def test_unreadable_files_are_reported_as_input_errors(self):
        with tempfile.TemporaryDirectory() as directory:
            missing = Path(directory) / "missing"
            err = io.StringIO()
            with contextlib.redirect_stderr(err):
                self.assertEqual(pc.main([str(missing)]), 1)
            self.assertIn("pc_profile:", err.getvalue())
            self.assertIn("missing", err.getvalue())

            listing = Path(directory) / "symbols.nm"
            listing.write_text(NM, encoding="utf-16")
            for path in (missing, listing):
                with self.subTest(path=path):
                    code, out, err = self.run_main(dump_lines(), "--nm-file", str(path))
                    self.assertEqual(code, 1)
                    self.assertIn(f"pc_profile: {path}", err)
                    self.assertEqual(out, "")

    def test_a_toolchain_on_path_needs_no_override(self):
        with tempfile.TemporaryDirectory() as directory:
            tool = Path(directory) / ("arm-none-eabi-nm.exe" if os.name == "nt" else "arm-none-eabi-nm")
            tool.touch(mode=0o755)
            with mock.patch.dict(os.environ, {"PATH": directory}):
                self.assertEqual(os.path.normcase(pc.toolchain_tool("nm", None)), os.path.normcase(tool))
                self.assertEqual(pc.toolchain_tool("nm", "mine"), "mine")

    def test_missing_nm_reports_the_tool_override(self):
        with tempfile.TemporaryDirectory() as directory:
            log, elf, missing_nm = (Path(directory) / name
                                    for name in ("capture.log", "firmware.elf", "missing-nm"))
            log.write_text("\n".join(dump_lines()), encoding="utf-8")
            elf.touch()
            err = io.StringIO()
            with contextlib.redirect_stderr(err):
                code = pc.main([str(log), "--elf", str(elf), "--nm", str(missing_nm)])
            self.assertEqual(code, 1)
            self.assertIn("pass --nm or set HS_ARM_NM", err.getvalue())

    def test_sibling_provenance_supplies_missing_fields_and_checks_overrides(self):
        with tempfile.TemporaryDirectory() as directory:
            elf = Path(directory) / "profile.elf"
            elf.write_bytes(b"captured firmware")
            digest = hashlib.sha256(elf.read_bytes()).hexdigest()
            provenance = (f"profile provenance: artifact_profile_elf={elf}\n"
                          f"profile provenance: profile_elf_sha256={digest}\n")
            for lines in (dump_lines(), [*dump_lines(), "profile provenance: artifact_profile_elf="]):
                code, out, err = self.run_main(lines, "--ranges", "0", provenance=provenance)
                self.assertEqual(code, 0, err)
                self.assertIn(f"elf: {elf}\n", out)

            other = elf.with_name("other.elf")
            other.write_bytes(b"another firmware")
            code, _, err = self.run_main(dump_lines(), "--elf", str(other), provenance=provenance)
            self.assertEqual(code, 1)
            self.assertIn("firmware ELF digest mismatch", err)

            for field, path in ((f"artifact_profile_elf={other}", other), ("profile_elf_sha256=", elf)):
                with self.subTest(field=field):
                    lines = [*dump_lines(), f"profile provenance: {field}"]
                    code, _, err = self.run_main(lines, provenance=provenance)
                    self.assertEqual(code, 1)
                    self.assertIn(f"firmware ELF digest mismatch for {path}", err)

    def test_explicit_elf_must_match_the_capture_digest(self):
        with tempfile.TemporaryDirectory() as directory:
            elf = Path(directory) / "firmware.elf"
            original = b"captured firmware"
            expected = hashlib.sha256(original).hexdigest()
            lines = [f"profile provenance: profile_elf_sha256={expected}", *dump_lines()]
            elf.write_bytes(original)
            code, _, err = self.run_main(lines, "--elf", str(elf), "--ranges", "0")
            self.assertEqual(code, 0, err)

            elf.write_bytes(b"another firmware")
            code, out, err = self.run_main(lines, "--elf", str(elf))
            self.assertEqual(code, 1)
            self.assertEqual(out, "")
            self.assertIn("firmware ELF digest mismatch", err)

            elf.unlink()
            code, _, err = self.run_main(lines, "--elf", str(elf))
            self.assertEqual(code, 0, err)


if __name__ == "__main__":
    unittest.main()
