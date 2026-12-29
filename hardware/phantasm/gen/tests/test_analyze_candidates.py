import contextlib
import io
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

GEN = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(GEN))

import analyze_candidates  # noqa: E402
import kicad_common  # noqa: E402
from committed_boards import committed_project  # noqa: E402
from heal_clearance import heal_project  # noqa: E402
from heal_zones import heal_zones  # noqa: E402


class CandidateBoardTests(unittest.TestCase):
    def test_directory_glob_characters_are_literal(self):
        with tempfile.TemporaryDirectory() as directory:
            folder = Path(directory) / "Run [2]" / "Candidate 1"
            folder.mkdir(parents=True)
            board = folder / "board.kicad_pcb"
            board.touch()
            self.assertEqual(analyze_candidates.candidate_board(str(folder)), str(board))

    def test_accepts_any_single_board_filename(self):
        with tempfile.TemporaryDirectory() as directory:
            board = Path(directory) / "phantasm.kicad_pcb"
            board.touch()

            self.assertEqual(
                analyze_candidates.candidate_board(directory), str(board))

    def test_cli_rejects_empty_or_multi_document_boards(self):
        with tempfile.TemporaryDirectory() as directory:
            board = Path(directory) / "board.kicad_pcb"
            for content, count in (("", 0), ("(kicad_pcb) (kicad_pcb)", 2)):
                with self.subTest(count=count), contextlib.redirect_stderr(io.StringIO()) as errors:
                    board.write_text(content, encoding="utf-8")
                    self.assertEqual(analyze_candidates.main([str(board)]), 1)
                    self.assertIn(f"{board}: expected one document, found {count}",
                                  errors.getvalue())

    def test_directory_with_board_suffix_is_not_a_board(self):
        with tempfile.TemporaryDirectory() as directory:
            Path(directory, "board.kicad_pcb").mkdir()
            with self.assertRaisesRegex(ValueError, "0 found"):
                analyze_candidates.candidate_board(directory)

    def test_cli_reports_unreadable_board(self):
        with tempfile.TemporaryDirectory() as directory:
            board = Path(directory, "board.kicad_pcb")
            board.touch()
            with mock.patch("builtins.open", side_effect=PermissionError("denied")), \
                    contextlib.redirect_stderr(io.StringIO()) as errors:
                self.assertEqual(analyze_candidates.main([directory]), 1)
            self.assertIn(f"{board}: denied", errors.getvalue())

    def test_rejects_missing_board(self):
        with tempfile.TemporaryDirectory() as directory:
            with self.assertRaisesRegex(ValueError, "0 found"):
                analyze_candidates.candidate_board(directory)

    def test_default_discovery_matches_quilter_folder_names(self):
        with tempfile.TemporaryDirectory() as directory:
            candidates = Path(directory) / "Run [2]" / "candidates"
            expected = candidates / "Candidate 1"
            expected.mkdir(parents=True)
            (candidates / "Candidate_2").mkdir()
            prefixed = candidates / "Quilter_phantasm_unplaced.kicad_pcb_Candidate_4"
            prefixed.mkdir()
            (candidates / f"{prefixed.name}.zip").touch()

            with mock.patch.object(analyze_candidates, "CANDIDATES", str(candidates)):
                self.assertEqual(analyze_candidates.default_candidates(),
                                 [str(expected), str(candidates / "Candidate_2"),
                                  str(prefixed)])

    def test_rejects_ambiguous_boards(self):
        with tempfile.TemporaryDirectory() as directory:
            Path(directory, "a.kicad_pcb").touch()
            Path(directory, "b.kicad_pcb").touch()

            with self.assertRaisesRegex(ValueError, "2 found"):
                analyze_candidates.candidate_board(directory)


class ParserTests(unittest.TestCase):
    def test_parentheses_inside_strings_do_not_split_blocks(self):
        source = (
            '(kicad_pcb '
            '(footprint "A" (descr "contains ) and ( characters")) '
            '(footprint "B"))'
        )

        found = kicad_common.F(analyze_candidates.sexp.parse_one(source), "footprint")

        self.assertEqual([str(block[1]) for block in found], ["A", "B"])

    def test_uses_shared_kicad_cli_discovery(self):
        self.assertEqual(analyze_candidates.kicad_cli, kicad_common.kicad_cli)


SYNTHETIC_BOARD = """
(kicad_pcb
  (title_block (rev "1.2"))
  (segment (start 0 0) (end 10 0) (width 0.25) (layer "F.Cu") (net "/DATA"))
  (segment (start 0 1) (end 1 1) (width 0.25) (layer "F.Cu") (net "/CLK"))
  (segment (start 0 2) (end 1 2) (width 0.25) (layer "F.Cu") (net "/DATA_IN"))
  (segment (start 0 3) (end 1 3) (width 0.25) (layer "F.Cu") (net "/CLK_IN"))
  (segment (start 0 4) (end 1 4) (width 0.25) (layer "F.Cu") (net "/DATA_SRC"))
  (segment (start 0 5) (end 1 5) (width 0.25) (layer "F.Cu") (net "/CLK_SRC"))
  (segment (start 0 6) (end 1 6) (width 0.25) (layer "F.Cu") (net "/SYNC_BUS"))
  (segment (start 0 7) (end 1 7) (width 0.25) (layer "F.Cu") (net "/FRAME_SYNC"))
  (segment (start 0 8) (end 1 8) (width 0.25) (layer "F.Cu") (net "/SYNC_SRC"))
  (segment (start 0 9) (end 1 9) (width 0.25) (layer "F.Cu") (net "/SYNC_TX"))
  (via (at 3 4) (size 0.6) (drill 0.3) (layers "F.Cu" "B.Cu") (net "GND"))
  (footprint "Resistor_SMD:R_0402"
    (layer "F.Cu")
    (at 10 20)
    (property "Reference" "R1" (at 0 0 0))
    (property "Value" "10k" (at 0 0 0)))
)
"""


class AnalyzeTests(unittest.TestCase):
    def test_termination_distances_are_measured_from_the_driver(self):
        footprints = "".join(
            f'(footprint "Test" (layer "F.Cu") (at {x} {y}) (property "Reference" "{ref}"))'
            for ref, x, y in (("U1", 1, 1), ("R_D1", 4, 1), ("R_D2", 1, 6),
                              ("R_S", 1, 4), ("J2", 30, 1), ("J3A", 1, 50)))
        result = self.analyze_source(SYNTHETIC_BOARD.rstrip()[:-1] + footprints + ")")
        self.assertEqual(result["ergo"]["term_u1"], 4.0)
        self.assertEqual(result["ergo"]["rs_u1"], 3.0)

    def analyze_source(self, source):
        with tempfile.TemporaryDirectory() as directory:
            board = Path(directory) / "phantasm.kicad_pcb"
            board.write_text(source, encoding="utf-8")
            return analyze_candidates.analyze(str(board))

    def test_reads_segments_and_vias(self):
        r = self.analyze_source(SYNTHETIC_BOARD)

        self.assertEqual(r["nseg"], len(analyze_candidates.CRIT))
        self.assertEqual(r["nvia"], 1)
        self.assertAlmostEqual(r["total_len"], 19.0)
        # net_name drops the leading slash
        self.assertAlmostEqual(r["netlen"]["DATA"], 10.0)
        self.assertEqual(r["netseg"]["DATA"], 1)
        self.assertEqual(r["netlayers"]["DATA"], {"F.Cu"})
        self.assertEqual(r["netvias"]["GND"], 1)
        self.assertEqual(r["gnd_vias"], 1)
        self.assertEqual(r["small_vias"], 0)

    def test_records_every_non_front_footprint(self):
        for layer in ('(layer "B.Cu")', ''):
            with self.subTest(layer=layer):
                source = SYNTHETIC_BOARD.replace(
                    '(footprint "Resistor_SMD:R_0402"\n    (layer "F.Cu")',
                    '(footprint "Resistor_SMD:R_0402"\n    ' + layer)
                self.assertEqual(self.analyze_source(source)["back_footprints"], ["R1"])
        self.assertEqual(self.analyze_source(SYNTHETIC_BOARD)["back_footprints"], [])

    def test_arc_length_follows_the_sweep_through_the_midpoint(self):
        for middle, end, expected in (("0 1", "-1 0", math.pi),
                                      ("0 -1", "0 1", 1.5 * math.pi),
                                      ("1 0", "4 0", 3)):
            with self.subTest(middle=middle, end=end):
                source = SYNTHETIC_BOARD.replace(
                    '(segment (start 0 0) (end 10 0)', f'(arc (start 1 0) (mid {middle}) (end {end})')
                self.assertAlmostEqual(self.analyze_source(source)["netlen"]["DATA"], expected)

    def test_rejects_nonfinite_track_geometry(self):
        for track in ("segment (start 0 inf) (end 10 0)",
                      "segment (start 0 0) (end nan 0)",
                      "arc (start 0 0) (mid 1 -inf) (end 10 0)",
                      "segment (start -1e308 0) (end 1e308 0)"):
            with self.subTest(track=track), self.assertRaisesRegex(
                    ValueError, "invalid track coordinates|nonfinite copper length"):
                self.analyze_source(SYNTHETIC_BOARD.replace("segment (start 0 0) (end 10 0)", track))

    def test_flags_each_nonfinite_via_dimension(self):
        for dimension in ("size 0.6", "drill 0.3"):
            with self.subTest(dimension=dimension):
                source = SYNTHETIC_BOARD.replace(dimension, dimension.split()[0] + " nan")
                self.assertEqual(self.analyze_source(source)["small_vias"], 1)

    def test_flags_undersized_via(self):
        source = SYNTHETIC_BOARD.replace("(size 0.6) (drill 0.3)",
                                         "(size 0.4) (drill 0.15)")

        self.assertEqual(self.analyze_source(source)["small_vias"], 1)

    def test_undersized_via_with_invalid_position_reports_both_faults(self):
        source = SYNTHETIC_BOARD.replace("(at 3 4) (size 0.6)", "(at nan 4) (size 0.4)")
        result = self.analyze_source(source)
        self.assertEqual(result["small_vias"], 1)
        self.assertEqual(analyze_candidates.gate_tag(result), "VIA")
        self.assertIn("diameter is below", result["via_error"])
        self.assertIn("position is invalid", result["via_error"])

    def test_u1_spacing_uses_its_own_decoupler(self):
        footprints = (
            '(footprint "Logic" (at 0 0) (property "Reference" "U1"))'
            '(footprint "Capacitor" (at 3 4) (property "Reference" "C_DEC2"))'
        )
        for vin_cap in (
                '(footprint "Capacitor" (at 0 1) (property "Reference" "C_DEC1"))',
                ''):
            with self.subTest(vin_cap=vin_cap):
                source = SYNTHETIC_BOARD.rstrip()[:-1] + footprints + vin_cap + ')'
                self.assertEqual(self.analyze_source(source)["ergo"]["decap_u1"], 5.0)

    def test_u1_spacing_is_missing_without_its_decoupler(self):
        source = SYNTHETIC_BOARD.rstrip()[:-1] + (
            '(footprint "Logic" (at 0 0) (property "Reference" "U1"))'
            '(footprint "Capacitor" (at 0 1) (property "Reference" "C_DEC1")))'
        )
        self.assertTrue(math.isnan(self.analyze_source(source)["ergo"]["decap_u1"]))

    def test_reads_the_id_first_net_form(self):
        source = (SYNTHETIC_BOARD.replace('(net "/DATA")', '(net 9 "/DATA")')
                  .replace('(net "GND")', '(net 1 "GND")'))
        r = self.analyze_source(source)

        self.assertAlmostEqual(r["netlen"]["DATA"], 10.0)
        self.assertAlmostEqual(r["crit_len"], 19.0)
        self.assertEqual(r["netvias"]["GND"], 1)

    def test_resolves_board_declared_net_ids_for_tracks_and_vias(self):
        source = SYNTHETIC_BOARD.rstrip()[:-1] + '(via (at 3.1 4) (size 0.6) (drill 0.3) (net "/DATA")))'
        declarations = []
        for number, name in enumerate(["GND", *("/" + n for n in analyze_candidates.CRIT)], 1):
            source = source.replace(f'(net "{name}")', f'(net {number})')
            declarations.append(f'(net {number} "{name}")')
        result = self.analyze_source(source.replace("(kicad_pcb", "(kicad_pcb " + " ".join(declarations), 1))
        self.assertEqual(result["crit_len"], 19.0)
        self.assertEqual(result["netlen"]["DATA"], 10.0)
        self.assertEqual(result["netvias"], {"GND": 1, "DATA": 1})
        self.assertEqual(result["crit_vias_stitched"], 1)

    def test_ground_via_two_mm_away_does_not_stitch_a_data_via(self):
        source = SYNTHETIC_BOARD.rstrip()[:-1] + '(via (at 5 4) (size 0.6) (drill 0.3) (net "/DATA")))'
        result = self.analyze_source(source)
        self.assertEqual(result["crit_vias"], 1)
        self.assertEqual(result["crit_vias_stitched"], 0)

    def test_rejects_a_board_whose_nets_are_ids_only(self):
        source = SYNTHETIC_BOARD
        for net in analyze_candidates.CRIT:
            source = source.replace(f'(net "/{net}")', "(net 9)")

        with self.assertRaisesRegex(ValueError, "no critical net"):
            self.analyze_source(source)

    def test_rejects_a_missing_critical_net(self):
        source = SYNTHETIC_BOARD.replace(
            '  (segment (start 0 0) (end 10 0) (width 0.25) '
            '(layer "F.Cu") (net "/DATA"))\n', '')

        with self.assertRaisesRegex(ValueError, "unrouted critical nets.*DATA"):
            self.analyze_source(source)

    def test_revision_1_2_requires_transmit_routing(self):
        source = SYNTHETIC_BOARD.replace(
            '  (segment (start 0 9) (end 1 9) (width 0.25) '
            '(layer "F.Cu") (net "/SYNC_TX"))\n', '')
        with self.assertRaisesRegex(ValueError, "unrouted critical nets.*SYNC_TX"):
            self.analyze_source(source)
        self.analyze_source(source.replace('(rev "1.2")', '(rev "1.1")'))

    def test_rejects_a_missing_title_block_revision(self):
        self.analyze_source(SYNTHETIC_BOARD)
        for source in (SYNTHETIC_BOARD.replace('(rev "1.2")', ''),
                       SYNTHETIC_BOARD.replace('(title_block (rev "1.2"))', '')):
            with self.subTest(source=source):
                with self.assertRaisesRegex(ValueError, "no title_block rev"):
                    self.analyze_source(source)

    def test_rejects_a_zero_length_critical_net(self):
        source = SYNTHETIC_BOARD.replace("(end 10 0)", "(end 0 0)")

        with self.assertRaisesRegex(ValueError, "unrouted critical nets.*DATA"):
            self.analyze_source(source)


class ScoreTests(unittest.TestCase):
    def test_heavy_candidates_keep_copper_and_via_ordering_below_zero(self):
        base = {"crit_len": 300.0, "spi_vias": 8, "sync_vias": 5}
        score = analyze_candidates.score(base)
        self.assertLess(score, 0.0)
        self.assertLess(analyze_candidates.score({**base, "crit_len": 390.0}), score)
        self.assertLess(analyze_candidates.score({**base, "spi_vias": 9}), score)

    def test_fast_net_vias_reduce_score_with_spi_weighted_higher(self):
        base = {"crit_len": 90.0, "spi_vias": 0, "sync_vias": 0}
        clean = analyze_candidates.score(base)
        spi = analyze_candidates.score({**base, "spi_vias": 1})
        sync = analyze_candidates.score({**base, "sync_vias": 1})
        self.assertLess(spi, clean)
        self.assertLess(sync, clean)
        self.assertLess(spi, sync)
        self.assertLess(analyze_candidates.score({**base, "spi_vias": 2}), spi)
        self.assertLess(analyze_candidates.score({**base, "sync_vias": 2}), sync)

    def test_fully_routed_candidates_keep_the_shorter_copper_ordering(self):
        base = {
            "spi_vias": 0,
            "sync_vias": 0,
            "ergo": {
                "decap_u1": 0.0,
                "divider": 0.0,
                "term_u1": 0.0,
                "rs_u1": 0.0,
            },
        }

        short = analyze_candidates.score({**base, "crit_len": 90.0})
        long = analyze_candidates.score({**base, "crit_len": 180.0})

        self.assertGreater(short, long)
        changed_placement = {**base, "crit_len": 90.0, "ergo": {
            "decap_u1": 50.0, "divider": 40.0, "term_u1": 120.0, "rs_u1": 90.0}}
        self.assertEqual(analyze_candidates.score(changed_placement), short)


class MainTests(unittest.TestCase):
    CLEAN_DRC = {"status": analyze_candidates.DRC_OK,
                 "errors": 0, "unconnected": 0}

    @staticmethod
    def emitted(emit):
        return "\n".join(" ".join(map(str, call.args)) for call in emit.call_args_list)

    def test_candidate_label_comes_from_the_last_path_match(self):
        with tempfile.TemporaryDirectory() as directory:
            folder = Path(directory) / "Candidate_runs" / "Quilter_Candidate_7"
            folder.mkdir(parents=True)
            (folder / "board.kicad_pcb").write_text(SYNTHETIC_BOARD, encoding="utf-8")
            with mock.patch("builtins.print") as emit, mock.patch.object(
                    analyze_candidates, "run_drc", return_value=self.CLEAN_DRC):
                result = analyze_candidates.main([str(folder)])
        output = self.emitted(emit)
        self.assertEqual(result, 0)
        self.assertIn(">> best by signal integrity: Candidate 7", output)

    def rank_sources(self, sources, results):
        with tempfile.TemporaryDirectory() as directory:
            boards = []
            for index, source in enumerate(sources, 1):
                board = Path(directory) / f"Candidate {index}.kicad_pcb"
                board.write_text(source, encoding="utf-8")
                boards.append(str(board))
            with mock.patch("builtins.print") as emit, mock.patch.object(
                    analyze_candidates, "run_drc", side_effect=results):
                result = analyze_candidates.main(boards)
        output = self.emitted(emit)
        return result, output

    def test_mixed_revisions_cannot_be_ranked(self):
        older = SYNTHETIC_BOARD.replace('(rev "1.2")', '(rev "1.1")')
        for source in (older, older.replace("(end 10 0)", "(end 0 0)")):
            with self.subTest(source=source):
                result, output = self.rank_sources([source, SYNTHETIC_BOARD], [])
                self.assertEqual(result, 1)
                self.assertIn("cannot rank mixed board revisions: 1.1, 1.2", output)
                self.assertNotIn("best by signal integrity", output)

    def test_clean_candidates_recommend_shorter_copper(self):
        shorter = SYNTHETIC_BOARD.replace("(end 10 0)", "(end 2 0)")
        result, output = self.rank_sources([SYNTHETIC_BOARD, shorter], [self.CLEAN_DRC, self.CLEAN_DRC])
        self.assertEqual(result, 0)
        self.assertIn(">> best by signal integrity: Candidate 2", output)
        self.assertNotIn("top geometric scorer", output)

    def test_pair_skew_reports_absolute_data_and_clock_length_differences(self):
        longer_clocks = (SYNTHETIC_BOARD.replace("(end 1 1)", "(end 12 1)")
                         .replace("(end 1 3)", "(end 4 3)"))
        result, output = self.rank_sources([SYNTHETIC_BOARD, longer_clocks], [self.CLEAN_DRC] * 2)
        self.assertEqual(result, 0)
        self.assertRegex(output, r"(?m)^ +Cand +DATA-CLK +DATA_IN-CLK_IN\n"
                                 r" +1 +9\.0 +0\.0\n"
                                 r" +2 +2\.0 +3\.0$")

    def test_signal_via_penalty_is_higher_for_spi_than_sync(self):
        def with_via(net, y):
            return SYNTHETIC_BOARD.rstrip()[:-1] + (
                f'(via (at 1 {y}) (size 0.6) (drill 0.3) (layers "F.Cu" "B.Cu") (net "{net}")))')

        boards = {"none": SYNTHETIC_BOARD, "sync": with_via("/SYNC_BUS", 6), "spi": with_via("/DATA", 0)}
        for first, second in (("none", "sync"), ("none", "spi"), ("sync", "spi")):
            with self.subTest(first=first, second=second):
                result, output = self.rank_sources(
                    [boards[first], boards[second]], [self.CLEAN_DRC, self.CLEAN_DRC])
                self.assertEqual(result, 0)
                self.assertRegex(output, r"(?m)^ +2 +[0-9.]+  ok$")
                self.assertIn(">> best by signal integrity: Candidate 1", output)

    def test_below_zero_candidates_recommend_shorter_copper_over_label_order(self):
        shorter = SYNTHETIC_BOARD.replace("(end 10 0)", "(end 1000 0)")
        longer = SYNTHETIC_BOARD.replace("(end 10 0)", "(end 1200 0)")
        result, output = self.rank_sources([shorter, longer], [self.CLEAN_DRC, self.CLEAN_DRC])
        self.assertEqual(result, 0)
        self.assertIn(">> best by signal integrity: Candidate 1", output)

    def test_clean_drc_requires_copper_spacing_between_different_nets(self):
        base = SYNTHETIC_BOARD.replace("(drill 0.3)", "(drill 0.2)")
        for net, expected in (("GND", 0), ("/DATA", 1)):
            with self.subTest(net=net):
                source = base.rstrip()[:-1] + (
                    f'(via (at 3.72 4) (size 0.6) (drill 0.2) (net "{net}")))')
                result, output = self.rank_sources([source], [self.CLEAN_DRC])
                self.assertEqual(result, expected)
                if expected:
                    self.assertIn("via-to-via copper spacing", output)
                    self.assertIn("Candidate 1: GEOM", output)
                    self.assertNotIn("best by signal integrity", output)

    def test_clean_drc_does_not_admit_undersized_vias(self):
        small = SYNTHETIC_BOARD.replace("(end 10 0)", "(end 2 0)").replace(
            "(size 0.6) (drill 0.3)", "(size 0.4) (drill 0.15)")
        result, output = self.rank_sources([SYNTHETIC_BOARD, small], [self.CLEAN_DRC, self.CLEAN_DRC])
        self.assertEqual(result, 0)
        self.assertRegex(output, r"(?m)^ +2 +[0-9. ]+  SMALL VIAS$")
        self.assertIn(">> best by signal integrity: Candidate 1", output)
        self.assertIn("top geometric scorer Candidate 2 was ineligible: VIA -- skipped", output)

    def test_clean_drc_does_not_recommend_back_side_parts(self):
        for footprint in ('Resistor_SMD:R_0402', 'TerminalBlock_GCT_TBC05'):
            with self.subTest(footprint=footprint):
                back = SYNTHETIC_BOARD.replace("(end 10 0)", "(end 2 0)").replace(
                    '(footprint "Resistor_SMD:R_0402"\n    (layer "F.Cu")',
                    f'(footprint "{footprint}"\n    (layer "B.Cu")')
                result, output = self.rank_sources([SYNTHETIC_BOARD, back], [self.CLEAN_DRC, self.CLEAN_DRC])
                self.assertEqual(result, 0)
                self.assertRegex(output, r"(?m)^ +2 +[0-9. ]+  BACK-SIDE FOOTPRINTS$")
                self.assertIn(">> best by signal integrity: Candidate 1", output)
                self.assertIn("Candidate 2 was ineligible: BACK -- skipped", output)

    def test_project_rules_refusal_names_the_rules_gate(self):
        shorter = SYNTHETIC_BOARD.replace("(end 10 0)", "(end 2 0)")
        result, output = self.rank_sources(
            [SYNTHETIC_BOARD, shorter],
            [self.CLEAN_DRC, analyze_candidates.no_drc(analyze_candidates.DRC_RULES)])
        self.assertEqual(result, 0)
        self.assertIn("top geometric scorer Candidate 2 was ineligible: RULES -- skipped", output)

    def test_via_and_rules_failure_has_one_classification_in_both_tables(self):
        small = SYNTHETIC_BOARD.replace(
            "(size 0.6) (drill 0.3)", "(size 0.4) (drill 0.15)")
        result, output = self.rank_sources(
            [small], [analyze_candidates.no_drc(analyze_candidates.DRC_RULES)])
        self.assertEqual(result, 1)
        self.assertRegex(output, r"(?m)^ +1 +[0-9.? ]+  SMALL VIAS$")
        self.assertIn("Candidate 1: VIA", output)
        self.assertNotIn("RULES (project/zone floor refusal)", output)

    def test_candidate_with_drc_fault_is_ineligible(self):
        fault = {**self.CLEAN_DRC, "errors": 1}
        shorter = SYNTHETIC_BOARD.replace("(end 10 0)", "(end 2 0)")
        result, output = self.rank_sources([SYNTHETIC_BOARD, shorter], [self.CLEAN_DRC, fault])
        self.assertEqual(result, 0)
        self.assertRegex(output, r"(?m)^ +2 +[0-9. ]+  REAL FAULTS$")
        self.assertIn(">> best by signal integrity: Candidate 1", output)
        self.assertIn("top geometric scorer Candidate 2 was ineligible: REAL -- skipped", output)

    def test_unconnected_candidate_is_ineligible(self):
        open_net = {**self.CLEAN_DRC, "unconnected": 1}
        result, output = self.rank_sources([SYNTHETIC_BOARD], [open_net])
        self.assertEqual(result, 1)
        self.assertRegex(output, r"(?m)^ +1 +[0-9. ]+  REAL FAULTS$")
        self.assertNotIn("best by signal integrity", output)

    def test_ineligible_candidates_are_not_recommended(self):
        result, output = self.rank_sources(
            [SYNTHETIC_BOARD],
            [analyze_candidates.no_drc(analyze_candidates.DRC_FAILED)])
        self.assertEqual(result, 1)
        self.assertIn("No eligible candidate", output)
        self.assertNotIn("best by signal integrity", output)

    def test_kicad_pin_error_prints_once_for_multiple_candidates(self):
        missing = analyze_candidates.no_drc(analyze_candidates.DRC_MISSING)
        with mock.patch("kicad_environment.pinned_kicad_cli_error", return_value="unexpected KiCad release"):
            result, output = self.rank_sources([SYNTHETIC_BOARD] * 2, [missing] * 2)
        self.assertEqual(result, 1)
        self.assertEqual(output.count("unexpected KiCad release"), 1)

    def test_tag_legend_prints_without_drc(self):
        result, output = self.rank_sources(
            [SYNTHETIC_BOARD],
            [analyze_candidates.no_drc(analyze_candidates.DRC_MISSING)])
        self.assertEqual(result, 1)
        self.assertIn("DRC skipped", output)
        self.assertIn("eligible: 'ok' = clean after zone refill.", output)
        for tag in ("'VIA' = SMALL VIAS", "'GEOM' = VIA GEOMETRY",
                    "'?' and 'FAILED' = NOT GATED", "'BACK' = BACK-SIDE FOOTPRINTS",
                    "'RULES' = ", "'REAL' = REAL FAULTS"):
            self.assertRegex(output, r"ineligible: .*" + re.escape(tag))

    def test_floor_refusals_have_a_distinct_report(self):
        result, output = self.rank_sources(
            [SYNTHETIC_BOARD, SYNTHETIC_BOARD],
            [analyze_candidates.no_drc(analyze_candidates.DRC_RULES),
             analyze_candidates.no_drc(analyze_candidates.DRC_MISSING)])
        self.assertEqual(result, 1)
        self.assertIn("OVERALL ROUTING  (DRC skipped)", output)
        self.assertIn("unconn  flag", output)
        self.assertIn("RULES (project/zone floor refusal)", output)
        self.assertIn("Candidate 1: RULES", output)
        self.assertNotIn("DRC run failed", output)

    def test_unrouted_candidate_leaves_complete_candidate_eligible(self):
        with tempfile.TemporaryDirectory() as directory:
            incomplete = Path(directory) / "Candidate 1.kicad_pcb"
            complete = Path(directory) / "Candidate 2.kicad_pcb"
            incomplete.write_text(SYNTHETIC_BOARD.replace("(end 10 0)", "(end 0 0)"), encoding="utf-8")
            complete.write_text(SYNTHETIC_BOARD, encoding="utf-8")
            with contextlib.redirect_stdout(io.StringIO()) as output, \
                    contextlib.redirect_stderr(io.StringIO()) as errors, \
                    mock.patch.object(analyze_candidates, "run_drc", return_value=self.CLEAN_DRC) as drc:
                result = analyze_candidates.main([str(incomplete), str(complete)])
        self.assertEqual(result, 0)
        self.assertIn(f"unrouted critical nets in {incomplete}: DATA", errors.getvalue())
        self.assertIn(">> best by signal integrity: Candidate 2", output.getvalue())
        drc.assert_called_once_with(str(complete))

    def test_unrouted_candidate_stops_before_skew_or_score_reports(self):
        source = SYNTHETIC_BOARD.replace("(end 10 0)", "(end 0 0)")
        with tempfile.TemporaryDirectory() as directory:
            board = Path(directory) / "Candidate 1.kicad_pcb"
            board.write_text(source, encoding="utf-8")

            with mock.patch("builtins.print") as emit, \
                    mock.patch.object(analyze_candidates, "run_drc") as run_drc:
                result = analyze_candidates.main([str(board)])

        output = self.emitted(emit)
        self.assertEqual(result, 1)
        self.assertIn("unrouted critical nets", output)
        self.assertIs(emit.call_args.kwargs["file"], sys.stderr)
        self.assertNotIn("PAIR SKEW", output)
        self.assertNotIn("SIGNAL-INTEGRITY SCORE", output)
        run_drc.assert_not_called()

    def test_dotted_directory_labels_survive_trailing_separators(self):
        with tempfile.TemporaryDirectory() as directory:
            folders = []
            for name in ("route.1", "route.2"):
                folder = Path(directory) / name
                folder.mkdir()
                (folder / "board.kicad_pcb").write_text(SYNTHETIC_BOARD, encoding="utf-8")
                folders.append(str(folder) + os.sep)
            with mock.patch("builtins.print") as emit, mock.patch.object(
                    analyze_candidates, "run_drc", return_value=self.CLEAN_DRC):
                self.assertEqual(analyze_candidates.main(folders), 0)
            output = self.emitted(emit)
            for label in ("route.1", "route.2"):
                self.assertIn(label, output)

    def test_two_runs_of_one_label_stop_rather_than_rank_one(self):
        with tempfile.TemporaryDirectory() as directory:
            boards = []
            for run in ("runA", "runB"):
                folder = Path(directory) / run / "Candidate 1"
                folder.mkdir(parents=True)
                board = folder / "phantasm.kicad_pcb"
                board.write_text(SYNTHETIC_BOARD, encoding="utf-8")
                boards.append(str(folder))

            with mock.patch("builtins.print") as emit, \
                    mock.patch.object(analyze_candidates, "run_drc") as run_drc:
                result = analyze_candidates.main(boards)

        output = self.emitted(emit)
        self.assertEqual(result, 1)
        self.assertIn("names two boards", output)
        for board in boards:
            self.assertIn(board, output)
        run_drc.assert_not_called()


class ResolveKicadCliTests(unittest.TestCase):
    def test_absolute_install_path_is_used_as_is(self):
        with tempfile.TemporaryDirectory() as directory:
            cli = Path(directory) / "kicad-cli"
            cli.touch()

            with mock.patch.object(analyze_candidates, "kicad_cli",
                                   return_value=str(cli)):
                self.assertEqual(analyze_candidates.resolve_kicad_cli(), str(cli))

    def test_bare_name_resolves_through_path(self):
        with mock.patch.object(analyze_candidates, "kicad_cli",
                               return_value="kicad-cli"), \
                mock.patch.object(analyze_candidates.shutil, "which",
                                  return_value="/opt/homebrew/bin/kicad-cli") as which:
            self.assertEqual(analyze_candidates.resolve_kicad_cli(),
                             "/opt/homebrew/bin/kicad-cli")
        which.assert_called_once_with("kicad-cli")

    def test_unresolvable_name_is_none(self):
        with mock.patch.object(analyze_candidates, "kicad_cli",
                               return_value="kicad-cli"), \
                mock.patch.object(analyze_candidates.shutil, "which",
                                  return_value=None):
            self.assertIsNone(analyze_candidates.resolve_kicad_cli())

    def test_an_unusable_kicad_is_ungated_not_fatal(self):
        with mock.patch.dict(os.environ, {}, clear=True), \
                mock.patch.object(analyze_candidates, "kicad_cli",
                               side_effect=SystemExit("KiCad 9, gates need 10")):
            self.assertIsNone(analyze_candidates.resolve_kicad_cli())

    def test_explicit_bad_override_is_not_an_ungated_run(self):
        with mock.patch.dict(os.environ, {"KICAD_CLI": "missing-cli"}), \
                mock.patch.object(analyze_candidates, "kicad_cli",
                                  side_effect=SystemExit("KICAD_CLI: missing-cli")), \
                self.assertRaisesRegex(SystemExit, "missing-cli"):
            analyze_candidates.resolve_kicad_cli()

    def test_drc_gate_reports_missing_only_when_unresolvable(self):
        with mock.patch.object(analyze_candidates, "resolve_kicad_cli",
                               return_value=None), \
                mock.patch.object(analyze_candidates.fab_gates, "validate_project_rules"), \
                mock.patch.object(analyze_candidates.fab_gates, "validate_zone_geometry"):
            self.assertEqual(analyze_candidates.run_drc("board.kicad_pcb")["status"],
                             analyze_candidates.DRC_MISSING)


def zone_clearance():
    """A clearance violation between a via and a copper pour."""
    return {"type": "clearance",
            "items": [{"description": "Via [/DATA] on F.Cu - B.Cu"},
                      {"description": "Zone [GND] on In1.Cu"}]}


class RunDrcReportTests(unittest.TestCase):
    """The gate reads kicad-cli's JSON report, so a shape change can't read clean."""

    def test_failed_cli_surfaces_stderr(self):
        result = subprocess.CompletedProcess(["kicad-cli"], 1, b"", b"cannot load board\n")
        stderr = io.StringIO()
        with mock.patch.object(analyze_candidates, "resolve_kicad_cli", return_value="kicad-cli"), \
                mock.patch.object(analyze_candidates.fab_gates, "validate_project_rules"), \
                mock.patch.object(analyze_candidates.fab_gates, "validate_zone_geometry"), \
                mock.patch.object(analyze_candidates.subprocess, "run", return_value=result), \
                contextlib.redirect_stderr(stderr):
            self.assertEqual(analyze_candidates.run_drc("board.kicad_pcb")["status"],
                             analyze_candidates.DRC_FAILED)
        self.assertEqual(stderr.getvalue(), "cannot load board\n")

    def run_drc(self, report_text):
        def write_report(cmd, **kwargs):
            Path(cmd[cmd.index("-o") + 1]).write_text(report_text,
                                                      encoding="utf-8")
            return subprocess.CompletedProcess(cmd, 0)

        return self.run_drc_with(write_report)

    def run_drc_with(self, side_effect):
        with mock.patch.object(analyze_candidates, "resolve_kicad_cli",
                               return_value="kicad-cli"), \
                mock.patch.object(analyze_candidates.fab_gates, "validate_project_rules"), \
                mock.patch.object(analyze_candidates.fab_gates, "validate_zone_geometry"), \
                mock.patch.object(analyze_candidates.subprocess, "run",
                                  side_effect=side_effect) as run:
            result = analyze_candidates.run_drc("board.kicad_pcb")
        self.assertIn("json", run.call_args.args[0])
        self.assertIn("--refill-zones", run.call_args.args[0])
        return result

    def test_relaxed_project_floors_prevent_drc(self):
        with mock.patch.object(analyze_candidates, "resolve_kicad_cli",
                               return_value="kicad-cli"), mock.patch.object(
                analyze_candidates.fab_gates, "validate_project_rules",
                side_effect=analyze_candidates.fab_gates.ProjectRulesError("relaxed floors")), \
                mock.patch.object(analyze_candidates.subprocess, "run") as run:
            result = analyze_candidates.run_drc("candidate.kicad_pcb")
        self.assertEqual(result["status"], analyze_candidates.DRC_RULES)
        run.assert_not_called()

    def test_unmanufacturable_zones_prevent_drc(self):
        with mock.patch.object(analyze_candidates, "resolve_kicad_cli",
                               return_value="kicad-cli"), \
                mock.patch.object(analyze_candidates.fab_gates, "validate_project_rules"), \
                mock.patch.object(analyze_candidates.fab_gates, "validate_zone_geometry",
                                  side_effect=analyze_candidates.fab_gates.ZoneGeometryError(
                                      "thermal_gap below fabrication floor")), \
                mock.patch.object(analyze_candidates.subprocess, "run") as run:
            result = analyze_candidates.run_drc("candidate.kicad_pcb")
        self.assertEqual(result["status"], analyze_candidates.DRC_RULES)
        run.assert_not_called()

    def test_floor_checks_run_without_kicad_and_report_rules(self):
        for validator, error in (("validate_project_rules", analyze_candidates.fab_gates.ProjectRulesError("rules")),
                                 ("validate_zone_geometry", analyze_candidates.fab_gates.ZoneGeometryError("zones"))):
            with self.subTest(validator=validator), \
                    mock.patch.object(analyze_candidates, "resolve_kicad_cli", return_value=None) as resolve, \
                    mock.patch.object(analyze_candidates.fab_gates, "validate_project_rules") as rules, \
                    mock.patch.object(analyze_candidates.fab_gates, "validate_zone_geometry") as zones:
                (rules if validator == "validate_project_rules" else zones).side_effect = error
                self.assertEqual(analyze_candidates.run_drc("candidate.kicad_pcb")["status"],
                                 analyze_candidates.DRC_RULES)
                rules.assert_called_once_with("candidate.kicad_pro")
                zones.assert_called_once_with("candidate.kicad_pcb")
                resolve.assert_not_called()

    def test_counts_violations_and_unconnected_items(self):
        report = self.run_drc(json.dumps({
            "violations": [zone_clearance(), zone_clearance(),
                           {"type": "shorting_items", "items": [
                               {"description": "Track [/DATA] on F.Cu"},
                               {"description": "Track [/CLK] on F.Cu"}]}],
            "unconnected_items": [{"type": "unconnected_items"}],
        }))

        self.assertEqual(report["status"], analyze_candidates.DRC_OK)
        self.assertEqual(report["errors"], 3)
        self.assertEqual(report["unconnected"], 1)

    def test_zone_clearance_after_refill_is_ineligible(self):
        report = self.run_drc(json.dumps({"violations": [zone_clearance()],
                                          "unconnected_items": []}))
        candidate = {"back_footprints": [], "small_vias": 0, "via_error": None, "drc": report}
        self.assertEqual(analyze_candidates.gate_tag(candidate), "REAL")

    def test_clean_report_reports_no_faults(self):
        report = self.run_drc(json.dumps({"violations": [],
                                          "unconnected_items": []}))

        self.assertEqual(report["status"], analyze_candidates.DRC_OK)
        self.assertEqual((report["errors"], report["unconnected"]), (0, 0))

    def test_report_without_sections_fails_rather_than_reading_clean(self):
        with contextlib.redirect_stderr(io.StringIO()) as errors:
            report = self.run_drc(json.dumps({"violations": []}))
        self.assertEqual(report["status"], analyze_candidates.DRC_FAILED)
        self.assertIn("board.kicad_pcb: DRC report has no violations/unconnected_items sections",
                      errors.getvalue())

    def test_timeout_reports_board_and_reason(self):
        timeout = subprocess.TimeoutExpired(["kicad-cli"], 120)
        with contextlib.redirect_stderr(io.StringIO()) as errors:
            report = self.run_drc_with(timeout)
        self.assertEqual(report["status"], analyze_candidates.DRC_FAILED)
        self.assertIn(f"board.kicad_pcb: {timeout}", errors.getvalue())

    def test_drc_refills_empty_pours_without_saving_the_board(self):
        if analyze_candidates.resolve_kicad_cli() is None:
            self.skipTest(f"requires KiCad {kicad_common.KICAD_VERSION}")

        archived = committed_project("1.2") / "routed"
        unfilled, _ = heal_zones((archived / "phantasm.kicad_pcb").read_text(encoding="utf-8"))
        self.assertNotIn("(filled_polygon", unfilled)
        with tempfile.TemporaryDirectory() as directory:
            board = Path(directory) / "phantasm.kicad_pcb"
            source = unfilled.encode("utf-8")
            board.write_bytes(source)
            project = board.with_suffix(".kicad_pro")
            shutil.copyfile(archived / project.name, project)
            with contextlib.redirect_stdout(io.StringIO()):
                heal_project(project)

            result = analyze_candidates.run_drc(str(board))

            self.assertEqual(result, analyze_candidates.no_drc(analyze_candidates.DRC_OK))
            self.assertEqual(board.read_bytes(), source)


if __name__ == "__main__":
    unittest.main()
