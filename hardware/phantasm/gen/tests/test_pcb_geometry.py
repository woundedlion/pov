import os
import math
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import pcb
import pcb_footprints
import pcb_model
import pcb_pack
import sexp
from kicad_env import footprints_by_ref, read
from kicad_common import F, rotate_point
from committed_boards import committed_board


ROUTED = committed_board()
UNPLACED = committed_board("1.2")


def _without_uuids(node):
    if not isinstance(node, list):
        return node
    return tuple(
        _without_uuids(child)
        for child in node
        if not (isinstance(child, list) and child and child[0] == "uuid")
    )


def _silk_outline(footprint):
    return [
        node
        for node in footprint
        if isinstance(node, list) and node
        and node[0] in ("fp_line", "fp_arc")
        and sexp.val(node, "layer")[0] == "F.SilkS"
    ]


class FootprintBoundsTests(unittest.TestCase):
    def test_circle_uses_full_radius(self):
        footprint = sexp.parse("(footprint (fp_circle (center 2 3) (end 5 7)))")[0]
        self.assertEqual(pcb.fp_bbox(footprint), (-3.0, -2.0, 7.0, 8.0))

    def test_arc_includes_cardinal_extrema(self):
        footprint = sexp.parse(
            "(footprint (fp_arc (start 0.8 0.6) (mid -0.6 0.8) (end -0.8 -0.6)))")[0]
        bounds = pcb.fp_bbox(footprint)
        for actual, expected in zip(bounds, (-1.0, -0.6, 0.8, 1.0)):
            self.assertAlmostEqual(actual, expected)


    def test_rotated_custom_pad_obstructs_only_its_board_extent(self):
        probe = sexp.parse_one(
            '(footprint "Probe" (layer "F.Cu") (at 20 20 90)'
            ' (property "Reference" "U1")'
            ' (pad "1" smd custom (at 1 2 90) (size 0.5 0.5) (layers "F.Cu")'
            ' (primitives (gr_line (start 0 0) (end 4 0) (width 0.5)))))')
        reserved = sexp.parse_one(
            '(footprint "Terminal" (layer "F.Cu") (at 30 20 0)'
            ' (property "Reference" "J1")'
            ' (zone (name "Terminal wire access")'
            ' (polygon (pts (xy 21.5 15.5) (xy 22.5 15.5)'
            ' (xy 22.5 16.5) (xy 21.5 16.5)))))')
        with self.assertRaisesRegex(ValueError, "J1 Terminal wire access obstructed by U1"):
            pcb_footprints.validate_front_access([reserved, probe], pcb.QUILTER_LENGTH)

        points = F(F(F(reserved, "zone")[0], "polygon")[0], "pts")[0]
        points[1:] = [["xy", 19.5, 18.5], ["xy", 20.5, 18.5],
                      ["xy", 20.5, 19.5], ["xy", 19.5, 19.5]]
        pcb_footprints.validate_front_access([reserved, probe], pcb.QUILTER_LENGTH)


class RotatedBoundsTests(unittest.TestCase):
    BOX = (-1.0, -3.0, 2.0, 4.0)

    def test_right_angles_swap_the_extent(self):
        self.assertEqual(pcb_pack.rotate_box(self.BOX, 0), self.BOX)
        self.assertEqual(pcb_pack.rotate_box(self.BOX, 90), (-3.0, -2.0, 4.0, 1.0))
        self.assertEqual(pcb_pack.rotate_box(self.BOX, 180), (-2.0, -4.0, 1.0, 3.0))
        self.assertEqual(pcb_pack.rotate_box(self.BOX, 270), (-4.0, -1.0, 3.0, 2.0))

    def test_rejects_an_angle_it_cannot_rotate(self):
        for rot in (45, "90", sexp.Sym("90")):
            with self.subTest(rot=rot):
                with self.assertRaisesRegex(ValueError, "0/90/180/270"):
                    pcb_pack.rotate_box(self.BOX, rot)


class RoutedTraceTests(unittest.TestCase):
    def test_master_enable_bottom_route_uses_an_obtuse_corner(self):
        board_path = ROUTED
        board = read(board_path)
        expected_corner = (23.544, 23.506)
        segments = [
            node
            for node in F(board, "segment")
            if sexp.val(node, "net") == ["/MASTER_EN"]
            and sexp.val(node, "layer") == ["B.Cu"]
            and expected_corner in {
                tuple(map(float, sexp.val(node, "start")[:2])),
                tuple(map(float, sexp.val(node, "end")[:2])),
            }
        ]
        self.assertEqual(len(segments), 2)

        endpoints = [
            {
                tuple(map(float, sexp.val(segment, "start")[:2])),
                tuple(map(float, sexp.val(segment, "end")[:2])),
            }
            for segment in segments
        ]
        corner, = endpoints[0] & endpoints[1]
        outer = [next(iter(points - {corner})) for points in endpoints]
        vectors = [(x - corner[0], y - corner[1]) for x, y in outer]
        cosine = sum(a * b for a, b in zip(*vectors)) / math.prod(
            math.hypot(*vector) for vector in vectors
        )
        angle = math.degrees(math.acos(max(-1.0, min(1.0, cosine))))
        self.assertGreater(angle, 90.0)


class CathodeMarkTests(unittest.TestCase):
    """A reversed D_BUS forward-clamps the bus below logic HIGH. The silk bar
    beside pad 1 shows its orientation on the assembled board."""

    def test_d_bus_carries_a_silk_bar_beside_its_cathode(self):
        for board_path in (ROUTED, UNPLACED):
            with self.subTest(project=board_path.parent.name):
                board = read(board_path)
                footprint = footprints_by_ref(board)["D_BUS"]
                cathode_x, = [
                    float(sexp.val(pad, "at")[0])
                    for pad in F(footprint, "pad")
                    if str(pad[1]) == "1"
                ]
                bars = [
                    node
                    for node in F(footprint, "fp_line")
                    if sexp.val(node, "layer")[0] == "F.SilkS"
                    and max(float(sexp.val(node, "start")[0]),
                            float(sexp.val(node, "end")[0])) <= cathode_x
                ]
                self.assertEqual(len(bars), 1)


class IdStrapSilkscreenTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.boards = {
            path: read(path)
            for path in (ROUTED, UNPLACED, committed_board("1.3"))
        }

    def test_every_id_strap_has_the_same_outline(self):
        for path, board in self.boards.items():
            expected = [_without_uuids(node)
                        for node in _silk_outline(footprints_by_ref(board)["JP_ID0"])]
            self.assertEqual(
                [node[0] for node in expected].count("fp_line"), 4)
            self.assertEqual(
                [node[0] for node in expected].count("fp_arc"), 4)
            for ref in ("JP_ID1", "JP_ID2", "JP_SHLD"):
                with self.subTest(board=path.parent.name, ref=ref):
                    actual = [_without_uuids(node) for node in
                              _silk_outline(footprints_by_ref(board)[ref])]
                    self.assertEqual(actual, expected)

    def test_generator_keeps_jp_id2_outline_on_silkscreen(self):
        fixture_root = self.enterContext(tempfile.TemporaryDirectory())
        self.enterContext(mock.patch.object(pcb_footprints, "FP_DIR", fixture_root))
        source = footprints_by_ref(self.boards[ROUTED])["JP_ID0"]
        libid = "Test:Jumper"
        with mock.patch.dict(pcb_footprints._MOD_CACHE, {(os.path.join(pcb_footprints.FP_DIR, "Test.pretty"), libid): source}):
            generated = pcb_footprints.embed(libid, "JP_ID2", "Jumper", 0, 0, 0,
                                             {}, {})
        self.assertEqual(len(_silk_outline(generated)), 8)

    def test_boards_describe_the_id2_half_of_the_truth_table(self):
        expected = "N8 ID2 OPEN=0-3 GND=4-7; M=OPEN; SHLD=M"
        for path, board in self.boards.items():
            texts = [str(node[1]) for node in F(board, "gr_text")
                     if sexp.val(node, "layer")[0] == "B.SilkS"]
            with self.subTest(board=path.parent.name):
                self.assertIn(expected, texts)
                self.assertIn("ID  ID0   ID1   ROLE(N4)", texts)


class RotationPolicyTests(unittest.TestCase):
    """Only R*/C* chip parts other than C_IN may be packed at 90."""

    def test_chip_passives_rotate(self):
        for ref in ("R1", "R_D1", "C_DEC1", "C_LF"):
            self.assertTrue(pcb_pack._rotatable(ref), ref)

    def test_jumpers_c_in_and_non_rc_parts_stay_at_zero(self):
        for ref in ("C_IN", "JP_ID0", "JP_SHLD", "D_BUS", "F1", "FB", "U1"):
            self.assertFalse(pcb_pack._rotatable(ref), ref)

    def test_every_connector_is_pinned_to_a_board_end(self):
        pinned = set(pcb_model.HUB_CONNS) | set(pcb_model.FAR_CONNS)
        components = pcb_model.schematic_components(UNPLACED.with_suffix(".kicad_sch"))
        connectors = {part.ref for part in components
                      if part.ref.startswith("J") and not part.ref.startswith("JP")}
        self.assertTrue(connectors)
        self.assertEqual(connectors - pinned, set())


class BoardWidthCapTests(unittest.TestCase):
    """R-MECH-6 caps the segment board width."""

    def test_the_staged_board_note_names_the_same_cap(self):
        texts = [str(node[1]) for node in read(UNPLACED)
                 if isinstance(node, list) and node and node[0] == "gr_text"]
        self.assertTrue(
            any(f"width <={pcb.fmt(pcb.PCB_W_MAX)}mm" in text for text in texts),
            texts)


class MountingKeepoutTests(unittest.TestCase):
    """Nothing may be packed onto a mounting hole: the screw head sits there,
    and the hole footprint's courtyard reaches past the screw-head square."""

    BOXES = {
        "J1": (-1.8, -3.0, 1.8, 3.0),
        "J2": (-1.8, -1.8, 1.8, 6.8),
        "J3A": (-1.8, -4.3, 1.8, 4.3),
        "J3B": (-1.8, -4.3, 1.8, 4.3),
        "U_MCU": (-24.2, -9.5, 24.2, 9.5),
        "C_IN": (-1.5, -0.8, 1.5, 0.8),
        "R1": (-1.5, -0.8, 1.5, 0.8),
    }

    def test_pack_places_every_part_clear_of_every_hole(self):
        place, length = pcb.pack(dict(self.BOXES), pcb.PCB_W)
        self.assertEqual(sorted(place), sorted(self.BOXES))
        self.assertEqual(pcb.keepout_clashes(place, self.BOXES, length), [])

    def test_packed_terminal_wire_entries_face_outward(self):
        place, _ = pcb.pack(self.BOXES, pcb.PCB_W)
        for ref in pcb_model.HUB_CONNS + pcb_model.FAR_CONNS:
            with self.subTest(ref=ref):
                entry_x, _ = rotate_point((-1, 0), place[ref][2])
                self.assertAlmostEqual(entry_x, 1 if ref in pcb_model.FAR_CONNS else -1)

    def test_far_column_has_one_gap_after_the_interior(self):
        gap = 1.2
        place, _ = pcb.pack(dict(self.BOXES), pcb.PCB_W, gap=gap)
        bounds = {}
        for ref, (x, _, rotation) in place.items():
            left, _, right, _ = pcb_pack.rotate_box(self.BOXES[ref], rotation)
            bounds[ref] = (x + left, x + right)
        interior_right = max(bounds[ref][1] for ref in ("U_MCU", "C_IN", "R1"))
        far_left = min(bounds[ref][0] for ref in ("J3A", "J3B"))
        self.assertAlmostEqual(far_left - interior_right, gap, places=3)

    def test_packed_length_reserves_a_tail_for_the_far_holes(self):
        place, length = pcb.pack(dict(self.BOXES), pcb.PCB_W)
        extent = max(x + pcb_pack.rotate_box(self.BOXES[ref], rot)[2]
                     for ref, (x, _, rot) in place.items())
        self.assertGreaterEqual(length - extent,
                                pcb_model.MOUNTING_HOLE_INSET + pcb_model.MOUNTING_RESERVE_HALF_SIDE)

    def test_pack_keeps_every_part_inside_the_outline(self):
        place, length = pcb.pack(dict(self.BOXES), pcb.PCB_W)
        self.assertEqual(
            pcb.outline_overflows(place, self.BOXES, length, list(self.BOXES)), [])

    def test_a_part_too_tall_to_pack_overflows_the_outline(self):
        boxes = dict(self.BOXES, TALL=(-1.5, -pcb.PCB_W, 1.5, pcb.PCB_W))
        place, length = pcb.pack(boxes, pcb.PCB_W)
        self.assertEqual(
            [entry.split()[0]
             for entry in pcb.outline_overflows(place, boxes, length, list(boxes))],
            ["TALL"])

    def test_clash_report_names_the_hole(self):
        place = {"J1": (pcb_model.MOUNTING_HOLE_INSET, pcb_model.MOUNTING_HOLE_INSET, 0)}
        self.assertEqual(pcb.keepout_clashes(place, self.BOXES, 40.0), ["J1/H1"])

    def test_a_part_flush_with_the_reservation_edge_is_not_a_clash(self):
        edge = pcb_model.MOUNTING_HOLE_INSET + pcb_model.MOUNTING_RESERVE_HALF_SIDE
        place = {"C_IN": (edge + 1.5, pcb_model.MOUNTING_HOLE_INSET, 0)}
        self.assertEqual(pcb.keepout_clashes(place, self.BOXES, 40.0), [])

    def test_the_reservation_covers_the_hole_courtyard(self):
        self.assertGreater(pcb_model.MOUNTING_RESERVE_HALF_SIDE,
                           pcb_model.MOUNTING_COURTYARD_RADIUS)

    def test_a_part_flush_with_the_screw_head_still_clashes(self):
        edge = pcb_model.MOUNTING_HOLE_INSET + pcb_model.MOUNTING_KEEPOUT_HALF_SIDE
        place = {"C_IN": (edge + 1.5, pcb_model.MOUNTING_HOLE_INSET, 0)}
        self.assertEqual(pcb.keepout_clashes(place, self.BOXES, 40.0),
                         ["C_IN/H1"])


if __name__ == "__main__":
    unittest.main()
