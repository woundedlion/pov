import os
import sys
import tempfile
import unittest
import unittest.mock
from pathlib import Path

GEN_DIR = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(GEN_DIR))

import fab  # noqa: E402
import pcb_footprints  # noqa: E402
import pcb_model  # noqa: E402
import pcb  # noqa: E402
import sexp  # noqa: E402
from kicad_env import footprints_by_ref, read  # noqa: E402
from kicad_common import F  # noqa: E402
from committed_boards import committed_board  # noqa: E402

UNPLACED = committed_board("1.2")
PROTOTYPE = committed_board("1.3")
ROUTED = committed_board()
TEENSY_LIBRARY = Path(pcb_footprints.LOCAL_FOOTPRINT_DIR) / "Teensy4.0.kicad_mod"

# Chip-passive references whose library lands embed must leave untouched.
LIBRARY_LAND_REFS = ("R1", "R2", "R_PD", "R_S", "R_MEN", "R_DE", "R_D1", "R_D2",
                     "R_LF", "R_TX", "C_SYNC", "C_DEC1", "C_DEC2", "C_LF", "F1", "FB")


def chip(width, pitch, height=0.95):
    return (("1", -pitch, 0.0, width, height), ("2", pitch, 0.0, width, height))


# Rev 1.1 as-built lands; re-baseline to HandSolder ids and geometry when a
# regenerated rev 1.2 board is promoted. A footprint id does not
# preserve in-place pad edits, so every fitted two-pad SMD land is pinned as-built.
SHIPPED_CHIP_LANDS = {
    "R1": ("Resistor_SMD:R_0603_1608Metric", chip(1.2, 0.825)),
    "R2": ("Resistor_SMD:R_0603_1608Metric", chip(1.2, 0.825)),
    "R_PD": ("Resistor_SMD:R_0603_1608Metric", chip(1.2, 0.825)),
    "R_S": ("Resistor_SMD:R_0805_2012Metric", chip(1.4, 0.9125, 1.4)),
    "R_MEN": ("Resistor_SMD:R_0603_1608Metric", chip(0.8, 0.825)),
    "R_D1": ("Resistor_SMD:R_0805_2012Metric", chip(1.025, 0.9125, 1.4)),
    "R_D2": ("Resistor_SMD:R_0805_2012Metric", chip(1.025, 0.9125, 1.4)),
    "R_LF": ("Resistor_SMD:R_0805_2012Metric", chip(1.025, 0.9125, 1.4)),
    "C_SYNC": ("Capacitor_SMD:C_0603_1608Metric", chip(0.9, 0.775)),
    "C_DEC1": ("Capacitor_SMD:C_0603_1608Metric", chip(0.9, 0.775)),
    "C_DEC2": ("Capacitor_SMD:C_0603_1608Metric", chip(0.9, 0.775)),
    "C_LF": ("Capacitor_SMD:C_1206_3216Metric", chip(1.15, 1.475, 1.8)),
    "F1": ("Fuse:Fuse_1206_3216Metric", chip(1.25, 1.4, 1.75)),
    "FB": ("Inductor_SMD:L_1206_3216Metric", chip(1.05, 1.575, 1.9)),
    "D_BUS": ("Diode_SMD:D_SOD-323", chip(0.8, 1.1, 0.5)),
}

CHIP_LIBID = "Test:R_chip"
CHIP_MOD = """(footprint "R_chip"
\t(layer "F.Cu")
\t(pad "1" smd roundrect (at -0.825 0) (size 0.8 0.95)
\t\t(layers "F.Cu" "F.Mask" "F.Paste") (uuid "a"))
\t(pad "2" smd roundrect (at 0.825 0) (size 0.8 0.95)
\t\t(layers "F.Cu" "F.Mask" "F.Paste") (uuid "b"))
)"""

SCH_TEENSY = """(kicad_sch
\t(symbol (lib_id "phantasm:Teensy4.0")
\t\t(property "Reference" "U_MCU")
\t\t(property "Value" "Teensy4.0")
\t\t(property "Footprint" "")
\t)
)"""

SCH_BLANK_PASSIVE = """(kicad_sch
\t(symbol (lib_id "Device:R")
\t\t(property "Reference" "R1")
\t\t(property "Value" "10k")
\t\t(property "Footprint" "")
\t)
)"""


def pad_lands(node):
    """Sorted (pad number, at x, at y, size x, size y) tuples — pad numbers repeat
    on multi-pad nets. Pad angle is placement state (the footprint rotation folded
    in), not part of the land pattern."""
    lands = []
    for pad in F(node, "pad"):
        at = sexp.val(pad, "at")
        size = sexp.val(pad, "size")
        lands.append((str(pad[1]), float(at[0]), float(at[1]),
                      float(size[0]), float(size[1])))
    return tuple(sorted(lands))


def is_chip_passive(node):
    """True for a fitted two-terminal surface-mount component."""
    attrs = {str(value) for value in sexp.val(node, "attr", [])}
    return "smd" in attrs and len(F(node, "pad")) == 2


def board_lands(path, ref):
    """Pad lands the named footprint carries on a committed board."""
    node = footprints_by_ref(read(path)).get(ref)
    return pad_lands(node) if node is not None else None


def routed_chip_lands():
    return {
        ref: (str(node[1]), pad_lands(node))
        for ref, node in footprints_by_ref(read(ROUTED)).items()
        if is_chip_passive(node)
    }


class EmbedLandTests(unittest.TestCase):
    """Library passive lands survive embedding without mutating the cache."""

    def setUp(self):
        fixture_root = self.enterContext(tempfile.TemporaryDirectory())
        self.enterContext(unittest.mock.patch.object(pcb_footprints, "FP_DIR", fixture_root))
        self.cache_key = (os.path.join(pcb_footprints.FP_DIR, "Test.pretty"), CHIP_LIBID)
        pcb_footprints._MOD_CACHE[self.cache_key] = sexp.parse(CHIP_MOD)[0]
        self.addCleanup(pcb_footprints._MOD_CACHE.pop, self.cache_key, None)

    def test_embedded_footprint_leaves_the_cached_library_node_alone(self):
        before = sexp.dumps(pcb_footprints._MOD_CACHE[self.cache_key])
        node = pcb.embedded_footprint("R1", CHIP_LIBID)
        node.append([sexp.Sym("scratch")])
        self.assertEqual(sexp.dumps(pcb_footprints._MOD_CACHE[self.cache_key]), before)
        self.assertEqual(sexp.dumps(pcb.embedded_footprint("R1", CHIP_LIBID)),
                         before)

    def test_embed_keeps_the_library_land(self):
        def angles(footprint, rotation=0):
            result = {}
            for pad in F(footprint, "pad"):
                at = sexp.val(pad, "at")
                angle = float(at[2]) if len(at) > 2 else 0
                result[pad[1]] = (angle - rotation) % 180
            return result

        library = sexp.parse(CHIP_MOD)[0]
        expected = pad_lands(library)
        for ref in LIBRARY_LAND_REFS:
            for rot in (0, 90, 180):
                node = pcb_footprints.embed(CHIP_LIBID, ref, "10k", 10.0, 20.0, rot,
                                            {}, {"": 0})
                self.assertEqual(pad_lands(node), expected, f"{ref} at {rot}")
                self.assertEqual(angles(node, rot), angles(library), f"{ref} at {rot}")


class UnplacedBoardLandTests(unittest.TestCase):
    """The unplaced boards are the placement/routing input, so they are where a land
    deviation would reach fabrication."""

    def test_d_bus_uses_the_pinned_land(self):
        self.assertEqual(board_lands(UNPLACED, "D_BUS"), SHIPPED_CHIP_LANDS["D_BUS"][1])

    def test_one_land_per_footprint_library_id(self):
        for path in (UNPLACED, PROTOTYPE):
            with self.subTest(project=path.parent.name):
                families = {}
                for ref, node in footprints_by_ref(read(path)).items():
                    families.setdefault(str(node[1]), {})[ref] = pad_lands(node)
                self.assertTrue(families)
                for libid, lands in sorted(families.items()):
                    self.assertEqual(len(set(lands.values())), 1, f"{libid}: {lands}")


class RoutedBoardLandTests(unittest.TestCase):
    """The routed board is the fabrication source of truth, and its chip lands are
    not all the library ones: sync resistors are widened in place and D_BUS
    carries the Bourns land under a stock footprint id."""

    def test_routed_board_ships_the_pinned_lands(self):
        self.assertEqual(routed_chip_lands(), SHIPPED_CHIP_LANDS)


class PowerInletTests(unittest.TestCase):
    """The routed inlet and generator terminals are hand-soldered."""

    SHIPPED = "Connector_PinHeader_2.54mm:PinHeader_1x02_P2.54mm_Vertical"
    TERMINALS = ("phantasm:TerminalBlock_GCT_TBC05-02-1-G-G",
                 "phantasm:TerminalBlock_GCT_TBC05-03-1-G-G")

    def test_schematic_ships_the_unkeyed_header(self):
        with unittest.mock.patch.object(pcb_model, "SCH", str(ROUTED.with_suffix(".kicad_sch"))):
            footprints = {ref: fp for ref, fp, _, _ in pcb_model.schematic_components()}
        self.assertEqual(footprints["J1"], self.SHIPPED)

    def test_routed_board_ships_the_unkeyed_header(self):
        footprints = footprints_by_ref(read(ROUTED))
        self.assertEqual(str(footprints["J1"][1]), self.SHIPPED)

    def test_the_assembly_gate_excludes_headers_and_terminals(self):
        for footprint in (self.SHIPPED, *self.TERMINALS):
            with self.subTest(footprint=footprint):
                self.assertFalse(fab.is_assembled(
                    {"footprint": footprint, "value": "", "dnp": False}))


class TeensyLibraryTests(unittest.TestCase):
    """A board embeds its own copy of every footprint, so the generator, the
    library and every committed board each pin the Teensy footprint."""

    def library_lands(self):
        return pad_lands(read(TEENSY_LIBRARY))

    def test_generator_matches_the_committed_library(self):
        committed = read(TEENSY_LIBRARY)
        zone_uuid = str(F(F(committed, "zone")[0], "uuid")[0][1])
        with unittest.mock.patch.object(pcb_footprints, "uid", return_value=zone_uuid):
            generated = pcb.teensy_footprint()
        self.assertEqual(pad_lands(generated), self.library_lands())
        generated[1] = "Teensy4.0"
        generated.insert(2, [sexp.Sym("version"), sexp.Sym(sexp.FOOTPRINT_FORMAT)])
        generated.insert(3, [sexp.Sym("generator"), "phantasm-gen"])
        generated.insert(4, [sexp.Sym("generator_version"), sexp.GENERATOR_VERSION])
        self.assertEqual(sexp.dumps(generated) + "\n",
                         TEENSY_LIBRARY.read_text(encoding="utf-8"))

    def test_committed_boards_embed_the_library_land(self):
        expected = self.library_lands()
        for board in (ROUTED, UNPLACED, PROTOTYPE):
            with self.subTest(board=board.parent.name):
                self.assertEqual(board_lands(board, "U_MCU"), expected)


class SchematicFootprintTests(unittest.TestCase):
    """Every component must name its footprint."""

    def components(self, text):
        path = Path(self.enterContext(tempfile.TemporaryDirectory())) / "s.kicad_sch"
        path.write_text(text, encoding="utf-8")
        self.enterContext(unittest.mock.patch.object(pcb_model, "SCH", str(path)))
        return pcb_model.schematic_components()

    def test_blank_teensy_footprint_is_rejected(self):
        with self.assertRaisesRegex(SystemExit, "U_MCU.*empty Footprint"):
            self.components(SCH_TEENSY)

    def test_blank_footprint_on_another_symbol_is_rejected(self):
        with self.assertRaises(SystemExit) as caught:
            self.components(SCH_BLANK_PASSIVE)
        self.assertIn("R1", str(caught.exception))
        self.assertIn("Device:R", str(caught.exception))

    def test_committed_schematic_names_every_footprint(self):
        for ref, fp, _, _ in pcb_model.schematic_components():
            self.assertTrue(fp, ref)


if __name__ == "__main__":
    unittest.main()
