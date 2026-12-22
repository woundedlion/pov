import sys
import unittest
from unittest import mock
from pathlib import Path

GEN = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(GEN))

import builder  # noqa: E402
import sexp  # noqa: E402
from kicad_env import read  # noqa: E402
from kicad_common import F  # noqa: E402
from pin_landing import dangling_pins, pin_positions, placed_pins  # noqa: E402

from committed_boards import committed_project  # noqa: E402

SCHEMATIC = committed_project() / "phantasm.kicad_sch"

ORIGIN = (10.0, 20.0)
LOCAL = (2.0, 1.0)  # library frame, y up

# Library (2, 1) is (2, -1) on screen before rotation.
TRANSFORM_CASES = [
    (0, (12.0, 19.0)),
    (90, (9.0, 18.0)),
    (180, (8.0, 21.0)),
    (270, (11.0, 22.0)),
]

# Screen stub direction for an unplaced pin: the pin angle points tip->body in
# the y-up library frame, so outward is angle+180, y-flipped onto the screen.
OUTWARD = {0: (-1, 0), 90: (0, 1), 180: (1, 0), 270: (0, -1)}
ROTATE = {
    0: lambda v: v,
    90: lambda v: (v[1], -v[0]),
    180: lambda v: (-v[0], -v[1]),
    270: lambda v: (-v[1], v[0]),
}

PIN_DIR_HAND_CHECKED = [
    # (pin angle, rot, expected stub direction)
    (0, 0, (-1, 0)),   # pin left of body: stub goes left
    (90, 0, (0, 1)),   # pin below body: stub goes down (screen y is down)
    (0, 90, (0, 1)),   # left stub turned a quarter CCW: down
]


def stub_symbol(angle, rot):
    sym = builder.Symbol("Test:Stub", "U1", "stub", 0, 0, rot=rot)
    sym._pins = {"1": {"x": 0.0, "y": 0.0, "angle": float(angle), "name": "1"}}
    return sym


class TransformMatrixTests(unittest.TestCase):
    def test_rotation_matrix(self):
        for rot, expected in TRANSFORM_CASES:
            with self.subTest(rot=rot):
                got = builder.transform(*ORIGIN, rot, *LOCAL)
                self.assertEqual(got, expected)

    def test_symbol_origin_is_a_fixed_point(self):
        for rot, _ in TRANSFORM_CASES:
            with self.subTest(rot=rot):
                got = builder.transform(*ORIGIN, rot, 0.0, 0.0)
                self.assertEqual(got, ORIGIN)


class PinDirMatrixTests(unittest.TestCase):
    def test_hand_checked_cases(self):
        for angle, rot, expected in PIN_DIR_HAND_CHECKED:
            with self.subTest(angle=angle, rot=rot):
                self.assertEqual(stub_symbol(angle, rot).pin_dir("1"),
                                 expected)

    def test_full_rotation_matrix(self):
        for angle, outward in OUTWARD.items():
            for rot, turn in ROTATE.items():
                with self.subTest(angle=angle, rot=rot):
                    got = stub_symbol(angle, rot).pin_dir("1")
                    self.assertEqual(got, turn(outward))


class PlacedPinTests(unittest.TestCase):
    def fixture(self):
        return sexp.parse_one('''(kicad_sch
            (lib_symbols (symbol "Test:Dual"
                (symbol "Dual_0_1"
                    (pin passive line (at 1 0) (name "common") (number "0"))
                    (pin passive line (at 0 0) (name "override") (number "1")))
                (symbol "Dual_1_1"
                    (pin passive line (at 2 1) (name "one") (number "1"))
                    (pin passive line (at 4 2) (name "two") (number "2")))
                (symbol "Dual_2_1"
                    (pin passive line (at 6 3) (name "three") (number "3")))))
            (symbol (lib_id "Test:Dual") (at 10 20 90) (unit 1)
                (property "Reference" "U1"))
            (symbol (lib_id "Test:Dual") (at 30 40)
                (property "Reference" "U2"))
            (symbol (lib_id "Test:Dual") (at 50 60 180) (unit 2)
                (property "Reference" "U3")))''')

    def test_mirrored_symbol_is_rejected(self):
        root = self.fixture()
        F(root, "symbol")[0].append(["mirror", "x"])
        with self.assertRaisesRegex(ValueError, "mirrored"):
            list(placed_pins(root))

    def test_placed_pin_coordinates_are_hand_checked_across_units_and_transforms(self):
        root = self.fixture()
        expected = [
            ("U1", "0", (10.0, 19.0)), ("U1", "1", (9.0, 18.0)), ("U1", "2", (8.0, 16.0)),
            ("U2", "0", (31.0, 40.0)), ("U2", "1", (32.0, 39.0)), ("U2", "2", (34.0, 38.0)),
            ("U3", "0", (49.0, 60.0)), ("U3", "1", (50.0, 60.0)), ("U3", "3", (44.0, 63.0)),
        ]
        self.assertEqual(list(placed_pins(root)), expected)
        self.assertEqual(pin_positions(root), {(ref, number): point for ref, number, point in expected})

    def test_dangling_pins_respect_anchors_and_coincident_pins(self):
        root = self.fixture()
        root.extend(sexp.parse('''
            (wire (pts (xy 10 19) (xy 9 18)))
            (no_connect (at 8 16))
            (label "L" (at 31 40))
            (global_label "G" (at 32 39))
            (hierarchical_label "H" (at 34 38))
            (junction (at 49 60))
            (symbol (lib_id "Test:Single") (at 50 60) (property "Reference" "U4"))'''))
        F(root, "lib_symbols")[0].append(sexp.parse_one('''(symbol "Test:Single"
            (symbol "Single_0_1" (pin passive line (at 0 0) (name "single") (number "0"))))'''))
        self.assertEqual(dangling_pins(root), [("U3", "3", (44.0, 63.0))])


class DumpsTests(unittest.TestCase):
    def build(self):
        b = builder.Builder("Test")
        b.wire((0.0, 0.0), (10.0, 0.0))
        b.junction((10.0, 0.0))
        b.junction((10.0, 0.0))
        b.label((10.0, 0.0), "NET")
        b.text((0.0, 10.0), "block")
        return b

    def test_dumps_is_idempotent(self):
        b = self.build()
        self.assertEqual(b.dumps(), b.dumps())

    def test_repeated_junctions_collapse_to_one(self):
        self.assertEqual(self.build().dumps().count("\t(junction\n"), 1)

    def test_derived_properties_override_and_extend_the_base(self):
        base = ['symbol', 'Base', ['property', 'Value', 'base'],
                ['symbol', 'Base_1_1']]
        derived = ['symbol', 'Derived', ['property', 'Value', 'derived'],
                   ['property', 'Manufacturer', 'Vendor']]
        builder.overlay_props(base, derived)
        self.assertEqual(base, ['symbol', 'Base',
                               ['property', 'Value', 'derived'],
                               ['property', 'Manufacturer', 'Vendor'],
                               ['symbol', 'Base_1_1']])
        derived[3][2] = 'changed'
        self.assertEqual(base[3][2], 'Vendor')

    def test_flattened_stock_symbol_keeps_derived_only_fields(self):
        symbols = {
            'Base': ['symbol', 'Base', ['property', 'Value', 'base'],
                     ['symbol', 'Base_1_1']],
            'Derived': ['symbol', 'Derived', ['extends', 'Base'],
                        ['property', 'Manufacturer', 'Vendor']],
        }
        with mock.patch.object(sexp, 'get_symbol', side_effect=lambda lib, name: symbols[name]):
            resolved = builder.Builder('Test').resolve('Test', 'Derived')
        self.assertEqual(resolved[1], 'Derived')
        self.assertEqual(sexp.val(resolved, 'property'), ['Value', 'base'])
        self.assertIn(['property', 'Manufacturer', 'Vendor'], resolved)
        self.assertIn(['symbol', 'Derived_1_1'], resolved)

    def test_resolved_stock_symbol_is_an_independent_deep_copy(self):
        original = ['symbol', 'Base', ['property', 'Value', 'base'],
                    ['symbol', 'Base_1_1']]
        with mock.patch.object(sexp, 'get_symbol', return_value=original):
            b = builder.Builder('Test')
            resolved = b.resolve('Test', 'Base')
            resolved[2][2] = 'changed'
            resolved[3][1] = 'Changed_1_1'
            self.assertEqual(b.resolve('Test', 'Base'),
                             ['symbol', 'Base', ['property', 'Value', 'base'],
                              ['symbol', 'Base_1_1']])
        self.assertEqual(original, ['symbol', 'Base', ['property', 'Value', 'base'],
                                    ['symbol', 'Base_1_1']])


class SchematicPinnedTests(unittest.TestCase):
    """Pin transform against the committed, netlist-verified schematic."""

    @classmethod
    def setUpClass(cls):
        cls.root = read(SCHEMATIC)
        cls.pins = pin_positions(cls.root)
        cls.rotations = {float(sexp.val(node, "at")[2])
                         for node in F(cls.root, "symbol")}

    def test_exercises_every_rotation(self):
        self.assertEqual(self.rotations, {0.0, 90.0, 180.0, 270.0})
        self.assertGreaterEqual(len(self.pins), 100)

    def test_every_pin_lands_on_the_drawn_net(self):
        self.assertEqual(dangling_pins(self.root), [])


if __name__ == "__main__":
    unittest.main()
