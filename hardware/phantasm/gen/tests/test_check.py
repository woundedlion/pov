import contextlib
import io
import sys
import unittest
from pathlib import Path
from unittest import mock

GEN = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(GEN))

from kicad_env import committed_board_nets, expected_nodes  # noqa: E402
import check  # noqa: E402
from constraints import SCHEMATIC_REVISIONS  # noqa: E402
import sexp  # noqa: E402


def netlist(nets):
    """Render {net: [(ref, pin), ...]} as a kicadsexpr netlist root."""
    out = ['(export (version "E") (nets']
    for code, (name, nodes) in enumerate(sorted(nets.items()), 1):
        out.append(f'(net (code "{code}") (name "/{name}")')
        out += [f'(node (ref "{ref}") (pin "{pin}"))' for ref, pin in nodes]
        out.append(")")
    out.append("))")
    return sexp.parse_one("\n".join(out))


def run(nets):
    """Run the gate over a synthetic netlist; return (ok, printed output)."""
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        ok = check.check(check.netlist_nets(netlist(nets)), "1.2")
    return ok, buf.getvalue()


def swap_pins(nets, ref, a, b):
    return {
        name: [(r, b if p == a else a if p == b else p) if r == ref else (r, p)
               for r, p in nodes]
        for name, nodes in nets.items()
    }


class NodeKeyTests(unittest.TestCase):
    def test_keys_fixed_pinouts_on_ref_and_pin(self):
        self.assertEqual(check.node_key("J2", "1"), "J2.1")
        self.assertEqual(check.node_key("U_MCU", "VIN"), "U_MCU.VIN")

    def test_keys_interchangeable_terminals_on_ref_alone(self):
        self.assertEqual(check.node_key("R_D1", "2"), "R_D1")


class ExpectTableTests(unittest.TestCase):
    def test_every_fixed_pinout_node_carries_a_pin(self):
        for revision in SCHEMATIC_REVISIONS:
            for name, keys in check.expected_nets(revision).items():
                for key in keys:
                    if key.split(".")[0] not in check.SYMMETRIC:
                        self.assertIn(".", key, f"{revision} {name}: {key} has no pin")

    def test_every_symmetric_ref_spans_two_nets(self):
        for revision in SCHEMATIC_REVISIONS:
            expected = check.expected_nets(revision)
            used = set().union(*expected.values()) & check.SYMMETRIC
            for ref in used:
                hits = [n for n, keys in expected.items() if ref in keys]
                self.assertEqual(len(hits), 2, f"{revision} {ref} on nets {sorted(hits)}")
        self.assertEqual(set().union(*(set().union(*check.expected_nets(rev).values())
                                      for rev in SCHEMATIC_REVISIONS)) & check.SYMMETRIC,
                         check.SYMMETRIC)


class MalformedNetlistTests(unittest.TestCase):
    MALFORMED = sexp.parse_one(
        '(export (nets'
        ' (net (code "1"))'
        ' (net (code "2") (name "/DATA") (node (ref "J2")))'
        ' (net (code "3") (name "/CLK") (node (ref "J2") (pin "2")))'
        "))")

    def test_skips_entries_a_malformed_export_left_incomplete(self):
        self.assertEqual(check.netlist_nets(self.MALFORMED),
                         {"DATA": set(), "CLK": {"J2.2"}})

    def test_rejects_a_local_label_colliding_with_a_power_net(self):
        root = sexp.parse_one(
            '(export (nets'
            ' (net (code "1") (name "GND") (node (ref "J1") (pin "1")))'
            ' (net (code "2") (name "/GND") (node (ref "J2") (pin "1")))'
            '))')
        with self.assertRaisesRegex(ValueError, "two nets named 'GND': 'GND' and '/GND'"):
            check.netlist_nets(root)


class GateTests(unittest.TestCase):
    def test_accepts_committed_upload_board(self):
        self.assertTrue(check.check(committed_board_nets("1.2"), "1.2"))

    def test_old_shared_input_is_rejected_for_revision_1_2(self):
        output = io.StringIO()
        with contextlib.redirect_stdout(output):
            ok = check.check(committed_board_nets(), "1.2")
        self.assertFalse(ok)
        self.assertIn("FAIL FRAME_SYNC", output.getvalue())
        self.assertIn("FAIL SYNC_TX", output.getvalue())

    def test_transmit_pulldown_is_required(self):
        nets = expected_nodes()
        nets["GND"] = [node for node in nets["GND"] if node[0] != "R_TX"]
        ok, out = run(nets)
        self.assertFalse(ok)
        self.assertIn("FAIL GND\n   missing ['R_TX']", out)

    def test_unknown_revision_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "unsupported board revision"):
            check.check({}, "1.4")

    def test_netlist_without_revision_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "no root-sheet board revision"):
            check.netlist_revision(netlist(expected_nodes()))

    def test_accepts_committed_board(self):
        output = io.StringIO()
        with contextlib.redirect_stdout(output):
            ok = check.check(committed_board_nets(), "1.1")
        self.assertTrue(ok, output.getvalue())
        self.assertEqual(output.getvalue(), "")

    def test_accepts_spec_netlist(self):
        ok, out = run(expected_nodes())
        self.assertTrue(ok, out)
        self.assertEqual(out, "")

    def test_rejects_swapped_strip_data_and_clock(self):
        ok, out = run(swap_pins(expected_nodes(), "J2", "1", "3"))
        self.assertFalse(ok)
        self.assertIn("FAIL CLK\n   missing ['J2.3']", out)
        self.assertIn("FAIL DATA\n   missing ['J2.1']", out)

    def test_rejects_swapped_sync_and_ground(self):
        ok, out = run(swap_pins(expected_nodes(), "J3A", "1", "2"))
        self.assertFalse(ok)
        self.assertIn("FAIL GND\n   missing ['J3A.2']", out)
        self.assertIn("FAIL SYNC_BUS\n   missing ['J3A.1']", out)

    def test_rejects_swapped_teensy_rails(self):
        ok, out = run(swap_pins(expected_nodes(), "U_MCU", "3V3", "GND"))
        self.assertFalse(ok)
        self.assertIn("FAIL +3V3", out)
        self.assertIn("FAIL GND", out)

    def test_rejects_bridged_series_resistor(self):
        nets = expected_nodes()
        nets["DATA"] = nets["DATA"] + nets["DATA_SRC"]
        nets["DATA_SRC"] = [n for n in nets["DATA_SRC"] if n[0] != "R_D1"]
        ok, out = run(nets)
        self.assertFalse(ok)
        self.assertIn("FAIL DATA_SRC\n   missing ['R_D1']", out)

    def test_notes_named_net_outside_the_spec_table(self):
        nets = expected_nodes()
        nets["STRAY"] = [("J2", "9")]
        ok, out = run(nets)
        self.assertTrue(ok, out)
        self.assertIn("NOTE extra named net STRAY", out)

    def test_notes_a_net_sharing_a_prefix_with_the_auto_generated_skip(self):
        nets = expected_nodes()
        nets["Net_EN"] = [("J4", "9")]
        ok, out = run(nets)
        self.assertTrue(ok, out)
        self.assertIn("NOTE extra named net Net_EN", out)

    def test_skips_kicad_auto_generated_net_names(self):
        nets = expected_nodes()
        nets["unconnected-(U1-Pad2)"] = [("U1", "2")]
        nets["Net-(R_S-Pad1)"] = [("R_S", "1")]
        ok, out = run(nets)
        self.assertTrue(ok, out)
        self.assertNotIn("NOTE", out)


class CheckCliRevisionTests(unittest.TestCase):
    def test_valid_revision_succeeds(self):
        with mock.patch.object(check, "kicad_cli", return_value="cli"), \
                mock.patch.object(check, "export_netlist", return_value=[]), \
                mock.patch.object(check, "netlist_revision", return_value="1.3"), \
                mock.patch.object(check, "check", return_value=True), \
                contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(check.main(["board.kicad_sch"]), 0)
            check.check.assert_called_once_with(mock.ANY, "1.3")

    def test_netlist_mismatch_returns_one(self):
        with mock.patch.object(check, "kicad_cli", return_value="cli"), \
                mock.patch.object(check, "export_netlist", return_value=[]), \
                mock.patch.object(check, "netlist_revision", return_value="1.3"), \
                mock.patch.object(check, "netlist_nets", return_value={}), \
                mock.patch.object(check, "check", return_value=False), \
                contextlib.redirect_stdout(io.StringIO()) as output:
            self.assertEqual(check.main(["board.kicad_sch"]), 1)
        self.assertIn("NETLIST MISMATCH", output.getvalue())

    def test_mismatched_requested_revision_reports_path_and_returns_two(self):
        with mock.patch.object(check, "kicad_cli", return_value="cli"), \
                mock.patch.object(check, "export_netlist", return_value=[]), \
                mock.patch.object(check, "netlist_revision", return_value="1.3"), \
                mock.patch.object(check, "check") as check_spec, \
                contextlib.redirect_stderr(io.StringIO()) as error:
            self.assertEqual(check.main(["--revision", "1.2", "board.kicad_sch"]), 2)
            self.assertEqual(error.getvalue(),
                             "board.kicad_sch: schematic revision 1.3 does not match requested 1.2\n")
            check_spec.assert_not_called()

    def test_invalid_revision_reports_path_and_returns_two(self):
        for root, message in (([], "netlist has no root-sheet board revision"),
                              (sexp.parse_one('(export (design (sheet (name "/") '
                                              '(title_block (rev "9.9")))))'),
                               "unsupported board revision: '9.9'")):
            with self.subTest(message=message), \
                    mock.patch.object(check, "kicad_cli", return_value="cli"), \
                    mock.patch.object(check, "export_netlist", return_value=root), \
                    contextlib.redirect_stderr(io.StringIO()) as error:
                self.assertEqual(check.main(["board.kicad_sch"]), 2)
                self.assertEqual(error.getvalue(), f"board.kicad_sch: {message}\n")


if __name__ == "__main__":
    unittest.main()
