"""Shared KiCad prerequisites, generators and board fixtures."""

import contextlib
import io
import os
import subprocess
import sys
from dataclasses import replace
from pathlib import Path

GEN = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(GEN))

import board  # noqa: E402
import pcb  # noqa: E402
import sexp  # noqa: E402
import check  # noqa: E402
import fab  # noqa: E402
from connectivity import footprint_reference  # noqa: E402
import kicad_common  # noqa: E402
from kicad_common import F, footprint_pose, kicad_cli, rotate_point  # noqa: E402
from kicad_environment import generation_blockers  # noqa: E402
from revision_policy import DEFAULT_REVISION  # noqa: E402
from committed_boards import committed_board  # noqa: E402
from constraints import ROUTED_REVISION  # noqa: E402

STOCK_SYMBOLS = os.path.isdir(sexp.KICAD_SHARE)


GENERATION_BLOCKERS = generation_blockers()
GENERATES = not GENERATION_BLOCKERS
GENERATES_REASON = "; ".join(GENERATION_BLOCKERS)


def expected_nodes():
    """EXPECT_REV_1_2 -> {net: [(ref, pin), ...]}, numbering symmetric terminals 1, 2."""
    seq, nets = {}, {}
    for name, keys in sorted(check.EXPECT_REV_1_2.items()):
        nodes = []
        for key in sorted(keys):
            if "." in key:
                ref, pin = key.split(".", 1)
            else:
                ref = key
                seq[ref] = seq.get(ref, 0) + 1
                pin = str(seq[ref])
            nodes.append((ref, pin))
        nets[name] = nodes
    return nets


def generate_schematic(out, revision=DEFAULT_REVISION):
    """Generate a schematic into `out`; return its path."""
    with contextlib.redirect_stdout(io.StringIO()):
        board.main(force=True, revision=revision, output_dir=str(out))
    return os.path.join(out, "phantasm.kicad_sch")


def generate(out, unplaced=False, revision=DEFAULT_REVISION):
    """Generate a schematic and board into `out`; return the board path."""
    generate_schematic(out, revision=revision)
    with contextlib.redirect_stdout(io.StringIO()):
        pcb.main(unplaced=unplaced, force=True, force_teensy_library=True,
                 revision=revision, output_dir=str(out))
    return os.path.join(out, pcb.UNPLACED_FILE if unplaced else pcb.DRAFT_FILE)


def refill_board(board_path):
    """Refill a board's zones and save it in place."""
    result = subprocess.run(
        [kicad_cli(), "pcb", "drc", "--refill-zones", "--save-board",
         "-o", str(Path(board_path).with_name("refill.rpt")), str(board_path)],
        capture_output=True, text=True)
    if result.returncode:
        raise AssertionError(result.stdout + result.stderr)


def parity_context(board_path, warning_counts):
    """Schematic parity context for a board and the schematic beside it."""
    return replace(
        fab.default_context(),
        pcb=str(board_path),
        sch=str(Path(board_path).with_name("phantasm.kicad_sch")),
        known_parity_warning_counts=warning_counts,
    )


def read(path):
    return sexp.load_one(path)


def footprints_by_ref(root):
    """Referenced board footprints, rejecting missing or duplicate identities."""
    footprints = {}
    for footprint in F(root, "footprint"):
        reference = footprint_reference(footprint)
        if not reference or reference == "?":
            raise AssertionError("footprint has no reference")
        if reference in footprints:
            raise AssertionError(f"duplicate footprint reference: {reference}")
        footprints[reference] = footprint
    return footprints


def pad_position(footprint, number):
    """Board coordinates of a numbered footprint pad."""
    pad = next(p for p in F(footprint, "pad") if str(p[1]) == number)
    x, y, angle = footprint_pose(footprint)
    dx, dy = rotate_point(tuple(map(float, sexp.val(pad, "at")[:2])), angle)
    return x + dx, y + dy


def zone_polygon(zone):
    points = F(F(F(zone, "polygon")[0], "pts")[0], "xy")
    return [(float(point[1]), float(point[2])) for point in points]


def assert_board_id_label(test, root, expected_at):
    """Check the back silk legend and any specified position coordinates."""
    labels = [node for node in F(root, "gr_text") if str(node[1]) == "BOARD ID: ____"]
    test.assertEqual(len(labels), 1)
    label = labels[0]
    test.assertEqual(str(sexp.val(label, "layer")[0]), "B.SilkS")
    font = F(F(label, "effects")[0], "font")[0]
    test.assertEqual([float(value) for value in sexp.val(font, "size")], [2.0, 2.0])
    at = sexp.val(label, "at")
    for axis, expected in enumerate(expected_at):
        if expected is not None:
            test.assertEqual(float(at[axis]), expected)


def board_nets(root):
    """Map board net names to normalized pad node keys."""
    nets = {}
    for reference, footprint in footprints_by_ref(root).items():
        for pad in F(footprint, "pad"):
            name = kicad_common.net_name(pad)
            if name:
                nets.setdefault(name, set()).add(check.node_key(reference, str(pad[1])))
    return nets


def committed_board_nets(revision=ROUTED_REVISION):
    return board_nets(read(committed_board(revision)))
