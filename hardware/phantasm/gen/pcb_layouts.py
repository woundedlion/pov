"""Revision placements, labels and locked local routes."""
import connectivity
import sexp
from constraints import GROUND_NET, UNPLACED_DEFAULT_CLASS, UNPLACED_RULES
from kicad_common import (uid, fmt, F, rotate_point, footprint_pose)
from pcb_model import TERMINAL_LIBIDS, GenerationContext, silk_revision
from revision_policy import DEFAULT_REVISION, RevisionLayout, revision_paths

LOCAL_ROUTE_UID_SITE = "pcb.py:local_routes"  # Stable UUID seed.

TERMINAL_EDGE_PLACEMENTS_1_2 = {
    "J1": (3.43, 8.95, 0),
    "J2": (25.5, 3.43, 270),
    "J3A": (38.0, 3.43, 270),
    "J3B": (48.6, 3.43, 270),
}


TERMINAL_EDGE_PLACEMENTS_1_3 = {
    "J1": (13.11, 3.43, 270),
    "J2": (22.23, 3.43, 270),
    "J3A": (33.89, 3.43, 270),
    "J3B": (45.55, 3.43, 270),
}


COMPONENT_PLACEMENTS_1_3 = {
    "U_MCU": (27.15, 20.2, 0),
    "C_IN": (2.55, 10.75, 0),
    "C_DEC1": (11.5, 9.8, 0),
    "U1": (50.8, 19.0, 90),
    "C_DEC2": (47.19, 14.5, 0),
    "R_D1": (52.27, 23.7, 0),
    "R_D2": (48.3, 23.7, 0),
    "JP_ID0": (24.55, 8.93, 0),
    "JP_ID1": (28.35, 8.93, 0),
    "JP_ID2": (32.15, 8.93, 0),
    "JP_SHLD": (35.95, 8.93, 0),
    "JP_TERM": (39.35, 8.93, 90),
    "F1": (15.76, 8.93, 0),
    "Q_REV": (20.47, 8.93, 0),
    "D_SYNC": (43.03, 8.93, 0),
    "U_SYNC": (50.2, 10.15, 0),
    "C_DEC3": (55.5, 8.5, 0),
    "C_BULK3": (55.5, 10.25, 0),
    "R_A": (55.6, 12.8, 0),
    "R_B": (55.6, 14.5, 0),
    "R_TERM": (50.75, 14.25, 0),
    "FB": (56.82, 22.5, 90),
    "C_LF": (48.7, 30.0, 0),
    "R_LF": (44, 30.75, 0),
    "R_TX": (13, 30.95, 0),
    "R_DE": (20, 30.95, 0),
    "R_DATA_PD": (48.5, 26.5, 270),
    "R_CLK_PD": (46.5, 26.5, 270),
}


SYNC_FILTER_PLACEMENTS = {
    "R1": (17.2, 30.6, 0),
    "R2": (25.0, 30.6, 0),
    "C_SYNC": (20.8, 30.6, 0),
}


COMPONENT_PLACEMENTS_1_2 = {
    "JP_ID0": (24.55, 8.93, 0),
    "JP_ID1": (28.35, 8.93, 0),
    "JP_ID2": (32.15, 8.93, 0),
    "JP_SHLD": (35.95, 8.93, 0),
    "U_MCU": (27.15, 20.2, 0),
    "C_IN": (12.3, 4.8, 0),
    "C_DEC1": (11.5, 9.8, 0),
    "U1": (50.8, 19.0, 90),
    "C_DEC2": (48.4, 14.1, 0),
    "R_D1": (48.3, 24.2, 0),
    "R_D2": (52.27, 24.2, 0),
    **SYNC_FILTER_PLACEMENTS,
}


TEENSY_CUT_MARK = ("CUT TEENSY VIN-VUSB", 10.6, 0.8)


BOARD_ID_LABEL = "BOARD ID: ____"


DRAFT_BOARD_ID_LEGEND_GAP_MM = 21.0


ROLE_LEGEND = (
    ("ID  ID0   ID1   ROLE(N4)", 17.0, 0.9),
    ("0   OPEN  OPEN  MASTER", 19.0, 0.9),
    ("1   GND   OPEN  A-SOUTH", 21.0, 0.9),
    ("2   OPEN  GND   B-NORTH", 23.0, 0.9),
    ("3   GND   GND   B-SOUTH", 25.0, 0.9),
)


JUMPER_MARKS = (
    ("ID0", "JP_ID0"),
    ("ID1", "JP_ID1"),
    ("ID2", "JP_ID2"),
    ("SHLD", "JP_SHLD"),
)


ID_JUMPER_LEGEND = ("N8 ID2 OPEN=0-3 GND=4-7; M=OPEN; SHLD=M", 29.5, 0.8)


REVISION_LAYOUTS = {
    "1.2": RevisionLayout(
        front_fixed_layout=False,
        edge_placements=TERMINAL_EDGE_PLACEMENTS_1_2,
        fixed=COMPONENT_PLACEMENTS_1_2,
        local_routes=(
            (("C_DEC1", "1"), ("U_MCU", "VIN"), ()),
            (("U_MCU", "3"), ("C_SYNC", "1"), ()),
            (("R1", "2"), ("C_SYNC", "1"), ()),
            (("R2", "1"), ("C_SYNC", "1"),
             ((23.2875, 29.6), (21.025, 29.6))),
        ),
        ground_routes=((("C_DEC1", "2"), (12.275, 10.95)),
                          (("C_SYNC", "2"), (22.65, 30.6)),
                          (("R2", "2"), (26.95, 30.6))),
        jumper_marks=JUMPER_MARKS,
        back_silk=[
            *ROLE_LEGEND,
            ID_JUMPER_LEGEND,
            TEENSY_CUT_MARK,
            (BOARD_ID_LABEL, 14.8, 2.0),
            (silk_revision("1.2"), 31.0, 0.8),
        ],
        back_silk_x={BOARD_ID_LABEL: 20.0},
        sync_marks="SGH",
        terminal_by_ref={
            "J1": TERMINAL_LIBIDS[0],
            **dict.fromkeys(("J2", "J3A", "J3B"), TERMINAL_LIBIDS[1]),
        },
    ),
    "1.3": RevisionLayout(
        front_fixed_layout=True,
        edge_placements=TERMINAL_EDGE_PLACEMENTS_1_3,
        fixed=COMPONENT_PLACEMENTS_1_3,
        local_routes=((("C_DEC1", "1"), ("U_MCU", "VIN"), ()),),
        ground_routes=((("C_DEC1", "2"), (12.275, 10.95)),),
        jumper_marks=(*JUMPER_MARKS, ("TERM", "JP_TERM")),
        back_silk=[
            ("TERM=CABLE ENDS", 7.0, 0.8),
            *ROLE_LEGEND,
            ID_JUMPER_LEGEND,
            TEENSY_CUT_MARK,
            (BOARD_ID_LABEL, 14.8, 2.0),
            (silk_revision("1.3"), 31.0, 0.8),
        ],
        back_silk_x={BOARD_ID_LABEL: 20.0},
        sync_marks="ABGH",
        terminal_by_ref={
            "J1": TERMINAL_LIBIDS[0],
            "J2": TERMINAL_LIBIDS[1],
            **dict.fromkeys(("J3A", "J3B"), TERMINAL_LIBIDS[2]),
        },
    ),
}


def fixed_placements(comps, ctx):
    """Verified fixed origins for the context's component records."""
    layout = ctx.layout
    fixed = {ref: placement for ref, placement in layout.fixed.items()
             if ref in comps}
    fixed.update({ref: placement for ref, placement in layout.edge_placements.items()
                  if ref in comps and comps[ref].footprint == layout.terminal_by_ref[ref]})
    return fixed


def terminal_edge_distances(layout):
    """Resolve one board-edge distance per terminal library footprint."""
    distances = {}
    for ref, (x, y, rot) in layout.edge_placements.items():
        libid = layout.terminal_by_ref[ref]
        distance = y if rot == 270 else x
        if libid in distances and distances[libid] != distance:
            raise ValueError(f"terminal library {libid} has conflicting board-edge distances")
        distances[libid] = distance
    return distances


def pin_silk_marks(ctx, fixed):
    """Resolve jumper and terminal-pin silkscreen labels."""
    layout = ctx.layout
    silk_marks = [(label, *fixed[ref][:2]) for label, ref in layout.jumper_marks]
    for ref, pin_marks in (("J1", "+-"), ("J2", "DGC"),
                           ("J3A", layout.sync_marks), ("J3B", layout.sync_marks)):
        x, y, rot = fixed[ref]
        for pin, mark in enumerate(pin_marks):
            dx, dy = rotate_point((2.2, pin * 2.54), rot)
            silk_marks.append((mark, x + dx, y + dy))
    return silk_marks


def local_routes(ctx, footprints):
    """Pre-route the revision's locked local tracks and ground-via stubs on front copper."""
    by_ref = {connectivity.footprint_reference(footprint): footprint
              for footprint in footprints}

    def terminal(ref, number):
        footprint = by_ref[ref]
        if sexp.val(footprint, "locked") != ["yes"]:
            raise ValueError(f"local route requires locked {ref}")
        pad = next(pad for pad in F(footprint, "pad") if str(pad[1]) == number)
        x, y, angle = footprint_pose(footprint)
        dx, dy = rotate_point(tuple(map(float, sexp.val(pad, "at")[:2])), angle)
        return (x + dx, y + dy), sexp.val(pad, "net")

    layout = ctx.layout
    lines = []
    for source, destination, bends in layout.local_routes:
        start, net = terminal(*source)
        end, other_net = terminal(*destination)
        if not net or net != other_net:
            raise ValueError(f"local route net mismatch: {source} / {destination}")
        points = (start, *bends, end)
        for a, b in zip(points, points[1:]):
            lines.append(f'\t(segment (start {fmt(a[0])} {fmt(a[1])}) '
                         f'(end {fmt(b[0])} {fmt(b[1])}) '
                         f'(width {fmt(UNPLACED_RULES["min_track_width"])}) '
                         f'(layer "F.Cu") (net {net[0]}) '
                         f'(uuid "{uid(site=LOCAL_ROUTE_UID_SITE)}") (locked yes))')
    for source, end in layout.ground_routes:
        start, net = terminal(*source)
        if str(net[-1]).lstrip("/") != GROUND_NET:
            raise ValueError(f"local ground via net mismatch: {source}")
        lines.append(f'\t(segment (start {fmt(start[0])} {fmt(start[1])}) '
                     f'(end {fmt(end[0])} {fmt(end[1])}) '
                     f'(width {fmt(UNPLACED_DEFAULT_CLASS["track_width"])}) '
                     f'(layer "F.Cu") (net {net[0]}) '
                     f'(uuid "{uid(site=LOCAL_ROUTE_UID_SITE)}") (locked yes))')
        lines.append(f'\t(via (at {fmt(end[0])} {fmt(end[1])}) '
                     f'(size {fmt(UNPLACED_DEFAULT_CLASS["via_diameter"])}) '
                     f'(drill {fmt(UNPLACED_DEFAULT_CLASS["via_drill"])}) (layers "F.Cu" "B.Cu") '
                     f'(net {net[0]}) (uuid "{uid(site=LOCAL_ROUTE_UID_SITE)}") (locked yes))')
    return lines


def generation_context(revision=DEFAULT_REVISION, unplaced=False, output_dir=None):
    """Resolve the revision layout and output destination."""
    if revision not in REVISION_LAYOUTS:
        raise ValueError(f"unsupported board revision: {revision!r}")
    out, _ = revision_paths(revision, output_dir)
    return GenerationContext(revision, unplaced, REVISION_LAYOUTS[revision], out)
