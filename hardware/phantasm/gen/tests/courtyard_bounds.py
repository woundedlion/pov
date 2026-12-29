"""Placed courtyard bounds for board-generation tests."""

import math
from itertools import combinations

import pcb_pack
import sexp
from kicad_common import F, arc_points, footprint_pose, rotate_point
from pcb_model import COURTYARD_LAYERS


def _graphic_points(node, place):
    """Board-frame extrema of one footprint graphic."""
    kind = str(node[0])
    if kind == "fp_circle":
        centre = tuple(map(float, sexp.val(node, "center")))
        rim = tuple(map(float, sexp.val(node, "end")))
        radius = math.dist(centre, rim)
        x, y = place(centre)
        return [(x - radius, y - radius), (x + radius, y + radius)]
    if kind == "fp_poly":
        points = []
        for part in F(node, "pts")[0][1:]:
            if part[0] == "xy":
                points.append(place(tuple(map(float, part[1:]))))
            elif part[0] == "arc":
                points.extend(arc_points(*(place(tuple(map(float, sexp.val(part, key))))
                                           for key in ("start", "mid", "end"))))
        return points
    points = [tuple(map(float, value)) for key in ("start", "mid", "end", "center")
              if (value := sexp.val(node, key))]
    if kind == "fp_arc":
        return arc_points(*map(place, points))
    if kind == "fp_rect" and len(points) == 2:
        (x0, y0), (x1, y1) = points
        points = [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]
    return [place(point) for point in points]


def courtyard_box(footprint):
    """Placed bounding box of a footprint's courtyard, or None if it draws none.

    The box circumscribes the courtyard, so it over-reports a clash between two
    interlocking outlines.
    """
    origin_x, origin_y, rotation = footprint_pose(footprint)

    def place(point):
        x, y = rotate_point(point, rotation)
        return origin_x + x, origin_y + y

    points = []
    for child in footprint:
        if not (isinstance(child, list) and child):
            continue
        layer = sexp.val(child, "layer")
        if not layer or str(layer[0]) not in COURTYARD_LAYERS:
            continue
        points.extend(_graphic_points(child, place))
    if not points:
        return None
    xs, ys = zip(*points)
    return min(xs), min(ys), max(xs), max(ys)


def courtyard_overlaps(boxes):
    """Sorted reference pairs with overlapping courtyard boxes."""
    return [f"{a}/{b}" for a, b in combinations(sorted(boxes), 2)
            if pcb_pack.boxes_overlap(boxes[a], boxes[b])]
