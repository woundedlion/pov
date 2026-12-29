"""Pin locations and wiring connectivity for generator tests."""

from collections import Counter, defaultdict

import builder
import sexp
import shorts
from kicad_common import F, property_value


def reachable(start, edges):
    """Points connected to start by undirected edges, including start."""
    neighbors = defaultdict(set)
    for a, b in edges:
        neighbors[a].add(b)
        neighbors[b].add(a)
    pending = {start}
    reached = set()
    while pending:
        point = pending.pop()
        reached.add(point)
        pending.update(neighbors[point] - reached)
    return reached


def placed_pins(root):
    """Yield (reference, pin number, schematic point); unit/angle default to 1/0."""
    libs = {node[1]: builder.index_unit_pins(node)
            for node in sexp.val(root, "lib_symbols", [])
            if isinstance(node, list) and node and node[0] == "symbol"}
    for inst in F(root, "symbol"):
        at = sexp.val(inst, "at")
        if F(inst, "mirror"):
            raise ValueError("mirrored schematic symbols are unsupported")
        units = libs[sexp.val(inst, "lib_id")[0]]
        pins = dict(units.get(0, {}))
        pins.update(units.get(int(sexp.val(inst, "unit", [1])[0]), {}))
        ref = property_value(inst, "Reference")
        for number, pin in pins.items():
            point = shorts.grid_point(builder.transform(
                float(at[0]), float(at[1]),
                float(at[2]) if len(at) > 2 else 0.0,
                pin["x"], pin["y"]))
            yield ref, number, point


def dangling_pins(root):
    """[(ref, pin number, point)] for pins with no wiring or no-connect marker.

    Pin coordinates come from the schematic's own lib_symbols, so a stock
    symbol whose pin moved is measured where the generated file placed it.
    """
    _, wires, junctions = shorts.geometry(root)
    anchors = set(junctions)
    anchors.update(shorts.grid_point(sexp.val(node, "at"))
                   for kind in (*shorts.LABEL_KINDS, "no_connect")
                   for node in F(root, kind))
    for a, b in wires:
        anchors.add(a)
        anchors.add(b)
    placed = list(placed_pins(root))
    touching = Counter(point for ref, number, point in placed)
    return [(ref, number, point) for ref, number, point in placed
            if point not in anchors and touching[point] < 2]


def pin_positions(root):
    """(reference, pin number) -> schematic point, from the file's lib_symbols."""
    return {(ref, number): point for ref, number, point in placed_pins(root)}
