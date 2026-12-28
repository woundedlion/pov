"""Extract routed-board manufacturing facts from a KiCad PCB."""

import argparse
from collections import Counter
from dataclasses import dataclass
from decimal import Decimal, InvalidOperation
import math
from pathlib import Path
import sys

import sexp
import connectivity
from constraints import (ROUTED_REVISION, MAX_BOARD_WIDTH_MM)
from kicad_common import F, arc_points, atomic_write_text, is_copper_pour


FACTS_START = "<!-- BEGIN ROUTED PCB FACTS -->"
FACTS_END = "<!-- END ROUTED PCB FACTS -->"


class MetadataError(ValueError):
    pass


@dataclass(frozen=True)
class BoardMetadata:
    """Axis-aligned extents: width_mm is X (arm length), height_mm is Y (arm width)."""
    width_mm: Decimal
    height_mm: Decimal
    thickness_mm: Decimal
    footprint_sides: tuple[tuple[str, int], ...]
    track_segments: int
    vias: int
    copper_pours: int
    pour_layers: tuple[tuple[str, int], ...]
    rule_areas: int
    rule_area_layers: tuple[tuple[str, int], ...]
    copper_layers: tuple[str, ...]
    copper_stackup: tuple[tuple[str, Decimal], ...]
    copper_finish: str


def _one_child(node, key):
    children = F(node, key)
    if len(children) != 1:
        raise MetadataError(f"expected one {key}, found {len(children)}")
    return children[0]


def _one_value(node, key):
    child = _one_child(node, key)
    if len(child) != 2 or isinstance(child[1], list):
        raise MetadataError(f"expected one value for {key}")
    return str(child[1])


def _decimal(value, field):
    try:
        number = Decimal(str(value))
    except InvalidOperation as error:
        raise MetadataError(f"invalid decimal for {field}: {value}") from error
    if not number.is_finite():
        raise MetadataError(f"{field} must be finite: {value}")
    return number


def _point(node, key):
    child = _one_child(node, key)
    if len(child) < 3:
        raise MetadataError(f"expected x/y coordinates for {key}")
    return _decimal(child[1], key), _decimal(child[2], key)


def _rounded_decimal(value):
    return Decimal(str(round(value, 12)))


def _arc_points(node):
    declared = [_point(node, key) for key in ("start", "mid", "end")]
    points = arc_points(
        *[(float(x), float(y)) for x, y in declared],
        collinear_error=MetadataError("Edge.Cuts arc points are collinear"))
    return declared + [(_rounded_decimal(x), _rounded_decimal(y))
                       for x, y in points[3:]]


def _check_no_footprint_outline(root):
    """Rejects board-edge geometry drawn inside a footprint.

    outline_limits() reads top-level gr_* nodes only, so an outline drawn as
    footprint graphics would measure as a smaller board or as none at all.
    """
    graphics = {"fp_line", "fp_rect", "fp_poly", "fp_arc", "fp_circle", "fp_curve"}
    offenders = []
    for footprint in F(root, "footprint"):
        name = str(footprint[1]) if len(footprint) > 1 else "?"
        for node in footprint[1:]:
            if not isinstance(node, list) or not node:
                continue
            if str(node[0]) not in graphics:
                continue
            if any(str(value) == "Edge.Cuts"
                   for layer in F(node, "layer")
                   for value in layer[1:]):
                offenders.append(name)
                break
    if offenders:
        raise MetadataError(
            "Edge.Cuts graphics inside footprint: "
            + ", ".join(sorted(set(offenders)))
            + "; the board outline is measured from top-level gr_* only")


def outline_limits(root):
    """Return the minimum and maximum coordinates on each Edge.Cuts axis."""
    _check_no_footprint_outline(root)
    points = []
    supported = {"gr_line", "gr_rect", "gr_poly", "gr_arc", "gr_circle"}
    for node in root[1:]:
        if not isinstance(node, list) or not node:
            continue
        key = str(node[0])
        if not key.startswith("gr_") or not F(node, "layer"):
            continue
        if not any(str(value) == "Edge.Cuts"
                   for layer in F(node, "layer")
                   for value in layer[1:]):
            continue
        if key not in supported:
            raise MetadataError(f"unsupported Edge.Cuts primitive: {key}")
        if key in {"gr_line", "gr_rect"}:
            points.extend((_point(node, "start"), _point(node, "end")))
            continue
        if key == "gr_arc":
            points.extend(_arc_points(node))
            continue
        if key == "gr_circle":
            center = _point(node, "center")
            end = _point(node, "end")
            radius = math.hypot(float(end[0] - center[0]), float(end[1] - center[1]))
            radius = _rounded_decimal(radius)
            points.extend((
                (center[0] - radius, center[1] - radius),
                (center[0] + radius, center[1] + radius),
            ))
            continue
        pts = _one_child(node, "pts")
        polygon_points = []
        for child in pts[1:]:
            kind = str(child[0]) if isinstance(child, list) and child else None
            if kind == "xy":
                polygon_points.append(_point([child], "xy"))
            elif kind == "arc":
                polygon_points.extend(_arc_points(child))
            else:
                raise MetadataError(f"unsupported Edge.Cuts polygon point: {kind}")
        if not polygon_points:
            raise MetadataError("Edge.Cuts polygon has no points")
        points.extend(polygon_points)
    if not points:
        raise MetadataError("board has no supported Edge.Cuts geometry")
    xs = [point[0] for point in points]
    ys = [point[1] for point in points]
    limits = ((min(xs), max(xs)), (min(ys), max(ys)))
    if any(lo >= hi for lo, hi in limits):
        raise MetadataError("board outline has non-positive dimensions")
    return limits


def _outline_bounds(root):
    return tuple(hi - lo for lo, hi in outline_limits(root))


def copper_stackup(stackup):
    layers = []
    for layer in F(stackup, "layer"):
        if _one_value(layer, "type") == "copper":
            if len(layer) < 2 or isinstance(layer[1], list):
                raise MetadataError("stackup copper layer has no name")
            layers.append((
                str(layer[1]),
                _decimal(_one_value(layer, "thickness"), "copper thickness"),
            ))
    return tuple(layers)


def dielectric_stackup(stackup):
    layers = []
    for layer in F(stackup, "layer"):
        layer_type = sexp.val(layer, "type")
        if layer_type not in (["core"], ["prepreg"]):
            continue
        thickness = _decimal(_one_value(layer, "thickness"), "dielectric thickness")
        thickness_mm = _format_decimal(thickness)
        material = sexp.val(layer, "material") or [None]
        layers.append([str(layer[1]), str(layer_type[0]), thickness_mm, str(material[0])])
    return layers


def parse_board(text):
    try:
        root = sexp.parse_one(text)
    except ValueError as error:
        raise MetadataError(f"invalid KiCad S-expression: {error}") from error
    return from_root(root)


def from_root(root):
    """Extract manufacturing facts from a parsed KiCad board."""
    if not isinstance(root, list) or not root or str(root[0]) != "kicad_pcb":
        raise MetadataError("document is not a kicad_pcb")

    width, height = _outline_bounds(root)
    general = _one_child(root, "general")
    thickness = _decimal(_one_value(general, "thickness"), "thickness")

    _one_child(root, "layers")
    try:
        copper_layers = tuple(connectivity.copper_layers(root))
    except ValueError as error:
        raise MetadataError(str(error)) from error

    setup = _one_child(root, "setup")
    stackup = _one_child(setup, "stackup")
    copper = copper_stackup(stackup)
    if tuple(name for name, _ in copper) != copper_layers:
        raise MetadataError("declared copper layers do not match the stackup")

    footprint_counts = Counter({"F.Cu": 0, "B.Cu": 0})
    footprints = F(root, "footprint")
    for footprint in footprints:
        side = _one_value(footprint, "layer")
        if side not in footprint_counts:
            raise MetadataError(f"footprint is on unsupported layer: {side}")
        footprint_counts[side] += 1

    # Pours and keepout rule areas are both `(zone ...)` but are different
    # facts: only the pours are copper.
    pour_counts = Counter()
    rule_area_counts = Counter()
    pours = 0
    rule_areas = 0
    for zone in F(root, "zone"):
        try:
            layers = connectivity.zone_layers(zone, copper_layers)
        except ValueError as error:
            raise MetadataError(str(error)) from error
        if is_copper_pour(zone):
            pours += 1
            pour_counts.update(layers)
        else:
            rule_areas += 1
            rule_area_counts.update(layers)

    return BoardMetadata(
        width_mm=width,
        height_mm=height,
        thickness_mm=thickness,
        footprint_sides=tuple((side, footprint_counts[side]) for side in ("F.Cu", "B.Cu")),
        track_segments=len(F(root, "segment")) + len(F(root, "arc")),
        vias=len(F(root, "via")),
        copper_pours=pours,
        pour_layers=tuple((layer, pour_counts[layer])
                          for layer in copper_layers if pour_counts[layer]),
        rule_areas=rule_areas,
        rule_area_layers=tuple((layer, rule_area_counts[layer])
                               for layer in copper_layers if rule_area_counts[layer]),
        copper_layers=copper_layers,
        copper_stackup=copper,
        copper_finish=_one_value(stackup, "copper_finish"),
    )


def load_board(path):
    try:
        return parse_board(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeError) as error:
        raise MetadataError(f"cannot read {path}: {error}") from error


def _format_decimal(value):
    formatted = format(value, "f")
    if "." in formatted:
        formatted = formatted.rstrip("0").rstrip(".")
    return formatted or "0"


def render_facts(metadata):
    dimensions = f"{_format_decimal(metadata.width_mm)} × {_format_decimal(metadata.height_mm)} mm"
    footprint_sides = ", ".join(f"{side}: {count}" for side, count in metadata.footprint_sides)
    pour_layers = ", ".join(f"{layer}: {count}" for layer, count in metadata.pour_layers)
    rule_area_layers = ", ".join(
        f"{layer}: {count}" for layer, count in metadata.rule_area_layers)
    copper_stackup = "; ".join(
        f"{layer}: {_format_decimal(thickness)} mm"
        for layer, thickness in metadata.copper_stackup
    )
    rows = [
        ("Board dimensions", dimensions),
        ("Board thickness", f"{_format_decimal(metadata.thickness_mm)} mm"),
        ("Footprints by side", f"{sum(count for _, count in metadata.footprint_sides)} ({footprint_sides})"),
        ("Track segments", str(metadata.track_segments)),
        ("Vias", str(metadata.vias)),
        ("Copper pours", f"{metadata.copper_pours} ({pour_layers})"),
        ("Board-level keepout rule areas", f"{metadata.rule_areas} ({rule_area_layers})"),
        ("Copper layers", f"{len(metadata.copper_layers)} ({', '.join(metadata.copper_layers)})"),
        ("Copper thicknesses", copper_stackup),
        ("Copper finish", metadata.copper_finish),
    ]
    lines = [
        FACTS_START,
        "<!-- Generated by `python ../gen/board_metadata.py --write-readme`; do not edit. -->",
        "| Routed-board fact | Extracted value |",
        "|---|---|",
    ]
    lines.extend(f"| {name} | {value} |" for name, value in rows)
    lines.append(FACTS_END)
    return "\n".join(lines)


def replace_facts(readme, facts):
    if readme.count(FACTS_START) != 1 or readme.count(FACTS_END) != 1:
        raise MetadataError("README must contain exactly one routed PCB facts block")
    start = readme.index(FACTS_START)
    end = readme.index(FACTS_END)
    if end < start:
        raise MetadataError("README routed PCB facts END marker precedes START")
    end += len(FACTS_END)
    return readme[:start] + facts + readme[end:]


def check_facts(readme, facts):
    if replace_facts(readme, facts) != readme:
        raise MetadataError(
            "README routed PCB facts are stale; run "
            "python hardware/phantasm/gen/board_metadata.py --write-readme"
        )


def validate_mechanical_width(metadata):
    """Enforce R-MECH-6 across the arm (the board's Y extent)."""
    if metadata.height_mm > Decimal(str(MAX_BOARD_WIDTH_MM)):
        raise MetadataError(
            f"R-MECH-6: cross-arm width {metadata.height_mm} mm exceeds "
            f"{MAX_BOARD_WIDTH_MM:g} mm")


def main(argv=None):
    base = Path(__file__).resolve().parent.parent / ROUTED_REVISION
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--board", type=Path, default=base / "phantasm.kicad_pcb")
    parser.add_argument("--readme", type=Path, help="defaults to README.md beside the board")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--check", action="store_true")
    mode.add_argument("--write-readme", action="store_true")
    args = parser.parse_args(argv)

    try:
        metadata = load_board(args.board)
        validate_mechanical_width(metadata)
        facts = render_facts(metadata)
        if args.check or args.write_readme:
            readme_path = args.readme or args.board.parent / "README.md"
            try:
                readme = readme_path.read_text(encoding="utf-8")
            except UnicodeError as error:
                raise MetadataError(f"cannot read {readme_path}: {error}") from error
            if args.check:
                check_facts(readme, facts)
            else:
                atomic_write_text(readme_path, replace_facts(readme, facts))
        else:
            print(facts)
    except (MetadataError, OSError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
