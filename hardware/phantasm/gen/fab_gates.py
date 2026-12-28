"""KiCad board, project and DRC report validation without fabrication exports."""

import json
from dataclasses import asdict
import math
from pathlib import Path

import sexp
from connectivity import copper_layers, footprint_reference, zone_layers
from constraints import (DEFAULT_CLASS_MINIMUMS, GROUND_NET, GROUND_PLANE_LAYERS,
                         MIN_SOLDER_MASK_WEB_MM, MIN_VIA_TO_VIA_COPPER_SPACING_MM,
                         RULE_MINIMUMS, ZONE_FAB_MINIMUMS, rule_checks)
from kicad_common import F, is_copper_pour, net_name_resolver

MIN_STANDARD_VIA_DIAMETER_MM = RULE_MINIMUMS["min_via_diameter"]


MIN_STANDARD_VIA_DRILL_MM = DEFAULT_CLASS_MINIMUMS["via_drill"]


MIN_ZONE_GAP_MM = ZONE_FAB_MINIMUMS.thermal_gap


MIN_ZONE_WIDTH_MM = ZONE_FAB_MINIMUMS.min_thickness


ZONE_FILL_FEATURES = ("thermal_gap", "thermal_bridge_width")


ZONE_FEATURE_MINIMUMS = asdict(ZONE_FAB_MINIMUMS)


MIN_BOARD_VIAS = 99


MIN_COPPER_POURS = len(GROUND_PLANE_LAYERS)

ERC_PIN_CHECKS = {
    "pin_not_connected": ("error",),
    "pin_not_driven": ("error",),
    "power_pin_not_driven": ("error",),
    "pin_to_pin": ("warning", "error"),
}


class DesignRuleError(ValueError):
    pass


def read_drc_report(report_path):
    """Return (violations, unconnected_items) from a kicad-cli JSON DRC report.

    Raises unless both sections are present as lists, so a report whose shape
    changed reads as an error rather than as zero violations.
    """
    try:
        with open(report_path, encoding="utf-8") as fh:
            report = json.load(fh)
    except (OSError, UnicodeError, ValueError) as exc:
        raise DesignRuleError(
            f"cannot read DRC report: {report_path}") from exc

    if not isinstance(report, dict) or any(
            not isinstance(report.get(key), list)
            for key in ("violations", "unconnected_items")):
        raise DesignRuleError(
            "DRC report has no violations/unconnected_items sections: "
            f"{report_path}")
    return report["violations"], report["unconnected_items"]


class ProjectRulesError(ValueError):
    pass


def validate_project_rules(project_path):
    """Require the project's fabrication floors and electrical rule checks.

    kicad-cli reads its constraints from the .kicad_pro, and KiCad re-zeroes
    min_clearance every time the project is opened in the GUI, so a DRC run
    can report clean against a disabled floor.
    """
    custom_rules = Path(project_path).with_suffix(".kicad_dru")
    if custom_rules.exists():
        raise ProjectRulesError(
            f"{custom_rules}: custom DRC rules are not validated. "
            "Remove them or move the constraints into the project.")

    try:
        with open(project_path, encoding="utf-8") as project_file:
            document = json.load(project_file)
    except (OSError, UnicodeError, ValueError) as exc:
        raise ProjectRulesError(
            f"cannot read project file: {project_path}") from exc

    try:
        checks = rule_checks(document, RULE_MINIMUMS, DEFAULT_CLASS_MINIMUMS)
    except ValueError as exc:
        raise ProjectRulesError(f"{project_path}: {exc}") from exc

    settings = document.get("board", {}).get("design_settings", {})
    erc = document.get("erc", {})
    if not isinstance(erc, dict):
        raise ProjectRulesError(f"{project_path}: expected an ERC settings object")
    severities = erc.get("rule_severities", {})
    if not isinstance(severities, dict):
        raise ProjectRulesError(f"{project_path}: expected an ERC rule_severities object")
    downgraded = [f"{name} is {severities[name]!r}" for name, allowed in ERC_PIN_CHECKS.items()
                  if name in severities and severities[name] not in allowed]
    if downgraded:
        raise ProjectRulesError(
            f"{project_path}: {', '.join(downgraded)}. Restore these ERC checks in KiCad.")
    for section, key in ((settings, "drc_exclusions"), (erc, "erc_exclusions")):
        exclusions = section.get(key, [])
        if not isinstance(exclusions, list):
            raise ProjectRulesError(f"{project_path}: expected a list for {key}")
        if exclusions:
            raise ProjectRulesError(
                f"{project_path}: {len(exclusions)} saved {key}. Resolve exclusions in KiCad.")

    shortfalls = sorted((field, current, required)
                        for field, (current, required, met) in checks.items() if not met)
    if shortfalls:
        summary = "; ".join(
            f"{field} is {current!r}, requires {required!r}"
            for field, current, required in shortfalls)
        raise ProjectRulesError(
            f"{project_path} would compute DRC under relaxed constraints: "
            f"{summary}. Run gen/heal_clearance.py on a working copy of the project, then retry.")
    return len(checks)


class ViaGeometryError(ValueError):
    pass


class ZoneGeometryError(ValueError):
    pass


class PlotOriginError(ValueError):
    pass


class BoardReadError(ValueError):
    pass


def read_board(pcb_path, error=BoardReadError, what="board"):
    """Parse a KiCad board; raise `error` naming `what` when it cannot be read."""
    try:
        with open(pcb_path, encoding="utf-8") as fh:
            return sexp.parse_one(fh.read())
    except (OSError, UnicodeError, ValueError) as exc:
        raise error(f"cannot read {what}: {pcb_path}") from exc


class SolderMaskError(ValueError):
    pass


def _zero_mask_expansion(values):
    try:
        clearance, = values
        return finite_mm(clearance) == 0
    except (TypeError, ValueError):
        return False


def validate_solder_mask(pcb_path, board=None):
    """Require zero pad mask expansion, the minimum mask web and tented vias."""
    root = board if board is not None else read_board(
        pcb_path, SolderMaskError, "PCB solder mask")
    setups = F(root, "setup")
    if len(setups) != 1:
        raise SolderMaskError(f"{pcb_path}: expected one PCB setup")
    setup = setups[0]
    diagnostics = []
    if not _zero_mask_expansion(sexp.val(setup, "pad_to_mask_clearance", [])):
        diagnostics.append("pad solder mask expansion must be 0 mm")
    for footprint in F(root, "footprint"):
        if (any("allow_soldermask_bridges" in attr for attr in F(footprint, "attr"))
                and "SolderJumper" not in footprint[1]):
            diagnostics.append(
                f"{footprint_reference(footprint)}: solder mask bridges require a solder jumper")
        for node in [footprint] + F(footprint, "pad"):
            if any(not _zero_mask_expansion(margin[1:]) for margin in F(node, "solder_mask_margin")):
                label = footprint_reference(footprint)
                if node is not footprint:
                    label = f"{label} pad {node[1]}"
                diagnostics.append(f"{label}: solder mask margin must be 0 mm")
    try:
        width = float(sexp.val(setup, "solder_mask_min_width", [0])[0])
    except (ValueError, TypeError, IndexError):
        width = float("nan")
    if not math.isfinite(width) or width < MIN_SOLDER_MASK_WEB_MM:
        diagnostics.append(f"solder mask web must be at least {MIN_SOLDER_MASK_WEB_MM:g} mm")
    if sexp.val(setup, "allow_soldermask_bridges_in_footprints", []) != ["no"]:
        diagnostics.append("solder mask bridges within footprints must be disabled")
    for index, node in enumerate([setup] + F(root, "via")):
        tenting = F(node, "tenting")
        if not tenting and node is not setup:
            continue
        for side in ("front", "back"):
            value = sexp.val(tenting[0], side, []) if tenting else []
            if value == ["no"] or (node is setup and value != ["yes"]):
                location = ",".join(str(value) for value in sexp.val(node, "at", [])[:2])
                label = "setup" if node is setup else f"via at {location or f'index {index}'}"
                diagnostics.append(f"{label}: {side} via tenting must be enabled")
    if diagnostics:
        raise SolderMaskError(f"{pcb_path}: " + "; ".join(diagnostics))


def validate_plot_origin(pcb_path, board=None):
    """Return the board plot origin, or raise unless it is absolute (0, 0).

    Gerbers, drill, and centroid all export in absolute board coordinates. A
    non-zero `aux_axis_origin` shifts only the origin-relative exports, so the
    frames would diverge and JLC would place every part off-board.
    """
    root = board if board is not None else read_board(
        pcb_path, PlotOriginError, "PCB setup")

    origin = (0.0, 0.0)
    for setup in F(root, "setup"):
        raw = sexp.val(setup, "aux_axis_origin", [])
        if not raw:
            continue
        try:
            origin = (float(raw[0]), float(raw[1]))
        except (IndexError, TypeError, ValueError):
            raise PlotOriginError(
                f"{pcb_path}: aux_axis_origin is invalid: "
                + " ".join(str(value) for value in raw)) from None
        if origin != (0.0, 0.0):
            raise PlotOriginError(
                f"{pcb_path}: drill/place origin is {origin[0]:g},"
                f"{origin[1]:g} mm; the fab exports are pinned to absolute "
                "board coordinates. Reset the drill/place origin in Pcbnew "
                "before regenerating the fab package.")
    return origin


def finite_mm(value):
    mm = float(value)
    if not math.isfinite(mm):
        raise ValueError("nonfinite measurement")
    return mm


def via_dimensions(via):
    """Return the diameter and drill in mm and any fabrication floor violations."""
    try:
        diameter = finite_mm(sexp.val(via, "size", [])[0])
        drill = finite_mm(sexp.val(via, "drill", [])[0])
    except (IndexError, TypeError, ValueError):
        return None, None, ["size or drill is invalid"]
    errors = []
    if diameter < MIN_STANDARD_VIA_DIAMETER_MM:
        errors.append(f"{diameter:g} mm diameter is below {MIN_STANDARD_VIA_DIAMETER_MM:g} mm")
    if drill < MIN_STANDARD_VIA_DRILL_MM:
        errors.append(f"{drill:g} mm drill is below {MIN_STANDARD_VIA_DRILL_MM:g} mm")
    return diameter, drill, errors


def validate_via_geometry(pcb_path, min_vias=MIN_BOARD_VIAS, board=None):
    root = board if board is not None else read_board(
        pcb_path, ViaGeometryError, "PCB vias")
    resolve_net = net_name_resolver(root)

    diagnostics = []
    vias = F(root, "via")
    if len(vias) < min_vias:
        diagnostics.append(
            f"board lists {len(vias)} vias, fewer than the {min_vias} the "
            "routed board carries; re-measure with gen/board_metadata.py "
            "after promoting a re-route")
    valid_vias = []
    for index, via in enumerate(vias, 1):
        at = sexp.val(via, "at", [])
        location = ",".join(str(value) for value in at[:2]) or f"index {index}"
        diameter_mm, _, errors = via_dimensions(via)
        diagnostics.extend(f"via at {location}: {error}" for error in errors)
        if diameter_mm is None:
            continue
        try:
            x_mm = finite_mm(at[0])
            y_mm = finite_mm(at[1])
        except (IndexError, TypeError, ValueError):
            diagnostics.append(f"via at {location}: position is invalid")
            continue
        valid_vias.append((x_mm, y_mm, diameter_mm, resolve_net(via)))

    # Copper spacing is a different-net rule: same-net stitching vias may sit
    # as close as the drills allow. An unnetted via belongs to no net, so it
    # pairs against everything.
    for index, (x1, y1, diameter1, net1) in enumerate(valid_vias):
        for x2, y2, diameter2, net2 in valid_vias[index + 1:]:
            if net1 is not None and net1 == net2:
                continue
            spacing_mm = (
                math.hypot(x2 - x1, y2 - y1)
                - (diameter1 + diameter2) / 2
            )
            if spacing_mm + 1e-9 < MIN_VIA_TO_VIA_COPPER_SPACING_MM:
                diagnostics.append(
                    f"vias at {x1:g},{y1:g} and {x2:g},{y2:g}: "
                    f"{spacing_mm:g} mm via-to-via copper spacing is below "
                    f"{MIN_VIA_TO_VIA_COPPER_SPACING_MM:g} mm")

    if diagnostics:
        raise ViaGeometryError(
            "via geometry validation failed:\n  " + "\n  ".join(diagnostics))
    return len(vias)


def validate_zone_geometry(pcb_path, min_pours=MIN_COPPER_POURS, board=None,
                           *, plane_layers=GROUND_PLANE_LAYERS):
    """Gate required ground-plane presence, copper-pour pad connections and fill features.

    KiCad DRC never flags these: thermal reliefs are same-net geometry. A
    sub-process gap fabricates as a solid pour, defeating the reliefs R-ASM-6
    requires; `connect_pads yes` is a solid connection, and a zone with no
    `(fill ...)` node states no relief features. A zone whose fill is not
    enabled pours nothing.
    """
    root = board if board is not None else read_board(
        pcb_path, ZoneGeometryError, "PCB zones")

    diagnostics = []
    zones = [zone for zone in F(root, "zone") if is_copper_pour(zone)]
    resolved_net_name = net_name_resolver(root)

    def check_feature(label, key, value):
        try:
            feature_mm = finite_mm(value[0])
        except (IndexError, TypeError, ValueError):
            diagnostics.append(f"{label}: {key} is missing or invalid")
            return
        minimum_mm = ZONE_FEATURE_MINIMUMS[key]
        if feature_mm + 1e-9 < minimum_mm:
            diagnostics.append(f"{label}: {key} {feature_mm:g} mm is below {minimum_mm:g} mm")

    if len(zones) < min_pours:
        diagnostics.append(
            f"board lists {len(zones)} copper pours, fewer than the "
            f"{min_pours} reference planes the design pours")
    if plane_layers:
        try:
            stack = copper_layers(root) if zones else ()
            ground_layers = set()
            for zone in zones:
                layers = zone_layers(zone, stack)
                if resolved_net_name(zone) == GROUND_NET:
                    ground_layers.update(layers)
        except ValueError as exc:
            diagnostics.append(str(exc))
        else:
            for layer in plane_layers:
                if layer not in ground_layers:
                    diagnostics.append(f"required plane {layer} has no GND pour")
    for index, zone in enumerate(zones, 1):
        name = sexp.val(zone, "name", [])
        label = name[0] if name else f"index {index}"
        # (connect_pads [yes|no|thru_hole_only] (clearance X)): an absent mode
        # token is KiCad's thermal-relief default. `yes` is a solid connection.
        connect = sexp.val(zone, "connect_pads", [])
        if connect and not isinstance(connect[0], list) and connect[0] == "yes":
            diagnostics.append(
                f"zone {label}: connect_pads yes solders every pad straight "
                f"into the pour - through-hole GND joints need thermal "
                f"reliefs (R-ASM-6)")
        features = [("min_thickness", zone)]
        fills = F(zone, "fill")
        if not fills:
            diagnostics.append(
                f"zone {label}: no (fill ...) node, so "
                f"{' and '.join(ZONE_FILL_FEATURES)} are unstated")
        for fill in fills:
            # (fill [yes|no] (thermal_gap X) ...): an absent enable token leaves
            # the zone unfilled, so the plane plots as empty copper.
            enable = fill[1] if len(fill) > 1 and not isinstance(fill[1], list) \
                else "no"
            if enable != "yes":
                diagnostics.append(
                    f"zone {label}: fill {enable} pours no copper")
            features += [(key, fill) for key in ZONE_FILL_FEATURES]
        for key, node in features:
            check_feature(f"zone {label}", key, sexp.val(node, key, []))

    poured_nets = {name for zone in zones if (name := resolved_net_name(zone)) is not None}
    for footprint in F(root, "footprint"):
        for pad in F(footprint, "pad"):
            if len(pad) < 3 or resolved_net_name(pad) not in poured_nets:
                continue
            label = f"{footprint_reference(footprint)} pad {pad[1]}"
            for key in ZONE_FILL_FEATURES:
                value = sexp.val(pad, key)
                if key == "thermal_bridge_width" and value is None:
                    value = sexp.val(pad, "thermal_width")
                if value is not None:
                    check_feature(label, key, value)
            if pad[2] != "thru_hole":
                continue
            connection = sexp.val(pad, "zone_connect", [])
            if not connection:
                connection = sexp.val(footprint, "zone_connect", [])
            if connection and str(connection[0]) == "2":
                diagnostics.append(
                    f"{label}: zone_connect 2 "
                    "solders the through-hole joint straight into the pour (R-ASM-6)")

    if diagnostics:
        raise ZoneGeometryError(
            "zone geometry validation failed:\n  " + "\n  ".join(diagnostics))
    return len(zones)
