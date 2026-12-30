"""Shared PHANTASM fabrication constraints (millimeters) and assembly policy."""
from dataclasses import dataclass, replace
import math
import os

from revision_policy import DEFAULT_REVISION, GENERATION_REVISIONS, PHANTASM_ROOT

ROUTED_REVISION = "1.1"

SCHEMATIC_REVISIONS = (ROUTED_REVISION, *GENERATION_REVISIONS)


def revision_schematic(revision=None):
    """Committed schematic path for a revision, defaulting to the generator's."""
    return os.path.join(PHANTASM_ROOT, revision or DEFAULT_REVISION, "phantasm.kicad_sch")


def is_hand_assembled(footprint, value):
    """Whether a part is excluded from machine assembly."""
    return (any(token in footprint for token in EXCLUDE_FP_SUBSTR)
            or any(token in value for token in EXCLUDE_VAL_SUBSTR))


@dataclass(frozen=True)
class ZoneFloors:
    """Minimum fill thickness, thermal gap and spoke width in millimeters."""

    min_thickness: float
    thermal_gap: float
    thermal_bridge_width: float


ZONE_DEFAULTS = ZoneFloors(0.25, 0.5, 0.5)


GROUND_NET = "GND"
GROUND_PLANE_LAYERS = ("In1.Cu", "In2.Cu")

RULE_MINIMUMS = {
    "min_clearance": 0.1016,
    "min_copper_edge_clearance": 0.3,
    "min_hole_clearance": 0.1016,
    "min_hole_to_hole": 0.5,
    "min_resolved_spokes": 2,
    "min_through_hole_diameter": 0.2,
    "min_track_width": 0.13,
    "min_via_annular_width": 0.125,
    "min_via_diameter": 0.45,
}

NEW_LAYOUT_RULES = {
    "min_silk_clearance": 0.15,
    "solder_mask_to_copper_clearance": 0.1,
}

# DRC rule severities that `kicad-cli pcb drc --severity-error` must report and
# whose KiCad default is not "error".
REQUIRED_SEVERITIES = {
    "silk_over_copper": "error",
    "hole_to_hole": "error",
    "pth_inside_courtyard": "error",
    "npth_inside_courtyard": "error",
}

ERROR_IF_PRESENT = (
    "annular_width", "clearance", "copper_edge_clearance", "hole_clearance",
    "shorting_items", "track_width", "tracks_crossing", "zones_intersect",
    "unconnected_items", "starved_thermal", "drill_out_of_range", "solder_mask_bridge",
    "courtyards_overlap", "malformed_courtyard", "items_not_allowed", "invalid_outline",
    "through_hole_pad_without_hole", "item_on_disabled_layer", "unresolved_variable",
    "footprint", "text_on_edge_cuts",
)

WARNING_IF_PRESENT = (
    "net_conflict", "missing_footprint", "duplicate_footprints",
    "footprint_symbol_mismatch", "footprint_symbol_field_mismatch",
    "via_dangling", "track_dangling", "holes_co_located", "isolated_copper",
    "silk_edge_clearance", "silk_overlap", "lib_footprint_issues",
    "copper_sliver", "padstack", "connection_width", "missing_tuning_profile",
    "text_height", "text_thickness", "mirrored_text_on_front_layer",
    "nonmirrored_text_on_back_layer",
)

MIN_SOLDER_MASK_WEB_MM = 0.1
MIN_THERMAL_GAP_MM = 0.3
MIN_THERMAL_SPOKE_MM = 0.4
MAX_BOARD_WIDTH_MM = 35.0
MIN_VIA_TO_VIA_COPPER_SPACING_MM = 0.15

ZONE_FAB_MINIMUMS = ZoneFloors(
    RULE_MINIMUMS["min_track_width"], MIN_THERMAL_GAP_MM, MIN_THERMAL_SPOKE_MM)
KEEPOUT_FLOORS = replace(ZONE_FAB_MINIMUMS, min_thickness=ZONE_DEFAULTS.min_thickness)


DEFAULT_CLASS_MINIMUMS = {
    "via_diameter": RULE_MINIMUMS["min_via_diameter"],
    "via_drill": 0.2,
}

# Quilter placement starts with wider constraints than the accepted routed board.
UNPLACED_RULES = {
    "min_clearance": 0.2,
    "min_hole_clearance": 0.25,
    "min_hole_to_hole": 0.5,
    "min_resolved_spokes": 2,
    "min_through_hole_diameter": 0.3,
    "min_via_annular_width": 0.125,
    "min_via_diameter": 0.6,
    "min_track_width": 0.2,
    "min_copper_edge_clearance": 0.5,
}

UNPLACED_DEFAULT_CLASS = {
    "clearance": 0.2,
    "track_width": 0.3,
    "via_diameter": 0.6,
    "via_drill": 0.3,
}

# Assembly policy: JLC reflows only top-side SMD. Exclude hand-soldered
# through-hole (connectors, electrolytic, Teensy) and solder jumpers.
EXCLUDE_FP_SUBSTR = ("TerminalBlock", "PinHeader", "SolderJumper", "CP_Radial")
EXCLUDE_VAL_SUBSTR = ("Teensy",)


def meets_floor(value, minimum):
    return (type(value) is int or isinstance(value, float) and math.isfinite(value)) and value >= minimum


def _project_object(value, field):
    if not isinstance(value, dict):
        raise ValueError(f"{field} must be an object")
    return value


LAYOUT_VARIABLE = "PHANTASM_LAYOUT"
UNPLACED_LAYOUT = "unplaced"


def project_text_variables(project):
    """Return the project's text variables, defaulting to an empty mapping."""
    if not isinstance(project, dict):
        raise ValueError("project must be a JSON object")
    variables = project.get("text_variables", {})
    if not isinstance(variables, dict):
        raise ValueError("text_variables must be a JSON object")
    return variables


def project_floors(project):
    """Return the rule and default net-class floors for the project layout."""
    if project_text_variables(project).get(LAYOUT_VARIABLE) == UNPLACED_LAYOUT:
        return UNPLACED_RULES, UNPLACED_DEFAULT_CLASS
    return RULE_MINIMUMS, DEFAULT_CLASS_MINIMUMS


def rule_checks(d, rule_minimums, class_minimums):
    """Every fabrication floor and severity checked on project document d.

    Maps the field name -- Default net class fields prefixed "Default." -- to
    (current, required, met). A field KiCad has dropped reads as 0, the same
    as one it re-zeroed.
    """
    document = _project_object(d, "project")
    board = _project_object(document.get("board", {}), "board")
    settings = _project_object(board.get("design_settings", {}), "design_settings")
    rules = _project_object(settings.get("rules", {}), "rules")
    checks = {}
    for field, minimum in {**rule_minimums, **NEW_LAYOUT_RULES}.items():
        current = rules.get(field, 0) or 0
        met = meets_floor(current, minimum)
        checks[field] = (current, minimum, met)

    severities = _project_object(settings.get("rule_severities", {}), "rule_severities")
    for name, required in REQUIRED_SEVERITIES.items():
        severity = severities.get(name)
        checks[f"rule_severities.{name}"] = (severity, required, severity == required)

    for name in ERROR_IF_PRESENT:
        if name in severities:
            severity = severities[name]
            checks[f"rule_severities.{name}"] = (severity, "error", severity == "error")

    for name in WARNING_IF_PRESENT:
        if name in severities:
            severity = severities[name]
            checks[f"rule_severities.{name}"] = (
                severity, "warning", severity in ("warning", "error"))

    net_settings = _project_object(document.get("net_settings", {}), "net_settings")
    classes = net_settings.get("classes", [])
    if not isinstance(classes, list):
        raise ValueError("net_settings.classes must be an array")
    default = next((item for item in classes
                    if isinstance(item, dict) and item.get("name") == "Default"), None)
    if default is None:
        raise ValueError("missing Default net class")
    for field, minimum in class_minimums.items():
        current = default.get(field, 0) or 0
        met = meets_floor(current, minimum)
        checks[f"Default.{field}"] = (current, minimum, met)
    return checks


def rule_shortfalls(d, rule_minimums, class_minimums):
    """The `rule_checks` entries of d that are not met, as field -> (current, required)."""
    return {field: (current, required)
            for field, (current, required, met)
            in rule_checks(d, rule_minimums, class_minimums).items() if not met}


def apply_project_floors(document, rule_minimums, class_minimums):
    """Apply shared fabrication floors to a project, creating its default class."""
    settings = document.setdefault("board", {}).setdefault("design_settings", {})
    rules = settings.setdefault("rules", {})
    classes = document.setdefault("net_settings", {}).setdefault("classes", [])
    default = next((item for item in classes
                    if isinstance(item, dict) and item.get("name") == "Default"), None)
    if default is None:
        default = {"name": "Default"}
        classes.append(default)
    for field, (_, minimum) in rule_shortfalls(document, rule_minimums, class_minimums).items():
        if field.startswith("Default."):
            default[field[len("Default."):]] = minimum
        elif field.startswith("rule_severities."):
            settings.setdefault("rule_severities", {})[field[len("rule_severities."):]] = minimum
        else:
            rules[field] = minimum
