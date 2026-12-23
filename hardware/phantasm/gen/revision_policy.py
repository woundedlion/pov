"""Revision paths and typed schematic/placement policy data."""

from dataclasses import dataclass, field
import os

from parts_rev13 import PARTS as REV13_PARTS


GENERATION_REVISIONS = ("1.2", "1.3")
DEFAULT_REVISION = "1.2"
DEFAULT_OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                           DEFAULT_REVISION)
DEFAULT_SCH = os.path.join(DEFAULT_OUT, "phantasm.kicad_sch")

REV12_BUFFER = "SN74LV125AT"
REV12_BUFFER_MPN = "SN74LV125ATPWR"
REV12_BUFFER_FOOTPRINT = "Package_SO:TSSOP-14_4.4x5mm_P0.65mm"
REV12_BUFFER_DATASHEET = "https://www.ti.com/lit/ds/symlink/sn74lv125at.pdf"


def revision_paths(revision, output_dir=None, *, default_out=DEFAULT_OUT,
                   default_sch=DEFAULT_SCH):
    """Resolve a generation revision with an optional current-project override."""
    if revision not in GENERATION_REVISIONS:
        raise ValueError(f"unsupported board revision: {revision!r}")
    out = output_dir or (default_out if revision == DEFAULT_REVISION else os.path.join(
        os.path.dirname(default_out), revision))
    sch = default_sch if output_dir is None and revision == DEFAULT_REVISION else os.path.join(
        out, "phantasm.kicad_sch")
    return out, sch


@dataclass(frozen=True)
class RevisionLayout:
    """Fixed component locations, local wiring and placement annotations."""

    front_fixed_layout: bool
    edge_placements: dict[str, tuple[float, float, float]]
    fixed: dict[str, tuple[float, float, float]]
    local_routes: tuple
    ground_routes: tuple
    jumper_marks: tuple[tuple[str, str], ...]
    back_silk: list[tuple[str, float, float]]
    back_silk_x: dict[str, float]
    sync_marks: str
    terminal_by_ref: dict[str, str]

    @property
    def terminal_libids(self) -> tuple[str, ...]:
        return tuple(dict.fromkeys(self.terminal_by_ref.values()))


@dataclass(frozen=True)
class CircuitPolicy:
    """Electrical and drawing choices for one generated revision."""

    differential: bool
    paper: str
    logic_budget: str
    enable_net: str
    enable_ref: str
    enable_power: str
    tx_idle_power: str
    data_y: float
    clock_y: float
    channels: tuple[str, str]
    buffer_symbol: str = "74xx:74AHCT125"
    buffer_footprint: str = "Package_SO:SOIC-14_3.9x8.7mm_P1.27mm"
    part_properties: dict[str, dict[str, str]] = field(default_factory=dict)
    property_offsets: dict[str, dict[str, tuple[float, float]]] = field(default_factory=dict)
    unit_property_offsets: dict[tuple[str, int], dict[str, tuple[float, float]]] = field(default_factory=dict)


FIELD_OFFSETS = {
    "U_MCU": {"Reference": (0, -45.72), "Value": (0, 45.72)},
    "U1": {"Value": (-12.7, 5.08)},
    "Q_REV": {"Reference": (0, -10.16)},
}
UNIT_FIELD_OFFSETS = {
    ("U1", 5): {"Reference": (-12.7, -2.54)},
    ("U1", 3): {"Value": (-25.4, 5.08)},
    ("U1", 4): {"Value": (-25.4, 5.08)},
}


CIRCUIT_POLICIES = {
    "1.2": CircuitPolicy(differential=False, paper="A2", logic_budget="~0.15 A", enable_net="MASTER_EN", enable_ref="R_MEN", enable_power="+3V3", tx_idle_power="GND",
                          data_y=137.16, clock_y=167.64, channels=("DATA", "CLK"),
                          buffer_symbol=f"phantasm:{REV12_BUFFER}", buffer_footprint=REV12_BUFFER_FOOTPRINT,
                          property_offsets={**FIELD_OFFSETS, "D_BUS": {"Value": (0, 8.89)}},
                          unit_property_offsets=UNIT_FIELD_OFFSETS,
                          part_properties={"U1": {"Manufacturer": "Texas Instruments",
                                                  "MPN": REV12_BUFFER_MPN,
                                                  "Datasheet": REV12_BUFFER_DATASHEET}}),
    "1.3": CircuitPolicy(differential=True, paper="A2", logic_budget="0.25 A", enable_net="SYNC_DE", enable_ref="R_DE", enable_power="GND", tx_idle_power="+3V3",
                          data_y=167.64, clock_y=137.16, channels=("CLK", "DATA"), part_properties=REV13_PARTS,
                          property_offsets={
                              **FIELD_OFFSETS,
                              "U_SYNC": {"Reference": (-5.08, -15.24), "Value": (8.89, -15.24)},
                              "D_SYNC": {"Reference": (0, -7.62), "Value": (15.24, 5.08)},
                          },
                          unit_property_offsets=UNIT_FIELD_OFFSETS),
}


def circuit_policy(revision):
    """Return the supported revision's schematic policy."""
    try:
        return CIRCUIT_POLICIES[revision]
    except KeyError as error:
        raise ValueError(f"unsupported board revision: {revision!r}") from error
