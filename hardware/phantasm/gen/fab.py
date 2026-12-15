"""Export fabrication / assembly outputs from a committed board.

The CLI exports rev 1.1 into ../gen/out/:
  * jlc/        — Gerbers (Protel ext), Excellon drill, and a JLCPCB upload zip
  * jlc/phantasm-BOM.csv / phantasm-CPL.csv — JLCPCB assembly BOM + centroid
  * phantasm-erc.json — gating schematic ERC report
  * phantasm-drc.json — gating error-severity DRC report
  * phantasm-parity.json — gating board/schematic parity report
  * jlc/SHA256SUMS.txt — digest of every zipped artifact, the assembly
    CSVs, and the zip

--verify re-hashes an already-generated package against that manifest and
against the ordered-package baseline fab-SHA256SUMS.txt beside the board once
it is recorded. Until then --verify reports the missing baseline. It runs no
KiCad; gen/out/ is gitignored.

The CLI exports only the committed, routed rev 1.1 board and holds
gen/out/.fab.lock until it finishes; a second CLI run refuses while it
exists. A lock left by a killed run must be removed by hand.

release.py calls fabricate() with an explicit project/output context for rev
1.1 and 1.2 without taking the gen/out lock. Rev 1.2 overrides the U1
catalog assignment for the power-off-isolated buffer.

kicad-cli is found via $KICAD_CLI, else the pinned release among common install
paths. PATH is consulted only when no install path holds the pinned release.
"""
import argparse
import contextlib
import csv
from dataclasses import dataclass
from decimal import Decimal
from typing import Mapping
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import zipfile

import check as netlist_spec
from revision_policy import REV12_BUFFER, REV12_BUFFER_FOOTPRINT, REV12_BUFFER_MPN
import sexp
from fab_gates import (
    BoardReadError as BoardReadError,
    DesignRuleError as DesignRuleError,
    MIN_BOARD_VIAS as MIN_BOARD_VIAS,
    MIN_COPPER_POURS as MIN_COPPER_POURS,
    MIN_STANDARD_VIA_DIAMETER_MM as MIN_STANDARD_VIA_DIAMETER_MM,
    MIN_STANDARD_VIA_DRILL_MM as MIN_STANDARD_VIA_DRILL_MM,
    MIN_ZONE_GAP_MM as MIN_ZONE_GAP_MM,
    MIN_ZONE_WIDTH_MM as MIN_ZONE_WIDTH_MM,
    PlotOriginError as PlotOriginError,
    ProjectRulesError as ProjectRulesError,
    SolderMaskError as SolderMaskError,
    ViaGeometryError as ViaGeometryError,
    ZoneGeometryError as ZoneGeometryError,
    read_board as read_board,
    read_drc_report as read_drc_report,
    validate_plot_origin as validate_plot_origin,
    validate_project_rules as validate_project_rules,
    validate_solder_mask as validate_solder_mask,
    validate_via_geometry as validate_via_geometry,
    validate_zone_geometry as validate_zone_geometry,
)
from connectivity import footprint_reference
from constraints import ROUTED_REVISION
from constraints import (DEFAULT_CLASS_MINIMUMS as DEFAULT_CLASS_MINIMUMS,
                         RULE_MINIMUMS as RULE_MINIMUMS, rule_checks as rule_checks,
                         is_hand_assembled, MIN_SOLDER_MASK_WEB_MM,
                         MIN_THERMAL_SPOKE_MM, MIN_VIA_TO_VIA_COPPER_SPACING_MM)
from kicad_common import F, kicad_cli, require_annotated_export

GEN = os.path.dirname(os.path.abspath(__file__))
PROJ = os.path.join(os.path.dirname(GEN), ROUTED_REVISION)
PCB = os.path.join(PROJ, "phantasm.kicad_pcb")
SCH = os.path.join(PROJ, "phantasm.kicad_sch")
PRO = os.path.join(PROJ, "phantasm.kicad_pro")
OUT = os.path.join(GEN, "out")
JLC = os.path.join(OUT, "jlc")
# Prefix of the per-run staging directory the exports are written into, under OUT.
STAGE_PREFIX = "phantasm-jlc-"
#: Lock file under OUT that serializes fabrication runs.
LOCK_FILE = ".fab.lock"

# Layers JLCPCB needs (this board names silk "F.SilkS" / "B.SilkS").
GERBER_LAYERS = ("F.Cu,In1.Cu,In2.Cu,B.Cu,F.SilkS,B.SilkS,"
                 "F.Mask,B.Mask,F.Paste,B.Paste,Edge.Cuts")
# Fab-layer and drill files that belong in the JLC upload zip.
ZIP_MEMBERS = {
    "phantasm-F_Cu.gtl", "phantasm-In1_Cu.g1", "phantasm-In2_Cu.g2",
    "phantasm-B_Cu.gbl", "phantasm-F_Silkscreen.gto",
    "phantasm-B_Silkscreen.gbo", "phantasm-F_Mask.gts",
    "phantasm-B_Mask.gbs", "phantasm-F_Paste.gtp", "phantasm-B_Paste.gbp",
    "phantasm-Edge_Cuts.gm1", "phantasm-PTH.drl", "phantasm-NPTH.drl",
    "phantasm-job.gbrjob",
}
#: Digest manifest written beside the upload zip, never inside it.
SUMS_FILE = "SHA256SUMS.txt"
#: The upload zip, digested in the manifest alongside its own members.
ARCHIVE = "phantasm-jlc-gerbers.zip"
#: Digest baseline of the package that was ordered, in the tracked tree.
SHIPPED_SUMS = os.path.join(PROJ, "fab-SHA256SUMS.txt")

#: Assembly data JLC takes outside the upload zip, digested with the package.
ASSEMBLY_MEMBERS = ("phantasm-BOM.csv", "phantasm-CPL.csv")
# Everything else the run writes into jlc/: assembly data, the zip itself,
# and the zip's digest manifest.
ZIP_EXCLUDED = {*ASSEMBLY_MEMBERS, ARCHIVE, SUMS_FILE}


#: Creation stamp written over KiCad's wall clock in every exported artifact,
#: matching the zip member date.
FAB_TIMESTAMP = "1980-01-01T00:00:00+00:00"
FAB_DATE = "1980-01-01 00:00:00"

#: KiCad's four export-time stamp forms, each tagged with the stamp kind it
#: rewrites: the Gerber X2 file attribute and its plain banner, the two Excellon
#: header comments, and the job file's JSON field. Each substitution keeps the
#: tool-version text and stops before the line ending (Gerbers are CRLF, Excellon
#: files LF).
TIMESTAMP_SUBSTITUTIONS = (
    ("gerber attribute",
     re.compile(r"^%TF\.CreationDate,[^\r\n]*\*%(?=\r?$)", re.M),
     f"%TF.CreationDate,{FAB_TIMESTAMP}*%"),
    ("gerber banner",
     re.compile(r"^(G04 Created by KiCad \([^\r\n]*\) date )[^\r\n]*\*(?=\r?$)",
                re.M),
     r"\g<1>" + FAB_DATE + "*"),
    ("drill banner",
     re.compile(r"^(; DRILL file KiCad [^\r\n]* date )[^\r\n]*(?=\r?$)", re.M),
     r"\g<1>" + FAB_TIMESTAMP),
    ("drill attribute",
     re.compile(r"^; #@! TF\.CreationDate,[^\r\n]*(?=\r?$)", re.M),
     f"; #@! TF.CreationDate,{FAB_TIMESTAMP}"),
    ("job field",
     re.compile(r'^([ \t]*"CreationDate": ")[^"\r\n]*(")', re.M),
     r"\g<1>" + FAB_TIMESTAMP + r"\g<2>"),
)

#: The stamp kinds each artifact type records, keyed by file extension; every
#: kind in the set is required.
GERBER_STAMPS = frozenset({"gerber attribute", "gerber banner"})
REQUIRED_STAMPS = {
    extension: GERBER_STAMPS
    for extension in {os.path.splitext(name)[1] for name in ZIP_MEMBERS}
    - {".drl", ".gbrjob"}
}
REQUIRED_STAMPS[".drl"] = frozenset({"drill banner", "drill attribute"})
REQUIRED_STAMPS[".gbrjob"] = frozenset({"job field"})


class TimestampNormalizationError(ValueError):
    """An exported fab artifact would ship KiCad's export stamp."""


def normalize_fab_timestamps(directory):
    """Stamp FAB_TIMESTAMP over KiCad's export time; return the names stamped.

    The stamps are comments and metadata attributes; the copper is untouched.

    Every artifact must carry the whole REQUIRED_STAMPS set for its type. One
    that cannot be decoded, that is of no known type, or that misses one of its
    patterns raises.
    """
    stamped_names = []
    diagnostics = []
    for name in sorted(os.listdir(directory)):
        path = os.path.join(directory, name)
        try:
            with open(path, encoding="utf-8", newline="") as fh:
                text = fh.read()
        except (OSError, UnicodeError) as exc:
            raise TimestampNormalizationError(
                f"cannot read exported artifact {path}: {exc}\n"
                "  Its export stamp would ship unnormalized and every re-run "
                "of an unchanged board would differ.") from exc
        required = REQUIRED_STAMPS.get(os.path.splitext(name)[1])
        if required is None:
            diagnostics.append(f"{name}: not a known fab artifact type")
            continue
        stamped = text
        matched = set()
        for kind, pattern, replacement in TIMESTAMP_SUBSTITUTIONS:
            stamped, hits = pattern.subn(replacement, stamped)
            if hits:
                matched.add(kind)
        if missing := sorted(required - matched):
            diagnostics.append(
                f"{name}: carries no " + " and no ".join(missing) + " stamp")
            continue
        if stamped != text:
            with open(path, "w", encoding="utf-8", newline="") as fh:
                fh.write(stamped)
        stamped_names.append(name)
    if diagnostics:
        raise TimestampNormalizationError(
            "exported fab artifacts miss a creation stamp their type records:"
            "\n  " + "\n  ".join(diagnostics)
            + "\n  They would ship KiCad's export time and every re-run of an "
            "unchanged board would differ. Update TIMESTAMP_SUBSTITUTIONS to "
            "the current kicad-cli banner spellings.")
    return stamped_names


def zip_member(name):
    """Zip entry with fixed metadata, so an unchanged board rezips byte-identically."""
    info = zipfile.ZipInfo(name, date_time=(1980, 1, 1, 0, 0, 0))
    info.compress_type = zipfile.ZIP_STORED
    info.create_system = 3
    info.external_attr = 0o644 << 16
    return info


def sha256_file(path):
    """SHA-256 of a file, over the bytes the upload zip stores."""
    digest = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def package_manifest(directory, members, archive):
    """`sha256sum -c` lines for every artifact the fab receives.

    Covers the zipped members, the assembly CSVs that travel beside the zip,
    and the archive itself.
    """
    return "".join(
        f"{sha256_file(os.path.join(directory, name))}  {name}\n"
        for name in list(members) + list(ASSEMBLY_MEMBERS) + [archive])


class UploadPackageError(ValueError):
    """An exported fab artifact would not reach the JLC upload zip."""


def board_zip_members(board):
    """Upload members using the board's custom Gerber layer names."""
    expected = set(ZIP_MEMBERS)
    for table in F(board, "layers"):
        for layer in table[1:]:
            if not isinstance(layer, list) or len(layer) < 4:
                continue
            standard, custom = layer[1], layer[3]
            standard = {"F.SilkS": "F.Silkscreen", "B.SilkS": "B.Silkscreen"}.get(
                standard, standard)
            prefix = "phantasm-" + standard.replace(".", "_") + "."
            for name in ZIP_MEMBERS:
                if name.startswith(prefix):
                    expected.remove(name)
                    expected.add("phantasm-" + custom.replace(".", "_")
                                 + os.path.splitext(name)[1])
    return expected


def zip_members(names, expected=None):
    """Sorted upload-zip members; every expected file present, no others.

    The names bind every GERBER_LAYERS export plus both plated and unplated drill
    files.
    """
    expected = ZIP_MEMBERS if expected is None else expected
    members = sorted(n for n in names if n in expected)
    dropped = sorted(set(names) - set(members) - ZIP_EXCLUDED)
    if dropped:
        raise UploadPackageError(
            "exported fab artifacts the JLC upload zip would drop: "
            + ", ".join(dropped)
            + " - add the name to ZIP_MEMBERS or ZIP_EXCLUDED.")
    absent = sorted(expected - set(members))
    if absent:
        raise UploadPackageError(
            "the export produced no fab artifact for: " + ", ".join(absent)
            + " - check the kicad-cli gerber and drill exports.")
    return members


def write_upload_zip(directory, members, path):
    """Store `members` of `directory` uncompressed into `path`.

    Fixed member metadata makes an unchanged board rezip byte-identically.
    """
    with zipfile.ZipFile(path, "w", zipfile.ZIP_STORED) as archive:
        for name in members:
            with open(os.path.join(directory, name), "rb") as fh:
                archive.writestr(zip_member(name), fh.read())


class PackageVerificationError(ValueError):
    """A generated fab package does not match a recorded digest."""


MANIFEST_LINE = re.compile(r"^([0-9a-f]{64})  (\S.*)$")


def read_manifest(path):
    """{artifact name: digest} from a `sha256sum -c` manifest."""
    try:
        with open(path, encoding="utf-8") as fh:
            lines = fh.read().splitlines()
    except (OSError, UnicodeError) as exc:
        raise PackageVerificationError(
            f"cannot read digest manifest: {path}") from exc
    entries = {}
    for line in lines:
        match = MANIFEST_LINE.match(line)
        if not match:
            raise PackageVerificationError(
                f"{path}: malformed manifest line: {line!r}")
        name = match.group(2)
        if name in entries:
            raise PackageVerificationError(f"{path}: duplicate manifest entry: {name}")
        entries[name] = match.group(1)
    return entries


def verify_package(directory, baseline):
    """Re-hash a generated package; return the number of digests checked.

    The manifest records what a run produced and `baseline` what was ordered;
    the package is held to both. `baseline` of None checks the package against
    its own manifest only.
    """
    if not os.path.isdir(directory):
        raise PackageVerificationError(
            f"no fab package to verify: {directory}; run fab.py first")
    manifest_path = os.path.join(directory, SUMS_FILE)
    recorded = read_manifest(manifest_path)
    expected = set(ZIP_MEMBERS)
    for name in ZIP_MEMBERS:
        extension = os.path.splitext(name)[1]
        if extension not in {".drl", ".gbrjob"}:
            aliases = [entry for entry in recorded
                       if os.path.splitext(entry)[1] == extension]
            if len(aliases) == 1:
                expected.remove(name)
                expected.add(aliases[0])
    covered = expected | set(ASSEMBLY_MEMBERS) | {ARCHIVE}

    diagnostics = []
    if unknown := sorted(set(os.listdir(directory)) - covered - {SUMS_FILE}):
        diagnostics.append(
            f"{directory} contains unrecognized package files: "
            + ", ".join(unknown))
    if missing := sorted(covered - set(recorded)):
        diagnostics.append(
            f"{manifest_path} records no digest for: " + ", ".join(missing))
    if extra := sorted(set(recorded) - covered):
        diagnostics.append(
            f"{manifest_path} records artifacts the package does not hold: "
            + ", ".join(extra))
    for name in sorted(covered & set(recorded)):
        path = os.path.join(directory, name)
        if not os.path.exists(path):
            diagnostics.append(f"{name}: recorded but not in the package")
            continue
        digest = sha256_file(path)
        if digest != recorded[name]:
            diagnostics.append(
                f"{name}: {digest} is not the recorded {recorded[name]}")

    if baseline is not None:
        if not os.path.exists(baseline):
            diagnostics.append(
                f"no committed digest baseline at {baseline}: nothing records "
                "what was ordered. Copy the manifest of the ordered package "
                "there.")
        else:
            ordered = read_manifest(baseline)
            for name in sorted(set(ordered) | set(recorded)):
                if ordered.get(name) != recorded.get(name):
                    diagnostics.append(
                        f"{name}: {recorded.get(name, 'absent')} is not the "
                        f"ordered {ordered.get(name, 'absent')}")

    if diagnostics:
        raise PackageVerificationError(
            "fab package verification failed:\n  " + "\n  ".join(diagnostics))
    return len(recorded)


class FabContentError(ValueError):
    """An exported fab artifact does not carry what the board holds."""


#: The two Excellon exports, keyed to the hole kind each one drills.
DRILL_MEMBERS = {"phantasm-PTH.drl": "plated", "phantasm-NPTH.drl": "unplated"}

#: Aperture definitions and draw/flash commands, including region draws.
GERBER_APERTURE = re.compile(r"^%ADD\d+", re.M)
GERBER_OPERATION = re.compile(r"(?:G0?[123])?(?:[XYIJ][+-]?\d+)*D0[13]")
GERBER_CONTOUR = re.compile(r"(?:G0?[123])?(?:[XYIJ][+-]?\d+)+D01")
#: One Excellon hole: a drill-mode coordinate line (plain hole or G85 slot), or
#: the M15 plunge that opens a route-mode slot.
EXCELLON_HOLE = re.compile(r"^(?:X-?[\d.]+Y-?[\d.]+|M15\b)", re.M)


def read_export(path):
    """Text of an exported artifact, read as the export wrote it."""
    try:
        with open(path, encoding="utf-8", newline="") as fh:
            return fh.read()
    except (OSError, UnicodeError) as exc:
        raise FabContentError(
            f"cannot read exported artifact: {path}") from exc


def gerber_commands(text):
    """Word commands of a Gerber, with extended `%...%` blocks removed."""
    return [command.strip()
            for command in re.sub(r"%[^%]*%", "", text).split("*")]


def gerber_has_drawing(text, has_aperture):
    """Require balanced regions and a completed contour or ordinary aperture use."""
    in_region = False
    region_drawn = False
    completed = False
    for command in gerber_commands(text):
        if command == "G36":
            if in_region:
                return False
            in_region = True
            region_drawn = False
        elif command == "G37":
            if not in_region:
                return False
            completed |= region_drawn
            in_region = False
        elif in_region:
            region_drawn |= bool(GERBER_CONTOUR.fullmatch(command))
        elif has_aperture and GERBER_OPERATION.fullmatch(command):
            completed = True
    return completed and not in_region


def board_pads(node):
    """Every pad in a board tree, footprint by footprint."""
    pads = []
    for child in node:
        if isinstance(child, list) and child:
            if child[0] == "pad":
                pads.append(child)
            else:
                pads.extend(board_pads(child))
    return pads


def board_hole_counts(board):
    """{hole kind: count} the board drills: every via, plus every pad hole.

    A via is always plated; a pad's hole is plated unless the pad is
    np_thru_hole.
    """
    counts = {"plated": len(F(board, "via")), "unplated": 0}
    for pad in board_pads(board):
        kind = str(pad[2]) if len(pad) > 2 else ""
        if kind in {"thru_hole", "np_thru_hole"} and sexp.val(pad, "drill", []):
            counts["unplated" if kind == "np_thru_hole" else "plated"] += 1
    return counts


def validate_fab_content(directory, board):
    """Hold the exported Gerbers and drill files to what the board carries.

    Gerbers must draw with apertures or region contours; drill hole counts must
    match the board's own vias and pads.
    """
    holes = board_hole_counts(board)
    diagnostics = []
    for name in sorted(os.listdir(directory)):
        path = os.path.join(directory, name)
        extension = os.path.splitext(name)[1]
        if extension == ".gbrjob":
            continue
        if extension == ".drl":
            kind = DRILL_MEMBERS.get(name)
            if kind is None:
                diagnostics.append(
                    f"{name}: no board hole count covers this drill file")
                continue
            drilled = len(EXCELLON_HOLE.findall(read_export(path)))
            if drilled != holes[kind]:
                diagnostics.append(
                    f"{name}: drills {drilled} holes, the board carries "
                    f"{holes[kind]} {kind}")
            continue
        if extension == ".gbp":  # Top-side assembly leaves the bottom stencil empty.
            continue
        text = read_export(path)
        has_aperture = bool(GERBER_APERTURE.search(text))
        if not gerber_has_drawing(text, has_aperture):
            reason = ("draws with none of its apertures" if has_aperture
                      else "defines no apertures or drawn regions")
            diagnostics.append(f"{name}: {reason} or has unbalanced regions")

    if diagnostics:
        raise FabContentError(
            "exported fab artifacts do not carry the board:\n  "
            + "\n  ".join(diagnostics)
            + "\n  The upload zip is checked by filename, so these would "
            "fabricate as exported.")
    return holes

ASSEMBLY_SIDE = "top"
#: Footprint attributes that keep a part off the assembly BOM or the centroid.
BOARD_EXCLUSION_FLAGS = frozenset(
    {"exclude_from_bom", "exclude_from_pos_files", "dnp"})

# Parity items KiCad reports on a board that IS in sync with the schematic:
# the mounting holes have no symbol.
# Anything else means the routed copper predates the current schematic.
KNOWN_PARITY_ITEMS = {
    ("extra_footprint", "H1"): "Extra footprint",
    ("extra_footprint", "H2"): "Extra footprint",
    ("extra_footprint", "H3"): "Extra footprint",
    ("extra_footprint", "H4"): "Extra footprint",
}
KNOWN_PARITY_WARNING_COUNTS = {
    ("lib_footprint_mismatch", ref): 1
    for ref in ("R_D1", "R2", "R_D2", "U1", "R_PD", "U_MCU", "C_DEC2",
                "D_BUS", "R_S", "J4", "R1")
}
#: Parity warnings that may appear up to the given count.
OPTIONAL_PARITY_WARNING_MAX = {}

# JLCPCB part assignments (LCSC #) keyed by reference. R_D1/R_D2 use an 0805
# 33R (C17634) to match their 0805 land pattern.
LCSC_BY_REF = {
    "C_DEC1": "C14663", "C_DEC2": "C14663",
    "C_LF": "C12891", "C_SYNC": "C1603",
    "D_BUS": "C1973344", "F1": "C261952", "FB": "C73732",
    "Q_REV": "C15127",
    "R1": "C25804", "R_MEN": "C25804", "R_PD": "C25804", "R_TX": "C25804",
    "R_DATA_PD": "C25804", "R_CLK_PD": "C25804",
    "R2": "C22809", "R_D1": "C17634", "R_D2": "C17634",
    "R_LF": "C48928179", "R_S": "C17408", "U1": "C155176",
}
REV12_LCSC_BY_REF = {"U1": "C2675655"}

# Exact JLCPCB catalog identity keyed by LCSC #. The LCSC number drives
# automatic matching; manufacturer and MPN make every match independently
# auditable in the uploaded BOM.
PART_BY_LCSC = {
    "C14663": {
        "manufacturer": "YAGEO",
        "mpn": "CC0603KRX7R9BB104",
        "description": "100nF 50V X7R +/-10% 0603 MLCC",
    },
    "C12891": {
        "manufacturer": "Samsung Electro-Mechanics",
        "mpn": "CL31A226KAHNNNE",
        "description": "22uF 25V X5R +/-10% 1206 MLCC",
    },
    "C1603": {
        "manufacturer": "Samsung Electro-Mechanics",
        "mpn": "CL10B221KB8NNNC",
        "description": "220pF 50V X7R +/-10% 0603 MLCC",
    },
    "C1973344": {
        "manufacturer": "Bourns",
        "mpn": "CDSOD323-T08L",
        "description": "8V unidirectional 1pF 13.4V-clamp 350W SOD-323 TVS diode",
    },
    "C261952": {
        "manufacturer": "TLC",
        "mpn": "TLC-NSMD050",
        "description": "13.2V 500mA hold 1A trip 1206 resettable PPTC fuse",
    },
    "C73732": {
        "manufacturer": "FH (Guangdong Fenghua Advanced Tech)",
        "mpn": "CBW321609U601T",
        "description": "600ohm @ 100MHz +/-25% 2A 1206 ferrite bead",
    },
    "C15127": {
        "manufacturer": "Alpha & Omega Semiconductor",
        "mpn": "AO3401A",
        "description": "-30V P-channel MOSFET 60mohm @ -4.5V SOT-23",
        "rotation_offset": 180,
    },
    "C25804": {
        "manufacturer": "UNI-ROYAL",
        "mpn": "0603WAF1002T5E",
        "description": "10kohm +/-1% 100mW 0603 thick-film resistor",
    },
    "C22809": {
        "manufacturer": "UNI-ROYAL",
        "mpn": "0603WAF1502T5E",
        "description": "15kohm +/-1% 100mW 0603 thick-film resistor",
    },
    "C17634": {
        "manufacturer": "UNI-ROYAL",
        "mpn": "0805W8F330JT5E",
        "description": "33ohm +/-1% 125mW 0805 thick-film resistor",
    },
    "C48928179": {
        "manufacturer": "HKR (Hong Kong Resistors)",
        "mpn": "RCA051R5JLF",
        "description": "1.5ohm +/-5% 125mW 0805 thick-film resistor",
    },
    "C17408": {
        "manufacturer": "UNI-ROYAL",
        "mpn": "0805W8F1000T5E",
        "description": "100ohm +/-1% 125mW 0805 thick-film resistor",
    },
    "C155176": {
        "manufacturer": "Texas Instruments",
        "mpn": "SN74AHCT125DR",
        "description": "4.5V to 5.5V quad 3-state buffer SOIC-14",
        "rotation_offset": 270,
    },
    "C2675655": {
        "manufacturer": "Texas Instruments",
        "mpn": REV12_BUFFER_MPN,
        "description": "4.5V to 5.5V quad 3-state buffer with Ioff, TSSOP-14",
        "rotation_offset": 270,
    },
}


def run(args, check=True, **kw):
    print("  $", os.path.basename(args[0]), " ".join(args[1:]))
    try:
        result = subprocess.run(args, check=check, capture_output=True, text=True,
                                **kw)
        if result.returncode:
            sys.stderr.write(result.stderr or "")
        return result
    except subprocess.CalledProcessError as exc:
        sys.stderr.write(exc.stderr or "")
        raise
    except FileNotFoundError as exc:
        raise SystemExit(
            f"kicad-cli not found: {args[0]}; install KiCad, put kicad-cli on "
            "PATH, or set KICAD_CLI to its full path") from exc


def run_export(stage, args):
    """Run an export step, exiting with a diagnostic like the other stages."""
    try:
        result = run(args)
        if stage == "netlist":
            require_annotated_export(result, args[-1])
        return result
    except subprocess.CalledProcessError as exc:
        sys.exit(f"{stage} export failed: kicad-cli exited {exc.returncode}")


def require_clean_drc(report_path):
    """Return DRC counts or raise unless both report sections are empty."""
    violations, unconnected_items = read_drc_report(report_path)
    num_violations = len(violations)
    num_unconnected = len(unconnected_items)
    if num_violations or num_unconnected:
        raise DesignRuleError(
            f"DRC failed: {num_violations} error-severity violations, "
            f"{num_unconnected} unconnected items -> {report_path}")
    return num_violations, num_unconnected


class ElectricalRuleError(ValueError):
    pass


def require_clean_erc(report_path):
    """Read every sheet's violations and require a clean error-severity report."""
    try:
        with open(report_path, encoding="utf-8") as fh:
            report = json.load(fh)
    except (OSError, UnicodeError, ValueError) as exc:
        raise ElectricalRuleError(f"cannot read ERC report: {report_path}") from exc
    sheets = report.get("sheets") if isinstance(report, dict) else None
    if not isinstance(sheets, list) or not sheets or any(
            not isinstance(sheet, dict) or not isinstance(sheet.get("violations"), list)
            for sheet in sheets):
        raise ElectricalRuleError(f"ERC report has no sheets/violations sections: {report_path}")
    count = sum(len(sheet["violations"]) for sheet in sheets)
    if count:
        raise ElectricalRuleError(f"ERC failed: {count} error-severity violations -> {report_path}")
    return count


def run_erc(report_path, context=None):
    """Generate and require a clean schematic electrical-rule report."""
    context = context or default_context()
    if os.path.exists(report_path):
        os.remove(report_path)
    result = run([kicad_cli(), "sch", "erc", "--severity-error", "--format", "json",
                  "--exit-code-violations", "-o", report_path, context.sch], check=False)
    count = require_clean_erc(report_path)
    if result.returncode:
        raise ElectricalRuleError(f"kicad-cli erc exited {result.returncode} on a clean report: {report_path}")
    return count



def run_drc(report_path, refill=False, context=None):
    """Generate and require a clean error-severity DRC report."""
    context = context or default_context()
    if os.path.exists(report_path):
        os.remove(report_path)
    result = run([kicad_cli(), "pcb", "drc", "--severity-error", "--format", "json",
                  "--exit-code-violations", *(["--refill-zones"] if refill else []),
                  "-o", report_path, context.pcb],
                 check=False)
    counts = require_clean_drc(report_path)
    if result.returncode:
        raise DesignRuleError(
            f"kicad-cli drc exited {result.returncode} on a report that lists "
            f"no error-severity items: {report_path}")
    return counts



class SchematicParityError(ValueError):
    pass


def parity_refs(entry):
    """Footprint references named by a parity entry's items."""
    refs = []
    for item in entry.get("items", []):
        match = re.match(r"Footprint (\S+)$", str(item.get("description", "")))
        if match:
            refs.append(match.group(1))
    return refs


def require_schematic_parity(report_path, context=None):
    """Return the parity item count or raise on any unexpected difference.

    Every KNOWN_PARITY_ITEMS entry must appear exactly once with its expected
    description.
    """
    context = context or default_context()
    try:
        with open(report_path, encoding="utf-8") as fh:
            report = json.load(fh)
    except (OSError, UnicodeError, ValueError) as exc:
        raise SchematicParityError(
            f"cannot read parity report: {report_path}") from exc

    if (not isinstance(report, dict) or
            not isinstance(report.get("schematic_parity"), list)):
        raise SchematicParityError(
            f"parity report has no schematic_parity section: {report_path}")
    if not isinstance(report.get("violations"), list):
        raise SchematicParityError(
            f"parity report has no violations section: {report_path}")
    entries = report["schematic_parity"]
    violations = report["violations"]

    diagnostics = []
    drc_diagnostics = []
    land_diagnostics = []
    warning_counts = {}
    for violation in violations:
        kind = str(violation.get("type", ""))
        refs = parity_refs(violation)
        ref = refs[0] if len(refs) == 1 else repr(refs)
        key = (kind, ref)
        warning_counts[key] = warning_counts.get(key, 0) + 1
    for kind, ref in sorted(set(warning_counts) |
                            set(context.known_parity_warning_counts)):
        actual = warning_counts.get((kind, ref), 0)
        optional = context.optional_parity_warning_max.get((kind, ref))
        if optional is not None:
            if actual <= optional:
                continue
            expected = f"at most {optional}"
        else:
            expected = context.known_parity_warning_counts.get((kind, ref), 0)
            if actual == expected:
                continue
        target = (land_diagnostics if kind == "lib_footprint_mismatch"
                  else drc_diagnostics)
        target.append(
            f"{kind}: {ref} reported {actual} times in {report_path}, "
            f"expected {expected}")

    seen = {}
    for entry in entries:
        kind = str(entry.get("type", ""))
        refs = parity_refs(entry)
        description = str(entry.get("description", ""))
        key = (kind, refs[0]) if len(refs) == 1 else None
        expected_description = KNOWN_PARITY_ITEMS.get(key)
        if expected_description is not None and expected_description in description:
            seen[key] = seen.get(key, 0) + 1
            continue
        detail = "; ".join(str(item.get("description", ""))
                           for item in entry.get("items", []))
        diagnostics.append(f"{kind}: {description}"
                           + (f" [{detail}]" if detail else ""))
    for kind, ref in sorted(KNOWN_PARITY_ITEMS):
        times = seen.get((kind, ref), 0)
        if times != 1:
            diagnostics.append(
                f"{kind}: {ref} reported {times} times in {report_path}, "
                "expected exactly once")

    if diagnostics or drc_diagnostics or land_diagnostics:
        messages = []
        if diagnostics:
            messages.append(
                f"{context.pcb} no longer matches {context.sch}; update {context.pcb} "
                "from its schematic in Pcbnew (Update PCB from Schematic), "
                "re-route the affected nets and re-run DRC before shipping "
                "these gerbers:\n  " +
                "\n  ".join(diagnostics))
        if land_diagnostics:
            messages.append("Land edits: inspect footprint pads against the shipped-land "
                            "baseline before shipping these gerbers:\n  " +
                            "\n  ".join(land_diagnostics))
        if drc_diagnostics:
            messages.append("DRC warnings: resolve in Pcbnew before shipping "
                            "these gerbers:\n  " + "\n  ".join(drc_diagnostics))
        raise SchematicParityError(
            "\n".join(messages))
    return len(entries)



def run_parity(report_path, refill=False, context=None):
    """Generate and require a board that matches the committed schematic."""
    context = context or default_context()
    if os.path.exists(report_path):
        os.remove(report_path)
    # KiCad reports parity items at warning severity, so they are invisible to
    # the error-severity DRC gate and need their own run.
    result = run([kicad_cli(), "pcb", "drc", "--schematic-parity", "--format", "json",
         "--severity-error", "--severity-warning",
         *(["--refill-zones"] if refill else []), "-o", report_path, context.pcb],
        check=False)
    count = require_schematic_parity(report_path, context=context)
    if result.returncode:
        raise SchematicParityError(
            f"kicad-cli parity check exited with status {result.returncode}")
    return count



class NetlistSpecError(ValueError):
    pass


def validate_netlist_spec(net_path):
    """Hold an exported netlist to check.py's named-net table; return its size.

    Mismatches are printed by the table's own reporter before this raises.
    """
    try:
        with open(net_path, encoding="utf-8") as fh:
            root = sexp.parse_one(fh.read())
        revision = netlist_spec.netlist_revision(root)
        nets = netlist_spec.netlist_nets(root)
    except ValueError as exc:
        raise NetlistSpecError(str(exc)) from exc
    if not netlist_spec.check(nets, revision):
        raise NetlistSpecError(
            "netlist does not match the electrical specification (see the "
            "FAIL lines above)")
    return len(netlist_spec.expected_nets(revision))


def parse_components(net_path):
    """ref -> {value, footprint, dnp} from a kicadsexpr netlist."""
    with open(net_path, encoding="utf-8") as fh:
        root = sexp.parse_one(fh.read())
    comps = {}
    for block in F(root, "components"):
        for comp in F(block, "comp"):
            ref = sexp.val(comp, "ref")
            if not ref:
                continue
            props = {}
            for p in F(comp, "property"):
                name = sexp.val(p, "name")
                if name:
                    value = sexp.val(p, "value")
                    props[name[0]] = value[0] if value else ""
            val = sexp.val(comp, "value")
            fp = sexp.val(comp, "footprint")
            comps[ref[0]] = {
                "value": val[0] if val else "",
                "footprint": fp[0] if fp else "",
                "dnp": "dnp" in props or "DNP" in props,
            }
    return comps


def is_assembled(c):
    return not c["dnp"] and not is_hand_assembled(c["footprint"], c["value"])


class AssemblyMetadataError(ValueError):
    def __init__(self, diagnostics):
        self.diagnostics = tuple(diagnostics)
        message = "assembly metadata validation failed:\n  " + "\n  ".join(
            self.diagnostics)
        super().__init__(message)


def board_assembly_exclusions(board):
    """Refs the board itself keeps off the assembly BOM and centroid."""
    excluded = set()
    for footprint in F(board, "footprint"):
        flags = {str(flag) for attr in F(footprint, "attr") for flag in attr[1:]}
        if flags & BOARD_EXCLUSION_FLAGS:
            excluded.add(footprint_reference(footprint))
    return excluded


def validate_assembly_exclusions(comps, assembled, board):
    """Hold the assembly set to the board's own exclusion attributes.

    Board-only refs - the mounting holes, which have no symbol - are not in the
    netlist and so not in `comps`.
    """
    excluded = board_assembly_exclusions(board)
    assembled = set(assembled)
    diagnostics = []
    if clash := sorted(assembled & excluded):
        diagnostics.append(
            "assembled parts the board excludes from the BOM or centroid: "
            + ", ".join(clash))
    if unmarked := sorted(set(comps) - assembled - excluded):
        diagnostics.append(
            "parts held back from assembly that the board does not exclude: "
            + ", ".join(unmarked))
    if diagnostics:
        raise AssemblyMetadataError(diagnostics)
    return len(excluded)


def validate_assembled_refs(assembled, revision):
    actual = set(assembled)
    connected_refs = {
        node.split(".", 1)[0]
        for nodes in netlist_spec.expected_nets(revision).values()
        for node in nodes
    }
    expected = set(LCSC_BY_REF) & connected_refs
    diagnostics = []
    if missing := sorted(expected - actual):
        diagnostics.append(
            "assigned parts missing from assembly: " + ", ".join(missing))
    if unexpected := sorted(actual - expected):
        diagnostics.append(
            "assembled parts without assignments: " + ", ".join(unexpected))
    if diagnostics:
        raise AssemblyMetadataError(diagnostics)


def cpl_rotation(rotation, lcsc):
    """Convert a KiCad angle to the catalog part's JLCPCB orientation."""
    return (rotation + PART_BY_LCSC[lcsc].get("rotation_offset", 0)) % 360


class PartCatalogError(ValueError):
    pass


def passive_value(value):
    """Return ohms or farads from the first token of a value or catalog description."""
    token = value.split()[0] if isinstance(value, str) and value.strip() else ""
    match = re.fullmatch(r"(\d+(?:\.\d+)?)([RkMpun]?)(\d*)(?:ohm|F)?", token)
    if not match:
        raise PartCatalogError(f"invalid passive value {value!r}")
    whole, prefix, fraction = match.groups()
    if fraction and "." in whole:
        raise PartCatalogError(f"invalid passive value {value!r}")
    number = whole + "." + fraction if fraction else whole
    exponent = {"": 0, "R": 0, "k": 3, "M": 6, "p": -12, "n": -9, "u": -6}[prefix]
    return Decimal(f"{number}e{exponent}")


def validate_part_catalog(assembly_metadata, comps=None):
    """Check every assignment against the catalog, and the catalog for orphans.

    An entry no reference names is drift the assignment side cannot report.
    """
    diagnostics = []
    required = ("manufacturer", "mpn", "description")
    for ref, metadata in assembly_metadata.items():
        lcsc = metadata["lcsc"]
        part = PART_BY_LCSC.get(lcsc)
        if part is None:
            diagnostics.append(f"{ref}: LCSC {lcsc} has no catalog entry")
            continue
        for field in required:
            if not str(part.get(field, "")).strip():
                diagnostics.append(
                    f"{ref}: LCSC {lcsc} catalog {field} is blank")
        if comps is None:
            continue
        description = part.get("description")
        if ref.startswith(("R", "C")):
            value = comps[ref]["value"]
            try:
                if passive_value(value) != passive_value(description):
                    diagnostics.append(f"{ref}: {value!r} does not match LCSC {lcsc} {description!r}")
            except PartCatalogError as exc:
                diagnostics.append(f"{ref}: LCSC {lcsc}: {exc}")
        size = re.search(r"\b(0603|0805|1206)\b", description or "")
        if size:
            footprint = comps[ref].get("footprint") or ""
            label = footprint.rsplit(":", 1)[-1]
            if not re.search(rf"_{size[0]}(?:_|$)", label):
                diagnostics.append(
                    f"{ref}: footprint {footprint!r} does not match LCSC {lcsc} size {size[0]}")
    assigned_parts = set(LCSC_BY_REF.values()) | set(REV12_LCSC_BY_REF.values())
    for lcsc in sorted(set(PART_BY_LCSC) - assigned_parts):
        diagnostics.append(
            f"LCSC {lcsc}: catalog entry no reference is assigned")
    if diagnostics:
        raise PartCatalogError(
            "supplier catalog validation failed:\n  " +
            "\n  ".join(diagnostics))


def validate_assembly_metadata(posrows, assembled, *, revision=ROUTED_REVISION):
    """Return per-ref assembly metadata for a fabrication revision."""
    assignments = LCSC_BY_REF | REV12_LCSC_BY_REF if revision == "1.2" else LCSC_BY_REF
    diagnostics = []
    metadata = {}
    for ref in assembled:
        lcsc = assignments.get(ref, "")
        if not lcsc:
            diagnostics.append(f"{ref}: supplier part number (LCSC) is missing")

        pos = posrows.get(ref)
        if pos is None:
            diagnostics.append(f"{ref}: centroid row is missing")
            continue

        numeric_values = {}
        for field, label in (("PosX", "X"), ("PosY", "Y"),
                             ("Rot", "rotation")):
            raw_value = pos.get(field)
            if raw_value is None:
                diagnostics.append(f"{ref}: centroid {label} is missing")
                continue
            value_text = str(raw_value).strip()
            if not value_text:
                diagnostics.append(f"{ref}: centroid {label} is blank")
                continue
            try:
                value = float(value_text)
            except ValueError:
                diagnostics.append(
                    f"{ref}: centroid {label} is not numeric: {raw_value!r}")
                continue
            if not math.isfinite(value):
                diagnostics.append(
                    f"{ref}: centroid {label} is not finite: {raw_value!r}")
                continue
            numeric_values[field] = (value_text, value)

        raw_side = pos.get("Side")
        if raw_side is None:
            diagnostics.append(f"{ref}: centroid side is missing")
            side = ""
        else:
            side = str(raw_side).strip().lower()
            if not side:
                diagnostics.append(f"{ref}: centroid side is blank")
            elif side != ASSEMBLY_SIDE:
                diagnostics.append(
                    f"{ref}: centroid side is {raw_side!r}; expected "
                    f"{ASSEMBLY_SIDE!r}")

        if (lcsc and len(numeric_values) == 3 and side == ASSEMBLY_SIDE):
            metadata[ref] = {
                "lcsc": lcsc,
                "pos_x": numeric_values["PosX"][0],
                "pos_y": numeric_values["PosY"][0],
                "rotation": numeric_values["Rot"][1],
                "side": side,
            }

    if diagnostics:
        raise AssemblyMetadataError(diagnostics)
    return metadata


def fabrication_revision(value):
    if value != ROUTED_REVISION:
        raise argparse.ArgumentTypeError(
            f"rev {value}: routing, protection and revision-specific BOM are not validated; "
            "the exporter supports rev 1.1 only")
    return value


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--revision", choices=(ROUTED_REVISION,), type=fabrication_revision, default=ROUTED_REVISION,
                        help="rev 1.1 only; use release.py to validate and package rev 1.2")
    parser.add_argument(
        "--verify", action="store_true",
        help="re-hash the generated fab package against its digest manifest "
             "and the committed baseline; exports nothing and needs no KiCad")
    return parser.parse_args(argv)


def verify_main():
    """--verify: hold an already-generated package to the recorded digests."""
    try:
        checked = verify_package(JLC, SHIPPED_SUMS)
    except PackageVerificationError as exc:
        sys.exit(str(exc))
    print(f"fab package verified: {checked} digests match {SHIPPED_SUMS}")


def promote_package(staged, destination):
    """Replace a complete package; restore the backup if staged promotion fails."""
    backup = destination + ".previous"
    if os.path.lexists(backup):
        raise UploadPackageError(f"recover previous package before promotion: {backup}")
    previous = os.path.exists(destination)
    if previous:
        os.replace(destination, backup)
    try:
        os.replace(staged, destination)
    except OSError:
        if previous:
            os.replace(backup, destination)
        raise
    if previous:
        shutil.rmtree(backup)


@contextlib.contextmanager
def output_lock(directory):
    """Hold the exclusive fabrication lock in ``directory`` for the duration."""
    path = os.path.join(directory, LOCK_FILE)
    try:
        fd = os.open(path, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
    except FileExistsError:
        sys.exit(f"another fabrication run holds {path}; remove it only if no run is active")
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            fh.write(f"{os.getpid()}\n")
        yield
    finally:
        os.remove(path)


@dataclass(frozen=True)
class FabricationContext:
    """Project paths and parity allowances for one export operation."""

    pcb: str
    sch: str
    pro: str
    out: str
    jlc: str
    known_parity_warning_counts: Mapping[tuple[str, str], int]
    optional_parity_warning_max: Mapping[tuple[str, str], int]


def default_context():
    """Snapshot the CLI's default project and current parity allowances."""
    return FabricationContext(PCB, SCH, PRO, OUT, JLC,
                              KNOWN_PARITY_WARNING_COUNTS.copy(),
                              OPTIONAL_PARITY_WARNING_MAX.copy())


def main(revision=ROUTED_REVISION, context=None):
    context = context or default_context()
    os.makedirs(context.out, exist_ok=True)
    with output_lock(context.out):
        fabricate(revision, context=context)



def _validate_fabrication_board(revision, context=None):
    context = context or default_context()
    print(f"kicad-cli: {kicad_cli()}")
    if not os.path.exists(context.pcb):
        sys.exit(f"board not found: {context.pcb}")
    try:
        board = read_board(context.pcb)
    except BoardReadError as exc:
        sys.exit(str(exc))
    titles = F(board, "title_block")
    if len(titles) != 1 or sexp.val(titles[0], "rev") != [revision]:
        sys.exit(f"board revision does not match requested {revision}")
    print("[1/9] Plot origin + solder mask")
    try:
        validate_plot_origin(context.pcb, board=board)
    except PlotOriginError as exc:
        sys.exit(str(exc))
    print("  plot origin: absolute board coordinates for gerbers, drill, "
          "and centroid")
    try:
        validate_solder_mask(context.pcb, board=board)
    except SolderMaskError as exc:
        sys.exit(str(exc))
    print(f"  solder mask: {MIN_SOLDER_MASK_WEB_MM:g} mm minimum web; vias tented on both sides")
    print("[2/9] Via geometry")
    try:
        num_vias = validate_via_geometry(
            context.pcb, min_vias=MIN_BOARD_VIAS if revision == ROUTED_REVISION else 1, board=board)
    except ViaGeometryError as exc:
        sys.exit(str(exc))
    print(
        f"  via geometry: {num_vias} vias meet "
        f"{MIN_STANDARD_VIA_DIAMETER_MM:g}/"
        f"{MIN_STANDARD_VIA_DRILL_MM:g} mm diameter/drill minimum and "
        f"{MIN_VIA_TO_VIA_COPPER_SPACING_MM:g} mm minimum via-to-via "
        "copper spacing")
    print("[3/9] Zone geometry")
    try:
        num_zones = validate_zone_geometry(context.pcb, board=board)
    except ZoneGeometryError as exc:
        sys.exit(str(exc))
    print(
        f"  zone geometry: {num_zones} copper pours relieve their pads and "
        f"meet the {MIN_ZONE_GAP_MM:g} mm gap and "
        f"{MIN_THERMAL_SPOKE_MM:g} mm spoke / {MIN_ZONE_WIDTH_MM:g} mm fill minimums")
    return board



def _validate_fabrication_reports(refill_zones, context=None):
    context = context or default_context()
    print("[4/9] DRC + ERC reports and schematic parity")
    try:
        num_floors = validate_project_rules(context.pro)
    except ProjectRulesError as exc:
        sys.exit(str(exc))
    print(f"  project rules: {num_floors} DRC floors meet the fabrication "
          "minimums")
    rpt = os.path.join(context.out, "phantasm-drc.json")
    try:
        num_violations, num_unconnected = run_drc(rpt, refill=refill_zones, context=context)
    except DesignRuleError as exc:
        sys.exit(str(exc))
    print(f"  DRC: {num_violations} error-severity violations, "
          f"{num_unconnected} unconnected items -> {rpt}")
    erc_rpt = os.path.join(context.out, "phantasm-erc.json")
    try:
        num_erc = run_erc(erc_rpt, context=context)
    except ElectricalRuleError as exc:
        sys.exit(str(exc))
    print(f"  ERC: {num_erc} error-severity violations -> {erc_rpt}")
    parity_rpt = os.path.join(context.out, "phantasm-parity.json")
    try:
        num_parity = run_parity(parity_rpt, refill=refill_zones, context=context)
    except SchematicParityError as exc:
        sys.exit(str(exc))
    print(f"  parity: board matches schematic, {num_parity} known "
          f"differences -> {parity_rpt}")



def validate_rev12_buffer(comps):
    """Require the powered-off isolation part and its matching land."""
    buffer = comps.get("U1", {})
    if (buffer.get("value"), buffer.get("footprint")) != (REV12_BUFFER, REV12_BUFFER_FOOTPRINT):
        raise AssemblyMetadataError([
            f"rev 1.2 U1 requires {REV12_BUFFER} on {REV12_BUFFER_FOOTPRINT}"
        ])


def _prepare_fabrication_assembly(board, revision, context=None):
    context = context or default_context()
    print("[5/9] Netlist + centroid")
    net = os.path.join(context.out, "_fab.net")
    run_export("netlist", [kicad_cli(), "sch", "export", "netlist", "--format",
                           "kicadsexpr", "-o", net, context.sch])
    try:
        num_spec_nets = validate_netlist_spec(net)
    except NetlistSpecError as exc:
        sys.exit(str(exc))
    print(f"  netlist: {num_spec_nets} specified nets match member-for-member")
    pos = os.path.join(context.out, "_fab_pos.csv")
    # No --use-drill-file-origin: the CPL stays in the same absolute frame as
    # the gerbers and the drill file.
    run_export("centroid", [kicad_cli(), "pcb", "export", "pos", "--format", "csv",
                            "--units", "mm", "-o", pos, context.pcb])
    comps = parse_components(net)
    posrows = {}
    with open(pos, newline='', encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            posrows[r["Ref"]] = r
    assembled = sorted(r for r, c in comps.items() if is_assembled(c))
    # Gate before the jlc/ package is touched: a failure here must leave the
    # previous good package intact.
    try:
        validate_assembly_exclusions(comps, assembled, board)
        with open(net, encoding="utf-8") as fh:
            schematic_revision = netlist_spec.netlist_revision(sexp.parse_one(fh.read()))
        if schematic_revision != revision:
            raise AssemblyMetadataError(["schematic revision does not match requested revision"])
        validate_assembled_refs(assembled, revision)
        if revision == "1.2":
            validate_rev12_buffer(comps)
        assembly_metadata = validate_assembly_metadata(posrows, assembled, revision=revision)
    except AssemblyMetadataError as exc:
        sys.exit(str(exc))
    try:
        validate_part_catalog(assembly_metadata, comps)
    except PartCatalogError as exc:
        sys.exit(str(exc))
    return comps, assembled, assembly_metadata



def _write_assembly_files(staged, comps, assembled, assembly_metadata):
    print("[8/9] BOM + CPL")
    groups = {}
    for r in assembled:
        lcsc = assembly_metadata[r]["lcsc"]
        key = (comps[r]["value"], comps[r]["footprint"].split(":")[-1], lcsc)
        groups.setdefault(key, []).append(r)
    with open(os.path.join(staged, "phantasm-BOM.csv"), "w", newline='',
              encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["Comment", "Designator", "Footprint", "LCSC Part #",
                    "Manufacturer", "Manufacturer Part Number", "Description"])
        for (v, f, lcsc), refs in sorted(groups.items()):
            part = PART_BY_LCSC[lcsc]
            w.writerow([
                v,
                ",".join(sorted(refs)),
                f,
                lcsc,
                part["manufacturer"],
                part["mpn"],
                part["description"],
            ])
    with open(os.path.join(staged, "phantasm-CPL.csv"), "w", newline='',
              encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["Designator", "Mid X", "Mid Y", "Layer", "Rotation"])
        for r in assembled:
            p = assembly_metadata[r]
            rot = f"{cpl_rotation(p['rotation'], p['lcsc']):.6f}"
            w.writerow([r, p["pos_x"], p["pos_y"], p["side"], rot])
    return groups


def _export_fabrication_plots(staged, board, refill_zones, context=None):
    context = context or default_context()
    print("[6/9] Gerbers")
    run_export("gerber", [kicad_cli(), "pcb", "export", "gerbers",
                          *(["--check-zones"] if refill_zones else []), "--layers", GERBER_LAYERS,
                          "-o", staged + os.sep, context.pcb])
    print("[7/9] Drill")
    # Absolute origin, matching the gerbers and the centroid.
    run_export("drill", [kicad_cli(), "pcb", "export", "drill", "--format",
                         "excellon", "--drill-origin", "absolute",
                         "--excellon-units", "mm", "--excellon-separate-th",
                         "-o", staged + os.sep, context.pcb])

    try:
        zip_members(os.listdir(staged), board_zip_members(board))
    except UploadPackageError as exc:
        sys.exit(str(exc))

    # Every staged artifact must carry a creation stamp.
    try:
        stamped = normalize_fab_timestamps(staged)
    except TimestampNormalizationError as exc:
        sys.exit(str(exc))
    try:
        holes = validate_fab_content(staged, board)
    except FabContentError as exc:
        sys.exit(str(exc))

    return stamped, holes



def _promote_fabrication_package(staged, board, context=None):
    context = context or default_context()
    print("[9/9] JLC upload zip")
    zpath = os.path.join(staged, ARCHIVE)
    try:
        members = zip_members(os.listdir(staged), board_zip_members(board))
    except UploadPackageError as exc:
        sys.exit(str(exc))
    write_upload_zip(staged, members, zpath)

    manifest_path = os.path.join(staged, SUMS_FILE)
    with open(manifest_path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(package_manifest(staged, members, os.path.basename(zpath)))

    try:
        promote_package(staged, context.jlc)
    except UploadPackageError as exc:
        sys.exit(str(exc))



def fabricate(revision=ROUTED_REVISION, *, validate_only=False, refill_zones=True, context=None):
    context = context or default_context()
    board = _validate_fabrication_board(revision, context=context)
    _validate_fabrication_reports(refill_zones, context=context)

    comps, assembled, assembly_metadata = _prepare_fabrication_assembly(board, revision, context=context)

    if validate_only:
        return

    if os.path.lexists(context.jlc + ".previous"):
        sys.exit(f"recover previous package before promotion: {context.jlc}.previous")

    # TemporaryDirectory only removes its own: an aborted run strands its
    # staging directory under context.out, where nothing else clears it.
    for name in os.listdir(context.out):
        stranded = os.path.join(context.out, name)
        if name.startswith(STAGE_PREFIX) and os.path.isdir(stranded) \
                and not os.path.islink(stranded):
            shutil.rmtree(stranded)
    with tempfile.TemporaryDirectory(prefix=STAGE_PREFIX, dir=context.out) as staged:
        stamped, holes = _export_fabrication_plots(staged, board, refill_zones, context=context)
        groups = _write_assembly_files(staged, comps, assembled, assembly_metadata)

        _promote_fabrication_package(staged, board, context=context)
    zpath = os.path.join(context.jlc, ARCHIVE)
    manifest_path = os.path.join(context.jlc, SUMS_FILE)
    print(f"  creation stamps: {len(stamped)} artifact(s) normalized to {FAB_TIMESTAMP}")
    print(f"  export content: every plotted layer draws; {holes['plated']} "
          f"plated and {holes['unplated']} unplated holes match the board")

    print(f"\nDone. {len(assembled)} assembled SMD parts; "
          f"{len(groups)} BOM lines.")
    print(f"  fab package: {zpath}")
    print(f"  package sha256: {sha256_file(zpath)}")
    print(f"  digest manifest: {manifest_path}")
    if refill_zones:
        print(f"  copy this manifest to {SHIPPED_SUMS} only if this exact package "
              "is submitted for an order; a fresh export does not establish "
              "previously ordered bytes")



if __name__ == "__main__":
    args = parse_args()
    if args.verify:
        verify_main()
    else:
        main(args.revision)
