"""Validate candidates and publish source-bound fabrication releases."""

import argparse
from dataclasses import replace
from datetime import datetime
from decimal import Decimal
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import board_metadata
import connectivity
from constraints import GROUND_NET, GROUND_PLANE_LAYERS
import fab
from fab_gates import finite_mm
from pcb_layouts import REVISION_LAYOUTS
import pcb_model
import pcb_pack
import revision_policy
import sexp
from kicad_common import F, footprint_pose, is_copper_pour, net_name_resolver, rotate_point

PROJECT = "phantasm"
EXCLUDED_DIRS = {".history", "out", ".git", "releases", "routed", "candidates"}
SOURCE_SUFFIXES = {".kicad_pcb", ".kicad_pro", ".kicad_sch", ".kicad_sym",
                   ".kicad_mod", ".kicad_dru", ".kicad_wks", ".wrl", ".step", ".stp"}
TABLES = {"fp-lib-table", "sym-lib-table"}
PHANTASM_ROOT = Path(revision_policy.PHANTASM_ROOT)

GENERATOR_STACKUP = sexp.parse_one("(stackup " + " ".join(pcb_model.STACKUP) + ")")
GENERATOR_COPPER_STACKUP = board_metadata.copper_stackup(GENERATOR_STACKUP)
GENERATOR_DIELECTRICS = board_metadata.dielectric_stackup(GENERATOR_STACKUP)
GENERATOR_COPPER_FINISH = str(sexp.val(GENERATOR_STACKUP, "copper_finish")[0])


def sources(project):
    required = {f"{PROJECT}{suffix}" for suffix in
                (".kicad_pcb", ".kicad_pro", ".kicad_sch")}
    entries = (path for path in project.rglob("*")
               if not EXCLUDED_DIRS.intersection(path.relative_to(project).parts))
    paths = []
    for path in entries:
        if path.name.startswith("_autosave-") and not path.is_dir():
            continue
        if path.is_symlink():
            raise ValueError("project sources must not be symbolic links")
        if path.is_file() and (path.suffix in SOURCE_SUFFIXES or path.name in TABLES):
            paths.append(path)
    paths.sort()
    if not required <= {path.name for path in paths if path.parent == project}:
        raise ValueError("project requires matching phantasm PCB, schematic and project files")
    return {path.relative_to(project).as_posix(): fab.sha256_file(path) for path in paths}


def load_object(path, what):
    value = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(value, dict):
        raise ValueError(f"{what} must be a JSON object")
    return value


def check_candidate(project):
    status = load_object(project / "candidate.json", "candidate status")
    provenance = status.get("provenance")
    if (status.get("revision") != project.parent.name or status.get("status") != "unvalidated"
            or status.get("ordered") is not False or status.get("producer") != "Quilter"
            or not isinstance(provenance, str) or not provenance.strip()):
        raise ValueError("candidate must declare revision, unvalidated status, Quilter provenance and ordered=false")
    if status.get("source_sha256") != sources(project):
        raise ValueError("candidate source hashes changed; update provenance and source_sha256")
    return status


def fabrication_context(project, output, revision):
    """Build independent paths and parity warning counts for a release workspace."""
    context = fab.default_context()
    return replace(context, out=str(output), jlc=str(output / "jlc"),
                   pcb=str(project / f"{PROJECT}.kicad_pcb"),
                   sch=str(project / f"{PROJECT}.kicad_sch"),
                   pro=str(project / f"{PROJECT}.kicad_pro"),
                   known_parity_warning_counts=(pcb_model.GENERATED_LAND_DEVIATIONS.copy()
                       if revision == "1.2" else context.known_parity_warning_counts))


def fabrication_options(project, revision, board=None):
    if board is None:
        board = fab.read_board(project / f"{PROJECT}.kicad_pcb")
    metadata = board_metadata.from_root(board)
    if revision == "1.2":
        if metadata.copper_finish != GENERATOR_COPPER_FINISH:
            raise ValueError(f"copper finish is {metadata.copper_finish!r}; rev 1.2 requires {GENERATOR_COPPER_FINISH}")
        if (metadata.thickness_mm != Decimal(str(pcb_model.BOARD_THICKNESS_MM)) or
                metadata.copper_stackup != GENERATOR_COPPER_STACKUP):
            raise ValueError("rev 1.2 requires the 1.6 mm four-layer generator copper stackup")
    stackup = F(F(board, "setup")[0], "stackup")[0]
    dielectrics = board_metadata.dielectric_stackup(stackup)
    if revision == "1.2":
        if dielectrics != GENERATOR_DIELECTRICS:
            raise ValueError("rev 1.2 requires the generator FR4 dielectric stackup")
    return {"copper_finish": metadata.copper_finish,
            "dielectric_stackup_mm": dielectrics,
            "thickness_mm": str(metadata.thickness_mm),
            "copper_stackup_mm": [[name, str(value)] for name, value in metadata.copper_stackup],
            "assembly_side": fab.ASSEMBLY_SIDE}


def validate_fixed_placements(board):
    layout = REVISION_LAYOUTS["1.2"]
    expected = layout.fixed | layout.edge_placements
    holes = pcb_pack.mounting_holes(pcb_model.QUILTER_LENGTH)
    expected.update({ref: (x, y, None) for ref, (x, y) in holes.items()})
    footprints = {ref: [] for ref in expected}
    for footprint in F(board, "footprint"):
        ref = connectivity.footprint_reference(footprint)
        if ref in expected:
            footprints[ref].append(footprint)

    failures = []
    outline = board_metadata.outline_limits(board)
    expected_ends = (pcb_model.QUILTER_LENGTH, pcb_model.PCB_W)
    tolerance = Decimal("0.01")
    for axis, (lo, hi), expected_end in zip("xy", outline, expected_ends, strict=True):
        if abs(lo) > tolerance or abs(hi - Decimal(str(expected_end))) > tolerance:
            failures.append(f"Edge.Cuts bounds on {axis} are [{lo:g}, {hi:g}] mm; "
                            f"expected [0, {expected_end:g}] mm")

    for ref, (want_x, want_y, want_angle) in expected.items():
        if len(footprints[ref]) != 1:
            failures.append(f"{ref}: expected one footprint, found {len(footprints[ref])}")
            continue
        footprint = footprints[ref][0]
        if ref in layout.terminal_by_ref and footprint[1] != layout.terminal_by_ref[ref]:
            failures.append(f"{ref}: expected terminal {layout.terminal_by_ref[ref]}, found {footprint[1]}")
        at = F(footprint, "at")
        if len(at) != 1 or len(at[0]) not in (3, 4):
            failures.append(f"{ref}: expected one placement with x, y, and optional rotation")
            continue
        try:
            x, y = map(finite_mm, at[0][1:3])
            angle = finite_mm(at[0][3]) if len(at[0]) == 4 else 0
        except (ValueError, TypeError):
            failures.append(f"{ref}: invalid position or rotation")
            continue
        if ref in holes:
            pads = [pad for pad in F(footprint, "pad") if pad[2] == "np_thru_hole"]
            if len(pads) != 1 or pads[0][3] != "circle":
                failures.append(f"{ref}: expected one circular NPTH pad")
                continue
            try:
                offset = sexp.val(pads[0], "at", [])
                dx, dy = rotate_point(tuple(map(finite_mm, offset[:2])), angle)
            except (ValueError, TypeError):
                failures.append(f"{ref}: invalid mounting pad offset")
                continue
            x += dx
            y += dy
            want_angle = angle
        distance = math.hypot(x - want_x, y - want_y)
        rotation_error = abs(math.remainder(angle - want_angle, 360))
        if distance > 0.01 or rotation_error > 0.1:
            failures.append(f"{ref} at ({x:g}, {y:g}, {angle:g}°); "
                            f"expected ({want_x:g}, {want_y:g}, {want_angle:g}°)")
    if failures:
        raise ValueError("; ".join(failures))


def validate_local_routes(board):
    """Check rev 1.2 bypass and receive-filter tracks and ground via positions."""
    layout = REVISION_LAYOUTS["1.2"]
    resolve = net_name_resolver(board)
    vias = [tuple(map(finite_mm, sexp.val(via, "at", [])[:2]))
            for via in F(board, "via") if resolve(via) == GROUND_NET]
    failures = []
    for (ref, pin), end in layout.ground_routes:
        if not any(math.dist(at, end) <= 0.01 + 1e-9 for at in vias):
            failures.append(f"{ref}.{pin}: missing GND via within 0.01 mm of {end}")

    stack = connectivity.copper_layers(board)
    endpoints = {key for start, end, _ in layout.local_routes for key in (start, end)}
    pads = {}
    for footprint in F(board, "footprint"):
        ref = connectivity.footprint_reference(footprint)
        for pad in F(footprint, "pad"):
            key = ref, str(pad[1])
            if key in endpoints:
                x, y, rotation = footprint_pose(footprint)
                pads[key] = resolve(pad), connectivity.pad_copper(pad, (x, y), rotation, stack)

    tracks = {net: [] for net, _ in pads.values() if net}
    for track in F(board, "segment") + F(board, "arc"):
        net = resolve(track)
        if net not in tracks or sexp.val(track, "layer") != ["F.Cu"]:
            continue
        if track[0] == "segment":
            tracks[net].append(connectivity.segment_capsule(track))
        else:
            tracks[net].extend(connectivity.arc_capsules(track))
    for start, end, _ in layout.local_routes:
        net, a = pads.get(start, (None, None))
        other_net, b = pads.get(end, (None, None))
        if net and net == other_net:
            roots = connectivity.islands([a, b, *tracks[net]])
            if roots[0] == roots[1]:
                continue
        failures.append(f"missing F.Cu track connection from {'.'.join(start)} to {'.'.join(end)}")
    if failures:
        raise ValueError("; ".join(failures))


def validate_ground_planes(board):
    """Require track-free inner layers with GND-only pour outlines covering the 1 mm inset."""
    for track in F(board, "segment") + F(board, "arc"):
        for layer in sexp.val(track, "layer", []):
            if layer in GROUND_PLANE_LAYERS:
                raise ValueError(f"{track[0]} on ground plane {layer}")

    limits = tuple((float(lo + 1), float(hi - 1)) for lo, hi in board_metadata.outline_limits(board))
    if any(lo >= hi for lo, hi in limits):
        raise ValueError("board too small for 1 mm inset")
    stack = connectivity.copper_layers(board)
    resolve = net_name_resolver(board)
    planes = set(GROUND_PLANE_LAYERS)
    missing = planes.copy()
    for zone in F(board, "zone"):
        if not is_copper_pour(zone):
            continue
        layers = planes.intersection(connectivity.zone_layers(zone, stack))
        if not layers:
            continue
        net = resolve(zone)
        if net != GROUND_NET:
            raise ValueError(f"{net or 'Unassigned'} pour on ground plane {', '.join(sorted(layers))}")
        if missing.isdisjoint(layers):
            continue
        contours = []
        for polygon in F(zone, "polygon"):
            contour = []
            for point in sexp.val(polygon, "pts", []):
                if not isinstance(point, list) or len(point) != 3 or point[0] != "xy":
                    raise ValueError("expected xy points in ground plane outline")
                contour.append((finite_mm(point[1]), finite_mm(point[2])))
            contours.append(contour)
        if connectivity.polygon_covers_rectangle(contours, limits):
            missing.difference_update(layers)
    if missing:
        raise ValueError(f"{', '.join(sorted(missing))}: no GND pour covers the 1 mm inset")


def preflight(project, revision, check_copper=True):
    """Validate board settings and return the names of the completed checks."""
    board_path = project / f"{PROJECT}.kicad_pcb"
    board = fab.read_board(board_path)
    checks = {
        "fabrication_options": lambda: fabrication_options(project, revision, board=board),
        "front_footprints": lambda: connectivity.validate_front_footprints(board),
        "mechanical_width": lambda: board_metadata.validate_mechanical_width(
            board_metadata.from_root(board)),
        "project_rules": lambda: fab.validate_project_rules(project / f"{PROJECT}.kicad_pro"),
        "zones": lambda: fab.validate_zone_geometry(board_path, board=board),
        "ground_planes": lambda: validate_ground_planes(board),
        "vias": lambda: fab.validate_via_geometry(board_path, min_vias=1, board=board),
        "solder_mask": lambda: fab.validate_solder_mask(board_path, board=board),
        "plot_origin": lambda: fab.validate_plot_origin(board_path, board=board),
    }
    if revision == "1.2":
        checks["fixed_placements"] = lambda: validate_fixed_placements(board)
        checks["local_routes"] = lambda: validate_local_routes(board)
    failures = []
    for name, check in checks.items():
        try:
            check()
        except ValueError as error:
            failures.append(f"{name}: {error}")
    if failures:
        raise ValueError("\n".join(failures))
    completed = list(checks)
    if check_copper:
        broken = connectivity.opens(board)
        if broken:
            raise ValueError(connectivity.report(broken))
        completed.append("connectivity")
    return completed


def snapshot(project, destination):
    hashes = sources(project)
    destination.mkdir()
    for name in hashes:
        target = destination / name
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(project / name, target)
    if sources(destination) != hashes or sources(project) != hashes:
        raise ValueError("sources changed while snapshotting; retry")
    return hashes


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def inventory(directory):
    return {path.relative_to(directory).as_posix(): fab.sha256_file(path)
            for path in sorted(directory.rglob("*")) if path.is_file()
            and path != directory / "release.json"}


def verify(directory):
    record = load_object(directory / "release.json", "release manifest")
    if record.get("status") != "validated" or record.get("files") != inventory(directory):
        raise ValueError("release contents do not match validated manifest")
    if record.get("source_sha256") != sources(directory / "source"):
        raise ValueError("release source hashes do not match")
    if record.get("evaluated_source_sha256") != sources(directory / "evaluated"):
        raise ValueError("evaluated source hashes do not match")
    fab.verify_package(str(directory / "output" / "jlc"), None)
    return fab.sha256_file(directory / "release.json")


def build(project, revision, destination=None):
    if destination is not None and (destination == project or project in destination.parents):
        raise ValueError("release output must be outside the source project")
    if destination is not None and destination.exists():
        raise ValueError("release destination already exists; choose a new directory")
    parent = destination.parent if destination else None
    if parent:
        parent.mkdir(parents=True, exist_ok=True)
    stage = Path(tempfile.mkdtemp(prefix="phantasm-release-", dir=parent))
    output = stage / "output"
    try:
        source = stage / "source"
        hashes = snapshot(project, source)
        preflight(source, revision, check_copper=False)
        evaluated = stage / "evaluated"
        snapshot(source, evaluated)
        cli = fab.kicad_cli()
        output.mkdir()
        subprocess.run([cli, "pcb", "drc", "--refill-zones", "--save-board",
                        "--format", "json", "-o", str(output / "refill-drc.json"),
                        str(evaluated / f"{PROJECT}.kicad_pcb")], check=True)
        evaluated_hashes = sources(evaluated)
        preflight_checks = preflight(evaluated, revision)
        fab.fabricate(revision=revision, validate_only=destination is None,
                      refill_zones=False, context=fabrication_context(evaluated, output, revision))
        if sources(evaluated) != evaluated_hashes or sources(source) != hashes or sources(project) != hashes:
            raise ValueError("sources changed during validation/export; release refused")
        if destination is None:
            shutil.rmtree(stage)
            print("Validation passed; no release created.")
            return
        version = subprocess.check_output([cli, "--version"], text=True).strip()
        write_json(stage / "release.json", {
            "status": "validated", "revision": revision, "ordered": False,
            "source_sha256": hashes, "evaluated_source_sha256": evaluated_hashes,
            "fabrication_options": fabrication_options(evaluated, revision),
            "tools": {"kicad_cli": version, "python": sys.version,
                      "generator_sha256": {path.name: fab.sha256_file(path)
                                           for path in sorted(Path(__file__).parent.glob("*.py"))}},
            "validation": [*preflight_checks, "ERC", "DRC", "parity",
                           "netlist", "assembly", "export_content"],
            "files": inventory(stage),
        })
        verify(stage)
        stage.rename(destination)
    except BaseException:
        if output.is_dir():
            print(f"Reports kept in {stage}", file=sys.stderr)
        else:
            shutil.rmtree(stage, ignore_errors=True)
        raise
    print(f"Release: {destination}\n"
          f"  fab package: {destination / 'output' / 'jlc' / fab.ARCHIVE}\n"
          f"  digest manifest: {destination / 'output' / 'jlc' / fab.SUMS_FILE}\n"
          f"Release SHA256: {verify(destination)}")


def record_order(package, expected_hash, details, output):
    if not isinstance(details, dict):
        raise ValueError("order details must be a JSON object")
    if output.resolve() == package.resolve() or package.resolve() in output.resolve().parents:
        raise ValueError("order record must be outside the release package")
    actual = verify(package)
    if actual != expected_hash:
        raise ValueError("release SHA256 differs from the reviewed package")
    release = load_object(package / "release.json", "release manifest")
    for field in ("vendor", "order_id", "ordered_at"):
        if not isinstance(details.get(field), str) or not details[field].strip():
            raise ValueError(f"order details require {field}")
    try:
        datetime.fromisoformat(details["ordered_at"])
    except ValueError as exc:
        raise ValueError("order details require ISO ordered_at") from exc
    for field in ("assembly_preview_reviewed", "mechanical_access_reviewed"):
        if details.get(field) is not True:
            raise ValueError(f"order details require {field}=true")
    if details.get("fabrication_options") != release["fabrication_options"]:
        raise ValueError("actual order options differ from the validated fabrication options")
    with output.open("x", encoding="utf-8") as stream:
        json.dump({"release_sha256": actual, "revision": release["revision"],
                   "order": details}, stream, indent=2, sort_keys=True)
        stream.write("\n")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    for name in ("validate", "release"):
        command = commands.add_parser(name)
        command.add_argument("--revision", choices=("1.1", "1.2"), required=True)
        command.add_argument("--project", type=Path, required=True)
        if name == "release":
            command.add_argument("--output", type=Path, required=True)
    command = commands.add_parser("verify")
    command.add_argument("package", type=Path)
    command = commands.add_parser("record-order")
    command.add_argument("--package", type=Path, required=True)
    command.add_argument("--release-sha256", required=True)
    command.add_argument("--details", type=Path, required=True)
    command.add_argument("--output", type=Path, required=True)
    commands.add_parser("check-candidates")
    args = parser.parse_args(argv)
    try:
        if args.command == "check-candidates":
            projects = sorted(PHANTASM_ROOT.glob("*/routed"))
            if not projects or list(PHANTASM_ROOT.glob("*/final")):
                raise ValueError("expected routed candidates with provenance; final directories are forbidden")
            for project in projects:
                check_candidate(project)
            print("Candidate status and provenance verified; fabrication readiness is not asserted.")
        elif args.command == "record-order":
            record_order(args.package.resolve(), args.release_sha256,
                         load_object(args.details, "order details"), args.output)
        elif args.command == "verify":
            print(f"Release SHA256: {verify(args.package.resolve())}")
        else:
            build(args.project.resolve(), args.revision,
                  args.output.resolve() if args.command == "release" else None)
    except (OSError, ValueError, IndexError, KeyError, subprocess.CalledProcessError) as error:
        parser.exit(1, f"{error}\n")


if __name__ == "__main__":
    main()
