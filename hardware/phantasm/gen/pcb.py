"""Generate a placed draft or Quilter board from the schematic + its netlist.

Embeds footprints from KiCad stock libraries, terminal blocks in gen/footprints,
or the generated Teensy footprint. Assigns pad nets by name
from the exported netlist and declares the nets. Draft mode skyline-packs
footprints into a PCB_W-wide outline (R-MECH-6). --unplaced locks fixed
parts on the QUILTER_LENGTH outline; rev 1.3 fixes the complete front placement,
while rev 1.2 stages its remaining parts below the outline for the autoplacer.
Emits a 4-layer SIG/GND/GND/SIG board: the physical stackup and the inner GND
planes are encoded in the file, so an autoplacer/fab reads them on upload.
Draft placement is a rough starting arrangement; route/refine it in Pcbnew.
"""
import argparse
import os
import shutil
import sys
import pcb_model
import pcb_layouts
import board as schematic_generator
import builder
import check
import sexp
from kicad_common import (atomic_write_text, reset_uid_sequence, fmt, export_netlist,
                          kicad_cli, require_writable)
from pcb_emit import board_text
from pcb_footprints import (embed_components, embedded_footprint, fp_bbox, reference_bbox,
                            reserve_terminal_wire_access, teensy_footprint,
                            terminal_library_dir, trim_terminal_silkscreen)
from pcb_layouts import generation_context, terminal_edge_distances
from pcb_model import (COURTYARD_LAYERS, DRAFT_FILE, PCB_W, PCB_W_MAX, QUILTER_LENGTH,
                       TEENSY_LIBRARY_REASON, UNPLACED_FILE, UNPLACED_REASON,
                       Boxes, Netlist, Placement, build_paths)
from pcb_pack import keepout_clashes, outline_overflows, pack, unplaced_layout


def place_components(ctx, netlist):
    """Pack or stage the netlist and measure its copper and courtyard bounds."""
    comps, layout, unplaced = netlist.components, ctx.layout, ctx.unplaced
    bxs = {}
    pad_bxs = {}
    crt_bxs = {}
    for ref, (_, fp, _, _) in comps.items():
        node = embedded_footprint(ref, fp, ctx)
        bxs[ref] = reference_bbox(node, ref)
        pad_bxs[ref] = fp_bbox(node, pads_only=True)
        crt_bxs[ref] = fp_bbox(node, graphic_layers=COURTYARD_LAYERS)
    if unplaced:
        length = QUILTER_LENGTH
        fixed = pcb_layouts.fixed_placements(comps, ctx)
        edge_map = layout.edge_placements
        missing_edges = sorted(ref for ref, placement in edge_map.items()
                               if fixed.get(ref) != placement or ref not in comps or
                               comps[ref][1] != layout.terminal_by_ref[ref])
        if missing_edges:
            sys.exit("ERROR connectors require verified edge placements: "
                     + ", ".join(missing_edges))
        if ctx.front_fixed_layout:
            unmapped = sorted(set(bxs) - set(fixed))
            if unmapped:
                sys.exit(f"ERROR revision {ctx.revision} fixed layout has no placement for: "
                         + ", ".join(unmapped))
            placements = {ref: fixed[ref] for ref in bxs}
        else:
            staged = unplaced_layout(bxs, length, PCB_W)
            placements = {r: fixed.get(r, staged[r]) for r in bxs}
        # the staged grid sits below the outline by design; only locked parts are on it
        bounded = list(fixed)
        outfile = UNPLACED_FILE
        status = 'UNROUTED' if ctx.front_fixed_layout else 'UNPLACED'
        note = (f'PHANTASM segment board {status}  -  {fmt(length)}x{fmt(PCB_W)}mm outline '
                f'(width <={fmt(PCB_W_MAX)}mm); mechanical and signal-integrity '
                'placements locked')
    else:
        placements, length = pack(bxs, PCB_W)
        bounded = list(bxs)
        outfile = DRAFT_FILE
        note = (f'PHANTASM segment board  -  {fmt(length)}x{fmt(PCB_W)}mm '
                f'(width <={fmt(PCB_W_MAX)}mm, R-MECH-6); '
                'skyline-packed draft, route in Pcbnew')
    return (Placement(placements, length, bounded, outfile, note, fixed if unplaced else {}),
            Boxes(pad_bxs, crt_bxs))


def validate_placements(placement, boxes):
    """Reject copper outside the outline and courtyards inside reservations."""
    placements, length, bounded = placement.positions, placement.length, placement.bounded
    pad_bxs, crt_bxs = boxes.pads, boxes.courtyards
    outside = outline_overflows(placements, pad_bxs, length, bounded)
    if outside:
        sys.exit(f"ERROR placements outside the {fmt(length)}x{fmt(PCB_W)}mm outline: "
                 + ", ".join(outside))

    clashes = keepout_clashes(placements, crt_bxs, length)
    if clashes:
        sys.exit("ERROR footprints inside a mounting-hole reservation: "
                 + ", ".join(clashes))


def prepare_teensy_library(ctx, force_teensy_library):
    """Prepare the module library and enforce its overwrite policy."""
    out = ctx.out_dir
    pretty = os.path.join(out, "phantasm.pretty")
    mod = teensy_footprint(ctx)
    mod[1] = "Teensy4.0"
    mod.insert(2, [sexp.Sym("version"), sexp.Sym(sexp.FOOTPRINT_FORMAT)])
    mod.insert(3, [sexp.Sym("generator"), "phantasm-gen"])
    mod.insert(4, [sexp.Sym("generator_version"), sexp.GENERATOR_VERSION])
    mod_path = os.path.join(pretty, "Teensy4.0.kicad_mod")
    mod_text = sexp.dumps(mod) + "\n"
    if os.path.exists(mod_path):
        with open(mod_path, encoding="utf-8") as f:
            existing_mod_text = f.read()
    else:
        existing_mod_text = None
    if existing_mod_text != mod_text:
        require_writable(mod_path, force_teensy_library, TEENSY_LIBRARY_REASON,
                         flag="--force-teensy-library")
    return pretty, mod_path, mod_text, existing_mod_text


def write_footprint_library(ctx, pretty, mod_path, mod_text, existing_mod_text):
    """Write the generated project's local footprint libraries."""
    out, layout = ctx.out_dir, ctx.layout
    os.makedirs(pretty, exist_ok=True)
    if existing_mod_text != mod_text:
        atomic_write_text(mod_path, mod_text)
    edge_distances = terminal_edge_distances(layout)
    for libid in layout.terminal_libids:
        name = libid.split(":", 1)[1] + ".kicad_mod"
        source = os.path.join(terminal_library_dir(libid), name)
        destination = os.path.join(pretty, name)
        if not ctx.unplaced:
            if not os.path.exists(destination):
                shutil.copyfile(source, destination)
            continue
        with open(source, encoding="utf-8") as f:
            terminal = sexp.parse_one(f.read())
        reserve_terminal_wire_access(terminal)
        trim_terminal_silkscreen(terminal, edge_distances[libid])
        atomic_write_text(destination, sexp.dumps(terminal) + "\n")
    model_source = os.path.join(pcb_model.HERE, "footprints", "Teensy4.0.wrl")
    model_target = os.path.join(pretty, "Teensy4.0.wrl")
    shutil.copyfile(model_source, model_target)
    fplt = os.path.join(out, "fp-lib-table")
    if not os.path.exists(fplt):
        atomic_write_text(fplt, '(fp_lib_table\n\t(version 7)\n'
                '\t(lib (name "phantasm")(type "KiCad")(uri "${KIPRJMOD}/phantasm.pretty")'
                '(options "")(descr "PHANTASM custom footprints"))\n)\n')


def main(unplaced=False, force=False, force_teensy_library=False,
         revision=builder.REVISION, output_dir=None):
    """Generate the selected revision's draft or fixed-placement project."""
    out, sch = schematic_generator.revision_paths(revision, output_dir)
    ctx = generation_context(revision, unplaced, out)
    selected = ctx.revision
    if ctx.front_fixed_layout and not unplaced:
        sys.exit("ERROR revision 1.3 has a fixed placement and requires --unplaced")
    out = ctx.out_dir
    reset_uid_sequence()
    if unplaced:
        require_writable(os.path.join(out, UNPLACED_FILE), force, UNPLACED_REASON)
    else:
        require_writable(os.path.join(out, DRAFT_FILE), force)
    nlroot = export_netlist(kicad_cli(), sch)
    revision = check.netlist_revision(nlroot)
    if revision != selected:
        sys.exit(f"ERROR schematic revision {revision} does not match generator "
                 f"revision {selected}; regenerate the schematic first")
    if not check.check(check.netlist_nets(nlroot), revision):
        sys.exit("ERROR schematic does not match the electrical specification")
    pad_net, netid = pcb_model.build_nets(nlroot)
    paths = build_paths(nlroot)                   # ref -> schematic-symbol path
    comps = {r: (r, fp, v, dnp) for r, fp, v, dnp in pcb_model.schematic_components(sch)}
    netlist = Netlist(comps, pad_net, netid, paths)
    placement, boxes = place_components(ctx, netlist)
    validate_placements(placement, boxes)
    foot_nodes = embed_components(ctx, netlist, placement)
    text = board_text(ctx, netlist, placement, foot_nodes)
    pretty, mod_path, mod_text, existing_mod_text = prepare_teensy_library(
        ctx, force_teensy_library)
    outpath = os.path.join(out, placement.outfile)
    project_path = os.path.splitext(outpath)[0] + ".kicad_pro"
    with open(sch, encoding="utf-8") as f:
        root_uuid = sexp.val(sexp.parse_one(f.read()), "uuid", [""])[0]
    project_data = schematic_generator.project_text(project_path, root_uuid, unplaced=unplaced)

    os.makedirs(os.path.dirname(outpath), exist_ok=True)
    atomic_write_text(outpath, text)
    atomic_write_text(project_path, project_data)
    write_footprint_library(ctx, pretty, mod_path, mod_text, existing_mod_text)
    print(f"wrote {placement.outfile}  footprints:{len(foot_nodes)} nets:{len(netid)} length:{fmt(placement.length)}mm")


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--revision", choices=schematic_generator.GENERATION_REVISIONS, default=builder.REVISION)
    parser.add_argument("--unplaced", action="store_true",
                        help="write the revisioned unplaced project for "
                             "the autoplacer instead")
    parser.add_argument("--force", action="store_true",
                        help=f"overwrite {DRAFT_FILE} / "
                             f"{UNPLACED_FILE}")
    parser.add_argument("--force-teensy-library", action="store_true",
                        help="overwrite phantasm.pretty/Teensy4.0.kicad_mod "
                             "when the generated footprint differs; this revision's "
                             "committed phantasm.kicad_pcb resolves its pads against it")
    return parser.parse_args(argv)


if __name__ == "__main__":
    ARGS = parse_args()
    try:
        main(unplaced=ARGS.unplaced, force=ARGS.force,
             force_teensy_library=ARGS.force_teensy_library, revision=ARGS.revision)
    except (RuntimeError, ValueError) as error:
        sys.exit(f"ERROR {error}")
