"""Rank Quilter autoplace/autoroute candidates by signal integrity.

Parses each candidate's single `.kicad_pcb` (KiCad 10 s-expr) directly
-- no KiCad needed -- and scores the fast nets (the 24 MHz SPI DATA/CLK to the
strip, DATA_IN/CLK_IN from the Teensy, their DATA_SRC/CLK_SRC stubs, and the
sync nets SYNC_BUS, FRAME_SYNC, SYNC_TX and SYNC_SRC).

Usage:
    python analyze_candidates.py [DIR ...]

With no args it globs `<DEFAULT_REVISION>/candidates/*Candidate[ _-]*` using the
default revision. Extract Quilter archives into that directory. Pass explicit
folders or .kicad_pcb files for rev 1.1 boards. The tool rejects rev 1.3
because it lacks a validated differential-bus scoring model.

Candidates with unrouted critical nets are reported and skipped before scoring.
A DRC gate runs kicad-cli with an in-memory zone refill on each remaining candidate.
KICAD_CLI overrides discovery
and must name an existing kicad-cli of the pinned KiCad release; a mismatched
override is fatal. With no pinned KiCad installed the ranking still runs, ungated.

Any DRC errors or unconnected items after refill disqualify the candidate.
A candidate whose DRC did not produce a result reports as
NOT GATED and is ineligible, as is one with vias below the fabrication floor,
an invalid via position or spacing, or a footprint off F.Cu. Project-rule and
zone floors run independently of KiCad availability. Refusals report as RULES.

Scoring favors fewer fast-net vias and shorter fast nets. Placement distances
are reported unscored.
"""
import argparse
import glob
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile

import fab_gates
from revision_policy import DEFAULT_REVISION
import sexp
from kicad_common import F, circle_arc, kicad_cli, net_name_resolver, property_value, title_block_revision

HERE = os.path.dirname(os.path.abspath(__file__))
CANDIDATES = os.path.join(os.path.dirname(HERE), DEFAULT_REVISION, "candidates")

# run_drc outcomes; counts are meaningful only for DRC_OK
DRC_OK = "ok"
DRC_MISSING = "tool-missing"
DRC_FAILED = "failed"
DRC_RULES = "rules"
MIN_STANDARD_VIA_DIAMETER_MM = fab_gates.MIN_STANDARD_VIA_DIAMETER_MM
MIN_STANDARD_VIA_DRILL_MM = fab_gates.MIN_STANDARD_VIA_DRILL_MM

# Fast / critical nets for the 24 MHz SPI + sync (source-side names
# DATA_SRC/CLK_SRC/SYNC_SRC are pre-terminator stubs -- included as fast too).
SPI = ["DATA", "CLK", "DATA_IN", "CLK_IN", "DATA_SRC", "CLK_SRC"]
SYNC = ["SYNC_BUS", "FRAME_SYNC", "SYNC_TX", "SYNC_SRC"]
CRIT = SPI + SYNC
# the two pairs we care about phase/length matching on
PAIRS = [("DATA", "CLK"), ("DATA_IN", "CLK_IN")]


def field(b, name):
    value = sexp.val(b, name, [])
    return str(value[0]) if value else None


def xy(b, tag):
    value = sexp.val(b, tag, [])
    try:
        return float(value[0]), float(value[1])
    except (IndexError, TypeError, ValueError):
        return None


def dist(a, b):
    return math.hypot(a[0] - b[0], a[1] - b[1])


def arc_length(start, mid, end):
    arc = circle_arc(start, mid, end)
    if arc is None:
        return dist(start, mid) + dist(mid, end)
    _, radius, (first, _, last), direction = arc
    return radius * (((last - first) * direction) % math.tau)


def no_drc(status):
    return dict(status=status, errors=0, unconnected=0)


def resolve_kicad_cli():
    """Return a runnable kicad-cli, or None if there is no usable one.

    kicad_cli() yields either an absolute install path or the bare name
    "kicad-cli" for a PATH install, resolved here through PATH. Its no-KiCad exit
    becomes None unless KICAD_CLI is set."""
    try:
        cli = kicad_cli()
    except SystemExit:
        if os.environ.get("KICAD_CLI"):
            raise
        return None
    return cli if os.path.exists(cli) else shutil.which(cli)


def run_drc(pcb_path):
    """Run kicad-cli DRC with an in-memory zone refill.

    Counts are populated for DRC_OK. Other statuses are DRC_MISSING (no usable
    kicad-cli), DRC_FAILED (failed run or invalid report), and DRC_RULES
    (project/zone floor refusal)."""
    refused = False
    for validate, path in (
            (fab_gates.validate_project_rules, os.path.splitext(pcb_path)[0] + ".kicad_pro"),
            (fab_gates.validate_zone_geometry, pcb_path)):
        try:
            validate(path)
        except (fab_gates.ProjectRulesError, fab_gates.ZoneGeometryError) as error:
            print(f"{pcb_path}: {error}", file=sys.stderr)
            refused = True
    if refused:
        return no_drc(DRC_RULES)
    cli = resolve_kicad_cli()
    if not cli:
        return no_drc(DRC_MISSING)
    # Unique report per call + returncode check: a shared fixed path lets a
    # kicad-cli early-exit leave a stale neighbor's report to be misattributed.
    fd, rpt = tempfile.mkstemp(suffix=".json", prefix="cand_drc_")
    os.close(fd)
    try:
        r = subprocess.run([cli, "pcb", "drc", "--severity-error", "--refill-zones",
                            "--format", "json", pcb_path, "-o", rpt],
                           capture_output=True, timeout=120, check=False)
        if r.returncode != 0:
            sys.stderr.write((r.stderr or b"").decode(errors="replace"))
            return no_drc(DRC_FAILED)
        violations, unconnected_items = fab_gates.read_drc_report(rpt)
    except (subprocess.SubprocessError, OSError, fab_gates.DesignRuleError) as error:
        print(f"{pcb_path}: {error}", file=sys.stderr)
        return no_drc(DRC_FAILED)
    finally:
        try:
            os.remove(rpt)
        except OSError:
            pass
    return dict(status=DRC_OK, errors=len(violations),
                unconnected=len(unconnected_items))


def _read_candidate(path):
    try:
        with open(path, encoding="utf-8") as fh:
            root = sexp.parse_one(fh.read())
    except (OSError, ValueError) as error:
        raise ValueError(f"{path}: {error}") from error
    revision = title_block_revision(root)
    if revision is None:
        raise ValueError(f"{path}: no title_block rev")
    if revision == "1.3":
        raise ValueError(f"{path}: rev 1.3 prototype has no validated differential-bus scoring model")
    if revision not in ("1.1", "1.2"):
        raise ValueError(f"{path}: unsupported board revision: {revision}")
    return root, revision


def analyze(path):
    return _analyze_routing(path, *_read_candidate(path))


def _analyze_routing(path, root, revision):
    required = CRIT if revision == "1.2" else [n for n in CRIT if n != "SYNC_TX"]
    resolve_net = net_name_resolver(root)
    segs = F(root, "segment")
    arcs = F(root, "arc")
    vias = F(root, "via")

    netlen, netseg, netlayers = {}, {}, {}
    total_len = 0.0
    for b, is_arc in [(s, False) for s in segs] + [(a, True) for a in arcs]:
        tags = ("start", "mid", "end") if is_arc else ("start", "end")
        points = [xy(b, tag) for tag in tags]
        if any(point is None or not all(map(math.isfinite, point)) for point in points):
            raise ValueError(f"{path}: invalid track coordinates")
        dl = arc_length(*points) if is_arc else dist(*points)
        if not math.isfinite(total_len + dl):
            raise ValueError(f"{path}: nonfinite copper length")
        n = resolve_net(b)
        ly = field(b, "layer")
        netlen[n] = netlen.get(n, 0) + dl
        netseg[n] = netseg.get(n, 0) + 1
        netlayers.setdefault(n, set()).add(ly or "?")
        total_len += dl

    netvias, gnd_pts, crit_via_pts = {}, [], []
    small_vias = []
    for b in vias:
        n = resolve_net(b)
        p = xy(b, "at")
        netvias[n] = netvias.get(n, 0) + 1
        try:
            diameter = fab_gates.finite_mm(field(b, "size"))
            drill = fab_gates.finite_mm(field(b, "drill"))
        except (TypeError, ValueError):
            small_vias.append(p)
        else:
            if (diameter < MIN_STANDARD_VIA_DIAMETER_MM or
                    drill < MIN_STANDARD_VIA_DRILL_MM):
                small_vias.append(p)
        if n == "GND" and p:
            gnd_pts.append(p)
        if n in CRIT and p:
            crit_via_pts.append(p)

    via_error = None
    try:
        fab_gates.validate_via_geometry(path, min_vias=0, board=root)
    except fab_gates.ViaGeometryError as error:
        via_error = str(error)

    # Every SI figure is keyed on the critical net NAMES; a board that carries
    # none of them would score a perfect 10.
    if not any(n in netlen or n in netvias for n in CRIT):
        raise ValueError(
            f"no critical net ({', '.join(CRIT)}) resolved by name in {path}; "
            "copper is present but its nets are unnamed, so the SI ranking "
            "would be scored on zeroes")
    unrouted = [n for n in required if netlen.get(n, 0) <= 0]
    if unrouted:
        raise ValueError(
            f"unrouted critical nets in {path}: {', '.join(unrouted)}; "
            "every critical net needs positive routed copper before scoring")

    # fast-net vias with a GND stitching via within 1 mm (clean return-path hop)
    near = sum(1 for p in crit_via_pts
               if min((dist(p, g) for g in gnd_pts), default=99) < 1.0)

    # footprint positions for ergonomics
    pos = {}
    back_footprints = []
    for b in F(root, "footprint"):
        ref = property_value(b, "Reference")
        if field(b, "layer") != "F.Cu":
            back_footprints.append(ref or "(unnamed)")
        at = xy(b, "at")
        if ref and at:
            pos[ref] = at

    def d(a, b):
        return dist(pos[a], pos[b]) if a in pos and b in pos else float("nan")

    ergo = dict(
        decap_u1=d("C_DEC2", "U1"),
        term_u1=(d("R_D1", "U1") + d("R_D2", "U1")) / 2,
        rs_u1=d("R_S", "U1"),
        divider=(d("R1", "R2") + d("R2", "C_SYNC")) / 2,      # high-Z RC divider tight
    )

    return dict(
        revision=revision, nseg=len(segs) + len(arcs), nvia=len(vias), total_len=total_len,
        netlen=netlen, netseg=netseg, netlayers=netlayers, netvias=netvias,
        spi_vias=sum(netvias.get(n, 0) for n in SPI),
        sync_vias=sum(netvias.get(n, 0) for n in SYNC),
        crit_len=sum(netlen.get(n, 0) for n in CRIT),
        crit_vias=len(crit_via_pts), crit_vias_stitched=near,
        gnd_vias=len(gnd_pts), small_vias=len(small_vias), pos=pos, ergo=ergo,
        back_footprints=back_footprints, via_error=via_error,
    )


def score(r):
    """Signal-integrity score: 10 minus fast-net copper and via penalties."""
    si = 10.0
    si -= r["crit_len"] / 90.0          # total fast-net copper (reflection/EMI)
    si -= r["spi_vias"] * 0.6           # SPI-bus vias hurt most (stub + plane hop)
    si -= r["sync_vias"] * 0.4
    # crit_vias_stitched is unscored: both inner planes are the same GND net.
    return si


GATE_TEXT = {
    "BACK": "BACK-SIDE FOOTPRINTS",
    "VIA": "SMALL VIAS",
    "GEOM": "VIA GEOMETRY",
    "?": "NOT GATED (no usable kicad-cli)",
    "FAILED": "NOT GATED (DRC run failed)",
    "RULES": "RULES (project/zone floor refusal)",
    "ok": "clean",
    "REAL": "REAL FAULTS",
}


def gate_tag(result):
    """Return the candidate's combined placement/via/DRC eligibility tag."""
    if result["back_footprints"]:
        return "BACK"
    if result["small_vias"]:
        return "VIA"
    if result["via_error"]:
        return "GEOM"
    dc = result["drc"]
    if dc["status"] == DRC_MISSING:
        return "?"
    if dc["status"] == DRC_FAILED:
        return "FAILED"
    if dc["status"] == DRC_RULES:
        return "RULES"
    return "REAL" if dc["errors"] or dc["unconnected"] else "ok"


def candidate_board(path):
    if path.endswith(".kicad_pcb"):
        if os.path.isfile(path):
            return path
        raise ValueError(f"candidate board not found: {path}")
    pattern = os.path.join(glob.escape(path), "*.kicad_pcb")
    matches = [board for board in glob.glob(pattern) if os.path.isfile(board)]
    if len(matches) != 1:
        raise ValueError(
            f"candidate folder must contain exactly one .kicad_pcb file: "
            f"{path} ({len(matches)} found)")
    return matches[0]


def default_candidates():
    """Return Quilter candidate folders using its supported separators."""
    pattern = os.path.join(glob.escape(CANDIDATES), "*Candidate[ _-]*")
    return sorted(path for path in glob.glob(pattern) if os.path.isdir(path))


def _print_overall_routing(results):
    statuses = {result["drc"]["status"] for result in results.values()}
    show_flags = bool(statuses - {DRC_MISSING})
    drc_ran = bool(statuses & {DRC_OK, DRC_FAILED})
    print("=" * 76)
    print("OVERALL ROUTING" + ("  +  DRC GATE" if drc_ran else "  (DRC skipped)"))
    print("=" * 76)
    hdr = (
        f"{'Cand':>6} {'tracks':>7} {'vias':>5} {'small':>5} "
        f"{'totLen(mm)':>11} {'GNDvias':>8}"
    )
    if show_flags:
        hdr += f" {'DRCerr':>7} {'unconn':>6}  flag"
    print(hdr)
    for k in sorted(results):
        r = results[k]
        line = (
            f"{k:>6} {r['nseg']:>7} {r['nvia']:>5} {r['small_vias']:>5} "
            f"{r['total_len']:>11.1f} {r['gnd_vias']:>8}"
        )
        if show_flags:
            dc = r["drc"]
            flag = GATE_TEXT[gate_tag(r)]
            if dc["status"] != DRC_OK:
                line += f" {'?':>7} {'?':>6}  {flag}"
            else:
                err, unc = dc["errors"], dc["unconnected"]
                line += f" {err:>7} {unc:>6}  {flag}"
        print(line)


def _print_critical_nets(results):
    print("\n" + "=" * 76)
    print("CRITICAL NETS  -  length(mm) / vias / layers")
    print("=" * 76)
    for net in CRIT:
        if not any(net in results[k]["netlen"] or net in results[k]["netvias"] for k in results):
            continue
        print(f"\n--- {net} ---")
        print(f"{'Cand':>6} {'len':>8} {'vias':>5} {'segs':>5}  layers")
        for k in sorted(results):
            r = results[k]
            ly = ",".join(sorted(r["netlayers"].get(net, set())))
            print(f"{k:>6} {r['netlen'].get(net,0):>8.1f} {r['netvias'].get(net,0):>5} "
                  f"{r['netseg'].get(net,0):>5}  {ly}")


def _print_fast_net_summary(results):
    print("\n" + "=" * 76)
    print("FAST-NET SUMMARY  (the SI levers)")
    print("=" * 76)
    print(f"{'Cand':>6} {'SPIvias':>8} {'SYNCvias':>9} {'critLen':>9} "
          f"{'vias/stitched':>14}")
    for k in sorted(results):
        r = results[k]
        print(f"{k:>6} {r['spi_vias']:>8} {r['sync_vias']:>9} {r['crit_len']:>9.1f} "
              f"{r['crit_vias']:>7}/{r['crit_vias_stitched']:<6}")


def _print_pair_skew(results):
    print("\n" + "=" * 76)
    print("PAIR SKEW (mm)")
    print("=" * 76)
    hdr = "  ".join(f"{a}-{b}" for a, b in PAIRS)
    print(f"{'Cand':>6}  {hdr}")
    for k in sorted(results):
        r = results[k]
        cells = []
        for a, b in PAIRS:
            cells.append(f"{abs(r['netlen'].get(a,0)-r['netlen'].get(b,0)):>7.1f}")
        print(f"{k:>6}  " + "   ".join(cells))


def _print_placement_distances(results):
    print("\n" + "=" * 76)
    print("PLACEMENT DISTANCES (mm; inspection only, unscored)")
    print("=" * 76)
    print(f"{'Cand':>6} {'decap->U1':>10} {'term->U1':>9} {'R_S->U1':>9} {'divider':>8}")
    for k in sorted(results):
        e = results[k]["ergo"]
        print(f"{k:>6} {e['decap_u1']:>10.1f} {e['term_u1']:>9.1f} "
              f"{e['rs_u1']:>9.1f} {e['divider']:>8.1f}")


def _print_candidate_ranking(results):
    print("\n" + "=" * 76)
    print("SIGNAL-INTEGRITY SCORE (rough, 10 minus penalties)")
    print("=" * 76)
    print(f"{'Cand':>6} {'SignalInteg':>12}  DRC")
    ranked = []
    for k in sorted(results):
        ranked.append((score(results[k]), k))

    def drc_tag(k):
        return gate_tag(results[k])

    for si, k in sorted(ranked, reverse=True):
        print(f"{k:>6} {si:>12.1f}  {drc_tag(k)}")
    print("  eligible: 'ok' = clean after zone refill.")
    print(f"  ineligible: 'VIA' = SMALL VIAS, below {MIN_STANDARD_VIA_DIAMETER_MM:g}/"
          f"{MIN_STANDARD_VIA_DRILL_MM:.2f} mm; 'GEOM' = invalid via position or spacing;"
          " '?' and 'FAILED' = NOT GATED, no DRC"
          " result; 'BACK' = BACK-SIDE FOOTPRINTS, a footprint not on F.Cu;"
          " 'RULES' = project/zone floor refusal; 'REAL' = REAL FAULTS,"
          " DRC errors or unconnected items after zone refill.")
    if ranked:
        # A candidate must pass the placement, via and DRC gates.
        eligible = [t for t in ranked if drc_tag(t[1]) == "ok"]
        if eligible:
            best = max(eligible)[1]
            note = "" if max(eligible) == max(ranked) else \
                f"  (top geometric scorer Candidate {max(ranked)[1]} was ineligible: " \
                f"{drc_tag(max(ranked)[1])} -- skipped)"
        else:
            print("\nNo eligible candidate: " + ", ".join(
                f"Candidate {k}: {drc_tag(k)}" for _, k in ranked))
            return 1
        print(f"\n>> best by signal integrity: Candidate {best}{note}")
        print("   verify by eye -- these are auto-routed; refill zones + DRC, then"
              " hand-polish the winner.")
    return 0


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("paths", nargs="*", help="candidate directories or boards")
    args = parser.parse_args(argv).paths
    if args:
        dirs = args
    else:
        dirs = default_candidates()
    if not dirs:
        print("no candidate folders found (pass them as args)", file=sys.stderr)
        return 1

    R = {}
    source = {}
    boards = {}
    revisions = set()
    for d in dirs:
        # Read the Quilter candidate label anywhere in the path, whether a folder
        # or a board file was passed and regardless of the board's filename.
        labels = re.findall(r"Candidate[ _-]+(\w+)", d)
        name = labels[-1] if labels else os.path.basename(os.path.normpath(d))
        if not labels and os.path.isfile(d):
            name = name.removesuffix(".kicad_pcb")
        try:
            # The label is scraped from the path, so two boards can share one.
            if name in source:
                raise ValueError(
                    f"candidate label {name!r} names two boards: {source[name]}"
                    f" and {d} - rename one folder so every board is ranked")
            f = candidate_board(d)
            source[name] = d
            root, revision = _read_candidate(f)
        except ValueError as exc:
            print(exc, file=sys.stderr)
            return 1
        revisions.add(revision)
        try:
            R[name] = _analyze_routing(f, root, revision)
        except ValueError as exc:
            print(exc, file=sys.stderr)
            continue
        finally:
            del root
        boards[name] = f

    if len(revisions) != 1:
        print("cannot rank mixed board revisions: " + ", ".join(sorted(revisions)), file=sys.stderr)
        return 1
    if not R:
        return 1
    for name, board in boards.items():
        if R[name]["via_error"]:
            print(f"{board}: {R[name]['via_error']}", file=sys.stderr)
        R[name]["drc"] = run_drc(board)
    _print_overall_routing(R)
    _print_critical_nets(R)
    _print_fast_net_summary(R)
    _print_pair_skew(R)
    _print_placement_distances(R)
    return _print_candidate_ranking(R)


if __name__ == "__main__":
    sys.exit(main())
