"""Gate: export the schematic's netlist and verify its named-net partition.

Nodes are keyed on (ref, pin), so a connector or IC pinout permutation fails the
gate as loudly as a short or a break does.
"""
import argparse
import sys

from revision_policy import DEFAULT_REVISION
import constraints
import sexp
from kicad_common import F, export_netlist, iter_netlist_nets, kicad_cli

# Refs whose terminals are electrically interchangeable: plain resistors,
# non-polarized caps, the fuse, the bead, solder jumpers. Their pin numbers
# follow schematic geometry rather than the spec, so these nodes are keyed on
# ref alone. Each such ref is expected on two nets, so a bridged or open
# terminal still fails. D_BUS (CDSOD323-T08L) is a unidirectional TVS and is
# pin-keyed: pin 1 cathode on SYNC_BUS, pin 2 anode on GND.
SYMMETRIC = {"R1", "R2", "R_D1", "R_D2", "R_S", "R_PD", "R_MEN", "R_DE", "R_LF", "R_TX",
             "C_LF", "C_DEC1", "C_DEC2", "C_SYNC", "F1", "FB",
             "JP_ID0", "JP_ID1", "JP_ID2", "JP_SHLD", "R_A", "R_B", "R_TERM",
             "JP_TERM", "C_DEC3", "C_BULK3", "R_DATA_PD", "R_CLK_PD"}


def node_key(ref, pin):
    return ref if ref in SYMMETRIC else f"{ref}.{pin}"


# Expected named net -> set of node keys across the electrical requirements.
EXPECT_REV_1_1 = {
    "+5V_IN":     {"J1.1", "F1"},
    "+5V_RAW":    {"F1", "Q_REV.3"},
    "+5V_PROT":   {"Q_REV.2", "FB"},
    "+5V_LOGIC":  {"FB", "R_LF", "C_IN.1", "C_DEC1", "C_DEC2",
                   "U1.14", "U_MCU.VIN"},
    "LF_DAMP":    {"R_LF", "C_LF"},
    "+3V3":       {"U_MCU.3V3", "R_MEN", "J4.1"},
    "DATA_IN":    {"U_MCU.11", "U1.2"},
    "CLK_IN":     {"U_MCU.13", "U1.5"},
    "DATA_SRC":   {"U1.3", "R_D1"},
    "CLK_SRC":    {"U1.6", "R_D2"},
    "DATA":       {"R_D1", "J2.1"},
    "CLK":        {"R_D2", "J2.3"},
    "FRAME_SYNC": {"U_MCU.3", "U1.9", "R1", "R2", "C_SYNC"},
    "MASTER_EN":  {"U_MCU.5", "U1.10", "U1.13", "R_MEN", "J4.3"},
    "SYNC_SRC":   {"U1.8", "R_S"},
    "SYNC_BUS":   {"R_S", "R1", "R_PD", "D_BUS.1", "J3A.1", "J3B.1"},
    "SYNC_PULLDOWN": {"U1.11", "R_PD"},
    "ID0":        {"U_MCU.21", "JP_ID0"},
    "ID1":        {"U_MCU.22", "JP_ID1"},
    "ID2":        {"U_MCU.23", "JP_ID2"},
    "SHIELD":     {"J3A.3", "J3B.3", "JP_SHLD"},
    "SERIAL1_TX": {"U_MCU.1", "J4.4"},
    "GND":        {"C_IN.2", "C_LF", "C_DEC1", "C_DEC2", "C_SYNC", "D_BUS.2",
                   "J1.2", "J2.2", "J3A.2", "J3B.2", "J4.2",
                   "JP_ID0", "JP_ID1", "JP_ID2", "JP_SHLD", "Q_REV.1", "R2",
                   "U1.1", "U1.4", "U1.7", "U1.12", "U_MCU.GND"},
}

EXPECT_REV_1_2 = {name: set(nodes) for name, nodes in EXPECT_REV_1_1.items()}
EXPECT_REV_1_2["FRAME_SYNC"].remove("U1.9")
EXPECT_REV_1_2["SYNC_TX"] = {"U_MCU.4", "U1.9", "R_TX"}
EXPECT_REV_1_2["DATA_IN"].add("R_DATA_PD")
EXPECT_REV_1_2["CLK_IN"].add("R_CLK_PD")
EXPECT_REV_1_2["GND"].update({"R_TX", "R_DATA_PD", "R_CLK_PD"})
del EXPECT_REV_1_2["SERIAL1_TX"]
for nodes in EXPECT_REV_1_2.values():
    nodes.difference_update({"J4.1", "J4.2", "J4.3"})

EXPECT_REV_1_3 = {name: set(nodes) for name, nodes in EXPECT_REV_1_2.items()
                  if name not in ("SYNC_BUS", "SYNC_SRC", "SYNC_PULLDOWN", "MASTER_EN")}
EXPECT_REV_1_3["+5V_LOGIC"].update({"U1.10", "U1.13"})
EXPECT_REV_1_3["+3V3"].discard("R_MEN")
EXPECT_REV_1_3["+3V3"].update({"R_TX", "U_SYNC.8", "C_DEC3", "C_BULK3"})
EXPECT_REV_1_3["FRAME_SYNC"] = {"U_MCU.3", "U_SYNC.1"}
EXPECT_REV_1_3["SYNC_DE"] = {"U_MCU.5", "U_SYNC.3", "R_DE"}
EXPECT_REV_1_3["SYNC_TX"] = {"U_MCU.4", "U_SYNC.4", "R_TX"}
EXPECT_REV_1_3["DATA_IN"] = {"U_MCU.11", "U1.5", "R_DATA_PD"}
EXPECT_REV_1_3["CLK_IN"] = {"U_MCU.13", "U1.2", "R_CLK_PD"}
EXPECT_REV_1_3["DATA_SRC"] = {"U1.6", "R_D1"}
EXPECT_REV_1_3["CLK_SRC"] = {"U1.3", "R_D2"}
EXPECT_REV_1_3["SHIELD"] = {"J3A.4", "J3B.4", "JP_SHLD"}
EXPECT_REV_1_3["GND"].difference_update({"C_SYNC", "D_BUS.2", "J3A.2", "J3B.2", "R2", "R_TX"})
EXPECT_REV_1_3["GND"].update({"J3A.3", "J3B.3", "R_DE", "U1.9", "U_SYNC.2", "U_SYNC.5",
                              "C_DEC3", "C_BULK3", "D_SYNC.3"})
EXPECT_REV_1_3.update({
    "SYNC_A": {"J3A.1", "J3B.1", "R_A", "D_SYNC.1", "R_TERM"},
    "SYNC_B": {"J3A.2", "J3B.2", "R_B", "D_SYNC.2", "JP_TERM"},
    "SYNC_A_IC": {"R_A", "U_SYNC.6"},
    "SYNC_B_IC": {"R_B", "U_SYNC.7"},
    "TERM_LINK": {"R_TERM", "JP_TERM"},
})


def expected_nets(revision):
    if revision == "1.1":
        return EXPECT_REV_1_1
    if revision == "1.2":
        return EXPECT_REV_1_2
    if revision == "1.3":
        return EXPECT_REV_1_3
    raise ValueError(f"unsupported board revision: {revision!r}")


def netlist_revision(root):
    for design in F(root, "design"):
        for sheet in F(design, "sheet"):
            if sexp.val(sheet, "name") == ["/"]:
                for title in F(sheet, "title_block"):
                    revision = str(sexp.val(title, "rev", [""])[0])
                    expected_nets(revision)
                    return revision
    raise ValueError("netlist has no root-sheet board revision")


def netlist_nets(root):
    """Parsed netlist -> {net name: set of node keys}."""
    nets = {}
    original_names = {}
    for name, nodes in iter_netlist_nets(root):
        key = name.lstrip("/")
        if key in original_names:
            raise ValueError(f"netlist has two nets named {key!r}: {original_names[key]!r} and {name!r}")
        original_names[key] = name
        nets[key] = {node_key(ref, pin) for ref, pin in nodes}
    return nets


def check(got, revision=DEFAULT_REVISION):
    """Report every net that differs from the revision's expected table; return True when all match.

    A named net absent from the revision's expected table is printed as an
    advisory NOTE and does not move the verdict: the gate partitions the nets it knows, it does not close
    the set.
    """
    expected = expected_nets(revision)
    ok = True
    for name, keys in sorted(expected.items()):
        g = got.get(name, set())
        if g != keys:
            ok = False
            print(f"FAIL {name}\n   missing {sorted(keys - g)}"
                  f"\n   unexpected {sorted(g - keys)}")
    # note any named net outside the spec table; the skipped prefixes are
    # KiCad's own auto-generated names
    for name, g in got.items():
        if name.startswith(("unconnected", "Net-")):
            continue
        if name not in expected:
            print(f"NOTE extra named net {name}: {sorted(g)}")
    return ok


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--revision", choices=constraints.SCHEMATIC_REVISIONS, default=None)
    parser.add_argument("schematic", nargs="?")
    args = parser.parse_args(argv)
    path = args.schematic or constraints.revision_schematic(args.revision)
    root = export_netlist(kicad_cli(), path)
    try:
        revision = netlist_revision(root)
    except ValueError as error:
        print(f"{path}: {error}", file=sys.stderr)
        return 2
    if args.revision and revision != args.revision:
        print(f"{path}: schematic revision {revision} does not match requested {args.revision}",
              file=sys.stderr)
        return 2
    try:
        nets = netlist_nets(root)
    except ValueError as error:
        print(f"{path}: {error}", file=sys.stderr)
        return 2
    ok = check(nets, revision)
    print("NETLIST OK" if ok else "NETLIST MISMATCH")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
