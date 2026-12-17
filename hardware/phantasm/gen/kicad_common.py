"""KiCad CLI discovery/netlist export and shared s-expression, format and geometry helpers."""
import glob
import math
import os
from pathlib import Path
import shutil
import stat
import subprocess
import sys
import tempfile
import uuid as _uuid
import sexp


KICAD_CLI_PATTERNS = (
    r"C:\Program Files\KiCad\*\bin\kicad-cli.exe",
    r"C:\Program Files (x86)\KiCad\*\bin\kicad-cli.exe",
    "/Applications/KiCad/KiCad.app/Contents/MacOS/kicad-cli",
    "/usr/bin/kicad-cli",
    "/usr/local/bin/kicad-cli",
)


KICAD_VERSION = "10.0.4"


def is_manifested(path):
    """Whether a file belongs to a candidate, release, or checksummed directory."""
    directory = Path(path).resolve().parent
    return (any((directory / name).exists() for name in ("candidate.json", "SHA256SUMS.txt"))
            or any((parent / "release.json").exists() for parent in (directory, *directory.parents)))


def kicad_cli_version(path):
    """Full reported KiCad release, or None when the binary cannot be queried."""
    try:
        reported = subprocess.run([path, "--version"], capture_output=True,
                                  text=True, check=True).stdout
    except (OSError, subprocess.SubprocessError):
        return None
    return reported.strip() or None


def find_kicad_cli():
    """Resolve a binary matching the exact fab-output release."""
    env = os.environ.get("KICAD_CLI")
    if env:
        if not os.path.isfile(env):
            sys.exit(f"KICAD_CLI does not name an existing file: {env}")
        version = kicad_cli_version(env)
        if version == KICAD_VERSION:
            return env
        sys.exit(f"KICAD_CLI reports KiCad {version or 'unknown'}; the fab gates "
                 f"require KiCad {KICAD_VERSION}: {env}")
    hits = [hit for pattern in KICAD_CLI_PATTERNS for hit in glob.glob(pattern)]
    pinned = [hit for hit in hits if kicad_cli_version(hit) == KICAD_VERSION]
    if pinned:
        return max(pinned, key=sexp.kicad_version_key)
    path_cli = shutil.which("kicad-cli")
    version = kicad_cli_version("kicad-cli") if path_cli is not None else None
    if version == KICAD_VERSION:
        return "kicad-cli"
    if hits:
        sys.exit(f"the fab gates are pinned to KiCad {KICAD_VERSION}, which is not "
                 "installed\n"
                 f"  found: {', '.join(hits)}\n"
                 f"  Install KiCad {KICAD_VERSION} or set KICAD_CLI to its "
                 "kicad-cli.")
    if path_cli is None:
        sys.exit(f"no kicad-cli found; install KiCad {KICAD_VERSION} or set "
                 "KICAD_CLI to its kicad-cli.")
    sys.exit(f"kicad-cli on PATH reports KiCad {version or 'unknown'}; the fab "
             f"gates require KiCad {KICAD_VERSION}\n"
             f"  Install KiCad {KICAD_VERSION} or set KICAD_CLI to its "
             "kicad-cli.")


_KCLI = None


def kicad_cli():
    """find_kicad_cli(), resolved on first use and memoized."""
    global _KCLI
    if _KCLI is None:
        _KCLI = find_kicad_cli()
    return _KCLI


UID_NAMESPACE = _uuid.UUID("73e63115-f1ba-4688-a7e5-5a689c53d6fd")
_uid_seq = {}


def reset_uid_sequence():
    _uid_seq.clear()


def uid(*, site=None):
    """UUID derived from the calling function and its occurrence count.

    Comprehensions and generator expressions use the enclosing function.
    The key is source file + function name + occurrence; an explicit site overrides the source location.
    """
    if site is None:
        frame = sys._getframe(1)
        while frame.f_code.co_name.startswith("<") and frame.f_back is not None:
            frame = frame.f_back
        code = frame.f_code
        site = f"{os.path.basename(code.co_filename)}:{code.co_name}"
    n = _uid_seq[site] = _uid_seq.get(site, 0) + 1
    return str(_uuid.uuid5(UID_NAMESPACE, f"{site}#{n}"))


def fmt(v):
    rounded = round(float(v), 6)
    return str(int(rounded)) if rounded == int(rounded) else f"{rounded:.6f}".rstrip("0").rstrip(".")


def F(n, k):
    return [c for c in n if isinstance(c, list) and c and c[0] == k]


def title_block_revision(root):
    """Revision from the first title block, or None if missing or empty."""
    blocks = F(root, "title_block")
    rev = sexp.val(blocks[0], "rev", []) if blocks else []
    if len(rev) != 1 or not isinstance(rev[0], str) or not rev[0].strip():
        return None
    return str(rev[0])


def iter_netlist_nets(root):
    """Yield each named net and its (reference, pin) pairs in file order."""
    for block in F(root, "nets"):
        for net in F(block, "net"):
            name = sexp.val(net, "name")
            if not name:
                continue
            nodes = []
            for node in F(net, "node"):
                ref = sexp.val(node, "ref")
                pin = sexp.val(node, "pin")
                if ref and pin:
                    nodes.append((ref[0], pin[0]))
            yield name[0], nodes


def property_value(node, name, default=None):
    """Text value of a named KiCad property, or the supplied default."""
    return next((str(prop[2]) for prop in F(node, "property")
                 if len(prop) >= 3 and prop[1] == name), default)


def net_name(node):
    """Net name of a pad, track, via or zone.

    Reads either KiCad form, `(net "/DATA")` or `(net 9 "/DATA")`, and drops
    the root-sheet slash; a hierarchical path keeps its remaining segments.
    An id-only `(net 9)` returns the id as text; use `net_name_resolver` to
    resolve it through a board's declarations.
    """
    value = sexp.val(node, "net", [])
    return str(value[-1]).lstrip("/") if value else None


def net_name_resolver(board):
    """Resolve named and board-declared numeric nets; return None for no net."""
    names = {str(declaration[1]): net_name([declaration])
             for declaration in F(board, "net") if len(declaration) > 2}

    def resolve(node):
        net = sexp.val(node, "net", [])
        if not net or (isinstance(net[0], sexp.Sym) and net[0] == "0"):
            return None
        explicit = sexp.val(node, "net_name", [])
        if explicit:
            return str(explicit[0]).lstrip("/") or None
        if len(net) == 1 and isinstance(net[0], sexp.Sym):
            name = str(net[0]).lstrip("/")
            return names.get(name, name) or None
        return net_name(node) or None

    return resolve


def is_copper_pour(zone):
    """True for a zone that pours copper.

    A rule area carries a keepout node and pours nothing; its net is not the
    discriminator.
    """
    return not F(zone, "keepout")


def footprint_pose(node):
    """Return the x, y and rotation of a placed footprint."""
    at = sexp.val(node, "at")
    x, y = map(float, at[:2])
    return x, y, float(at[2]) if len(at) > 2 else 0.0


def rotate_point(point, degrees):
    """Footprint-local (x, y) rotated by a KiCad footprint angle in degrees."""
    if not degrees:
        return point
    angle = math.radians(degrees)
    cos, sin = math.cos(angle), math.sin(angle)
    x, y = point
    # KiCad footprint rotation is counter-clockwise on a y-down canvas.
    return x * cos + y * sin, -x * sin + y * cos


def arc_points(start, mid, end, *, collinear_error=None):
    """Declared arc points followed by its axis-aligned extrema."""
    return [start, mid, end, *arc_extrema(start, mid, end, collinear_error)]


def circle_arc(start, mid, end):
    """Center, radius, sample angles and sweep direction, or None for collinear points."""
    bx, by = mid[0] - start[0], mid[1] - start[1]
    cx, cy = end[0] - start[0], end[1] - start[1]
    determinant = 2 * (bx * cy - by * cx)
    if abs(determinant) < 1e-12:
        return None
    b_sq, c_sq = bx * bx + by * by, cx * cx + cy * cy
    ux = (cy * b_sq - by * c_sq) / determinant
    uy = (bx * c_sq - cx * b_sq) / determinant
    centre = (start[0] + ux, start[1] + uy)
    radius = math.hypot(ux, uy)
    angles = tuple(math.atan2(y - centre[1], x - centre[0]) for x, y in (start, mid, end))
    return centre, radius, angles, 1 if determinant > 0 else -1


def arc_extrema(start, mid, end, collinear_error=None):
    """Axis-aligned extrema along the arc through three points."""
    arc = circle_arc(start, mid, end)
    if arc is None:
        if collinear_error is not None:
            raise collinear_error
        return []

    (center_x, center_y), radius, (first, _, last), direction = arc
    sweep = ((last - first) * direction) % math.tau
    points = []
    for angle in (0, math.pi / 2, math.pi, 3 * math.pi / 2):
        if ((angle - first) * direction) % math.tau <= sweep + 1e-12:
            points.append((center_x + radius * math.cos(angle),
                           center_y + radius * math.sin(angle)))
    return points


DEFAULT_OVERWRITE_REASON = (
    "It holds KiCad-authored work these generators do not reproduce\n"
    "  (routing, vias, silk, hand edits).")


def require_writable(path, force, reason=DEFAULT_OVERWRITE_REASON, flag="--force"):
    """Exit unless `path` is absent or `force` is set.

    `reason` states what the overwrite would cost, defaulting to the
    KiCad-authored routing and hand edits a committed board or schematic holds.
    `flag` names the option that authorizes this particular overwrite.
    """
    if force or not os.path.exists(path):
        return
    sys.exit(f"refusing to overwrite {path}\n"
             f"  {reason}\n"
             f"  Re-run with {flag} to regenerate it from scratch anyway.")


def require_annotated_export(result, sch):
    """Check symbol identities and surface KiCad's annotation diagnostic.

    Descriptive refs such as U_MCU trigger KiCad's numeric-suffix warning.
    They remain valid project identities; duplicate refs/units do not.
    """
    with open(sch, encoding="utf-8") as source:
        root = sexp.parse_one(source.read())
    seen = set()
    for symbol in root:
        if not isinstance(symbol, list) or symbol[0] != "symbol":
            continue
        ref = property_value(symbol, "Reference", "")
        identity = (ref, int(sexp.val(symbol, "unit", [1])[0]))
        if not ref or ref.endswith("?") or ref in ("#PWR", "#FLG") or identity in seen:
            sys.exit(f"netlist export failed: unannotated or duplicate symbol {ref!r}")
        seen.add(identity)
    output = (result.stdout or "") + (result.stderr or "")
    if "annotation errors" in output.lower():
        sys.stderr.write(output.rstrip() + "\n")


def export_netlist(kcli, sch):
    """Export `sch` to a kicadsexpr netlist via kicad-cli; return its parsed root.

    Exits with a diagnostic when kicad-cli is absent or the export fails.
    """
    fd, net = tempfile.mkstemp(suffix=".net")
    os.close(fd)
    try:
        try:
            result = subprocess.run([kcli, "sch", "export", "netlist", "--format", "kicadsexpr",
                                     "-o", net, sch], check=True, capture_output=True, text=True)
        except FileNotFoundError:
            sys.exit(f"kicad-cli not found: {kcli}; install KiCad, put kicad-cli on "
                     "PATH, or set KICAD_CLI to its full path")
        require_annotated_export(result, sch)
        with open(net, encoding="utf-8") as fh:
            return sexp.parse_one(fh.read())
    except subprocess.CalledProcessError as e:
        sys.stderr.write(e.stderr or "")
        sys.exit(f"netlist export failed: kicad-cli exited {e.returncode} on {sch}")
    finally:
        if os.path.exists(net):
            os.remove(net)


def replacement_mode(path):
    """Permission bits for a file written over `path`: its own, else the umask default."""
    try:
        return stat.S_IMODE(os.stat(path).st_mode)
    except FileNotFoundError:
        umask = os.umask(0)
        os.umask(umask)
        return 0o666 & ~umask


def atomic_write_text(path, text, newline="\n"):
    """Replace one UTF-8 artifact only after its complete write succeeds."""
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", newline=newline,
                                         dir=os.path.dirname(os.path.abspath(path)),
                                         prefix=".kicad-write-", delete=False) as output:
            temporary = output.name
            output.write(text)
            output.flush()
            os.fsync(output.fileno())
        os.chmod(temporary, replacement_mode(path))
        os.replace(temporary, path)
    finally:
        if temporary is not None and os.path.exists(temporary):
            os.unlink(temporary)
