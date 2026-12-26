#!/usr/bin/env python3
"""Per-commit Teensy 4 firmware size trail (ELF parser / recorder / classifier).

Reads ELF32 section sizes with stdlib struct; no PlatformIO or ARM tools required.
Shared local history lives at `$(git rev-parse --git-common-dir)/teensy-size-trail.tsv`;
per-worktree staging lives at `$(git rev-parse --absolute-git-dir)/teensy-size-trail.pending.json`.

`record` parses linked ELFs before committing.
The post-commit `commit` phase stamps pending sizes with HEAD, date and subject,
appends one row per environment and removes the pending record. A commit that
touches no build input leaves a capture of other inputs pending.
Subcommand failures report warnings and non-zero statuses that hooks swallow.
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import tempfile
from dataclasses import dataclass
from datetime import datetime, timezone
from functools import cache
from pathlib import Path

from elf32 import ElfFormatError, read_sections
from hot_layout import RECIPE_ENV
from teensy_warnings import CaptureError, declared_environments

# ---------------------------------------------------------------------------
# ELF32 section-header parsing
# ---------------------------------------------------------------------------
def parse_elf_section_sizes(data: bytes) -> dict[str, int]:
    """Return {section name: summed sh_size} for an ELF32 little-endian image."""
    sizes: dict[str, int] = {}
    for section in read_sections(data):
        if section.name:
            sizes[section.name] = sizes.get(section.name, 0) + section.size
    return sizes


# ---------------------------------------------------------------------------
# Section -> tracked region
# ---------------------------------------------------------------------------
#: Teensy 4 linker sections the trail follows, in report order.
_SECTION_REGION: tuple[tuple[str, str], ...] = (
    (".text.itcm", "itcm"),        # fast code in RAM1 — the binding figure
    (".text.code", "code"),        # flash-resident code
    (".text.progmem", "progmem"),  # flash const data
    (".data", "data"),             # DTCM initialized variables
    (".bss", "bss"),               # DTCM zero-init variables (the arena)
    (".bss.dma", "dma"),           # OCRAM DMAMEM (the framebuffers)
)

#: `ram1` sums .text.itcm, .data and .bss. It excludes .fini, .ARM.exidx and
#: FlexRAM bank padding, so it is not the gate's absolute RAM1 figure.
_RAM1_PARTS = ("itcm", "data", "bss")

#: Every column the trail carries a byte count for.
REGIONS: tuple[str, ...] = tuple(r for _, r in _SECTION_REGION) + ("ram1",)

#: Repository PlatformIO configuration used to list firmware environments.
_PLATFORMIO_INI = Path(__file__).resolve().parent.parent / "platformio.ini"


def default_environments() -> tuple[str, ...]:
    """Firmware environments declared by the current project configuration."""
    return declared_environments(_PLATFORMIO_INI)

PLATFORMIO_BUILD_OVERRIDES = (
    "PLATFORMIO_BUILD_FLAGS",
    "PLATFORMIO_BUILD_UNFLAGS",
    "PLATFORMIO_BUILD_SRC_FLAGS",
    "PLATFORMIO_SRC_BUILD_FLAGS",
    "PLATFORMIO_BUILD_SRC_FILTER",
    "PLATFORMIO_SRC_FILTER",
    "PLATFORMIO_EXTRA_SCRIPTS",
    "PLATFORMIO_LIB_EXTRA_DIRS",
    "PLATFORMIO_SRC_DIR",
    "PLATFORMIO_INCLUDE_DIR",
    "PLATFORMIO_LIB_DIR",
    "PLATFORMIO_BOARDS_DIR",
)
BUILD_OVERRIDES = PLATFORMIO_BUILD_OVERRIDES + (RECIPE_ENV,)

ELF_NAME = "firmware.elf"
BUILD_INPUTS = (
    "core", "effects", "targets", ":(exclude)targets/wasm",
    ":(glob)hardware/*.h", "tools/phantasm.ld", "tools/teensy_pre.py",
    "tools/cpp_roster.py", "tools/elf32.py", "tools/hot_layout.py", "tools/layout_audit.py",
    "tools/layout_records.py",
    "tools/teensy_hot_layout.py", "tools/stub_order.py", "tools/phantasm_layout.json",
    "tools/teensy_map.py", "tools/teensy_isystem.py", "tools/teensy_nano.py",
    "tools/teensy_gate.py", "tools/teensy_gate_extra.py",
    "tools/teensy_budget_schema.py", "tools/teensy_memory.py",
    "tools/profile_isr_window.h",
    "tools/profile_clock.h",
    "tools/pc_sampler.h",
    "tools/teensy_budgets.json", "platformio.ini", "cmake/engine_sources.ini",
)


def regions_from_sections(sizes: dict[str, int]) -> dict[str, int]:
    """Project parsed section sizes onto the tracked regions."""
    if ".text.itcm" not in sizes:
        raise ElfFormatError("required .text.itcm section is missing")
    out = {region: sizes.get(section, 0) for section, region in _SECTION_REGION}
    out["ram1"] = sum(out[part] for part in _RAM1_PARTS)
    return out


def regions_from_elf(path: str | Path) -> dict[str, int]:
    """Parse one firmware ELF into its tracked region sizes."""
    return regions_from_sections(parse_elf_section_sizes(Path(path).read_bytes()))


# ---------------------------------------------------------------------------
# Trail storage (TSV, one row per commit x environment)
# ---------------------------------------------------------------------------
TRAIL_NAME = "teensy-size-trail.tsv"
PENDING_NAME = "teensy-size-trail.pending.json"

_COLUMNS: tuple[str, ...] = ("sha", "date", "env") + REGIONS + ("subject",)
_HEADER = "#" + "\t".join(_COLUMNS)


@dataclass(frozen=True)
class TrailRow:
    sha: str
    date: str       # committer date, ISO-8601 with offset (%cI)
    env: str
    sizes: dict[str, int]
    subject: str

    def to_tsv(self) -> str:
        fields = [self.sha, self.date, self.env]
        fields += [str(self.sizes.get(r, 0)) for r in REGIONS]
        fields.append(_flatten(self.subject))
        return "\t".join(fields)


def _flatten(text: str) -> str:
    """Collapse anything that would break the one-row-per-line TSV."""
    return " ".join(text.split())


def parse_trail(text: str) -> list[TrailRow]:
    """Parse trail TSV text. Malformed rows are skipped, never fatal."""
    rows: list[TrailRow] = []
    columns = _COLUMNS
    for line in text.splitlines():
        if line.startswith("#"):
            header = tuple(line[1:].split("\t"))
            if {"sha", "date", "env", "subject"}.issubset(header):
                columns = header
            continue
        if not line.strip():
            continue
        fields = line.split("\t")
        if len(fields) != len(columns) or len(set(columns)) != len(columns):
            continue
        values = dict(zip(columns, fields))
        try:
            sizes = {name: int(value) for name, value in values.items()
                     if name not in {"sha", "date", "env", "subject"}}
        except ValueError:
            continue
        rows.append(TrailRow(sha=values["sha"], date=values["date"], env=values["env"],
                             sizes=sizes, subject=values["subject"]))
    return rows


def read_trail(path: str | Path) -> list[TrailRow]:
    p = Path(path)
    if not p.exists():
        return []
    return parse_trail(p.read_text(encoding="utf-8"))


def append_rows(path: str | Path, rows: list[TrailRow]) -> None:
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    headers = ([line for line in p.read_text(encoding="utf-8").splitlines()
                if line.startswith("#")] if p.exists() else [])
    with p.open("a", encoding="utf-8", newline="\n") as fh:
        if not headers or headers[-1] != _HEADER:
            fh.write(_HEADER + "\n")
        for row in rows:
            fh.write(row.to_tsv() + "\n")


# ---------------------------------------------------------------------------
# Deltas + regression classifier
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class Delta:
    """One row's byte change per region against its chosen predecessor."""

    row: TrailRow
    changes: dict[str, int]   # region -> signed delta; empty for a first row

    @property
    def first(self) -> bool:
        return not self.changes


#: Sort key for an unparseable committer date: oldest.
_UNDATED = datetime(1970, 1, 1, tzinfo=timezone.utc)


def instant(date: str) -> datetime:
    """The absolute instant of a trail row's ISO-8601 committer date."""
    try:
        parsed = datetime.fromisoformat(date)
    except ValueError:
        return _UNDATED
    return parsed if parsed.tzinfo else parsed.replace(tzinfo=timezone.utc)


def compute_deltas(rows: list[TrailRow], is_ancestor=lambda previous, current: True,
                   tail: int | None = None) -> list[Delta]:
    """Annotate trail rows with per-region deltas, comparing within an env.

    Rows sort by committer instant, with strict ancestors first within an
    environment when timestamps tie.
    The predicate selects eligible predecessors from earlier rows of the env.
    A positive `tail` annotates only the newest `tail` rows; older rows remain
    eligible predecessors without being evaluated.
    """
    rows = sorted(rows, key=lambda r: instant(r.date))
    tied: dict[str, list[int]] = {}
    for index, row in enumerate(rows):
        if index and instant(row.date) != instant(rows[index - 1].date):
            tied.clear()
        positions = tied.setdefault(row.env, [])
        positions.append(index)
        for offset, earlier in enumerate(positions[:-1]):
            other = rows[earlier]
            if (row.sha != other.sha and is_ancestor(row.sha, other.sha)
                    and not is_ancestor(other.sha, row.sha)):
                for i in range(len(positions) - 1, offset, -1):
                    rows[positions[i]] = rows[positions[i - 1]]
                rows[earlier] = row
                break
    start = len(rows) - tail if tail and tail > 0 else 0
    previous: dict[str, list[TrailRow]] = {}
    out: list[Delta] = []
    for index, row in enumerate(rows):
        history = previous.setdefault(row.env, [])
        if index < start:
            history.append(row)
            continue
        prev = next((candidate for candidate in reversed(history)
                     if is_ancestor(candidate.sha, row.sha)), None)
        changes = ({r: row.sizes[r] - prev.sizes[r]
                    for r in REGIONS if r in row.sizes and r in prev.sizes}
                   if prev else {})
        out.append(Delta(row=row, changes=changes))
        history.append(row)
    return out


@dataclass(frozen=True)
class Regression:
    """One region that GREW at one commit."""

    sha: str
    date: str
    env: str
    region: str
    delta: int
    size: int
    subject: str


def find_regressions(rows: list[TrailRow], *, min_delta: int = 1,
                     region: str | None = None,
                     is_ancestor=lambda previous, current: True) -> list[Regression]:
    """Every (commit, env, region) whose size grew by >= min_delta, largest first.

    A row without an eligible predecessor has no delta.
    """
    wanted = REGIONS if region is None else (region,)
    out: list[Regression] = []
    for delta in compute_deltas(rows, is_ancestor):
        for name in wanted:
            grew = delta.changes.get(name, 0)
            if grew >= min_delta:
                out.append(Regression(
                    sha=delta.row.sha, date=delta.row.date, env=delta.row.env,
                    region=name, delta=grew, size=delta.row.sizes.get(name, 0),
                    subject=delta.row.subject))
    out.sort(key=lambda r: r.delta, reverse=True)
    return out


# ---------------------------------------------------------------------------
# Git plumbing
# ---------------------------------------------------------------------------
class GitError(RuntimeError):
    pass


def _git(args: list[str], cwd: str | Path | None = None, *, env=None, stdin: str | None = None) -> str:
    try:
        proc = subprocess.run(["git", *args], cwd=cwd, check=False, input=stdin,
                              stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                              text=True, encoding="utf-8", errors="replace", env=env)
    except OSError as exc:
        raise GitError(f"cannot run git: {exc}") from exc
    if proc.returncode != 0:
        raise GitError(f"git {' '.join(args)}: {proc.stderr.strip()}")
    return proc.stdout.strip()


def ancestry_checker(cwd: str | Path | None = None):
    """Memoized ancestry queries; unavailable objects are unrelated."""
    @cache
    def is_ancestor(previous: str, current: str) -> bool:
        try:
            _git(["merge-base", "--is-ancestor", previous, current], cwd)
        except GitError:
            return False
        return True
    return is_ancestor


def git_common_dir(cwd: str | Path | None = None) -> Path:
    """Absolute path of the repo's COMMON git dir (shared by all worktrees)."""
    raw = Path(_git(["rev-parse", "--git-common-dir"], cwd))
    if raw.is_absolute():
        return raw
    return (Path(cwd or os.getcwd()) / raw).resolve()


def git_dir(cwd: str | Path | None = None) -> Path:
    """Absolute path of THIS worktree's git dir (`.git/worktrees/<name>`)."""
    return Path(_git(["rev-parse", "--absolute-git-dir"], cwd))


def default_trail(cwd: str | Path | None = None) -> Path:
    return git_common_dir(cwd) / TRAIL_NAME


def default_pending(cwd: str | Path | None = None) -> Path:
    return git_dir(cwd) / PENDING_NAME


def head_stamp(cwd: str | Path | None = None, rev: str = "HEAD"
               ) -> tuple[str, str, str]:
    """(sha, committer date, subject) for a revision."""
    out = _git(["log", "-1", "--format=%H%n%cI%n%s", rev], cwd)
    sha, date, subject = (out.split("\n", 2) + ["", "", ""])[:3]
    return sha, date, subject


def head_position(cwd: str | Path | None = None) -> list[str]:
    """git-checkout arguments that put a worktree back on its current HEAD.

    A branch is restored by name; a detached HEAD by sha.
    """
    try:
        return [_git(["symbolic-ref", "--short", "HEAD"], cwd)]
    except GitError:
        return ["--detach", _git(["rev-parse", "HEAD"], cwd)]


def tracked_changes(cwd: str | Path | None = None) -> str:
    """Porcelain status of tracked paths; empty when the checkout is clean."""
    return _git(["status", "--porcelain", "--untracked-files=no"], cwd)


# ---------------------------------------------------------------------------
# Subcommands
# ---------------------------------------------------------------------------
def collect(build_dir: str | Path, envs: tuple[str, ...],
            warn=print, *, newest_input: int | None = None) -> dict[str, dict[str, int]]:
    """Parse each environment's linked ELF under build_dir.

    An environment that did not build, or whose ELF will not parse, is warned
    about and skipped.
    """
    root = Path(build_dir)
    found: dict[str, dict[str, int]] = {}
    for env in envs:
        elf = root / env / ELF_NAME
        if not elf.is_file():
            warn(f"no {elf} - skipping env '{env}'")
            continue
        try:
            if newest_input is not None and elf.stat().st_mtime_ns < newest_input:
                warn(f"stale {elf} - skipping env '{env}'; rebuild it first")
                continue
            found[env] = regions_from_elf(elf)
        except (ElfFormatError, OSError) as exc:
            warn(f"cannot read {elf} ({exc}) - skipping env '{env}'")
    return found


def _warn(message: str) -> None:
    print(f"[size-trail] {message}", file=sys.stderr)


def working_tree(cwd: str | Path | None = None) -> str:
    """Write a tree of build inputs without changing the user's index."""
    root = _git(["rev-parse", "--show-toplevel"], cwd)
    with tempfile.TemporaryDirectory() as directory:
        env = dict(os.environ, GIT_INDEX_FILE=str(Path(directory) / "index"))
        _git(["read-tree", "HEAD"], root, env=env)
        paths = _git(["ls-files", "-z", "--cached", "--others", "--exclude-standard",
                      "--", *BUILD_INPUTS], root, env=env).split("\0")
        paths = sorted(set(filter(None, paths)))
        if paths:
            _git(["add", "-A", "--", *paths], root, env=env)
        return _git(["write-tree"], root, env=env)


def cmd_record(args) -> int:
    envs = tuple(args.env) if args.env else default_environments()
    root = Path(_git(["rev-parse", "--show-toplevel"]))
    newest_input = None
    if not args.built:
        paths = _git(["ls-files", "-z", "--cached", "--others", "--exclude-standard",
                      "--", *BUILD_INPUTS], root).split("\0")
        newest_input = max(((root / path).stat().st_mtime_ns
                            for path in paths if path and (root / path).is_file()),
                           default=None)
    found = collect(args.build_dir, envs, warn=_warn, newest_input=newest_input)
    if not found:
        _warn("no firmware ELF parsed - nothing recorded.")
        return 1
    out = Path(args.out) if args.out else default_pending()
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps({"envs": found,
                               "tree": args.tree or working_tree()},
                              indent=1, sort_keys=True) + "\n",
                   encoding="utf-8", newline="\n")
    print(f"[size-trail] recorded {', '.join(sorted(found))} -> {out}")
    return 0


def cmd_commit(args) -> int:
    pending = Path(args.pending) if args.pending else default_pending(args.repo)
    if not pending.is_file():
        return 0  # no capture this commit (doc-only, gate skipped): not an error
    trail = Path(args.trail) if args.trail else default_trail(args.repo)
    try:
        payload = json.loads(pending.read_text(encoding="utf-8"))
        if not isinstance(payload, dict) or not isinstance(payload.get("envs"), dict) or not payload["envs"]:
            raise ValueError("expected a capture object with a nonempty environment map")
        for env, sizes in payload["envs"].items():
            if (not isinstance(sizes, dict) or sizes.keys() != set(REGIONS)
                    or any(type(size) is not int or size < 0 for size in sizes.values())):
                raise ValueError(f"{env}: expected a complete nonnegative integer size map")
        tree = payload.get("tree")
        if not isinstance(tree, str) or not tree:
            raise ValueError("missing capture tree identifier")
        measured = sorted(payload["envs"].items())
    except OSError as exc:
        print(f"[size-trail] could not read {pending} ({exc}); kept for a retry.",
              file=sys.stderr)
        return 1
    except (ValueError, TypeError) as exc:
        print(f"[size-trail] {pending} is not a usable capture ({exc}); "
              f"discarding it.", file=sys.stderr)
        pending.unlink(missing_ok=True)
        return 1
    # A trail that cannot be written leaves the readable capture in place to be
    # retried.
    try:
        sha, date, subject = head_stamp(args.repo, args.rev)
        measured_tree = f"{tree}^{{tree}}"
        info = _git(["cat-file", "--batch-check"], args.repo, stdin=f"{measured_tree}\n")
        if info == f"{measured_tree} missing":
            _warn(f"measured tree {tree} is missing; discarding {pending}.")
            pending.unlink(missing_ok=True)
            return 1
        if _git(
                ["diff-tree", "--no-commit-id", "--name-only", "-r", tree,
                 f"{sha}^{{tree}}", "--", *BUILD_INPUTS], args.repo):
            if not _git(
                    ["diff-tree", "--root", "-m", "--no-commit-id", "--name-only", "-r",
                     sha, "--", *BUILD_INPUTS], args.repo):
                return 0  # no build input committed: the measured edits are still pending
            _warn(f"{pending} does not match the committed tree; discarding it.")
            pending.unlink(missing_ok=True)
            return 1
        rows = [TrailRow(sha=sha, date=date, env=env, sizes=sizes,
                         subject=subject)
                for env, sizes in measured]
        append_rows(trail, rows)
    except (OSError, GitError) as exc:
        print(f"[size-trail] could not append to {trail} ({exc}); {pending} "
              f"kept for a retry.", file=sys.stderr)
        return 1
    pending.unlink(missing_ok=True)
    summary = " ".join(f"{row.env} itcm={row.sizes['itcm']:,}" for row in rows)
    print(f"[size-trail] {sha[:8]} {summary}")
    return 0


def _fmt_delta(value: int | None) -> str:
    if value is None:
        return "n/a"
    return f"{value:+,}" if value else "."


def render_show(rows: list[TrailRow], last: int | None = None, *,
                is_ancestor=lambda previous, current: True) -> str:
    """Render the trail with per-row deltas, oldest first."""
    deltas = compute_deltas(rows, is_ancestor, tail=last)
    if not deltas:
        return "(trail empty)"
    env_width = max(len("env"), max(len(delta.row.env) for delta in deltas))
    head = f"{'sha':<9} {'env':<{env_width}} " + " ".join(f"{r:>10}" for r in REGIONS)
    lines = [head, "-" * len(head)]
    for d in deltas:
        sizes = " ".join(f"{d.row.sizes[r]:>10,}" if r in d.row.sizes else f"{'n/a':>10}"
                         for r in REGIONS)
        lines.append(f"{d.row.sha[:8]:<9} {d.row.env:<{env_width}} {sizes}"
                     f"  {d.row.date[:10]} {d.row.subject}")
        if not d.first:
            marks = " ".join(f"{_fmt_delta(d.changes.get(r)):>10}"
                             for r in REGIONS)
            lines.append(f"{'':<9} {'':<{env_width}} {marks}")
    return "\n".join(lines)


def cmd_show(args) -> int:
    if args.last is not None and args.last < 1:
        print(f"[size-trail] --last must be >= 1 (got {args.last})",
              file=sys.stderr)
        return 2
    trail = Path(args.trail) if args.trail else default_trail()
    rows = read_trail(trail)
    if not rows:
        print(f"[size-trail] {trail}: no rows yet.")
        return 0
    print(render_show(rows, args.last, is_ancestor=ancestry_checker()))
    return 0


def render_regressions(items: list[Regression]) -> str:
    if not items:
        return "(no growth recorded)"
    env_width = max(len("env"), max(len(item.env) for item in items))
    head = (f"{'delta':>10} {'now':>10}  {'region':<8} {'env':<{env_width}} "
            f"{'sha':<9} subject")
    lines = [head, "-" * len(head)]
    for r in items:
        lines.append(f"{r.delta:>+10,} {r.size:>10,}  {r.region:<8} "
                     f"{r.env:<{env_width}} {r.sha[:8]:<9} {r.subject}")
    return "\n".join(lines)


def cmd_regressions(args) -> int:
    trail = Path(args.trail) if args.trail else default_trail()
    if args.min_delta < 1:
        print(f"[size-trail] --min-delta must be >= 1 (got {args.min_delta})",
              file=sys.stderr)
        return 2
    if args.region and args.region not in REGIONS:
        print(f"[size-trail] unknown region '{args.region}' "
              f"(known: {', '.join(REGIONS)})", file=sys.stderr)
        return 2
    print(render_regressions(find_regressions(
        read_trail(trail), min_delta=args.min_delta, region=args.region,
        is_ancestor=ancestry_checker())))
    return 0


def _elf_stamp(build_dir: Path, env: str) -> int | None:
    """mtime of an environment's linked ELF in ns, or None when it is absent."""
    try:
        return (build_dir / env / ELF_NAME).stat().st_mtime_ns
    except OSError:
        return None


def cmd_backfill(args) -> int:
    """Build each commit of a rev-range in a worktree and record its sizes.

    SLOW: one full firmware build per commit. The worktree is detached at each
    commit and restored to its original HEAD afterwards. Checkouts are never
    forced: a commit that would overwrite an untracked or ignored file, or a
    build that leaves tracked changes, stops the backfill with status 1. A
    failed build records only relinked ELFs (the size gate can fail after
    linking).
    """
    worktree = Path(args.worktree)
    if not worktree.is_dir():
        print(f"[size-trail] no worktree at {worktree}", file=sys.stderr)
        return 2
    trail = Path(args.trail) if args.trail else default_trail()
    envs = tuple(args.env) if args.env else default_environments()
    build_dir = (Path(args.build_dir) if args.build_dir else worktree / ".pio" / "build").resolve()
    build_env = dict(os.environ, PLATFORMIO_BUILD_DIR=str(build_dir))
    for variable in BUILD_OVERRIDES:
        build_env.pop(variable, None)

    try:
        if tracked_changes(worktree):
            print(f"[size-trail] tracked changes in {worktree}; backfill refused",
                  file=sys.stderr)
            return 2
        revs = _git(["rev-list", "--reverse", args.rev_range], worktree).split()
    except GitError as exc:
        print(f"[size-trail] {exc}", file=sys.stderr)
        return 2
    have = {(r.sha, r.env) for r in read_trail(trail)}

    try:
        restore = head_position(worktree)
    except GitError as exc:
        print(f"[size-trail] {exc}", file=sys.stderr)
        return 2

    status = 0
    try:
        for rev in revs:
            sha, date, subject = head_stamp(worktree, rev)
            todo = [e for e in envs if (sha, e) not in have]
            if not todo:
                print(f"[size-trail] {sha[:8]} already trailed - skipping.")
                continue
            try:
                if tracked_changes(worktree):
                    raise GitError(f"tracked changes in {worktree}")
                _git(["checkout", "--detach", "--no-overwrite-ignore", rev], worktree)
            except GitError as exc:
                print(f"[size-trail] {sha[:8]}: checkout refused ({exc}); "
                      f"backfill stopped", file=sys.stderr)
                status = 1
                break
            try:
                available = declared_environments(worktree / "platformio.ini")
            except CaptureError as exc:
                print(f"[size-trail] {sha[:8]} has no usable environments ({exc}) - skipping.")
                continue
            todo = [env for env in todo if env in available]
            if not todo:
                print(f"[size-trail] {sha[:8]} has no requested environments - skipping.")
                continue
            pio = ["pio", "run", "-d", str(worktree)]
            for env in todo:
                pio += ["-e", env]
            before = {env: _elf_stamp(build_dir, env) for env in todo}
            try:
                rc = subprocess.run(pio, check=False, env=build_env).returncode
            except OSError as exc:
                print(f"[size-trail] pio not runnable ({exc})", file=sys.stderr)
                return 2
            linked = [env for env in todo
                      if rc == 0 or _elf_stamp(build_dir, env) != before[env]]
            for env in todo:
                if env not in linked:
                    print(f"[size-trail] {sha[:8]}: '{env}' ELF not relinked - "
                          f"build failed; skipping.", file=sys.stderr)
            found = collect(
                build_dir, tuple(linked),
                warn=lambda m: print(f"[size-trail] {sha[:8]}: {m}", file=sys.stderr),
            ) if linked else {}
            if tracked_changes(worktree):
                print(f"[size-trail] {sha[:8]}: tracked changes in {worktree}; "
                      "backfill stopped", file=sys.stderr)
                status = 1
                break
            if found:
                append_rows(trail, [TrailRow(sha=sha, date=date, env=env,
                                             sizes=sizes, subject=subject)
                                    for env, sizes in sorted(found.items())])
                print(f"[size-trail] {sha[:8]} recorded {', '.join(sorted(found))}")
    finally:
        try:
            _git(["checkout", "--no-overwrite-ignore", *restore], worktree)
        except GitError as exc:
            print(f"[size-trail] {worktree} left detached - "
                  f"restore failed ({exc})", file=sys.stderr)
            status = 1
    return status


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="Per-commit Teensy firmware size trail. The trail is local "
                    "only (git common dir), never committed.")
    sub = p.add_subparsers(dest="command", required=True)

    rec = sub.add_parser("record", help="parse built ELFs into a pending record")
    rec.add_argument("--build-dir", default=os.environ.get("PLATFORMIO_BUILD_DIR") or ".pio/build")
    rec.add_argument("--out", help=f"default: <git-dir>/{PENDING_NAME}")
    rec.add_argument("--tree", help="build-input tree captured before the build")
    rec.add_argument("--built", action="store_true",
                     help="record after a successful build, including unchanged cached ELFs")
    rec.add_argument("--env", action="append",
                     help="environment to record (repeatable); default "
                          + ", ".join(default_environments()))
    rec.set_defaults(func=cmd_record)

    com = sub.add_parser("commit", help="stamp the pending record and append it")
    com.add_argument("--pending", help=f"default: <git-dir>/{PENDING_NAME}")
    com.add_argument("--trail", help=f"default: <git-common-dir>/{TRAIL_NAME}")
    com.add_argument("--repo", help="repo/worktree to read the commit from")
    com.add_argument("--rev", default="HEAD")
    com.set_defaults(func=cmd_commit)

    show = sub.add_parser("show", help="print the trail with per-row deltas")
    show.add_argument("--trail")
    show.add_argument("--last", type=int, help="only the last N rows")
    show.set_defaults(func=cmd_show)

    reg = sub.add_parser("regressions", help="commits where a region grew")
    reg.add_argument("--trail")
    reg.add_argument("--min-delta", type=int, default=1)
    reg.add_argument("--region", help="one of: " + ", ".join(REGIONS))
    reg.set_defaults(func=cmd_regressions)

    bf = sub.add_parser("backfill",
                        help="build each commit of a rev-range and record it "
                             "(SLOW: one firmware link per commit)")
    bf.add_argument("rev_range", metavar="rev-range")
    bf.add_argument("--worktree", required=True,
                    help="checkout to build in; detached at each commit and "
                         "restored to its original HEAD at the end; stops "
                         "rather than overwrite an untracked or ignored file")
    bf.add_argument("--build-dir", help="default: <worktree>/.pio/build")
    bf.add_argument("--trail")
    bf.add_argument("--env", action="append")
    bf.set_defaults(func=cmd_backfill)
    return p


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        return args.func(args)
    except GitError as exc:
        print(f"[size-trail] {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
