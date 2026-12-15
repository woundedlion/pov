#!/usr/bin/env python3
"""Run `pio run` for the given Teensy envs and append a combined memory table.

Streams the pio output unchanged, then prints the per-env teensy_size
FLASH/RAM1/RAM2 details side by side and returns pio's exit code. With no env,
every platformio.ini environment is built.

Run:  python tools/teensy_size_table.py [--record-trail] [<env> ...]
"""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import teensy_gate
import teensy_size_trail
import teensy_warnings

# Table rows: (region, key, label). key is a teensy_size component, "free", or
# "used" (the component sum the size gate budgets against).
_ROWS = (
    ("flash", "code", "FLASH code"),
    ("flash", "data", "FLASH data"),
    ("flash", "headers", "FLASH headers"),
    ("flash", "used", "FLASH used (gate total)"),
    ("flash", "free", "FLASH free (files)"),
    ("ram1", "code", "RAM1 code (teensy_size)"),
    ("ram1", "variables", "RAM1 variables (DTCM)"),
    ("ram1", "padding", "RAM1 padding"),
    ("ram1", "used", "RAM1 used (gate total)"),
    ("ram1", "free", "RAM1 free (stack)"),
    ("ram2", "variables", "RAM2 variables (OCRAM)"),
    ("ram2", "free", "RAM2 free (malloc/new)"),
)


def split_by_env(lines: list[str]) -> tuple[list[str], dict[str, str]]:
    """Split a full `pio run` log into per-env chunks, in first-seen order.

    Repeated banners for one env join into that env's chunk.
    """
    chunks: dict[str, list[str]] = {}
    for section in teensy_warnings.parse_env_sections("\n".join(lines)):
        chunks.setdefault(section.name, []).extend(section.lines)
    return list(chunks), {env: "\n".join(ls) for env, ls in chunks.items()}


def collect_sizes(lines: list[str]) -> tuple[list[str], dict[str, dict]]:
    """Per-env {region: {used, free, components}} parsed from a pio run log."""
    order, chunks = split_by_env(lines)
    return order, {env: teensy_gate.parse_teensy_size(text)
                   for env, text in chunks.items()}


def _cell(sizes: dict, region: str, key: str) -> str:
    measured = sizes.get(region)
    if measured is None:
        return "-"
    value = measured.get(key) if key in ("used", "free") \
        else measured.get("components", {}).get(key)
    return f"{value:,}" if value is not None else "-"


def render_table(order: list[str], sizes_by_env: dict[str, dict]) -> str:
    """Side-by-side memory table: one row per teensy_size figure, one column
    per env. An env with no teensy_size output renders as '-' cells."""
    rows = [[label] + [_cell(sizes_by_env.get(env, {}), region, key)
                       for env in order]
            for region, key, label in _ROWS]
    header = ["Memory (bytes)"] + order
    widths = [max(len(r[i]) for r in [header] + rows) for i in range(len(header))]

    def fmt(cells: list[str]) -> str:
        # Left-align the label column, right-align the numeric columns.
        first = cells[0].ljust(widths[0])
        rest = (c.rjust(w) for c, w in zip(cells[1:], widths[1:]))
        return "  ".join([first, *rest]).rstrip()

    rule = "  ".join("-" * w for w in widths)
    return "\n".join([fmt(header), rule] + [fmt(r) for r in rows])


def main(argv: list[str] | None = None) -> int:
    args = sys.argv[1:] if argv is None else argv
    record_trail = "--record-trail" in args
    envs = [arg for arg in args if arg != "--record-trail"]
    pio = shutil.which("pio") or shutil.which("platformio")
    if pio is None:
        print("error: pio not found on PATH (pip install platformio)",
              file=sys.stderr)
        return 2

    cmd = [pio, "run"]
    for env in envs:
        cmd += ["-e", env]
    build_tree = None
    if record_trail:
        override = next((key for key in teensy_size_trail.PLATFORMIO_BUILD_OVERRIDES
                         if os.environ.get(key)), None)
        if override:
            print(f"[size-trail] {override} overrides build inputs; recording skipped.",
                  file=sys.stderr)
        else:
            try:
                build_tree = teensy_size_trail.working_tree()
            except teensy_size_trail.GitError as exc:
                print(f"[size-trail] cannot capture build inputs ({exc}); recording skipped.",
                      file=sys.stderr)
    # teensy_size prints to stderr; one ordered stream lets split_by_env
    # attribute its lines.
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, text=True,
                            encoding="utf-8", errors="replace")
    lines: list[str] = []
    assert proc.stdout is not None
    for line in proc.stdout:
        sys.stdout.write(line)
        lines.append(line.rstrip("\n"))
    rc = proc.wait()

    if build_tree is not None and rc == 0:
        subprocess.call([sys.executable, str(Path(__file__).with_name(
            "teensy_size_trail.py")), "record", "--built", "--tree", build_tree,
            *[f"--env={env}" for env in envs]])
    try:
        order, sizes_by_env = collect_sizes(lines)
    except teensy_gate.TeensySizeFormatError as exc:
        print(f"error: unparsable teensy_size output ({exc}); table omitted",
              file=sys.stderr)
        return rc
    if order:
        print()
        print(render_table(order, sizes_by_env))
    return rc


if __name__ == "__main__":
    sys.stdout.reconfigure(errors="replace")
    raise SystemExit(main())
