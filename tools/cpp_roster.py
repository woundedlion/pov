# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Extract roster rows from continued X-macro bodies and the playlist .def."""

from pathlib import Path
import re
import sys


_COMMENT_RE = re.compile(r"/\*.*?\*/|//[^\n]*", re.DOTALL)
_PLAYLIST_ROW_RE = re.compile(r"^[ \t]*(show|exclude)\([ \t]*(\w+)", re.MULTILINE)

#: The Phantasm playlist, relative to the repository root.
PHANTASM_PLAYLIST_SOURCE = "targets/Phantasm/phantasm_playlist.def"


def playlist_shows(source: str) -> list[str]:
    """Return the effect names of the playlist's show rows, in show order."""
    return [name for kind, name in _PLAYLIST_ROW_RE.findall(_COMMENT_RE.sub(" ", source))
            if kind == "show"]


def playlist_durations(source: str) -> list[tuple[str, int | None]]:
    """Return show rows with fixed seconds or None for a cycle."""
    rows = []
    text = _COMMENT_RE.sub(" ", source)
    for row in _PLAYLIST_ROW_RE.finditer(text):
        kind, effect = row.groups()
        if kind == "show":
            duration = re.match(r"\s*(?:,\s*(\d+)\s*)?\)", text[row.end():])
            if not duration:
                raise ValueError(f"cannot parse playlist duration for {effect}")
            rows.append((effect, int(duration[1]) if duration[1] else None))
    return rows


def named_rows(body: str) -> list[str]:
    """Return names from X(Name, ...) roster rows."""
    return re.findall(r"\bX\(\s*(\w+)\s*,", body)


def macro_body(source: str, macro: str) -> str | None:
    """Return a comment-free, line-spliced body, or None if absent."""
    head = re.search(r"(?m)^[ \t]*#[ \t]*define[ \t]+" + re.escape(macro)
                     + r"[ \t]*\([ \t]*X[ \t]*\)", source)
    if not head:
        return None
    body = []
    for line in source[head.end():].splitlines():
        body.append(line)
        if not line.rstrip().endswith("\\"):
            break
    return _COMMENT_RE.sub("", re.sub(r"\\[ \t]*\n", " ", "\n".join(body)))


if __name__ == "__main__":
    sys.stdout.reconfigure(newline="\n")
    for effect, seconds in playlist_durations(Path(sys.argv[1]).read_text(encoding="utf-8")):
        print(effect if seconds is None else f"{effect} {seconds}")
