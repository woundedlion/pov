#!/usr/bin/env python3
"""Report tracked working-tree edits against HEAD and untracked non-ignored files
that can reach an engine build or its daydream install. Exclude hardware/phantasm/
board files and docs/ except the screenshots the wasm install mirrors."""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

from git_files import git_nul_list


# Mirror of the wasm install's docs/ copies in CMakeLists.txt.
SHIPPED_DOCS = ("docs/screenshots/",)


def ships(path: str) -> bool:
    return not path.startswith(("docs/", "hardware/phantasm/")) or path.startswith(SHIPPED_DOCS)


def changed_sources(root: Path) -> list[str]:
    changed = [*git_nul_list(root, "diff", "HEAD", "--name-only", "--no-renames", "-z"),
               *git_nul_list(root, "ls-files", "--others", "--exclude-standard", "-z")]
    return [path for path in changed if ships(path)]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    args = parser.parse_args()
    try:
        changed = changed_sources(args.root.resolve())
    except (OSError, UnicodeError, ValueError, subprocess.SubprocessError) as error:
        print(f"Cannot determine engine source state: {error}", file=sys.stderr)
        return 1
    if changed:
        print("\n".join(changed))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
