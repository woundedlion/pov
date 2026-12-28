"""Compare generated headers with their committed text."""

import difflib
import itertools
import sys
from collections.abc import Callable
from pathlib import Path


def check_generated(path: str | Path, generate: Callable[[], str], generator: str,
                    regenerate: str, *, newline: str | None = None) -> bool:
    """Report missing or drifted headers. Pass newline="" to require exact line endings."""
    try:
        with open(path, encoding="utf-8", newline=newline) as source:
            committed = source.read()
    except FileNotFoundError:
        print(f"missing {path}", file=sys.stderr)
        diff = ()
    else:
        generated = generate()
        if committed == generated:
            return True
        print(f"{path} is out of sync with {generator}", file=sys.stderr)
        diff = difflib.unified_diff(committed.splitlines(keepends=True),
                                    generated.splitlines(keepends=True),
                                    fromfile=str(path), tofile="generated")
    print(f"Regenerate with: {regenerate}", file=sys.stderr)
    sys.stderr.writelines(itertools.islice(diff, 40))
    return False
