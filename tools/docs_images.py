#!/usr/bin/env python3
"""Verify documented image references; optionally stage them into Doxygen HTML."""

from __future__ import annotations

import argparse
import filecmp
import posixpath
import shutil
import subprocess
import sys
from html.parser import HTMLParser
from pathlib import Path, PurePosixPath
from urllib.parse import unquote, urlsplit

from git_files import git_nul_list
from docs_check_markdown import visible_lines
from docs_check_types import README_MIRRORED_PREFIXES

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_HTML_ROOT = ROOT / "build" / "docs" / "html"

_MARKDOWN_SUFFIXES = (".md", ".markdown")


class ImageSources(HTMLParser):
    def __init__(self):
        super().__init__()
        self.sources = []

    def handle_starttag(self, tag, attrs):
        if tag == "img":
            for name, value in attrs:
                if name == "src":
                    self.sources.append(value or "")
                    break


def image_sources(text: str) -> list[str]:
    parser = ImageSources()
    parser.feed(text)
    parser.close()
    return parser.sources


def references(html_root: Path) -> list[tuple[Path, str]]:
    """Return every (html file, <img> src) pair in the generated tree."""
    found: list[tuple[Path, str]] = []
    for path in sorted(html_root.rglob("*.html")):
        text = path.read_text(encoding="utf-8", errors="replace")
        found.extend((path, src) for src in image_sources(text))
    return found


def markdown_references(
        repo_root: Path
) -> tuple[list[tuple[PurePosixPath, str]], list[str], set[str]]:
    """Return (Markdown file, <img> src) pairs, read errors and tracked paths."""
    found: list[tuple[PurePosixPath, str]] = []
    errors: list[str] = []
    try:
        names = sorted(git_nul_list(repo_root, "ls-files", "-z"))
    except (OSError, subprocess.SubprocessError, UnicodeError) as error:
        return found, [f"git ls-files failed: {error}"], set()
    for name in names:
        if not name.casefold().endswith(_MARKDOWN_SUFFIXES):
            continue
        relative = PurePosixPath(name)
        # A tracked file can be absent from a sparse or interrupted checkout.
        try:
            text = repo_root.joinpath(*relative.parts).read_text(
                encoding="utf-8", errors="replace")
        except OSError as error:
            errors.append(
                f"{relative.as_posix()}: tracked Markdown is unreadable: {error}")
            continue
        visible, _, _ = visible_lines(relative, text)
        masked = "\n".join(line.masked for line in visible)
        found.extend((relative, src) for src in image_sources(masked))
    return found, errors, set(names)


def verify(repo_root: Path) -> tuple[list[str], int]:
    """Resolve tracked Markdown references; return (errors, references checked)."""
    repo_root = repo_root.resolve()
    found, errors, tracked = markdown_references(repo_root)
    checked = 0
    for source, src in found:
        where = f"{source.as_posix()}: {src!r}"
        parts = urlsplit(src)
        if parts.scheme or parts.netloc:
            continue
        checked += 1
        if not parts.path:
            errors.append(f"{where} has no path component")
            continue
        decoded = unquote(parts.path)
        if decoded.startswith("/"):
            errors.append(f"{where} root-relative src cannot be served from the "
                          "published docs; use a document-relative path")
            continue
        relative = posixpath.normpath(
            posixpath.join(source.parent.as_posix(), decoded))
        target = (repo_root / relative).resolve()
        if not target.is_relative_to(repo_root):
            errors.append(f"{where} resolves outside the repository")
        elif relative not in tracked or not target.is_file():
            errors.append(f"{where} names no file in the repository")
        elif (source == PurePosixPath("README.md")
              and not relative.startswith(README_MIRRORED_PREFIXES)):
            errors.append(f"{where} is not mirrored into daydream with the README; "
                          f"keep README images under {', '.join(README_MIRRORED_PREFIXES)}")
    return errors, checked


def stage(html_root: Path, repo_root: Path) -> tuple[list[str], int, int]:
    """Copy missing or changed repo-relative images into the artifact.

    Returns (errors, staged count, references checked).
    """
    html_root = html_root.resolve()
    repo_root = repo_root.resolve()
    errors: list[str] = []
    staged: set[Path] = set()
    checked = 0
    for html_file, src in references(html_root):
        where = f"{html_file.relative_to(html_root).as_posix()}: {src!r}"
        parts = urlsplit(src)
        if parts.scheme or parts.netloc:
            continue
        if not parts.path:
            errors.append(f"{where} has no path component")
            continue
        target = (html_file.parent / unquote(parts.path)).resolve()
        if not target.is_relative_to(html_root):
            errors.append(f"{where} resolves outside the artifact")
            continue
        source = repo_root / target.relative_to(html_root)
        if not source.is_file():
            if not target.is_file():
                errors.append(f"{where} is in neither the artifact nor the repository")
            continue
        checked += 1
        if target.is_file() and filecmp.cmp(source, target, shallow=False):
            continue
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source, target)
        staged.add(target)
    return errors, len(staged), checked


def report(errors: list[str]) -> None:
    for error in errors:
        print(f"::error::unresolvable docs image reference - {error}")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--stage", nargs="?", type=Path, const=DEFAULT_HTML_ROOT,
        metavar="HTML_ROOT",
        help="copy the referenced repository images into a generated Doxygen "
             "tree (default: build/docs/html) rather than verifying the "
             "tracked Markdown sources")
    parser.add_argument(
        "--root", type=Path, default=ROOT,
        help="repository root the references are resolved against")
    args = parser.parse_args(argv)
    repo_root = args.root.resolve()

    if args.stage is None:
        errors, checked = verify(repo_root)
        if errors:
            report(errors)
            return 1
        # Zero references checked would certify nothing.
        if not checked:
            print(f"[docs-images] tooling error: no repository-relative "
                  f"image references in tracked Markdown under "
                  f"{repo_root}", file=sys.stderr)
            return 2
        print(f"docs image references all resolve ({checked} checked)")
        return 0

    html_root = args.stage.resolve()
    if not html_root.is_dir():
        print(f"[docs-images] tooling error: {html_root}: no generated HTML "
              f"— build the docs first", file=sys.stderr)
        return 2
    errors, staged, checked = stage(html_root, repo_root)
    if errors:
        report(errors)
        return 1
    # Zero references checked would certify nothing.
    if not checked:
        print(f"[docs-images] tooling error: no repository-relative "
              f"image references under {html_root}", file=sys.stderr)
        return 2
    print(f"docs image references all resolve ({staged} staged from the repository)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
