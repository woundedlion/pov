#!/usr/bin/env python3
"""Validate fences, links, anchors, and path claims in tracked Markdown.

Fences close and anchors, repo links and supplied-checkout links resolve.
Backticked repo paths with a source-file suffix and tree fences match the
tracked tree. CARDINALITY_CLAIMS, the docs/effects.md composed roster, the README
effects/ counts, and the README §7.2 WASM bridge method list match their sources.
Doxyfile PREDEFINED names and backticked names in C/C++ comments must occur in
tracked code; --retired-term rejects old wording. Links to other hosts are never
visited.
"""

from __future__ import annotations

import argparse
import fnmatch
import functools
import posixpath
import re
import subprocess
import sys
from collections.abc import Callable, Iterator
from dataclasses import dataclass
from pathlib import Path, PurePosixPath
from urllib.parse import unquote, urlsplit

from cpp_roster import (PHANTASM_PLAYLIST_SOURCE as _PLAYLIST_PATH, macro_body,
                        playlist_shows)
from doc_coverage import CPP_LEXEMES, doxyfile_entries
from generated_paths import generated_path_pattern
from git_files import GIT_TIMEOUT_SECONDS, git_command, git_nul_list
from docs_check_types import MARKDOWN_SUFFIXES, README_MIRRORED_PREFIXES, Fence, Issue
from docs_check_markdown import (
    REFERENCE_DEFINITION_RE,
    MARKDOWN_ESCAPE_RE,
    code_span_ranges,
    normalize_label,
    visible_lines,
    collect_anchors,
    link_destination,
    inline_links,
    link_paragraphs,
)


# Anchor set of a (checkout name, path) Markdown document.
SiblingAnchors = Callable[[str, PurePosixPath], set[str]]

# A #L12 / #L12-L20 line-range fragment, which a link may not pin.
_LINE_FRAGMENT_RE = re.compile(r"^L\d+(?:-L?\d+)?$", re.IGNORECASE)

# A backticked token is linted as a repo path only when it carries one of these
# suffixes; anything else in backticks is prose, an identifier, or a command.
_SOURCE_SUFFIXES = frozenset({
    ".c", ".cc", ".cfg", ".cjs", ".cmake", ".cpp", ".css", ".csv",
    ".def", ".diff", ".h", ".hpp", ".html", ".in", ".ini", ".inl", ".jsonl", ".patch",
    ".ino", ".js", ".json", ".kicad_mod", ".kicad_pcb", ".kicad_pro",
    ".kicad_sch", ".kicad_sym", ".ld", ".markdown", ".md", ".mjs", ".png",
    ".ps1", ".py", ".sh", ".svg", ".toml", ".ts", ".txt", ".wasm", ".wrl", ".yaml",
    ".yml",
})
# Optional trailing :line or :line-line, citing a source span.
_PATH_SPAN_RE = re.compile(r"^([A-Za-z0-9_.][\w.\-/]*)(?::\d+(?:-\d+)?)?$")

# Fenced directory trees are path claims. An HTML-comment directive
# `tree [<checkout>] [exhaustive]` precedes the fence: bare `tree` is this
# repository; `tree <checkout>` is validated against --checkout's root unless
# --skip-checkout names it; `exhaustive` also requires a row for every tracked
# path under a drawn directory.
_TREE_TAG = "tree"
_TREE_EXHAUSTIVE = "exhaustive"
TREE_ROW_RE = re.compile(r"^(?P<indent>(?:│   |    )*)(?:├──|└──) +(?P<rest>\S.*)$")
_TREE_INDENT = 4
# A directory row may list its children in prose, wrapping onto spine-only
# continuation lines; each parenthesized group of bare stems names children,
# gated both ways like a row.
_TREE_CONT_RE = re.compile(r"^[│ \t]*(?P<rest>\S.*)$")
TREE_LIST_RE = re.compile(r"\(([^()]*)\)")
_TREE_STEM_RE = re.compile(r"[a-z0-9_]+")
# A drawn name: a path segment chain, optionally a directory's trailing slash,
# optionally a glob. Bare ellipsis rows elide a subtree and name nothing.
_TREE_NAME_RE = re.compile(r"^(?![.…]+/?$)[A-Za-z0-9_.*?][\w.\-*?]*(?:/[\w.\-*?]+)*/?$")

_SELF_REPO_HOSTS = frozenset({"github.com", "www.github.com"})
# The README, also installed into daydream, cites this repository through
# absolute GitHub URLs, validated like repo-relative links.
_SELF_REPO_PATH_RE = re.compile(
    r"^/woundedlion/pov/(?:blob|tree|raw)/[^/]+/(.+)$")
# A sibling repository's GitHub URLs resolve against its --checkout root.
_CHECKOUT_REPO_PATH_RE = re.compile(
    r"^/woundedlion/(?!pov/)(?P<checkout>[^/]+)/(?:blob|tree|raw)/[^/]+/"
    r"(?P<path>.+)$")

# The `effects/` summary row's counts: headers from the tracked tree, effects
# from the roster macro's cardinality.
_README = PurePosixPath("README.md")
EFFECTS_ROW_RE = re.compile(
    r"\beffects/\s+(?P<headers>\d+) headers covering (?P<effects>\d+) effects")
# The architecture diagram's roster cardinality, gated against the same source.
EFFECTS_DIAGRAM_RE = re.compile(
    r"\beffects/\s+\((?P<effects>\d+) visual algorithms\)")
EFFECTS_DIR = PurePosixPath("effects")
EFFECT_ROSTER_SOURCE = PurePosixPath("targets/effects.h")
_EFFECT_ROSTER_MACRO = "HS_EFFECT_LIST"
# X-row spelling mirrored by scripts/effect_roster.mjs; comments are stripped
# before matching.
_EFFECT_ROSTER_ENTRY_RE = re.compile(r"X\(\s*(\w+)\s*\)")

# The device playlist: the roster minus its exclude rows.
PHANTASM_PLAYLIST_SOURCE = PurePosixPath(_PLAYLIST_PATH)
_PLAYLIST = PHANTASM_PLAYLIST_SOURCE.name
# The shader promotion product group lives beside HS_EFFECT_LIST.
_PRODUCT_GROUP_MACRO = "HS_SHADER_PRODUCT_GROUP"
# The effects reference states the product group count and lists each
# composed effect with its preset count.
_EFFECTS_REFERENCE = "docs/effects.md"
_COMPOSED_ROSTER_ROW_RE = re.compile(
    r"^\|\s*`[^`|]+`\s*\|\s*`(?P<effect>\w+)`\s*\|\s*(?P<presets>\d+)\s*\|")
_PRESET_IDS_RE = re.compile(
    r"std::array<std::string_view,\s*(\d+)>\s*PRESET_IDS\b")
_NUMBER_WORDS = {
    word: value for value, word in enumerate((
        "zero", "one", "two", "three", "four", "five", "six", "seven",
        "eight", "nine", "ten", "eleven", "twelve", "thirteen", "fourteen",
        "fifteen", "sixteen", "seventeen", "eighteen", "nineteen", "twenty"))
} | {"thirty": 30, "forty": 40, "fifty": 50, "sixty": 60, "seventy": 70,
     "eighty": 80, "ninety": 90}
CARDINALITY_CLAIMS = (
    ("README.md",
     re.compile(r"compile-time roster and tests carry (\d+) firmware-capable"),
     "HS_EFFECT_LIST", "the firmware-capable roster size"),
    ("README.md", re.compile(r"\bcontains (\d+) effects\b"),
     _PLAYLIST, "the effects-reference playlist size"),
    ("README.md", re.compile(r"\b(\d+)-entry roster\b"),
     _PLAYLIST, "the frame-sync playlist size"),
    ("docs/specs/phantasm_frame_sync_spec.md",
     re.compile(r"\b(\d+)-entry roster\b"),
     _PLAYLIST, "the frame-sync playlist size"),
    (_EFFECTS_REFERENCE,
     re.compile(r"\bThese ([\w-]+) effects form the product-only\b"),
     "HS_SHADER_PRODUCT_GROUP", "the composed roster size"),
    (_EFFECTS_REFERENCE,
     re.compile(r"\bthe ([\w-]+) promoted fixed descriptors\b"),
     "HS_SHADER_PRODUCT_GROUP", "the promoted-descriptor count"),
)

# Names are matched against the C++ source kinds Doxyfile documents.
_DOXYFILE = PurePosixPath("Doxyfile")
_DOXYGEN_SOURCE_SUFFIXES = frozenset({".h", ".cpp", ".ino"})
_PREDEFINED_NAME_RE = re.compile(r"^[A-Za-z_]\w*")
# DOXYGEN enables doc-only branches and need not appear in source.
_PREDEFINED_UNREFERENCED_ALLOWED = frozenset({"DOXYGEN"})

# Path prefixes the docs cite that live only in the sibling daydream repository.
UNTRACKED_ALLOWED = (
    ".github/workflows/deploy.yml",
)
_UNTRACKED_LIST = "untracked-allowed"
_TREE_UNMAPPED_LIST = "tree-unmapped"

# Tracked paths an exhaustive tree leaves without a row. A trailing slash
# covers a subtree.
TREE_UNMAPPED = (
    ".gitattributes",
    ".gitignore",
    "README.md",
    "hardware/phantasm/.gitignore",
    "tests/",
)

# Rows a checkout's own repository gitignores, keyed by the directive's name.
CHECKOUT_UNTRACKED_ALLOWED = {
    "daydream": ("node_modules/", "three.js/", "vendor/", "README.md"),
}


# Prose also spells engine headers relative to core/ (`render/shading.h`), so
# every backticked candidate is resolved under this root as well.
_IMPLICIT_PATH_ROOT = PurePosixPath("core")


def _cited(allowlist: str, entry: str) -> str:
    """One citation token, namespaced by allowlist."""
    return f"{allowlist}:{entry}"


def _prefix_allowance(candidate: str, prefixes: tuple[str, ...], namespace: str,
                      used: set[str] | None) -> bool:
    for prefix in prefixes:
        if candidate == prefix.rstrip("/") or (
                prefix.endswith("/") and candidate.startswith(prefix)):
            if used is not None:
                used.add(_cited(namespace, prefix))
            return True
    return False


def _untracked_allowance(candidate: str, used: set[str] | None) -> bool:
    """Reports whether an UNTRACKED_ALLOWED prefix exempts candidate, recording it."""
    return _prefix_allowance(candidate, UNTRACKED_ALLOWED, _UNTRACKED_LIST, used)


def _stale_allowances(entries: set[PurePosixPath], used: set[str],
                      checkouts: dict[str, set[PurePosixPath]] | None = None
) -> list[str]:
    """Names allowlist entries the exemption no longer buys anything for.

    An UNTRACKED_ALLOWED path that became tracked, or a TREE_UNMAPPED path
    that became untracked, is stale. A checkout allowance is judged only
    against a supplied --checkout root.
    """
    stale = []
    for prefix in UNTRACKED_ALLOWED:
        if PurePosixPath(prefix.rstrip("/")) in entries:
            stale.append(f"{prefix} (now tracked)")
        elif _cited(_UNTRACKED_LIST, prefix) not in used:
            stale.append(f"{prefix} (uncited)")
    for prefix in TREE_UNMAPPED:
        entry = _cited(_TREE_UNMAPPED_LIST, prefix)
        if PurePosixPath(prefix.rstrip("/")) not in entries:
            stale.append(f"{entry} (untracked)")
        elif entry not in used:
            stale.append(f"{entry} (uncited)")
    for checkout, prefixes in CHECKOUT_UNTRACKED_ALLOWED.items():
        tracked = (checkouts or {}).get(checkout)
        if tracked is None:
            continue
        for prefix in prefixes:
            entry = _cited(checkout, prefix)
            if PurePosixPath(prefix.rstrip("/")) in tracked:
                stale.append(f"{entry} (now tracked)")
            elif entry not in used:
                stale.append(f"{entry} (uncited)")
    return stale


def _resolved_target(source: PurePosixPath, target: str) -> PurePosixPath | None:
    target = MARKDOWN_ESCAPE_RE.sub(r"\1", target.strip())
    if not target or target.startswith("#"):
        return None
    parsed = urlsplit(target)
    if parsed.scheme or parsed.netloc:
        if parsed.scheme.casefold() not in ("http", "https"):
            return None
        if parsed.netloc.casefold() not in _SELF_REPO_HOSTS:
            return None
        match = _SELF_REPO_PATH_RE.match(unquote(parsed.path))
        if not match:
            return None
        return PurePosixPath(posixpath.normpath(match.group(1)))
    decoded = unquote(parsed.path)
    if not decoded:
        return None
    if decoded.startswith("/"):
        resolved = posixpath.normpath(decoded.lstrip("/"))
    else:
        resolved = posixpath.normpath(posixpath.join(source.parent.as_posix(), decoded))
    return PurePosixPath(resolved)


def _checkout_link(target: str) -> tuple[str, PurePosixPath] | None:
    """Splits a sibling-repository GitHub URL into its checkout name and path."""
    parsed = urlsplit(MARKDOWN_ESCAPE_RE.sub(r"\1", target.strip()))
    if parsed.scheme.casefold() not in ("http", "https"):
        return None
    if parsed.netloc.casefold() not in _SELF_REPO_HOSTS:
        return None
    match = _CHECKOUT_REPO_PATH_RE.match(unquote(parsed.path))
    if not match:
        return None
    return (match.group("checkout"),
            PurePosixPath(posixpath.normpath(match.group("path"))))


def _fragment(target: str) -> str:
    parsed = urlsplit(MARKDOWN_ESCAPE_RE.sub(r"\1", target.strip()))
    return unquote(parsed.fragment)


def _anchor_issue(source: PurePosixPath, line: int, target: str,
                  document: PurePosixPath,
                  anchors: dict[PurePosixPath, set[str]]) -> Issue | None:
    fragment = _fragment(target)
    # Only tracked Markdown has resolvable anchors; a blob line range is not one.
    if not fragment or document not in anchors:
        return None
    if _LINE_FRAGMENT_RE.match(fragment):
        return None
    known = anchors[document]
    if fragment.casefold() in known:
        return None
    where = "this document" if document == source else document.as_posix()
    return Issue(source.as_posix(), line,
                 f"missing anchor {'#' + fragment!r} in {where}")


def _line_pin_issue(source: PurePosixPath, line: int, target: str,
                    document: PurePosixPath) -> Issue | None:
    if not _LINE_FRAGMENT_RE.match(_fragment(target)):
        return None
    return Issue(source.as_posix(), line,
                 f"link target {target!r} pins a line number in "
                 f"{document.as_posix()!r}, which any edit above it moves; "
                 f"link the file and name the symbol in the link text")


def _link_issue(source: PurePosixPath, line: int, target: str,
                entries: set[PurePosixPath],
                anchors: dict[PurePosixPath, set[str]],
                checkouts: dict[str, set[PurePosixPath]] | None = None,
                skipped: set[str] | None = None,
                sibling_anchors: SiblingAnchors | None = None) -> Issue | None:
    sibling = _checkout_link(target)
    if sibling is not None:
        name, path = sibling
        tracked = (checkouts or {}).get(name)
        if tracked is None:
            if skipped is not None:
                skipped.add(name)
            return None
        if path not in tracked:
            return Issue(source.as_posix(), line,
                         f"missing {name} link target {target!r} "
                         f"(resolved to {path.as_posix()!r})")
        issue = _line_pin_issue(source, line, target, path)
        if (issue is None and _fragment(target) and sibling_anchors is not None
                and path.suffix.casefold() in MARKDOWN_SUFFIXES):
            document = PurePosixPath(name) / path
            issue = _anchor_issue(source, line, target, document,
                                  {document: sibling_anchors(name, path)})
        return issue
    resolved = _resolved_target(source, target)
    if resolved is None:
        cleaned = MARKDOWN_ESCAPE_RE.sub(r"\1", target.strip())
        if cleaned.startswith("#"):
            return _anchor_issue(source, line, target, source, anchors)
        return None
    # A target above the root can never resolve on GitHub, whatever a local
    # checkout layout happens to put there.
    if resolved == PurePosixPath("..") or resolved.as_posix().startswith("../"):
        return Issue(source.as_posix(), line,
                     f"link target {target!r} escapes the repository root "
                     f"(resolved to {resolved.as_posix()!r})")
    if source == _README:
        parsed = urlsplit(MARKDOWN_ESCAPE_RE.sub(r"\1", target.strip()))
        if not parsed.scheme and not parsed.netloc and not any(
                resolved.as_posix().startswith(prefix)
                for prefix in README_MIRRORED_PREFIXES):
            return Issue(
                source.as_posix(), line,
                f"README is mirrored into daydream; cite {target!r} with an "
                f"absolute https://github.com/woundedlion/pov/blob/master/"
                f"{resolved.as_posix()} URL")
    if resolved not in entries:
        return Issue(source.as_posix(), line,
                     f"missing repo-relative link target {target!r} "
                     f"(resolved to {resolved.as_posix()!r})")
    return (_line_pin_issue(source, line, target, resolved)
            or _anchor_issue(source, line, target, resolved, anchors))


def _path_span_issue(source: PurePosixPath, line: int, span: str,
                     entries: set[PurePosixPath],
                     used: set[str] | None = None) -> Issue | None:
    """Reports a line-pinned span, a scoped path that is not tracked, or a basename
    several tracked files share; a basename matching no tracked file passes."""
    match = _PATH_SPAN_RE.match(span)
    if not match:
        return None
    candidate = match.group(1)
    if PurePosixPath(candidate).suffix not in _SOURCE_SUFFIXES:
        return None
    if span != candidate:
        return Issue(source.as_posix(), line,
                     f"backticked path {span!r} pins a line number in "
                     f"{candidate!r}, which any edit above it moves; "
                     "name the file and symbol")
    if _untracked_allowance(candidate, used):
        return None
    if "/" not in candidate:
        if source.parent / candidate in entries:
            return None
        matches = sorted(path.as_posix() for path in entries
                         if path.name == candidate)
        if len(matches) > 1:
            return Issue(source.as_posix(), line,
                         f"ambiguous basename {candidate!r}: {', '.join(matches)}")
        return None
    exists = _scoped_path_exists(source, candidate, entries)
    if exists is not False:
        return None
    return Issue(source.as_posix(), line, f"backticked path {candidate!r} does not exist")


def tree_names(rest: str) -> list[str]:
    """Names one tree row draws: its leading token plus any ` / ` siblings."""
    tokens = rest.split()
    if not tokens or not _TREE_NAME_RE.match(tokens[0]):
        return []
    names = [tokens[0]]
    index = 1
    while (index + 1 < len(tokens) and tokens[index] == "/"
           and _TREE_NAME_RE.match(tokens[index + 1])):
        names.append(tokens[index + 1])
        index += 2
    return names


def tree_listed(description: str) -> list[str]:
    """Child stems a directory row's prose enumerates, in the order drawn.

    A group holding anything but bare stems is prose, not a list, and names
    nothing; the row then elides its subtree as an undescribed one does.
    """
    stems = []
    for group in TREE_LIST_RE.findall(description):
        parts = [part.strip() for part in group.split(",")]
        if parts and all(_TREE_STEM_RE.fullmatch(part) for part in parts):
            stems.extend(parts)
    return stems


def tree_stem_paths(directory: str, stem: str,
                     entries: set[PurePosixPath]) -> list[str]:
    """Resolves a prose-named stem to the children it names, suffix and all.

    A stem no child carries resolves to itself, which the existence check then
    reports as the missing path the prose claims.
    """
    matches = sorted(entry.as_posix() for entry in entries
                     if entry.parent.as_posix() == directory
                     and entry.stem == stem)
    return matches or [posixpath.join(directory, stem)]


def tree_entry_exists(candidate: str, entries: set[PurePosixPath],
                      allowed: Callable[[str], bool]) -> bool:
    """Whether a tree row names a tracked or explicitly allowed path."""
    if allowed(candidate):
        return True
    if "*" in candidate or "?" in candidate:
        return any(fnmatch.fnmatchcase(entry.as_posix(), candidate)
                   for entry in entries)
    return PurePosixPath(candidate) in entries


@dataclass(frozen=True)
class TreeDirective:
    checkout: str
    exhaustive: bool


def tree_directive(tag: str) -> TreeDirective | None:
    """Parses `tree [<checkout>] [exhaustive]`; None when the tag is not one."""
    tokens = tag.split()
    if not tokens or tokens[0] != _TREE_TAG:
        return None
    rest = tokens[1:]
    exhaustive = bool(rest) and rest[-1] == _TREE_EXHAUSTIVE
    if exhaustive:
        rest = rest[:-1]
    if len(rest) > 1:
        return None
    return TreeDirective(rest[0] if rest else "", exhaustive)


_REQUIRED_TREES = frozenset({
    (PurePosixPath("README.md"), TreeDirective("", True)),
    (PurePosixPath("README.md"), TreeDirective("daydream", True)),
})


def tree_scope(directive: TreeDirective, entries: set[PurePosixPath],
               checkouts: dict[str, set[PurePosixPath]] | None,
               used: set[str] | None = None
) -> tuple[set[PurePosixPath], Callable[[str], bool], tuple[str, ...]] | None:
    """Resolve a tree directive's paths, allowance and omitted-prefix policy."""
    if directive.checkout:
        target = (checkouts or {}).get(directive.checkout)
        if target is None:
            return None
        allowed = functools.partial(
            _prefix_allowance, prefixes=CHECKOUT_UNTRACKED_ALLOWED.get(directive.checkout, ()),
            namespace=directive.checkout, used=used)
        return target, allowed, ()
    return entries, functools.partial(_untracked_allowance, used=used), TREE_UNMAPPED


def _tree_rows(source: PurePosixPath, fence: Fence,
               entries: set[PurePosixPath]) -> tuple[list[tuple[int, str]],
                                                     list[Issue]]:
    """Resolves a fence's rows to (line, repo-relative path) pairs."""
    rows = []
    issues = []
    explicit: set[str] = set()
    stack: list[str] = []
    # The directory row whose description is still open, and its text so far.
    described: tuple[int, str] | None = None
    words: list[str] = []

    def close() -> None:
        nonlocal described
        if described is not None:
            line_number, directory = described
            rows.extend(
                (line_number, path)
                for stem in tree_listed(" ".join(words))
                for path in tree_stem_paths(directory, stem, entries))
        described = None
        words.clear()

    for line_number, line in fence.body:
        match = TREE_ROW_RE.match(line)
        if not match:
            continuation = described and _TREE_CONT_RE.match(line)
            if continuation:
                words.append(continuation.group("rest"))
            else:
                close()
            continue
        close()
        depth = len(match.group("indent")) // _TREE_INDENT
        names = tree_names(match.group("rest"))
        if not names:
            continue
        if depth > len(stack):
            issues.append(Issue(source.as_posix(), line_number,
                                f"tree row {names[0]!r} is indented past its parent"))
            continue
        parent = "/".join(stack[:depth])
        stack[depth:] = [names[0].rstrip("/")]
        for name in names:
            path = posixpath.join(parent, name.rstrip("/"))
            if path in explicit:
                issues.append(Issue(source.as_posix(), line_number,
                                    f"duplicate tree path {path!r}"))
            explicit.add(path)
            rows.append((line_number, path))
        if names[0].endswith("/"):
            described = (line_number,
                         posixpath.join(parent, names[0].rstrip("/")))
            words = [match.group("rest")]
    close()
    return rows, issues


def _tree_omissions(source: PurePosixPath, fence: Fence,
                    rows: list[tuple[int, str]],
                    entries: set[PurePosixPath],
                    unmapped: tuple[str, ...],
                    used: set[str] | None = None) -> list[Issue]:
    """Reports tracked paths under a drawn directory that no row names.

    The root always lists its children. A subdirectory with no child rows
    summarizes its subtree; one that lists any child must list them all.
    """
    drawn = {""}
    for _, path in rows:
        drawn.add(path)
        drawn.update(parent.as_posix() for parent in PurePosixPath(path).parents
                     if parent != PurePosixPath("."))
    globs = tuple(path for path in drawn if "*" in path or "?" in path)

    def is_drawn(candidate: str) -> bool:
        return candidate in drawn or any(
            fnmatch.fnmatchcase(candidate, pattern) for pattern in globs)

    children: dict[str, set[str]] = {}
    for entry in entries:
        parent = entry.parent.as_posix()
        children.setdefault("" if parent == "." else parent, set()).add(
            entry.as_posix())

    omitted: set[str] = set()
    for directory in drawn:
        siblings = children.get(directory, ())
        if directory and not any(is_drawn(child) for child in siblings):
            continue
        omitted.update(child for child in siblings
                       if not is_drawn(child)
                       and not tree_unmapped(child, unmapped, used))
    return [Issue(source.as_posix(), fence.start,
                  f"tree omits tracked path {path!r}") for path in sorted(omitted)]


def tree_unmapped(candidate: str, prefixes: tuple[str, ...],
                   used: set[str] | None = None) -> bool:
    return _prefix_allowance(candidate, prefixes, _TREE_UNMAPPED_LIST, used)


def _tree_issues(source: PurePosixPath, fences: list[Fence],
                 entries: set[PurePosixPath],
                 used: set[str] | None = None,
                 checkouts: dict[str, set[PurePosixPath]] | None = None,
                 skipped: set[str] | None = None,
                 seen: set[tuple[PurePosixPath, TreeDirective]] | None = None
) -> list[Issue]:
    """Reports drawn tree rows that name a path the drawn repository lacks."""
    issues = []
    for fence in fences:
        if not fence.tag.split():
            continue
        directive = tree_directive(fence.tag)
        if directive is None:
            issues.append(Issue(source.as_posix(), fence.start,
                                f"unknown docs-check directive {fence.tag!r}"))
            continue
        if seen is not None:
            seen.add((source, directive))
        scope = tree_scope(directive, entries, checkouts, used)
        if scope is None:
            if skipped is not None:
                skipped.add(directive.checkout)
            continue
        target, allowed, unmapped = scope
        rows, row_issues = _tree_rows(source, fence, target)
        issues.extend(row_issues)
        issues.extend(
            Issue(source.as_posix(), line_number,
                  f"tree path {candidate!r} does not exist")
            for line_number, candidate in rows
            if not tree_entry_exists(candidate, target, allowed))
        if directive.exhaustive:
            issues.extend(_tree_omissions(source, fence, rows, target,
                                          unmapped, used))
    return issues


def effect_roster(source: str) -> set[str]:
    """Reads literal X(Name) rows from the roster header.

    The optional HS_CHAIN_INTERPRETER_EFFECT(X) row is outside that form.
    """
    return set(_EFFECT_ROSTER_ENTRY_RE.findall(
        (macro_body(source, _EFFECT_ROSTER_MACRO) or "")))


_BRIDGE_BINDINGS = {
    "HolosphereEngine": PurePosixPath("targets/wasm/engine_bindings.h"),
    "ShaderChainBindings": PurePosixPath("targets/wasm/workbench_bindings.h"),
}
_BRIDGE_HEADING = re.compile(r"^ {0,3}###[ \t]+7\.2(?:[ \t]|$)")
_SECTION_HEADING = re.compile(r"^ {0,3}#{1,3}(?:[ \t]+|$)")
_BOUND_METHOD = re.compile(r'\.(?:class_)?function\s*\(\s*"(\w+)"')
_METHOD_SPAN = re.compile(r"^(?:(\w+)\.)?(\w+)\s*\(")
_CPP_DELIMITER = re.compile(r"[()\[\]{};]")
_CPP_CLOSE = {"(": ")", "[": "]", "{": "}"}


def _bridge_registration(source: str, cls: str) -> str | None:
    """Finds the registration statement, ignoring delimiters in literals and comments."""
    masked = CPP_LEXEMES.sub(lambda match: " " * len(match[0]), source)
    start = re.search(rf"\bclass_<\s*{re.escape(cls)}\s*>\s*(?=\()", masked)
    if start is None:
        return None
    closing = []
    for token in _CPP_DELIMITER.finditer(masked, start.end()):
        char = token[0]
        if char in _CPP_CLOSE:
            closing.append(_CPP_CLOSE[char])
        elif char == ";":
            if not closing:
                return split_source(source[start.start():token.end()], script=False)[0]
        elif not closing or closing.pop() != char:
            return None
    return None


def bridge_method_issues(text: str, bindings: dict[str, str]) -> list[Issue]:
    """Checks for missing bridge methods and stale method table entries."""
    visible, _, _ = visible_lines(_README, text)
    start = next((i for i, line in enumerate(visible)
                  if _BRIDGE_HEADING.match(line.masked)), None)
    if start is None:
        return [Issue(_README.as_posix(), 1, "WASM bridge section 7.2 is missing")]
    documented = set()
    table_methods = []
    for line in visible[start + 1:]:
        if _SECTION_HEADING.match(line.masked):
            break
        for span in line.spans:
            if method := _METHOD_SPAN.match(span):
                documented.add(method.groups())
        if line.raw.startswith("|"):
            for _, _, span in code_span_ranges(line.raw.split("|", 2)[1]):
                if method := _METHOD_SPAN.match(span):
                    table_methods.append((line.number, *method.groups()))
    issues = []
    registered = set()
    for cls, source in bindings.items():
        binding = _bridge_registration(source, cls)
        if binding is None:
            issues.append(Issue(_BRIDGE_BINDINGS[cls].as_posix(), 1,
                                f"cannot locate the {cls} registration"))
            continue
        for name in dict.fromkeys(_BOUND_METHOD.findall(binding)):
            registered.update(((cls, name), (None, name)))
            if (cls, name) not in documented and (None, name) not in documented:
                issues.append(Issue(_README.as_posix(), visible[start].number,
                                    f"WASM bridge section omits {cls}.{name}()"))
    for number, cls, name in table_methods:
        if (cls, name) not in registered:
            label = f"{cls}.{name}" if cls else name
            issues.append(Issue(_README.as_posix(), number,
                                f"WASM bridge table lists unregistered method {label}()"))
    return issues


def effect_header_count(entries: set[PurePosixPath]) -> int:
    """Counts headers directly under the effects directory."""
    return sum(entry.parent == EFFECTS_DIR and entry.suffix == ".h" for entry in entries)


def roster_counts(roster: set[str], playlist: set[str], products: set[str]) -> dict[str, int]:
    """Maps each documented roster to its size."""
    return {"HS_EFFECT_LIST": len(roster),
            _PLAYLIST: len(playlist),
            "HS_SHADER_PRODUCT_GROUP": len(products)}


def effects_row_issues(text: str, entries: set[PurePosixPath],
                       roster: set[str] | None) -> list[Issue]:
    """Checks the summary row's header and effect counts against the tree."""
    headers = effect_header_count(entries)
    issues = []
    matched = False
    diagram_matched = False
    for number, line in enumerate(text.splitlines(), 1):
        diagram = EFFECTS_DIAGRAM_RE.search(line)
        if diagram:
            diagram_matched = True
            drawn = int(diagram.group("effects"))
            if roster is None:
                issues.append(Issue(
                    _README.as_posix(), number,
                    f"architecture diagram claims {drawn} effects, but "
                    f"{EFFECT_ROSTER_SOURCE} defines no HS_EFFECT_LIST to "
                    f"check it against"))
            elif drawn != len(roster):
                issues.append(Issue(
                    _README.as_posix(), number,
                    f"architecture diagram claims {drawn} effects, "
                    f"HS_EFFECT_LIST names {len(roster)}"))
        match = EFFECTS_ROW_RE.search(line)
        if not match:
            continue
        matched = True
        drawn_headers = int(match.group("headers"))
        if drawn_headers != headers:
            issues.append(Issue(
                _README.as_posix(), number,
                f"effects/ row claims {drawn_headers} headers, "
                f"the tracked tree has {headers}"))
        drawn_effects = int(match.group("effects"))
        if roster is None:
            issues.append(Issue(
                _README.as_posix(), number,
                f"effects/ row claims {drawn_effects} effects, but "
                f"{EFFECT_ROSTER_SOURCE} defines no HS_EFFECT_LIST to "
                f"check it against"))
        elif drawn_effects != len(roster):
            issues.append(Issue(
                _README.as_posix(), number,
                f"effects/ row claims {drawn_effects} effects, "
                f"HS_EFFECT_LIST names {len(roster)}"))
    if not matched:
        issues.append(Issue(
            _README.as_posix(), 1,
            "no effects/ summary row, so its counts go unchecked"))
    if not diagram_matched:
        issues.append(Issue(
            _README.as_posix(), 1,
            "no effects/ architecture-diagram row, so its effect count goes "
            "unchecked"))
    return issues


def doxyfile_predefined(text: str) -> list[tuple[int, str]]:
    """Macro names the Doxyfile's PREDEFINED tag defines, with their line numbers."""
    names: list[tuple[int, str]] = []
    for number, entry in doxyfile_entries(text, "PREDEFINED"):
        name = _PREDEFINED_NAME_RE.match(entry.strip('"'))
        if name:
            names.append((number, name.group()))
    return names


def unreferenced_predefined(root: Path, sources: list[PurePosixPath],
                            names: set[str]) -> set[str]:
    """Subset of names absent from code in the supplied sources."""
    pending = set(names) - _PREDEFINED_UNREFERENCED_ALLOWED
    if not pending:
        return pending
    pattern = re.compile(
        r"\b(" + "|".join(re.escape(name) for name in sorted(pending)) + r")\b")
    for relative in sources:
        try:
            text = root.joinpath(*relative.parts).read_text(
                encoding="utf-8", errors="replace")
        except OSError:
            continue
        code, _ = split_source(text, script=False)
        pending.difference_update(
            match.group(1) for match in pattern.finditer(code))
        if not pending:
            break
    return pending


def doxyfile_predefined_issues(predefined: list[tuple[int, str]],
                               unreferenced: set[str]) -> list[Issue]:
    """Reports PREDEFINED names that guard nothing, and a tag that parsed empty."""
    path = _DOXYFILE.as_posix()
    if not predefined:
        return [Issue(path, 1, "no PREDEFINED tag, so its macro names go "
                               "unchecked")]
    return [Issue(path, number,
                  f"PREDEFINED defines {name}, which no tracked C/C++ source "
                  f"names")
            for number, name in predefined if name in unreferenced]


def phantasm_roster(source: str) -> set[str]:
    """Returns the effect names of the playlist's show rows."""
    return set(playlist_shows(source))


def shader_product_group(source: str) -> set[str]:
    """Returns the effect names in HS_SHADER_PRODUCT_GROUP."""
    return set(_EFFECT_ROSTER_ENTRY_RE.findall(
        (macro_body(source, _PRODUCT_GROUP_MACRO) or "")))


def claimed_count(token: str) -> int | None:
    """The count a prose claim spells, in digits or English number words."""
    digits = token.replace(",", "")
    if digits.isdigit():
        return int(digits)
    total = 0
    for part in token.casefold().split("-"):
        if part not in _NUMBER_WORDS:
            return None
        total += _NUMBER_WORDS[part]
    return total


def roster_claim_issues(sources: dict[PurePosixPath, str], roster: set[str],
                        playlist: set[str],
                        products: set[str]) -> list[Issue]:
    """Checks prose roster cardinalities against their source macros."""
    if not playlist:
        return [Issue(PHANTASM_PLAYLIST_SOURCE.as_posix(), 1,
                      "no show rows, so every playlist count "
                      "restated in prose goes unchecked")]
    if not products:
        return [Issue(EFFECT_ROSTER_SOURCE.as_posix(), 1,
                      "no HS_SHADER_PRODUCT_GROUP, so every product count "
                      "restated in prose goes unchecked")]
    counts = roster_counts(roster, playlist, products)
    issues = []
    for document, pattern, macro, subject in CARDINALITY_CLAIMS:
        expected = counts[macro]
        text = sources.get(PurePosixPath(document), "")
        matched = False
        for number, line in enumerate(text.splitlines(), 1):
            for match in pattern.finditer(line):
                matched = True
                claimed = claimed_count(match.group(1))
                if claimed is None:
                    issues.append(Issue(
                        document, number,
                        f"{subject} is stated as {match.group(1)!r}, "
                        "which is not a count"))
                elif claimed != expected:
                    issues.append(Issue(
                        document, number,
                        f"{subject} is stated as {claimed}, "
                        f"{macro} names {expected}"))
        if not matched:
            issues.append(Issue(document, 1,
                                f"no statement of {subject}, so it goes "
                                f"unchecked"))
    return issues


def composed_roster_issues(root: Path, effects_text: str,
                           entries: set[PurePosixPath],
                           products: set[str]) -> list[Issue]:
    """Checks the composed-effect roster table against each row's effect header
    (its PRESET_IDS size) and against HS_SHADER_PRODUCT_GROUP's membership."""
    issues = []
    rows: dict[str, tuple[int, int]] = {}
    for number, line in enumerate(effects_text.splitlines(), 1):
        match = _COMPOSED_ROSTER_ROW_RE.match(line)
        if not match:
            continue
        effect = match.group("effect")
        if effect in rows:
            issues.append(Issue(_EFFECTS_REFERENCE, number,
                                f"composed roster lists {effect} twice"))
            continue
        rows[effect] = (number, int(match.group("presets")))
    if not rows:
        return [Issue(_EFFECTS_REFERENCE, 1,
                      "no composed-effect roster table, so its preset counts "
                      "go unchecked")]
    for effect, (number, claimed) in rows.items():
        header = EFFECTS_DIR / f"{effect}.h"
        if header not in entries:
            issues.append(Issue(
                _EFFECTS_REFERENCE, number,
                f"composed roster names {header.as_posix()}, which is not "
                "tracked"))
            continue
        try:
            text = root.joinpath(*header.parts).read_text(encoding="utf-8")
        except (OSError, UnicodeError) as error:
            issues.append(Issue(header.as_posix(), 1,
                                f"cannot read as UTF-8: {error}"))
            continue
        declared = _PRESET_IDS_RE.search(split_source(text, script=False)[0])
        if not declared:
            issues.append(Issue(
                _EFFECTS_REFERENCE, number,
                f"composed roster claims {claimed} presets for {effect}, "
                "which declares no PRESET_IDS"))
        elif int(declared.group(1)) != claimed:
            issues.append(Issue(
                _EFFECTS_REFERENCE, number,
                f"{effect} presets stated as {claimed}, PRESET_IDS holds "
                f"{declared.group(1)}"))
    for effect in sorted(products - rows.keys()):
        issues.append(Issue(
            _EFFECTS_REFERENCE, 1,
            f"composed roster omits {effect}, which HS_SHADER_PRODUCT_GROUP "
            "names"))
    for effect in sorted(rows.keys() - products):
        issues.append(Issue(
            _EFFECTS_REFERENCE, rows[effect][0],
            f"composed roster lists {effect}, which HS_SHADER_PRODUCT_GROUP "
            "does not name"))
    return issues


# Every backticked symbol in a C/C++ comment must occur in this repository's
# tracked code. Generated, vendored and script comments are not
# scanned; generated and vendored code is still indexed.
SYMBOL_COMMENT_SUFFIXES = frozenset({".c", ".cc", ".cpp", ".h", ".hpp", ".inl",
                                     ".ino"})
SCRIPT_SUFFIXES = frozenset({".cjs", ".js", ".mjs", ".mts", ".ts"})
SYMBOL_COMMENT_EXCLUDED_RE = re.compile(
    r"^core/vendor/FastNoiseLite\.h$|effects_legacy|" + generated_path_pattern("^"))
# Other tracked text whose every word counts as code.
_SYMBOL_INDEX_SUFFIXES = frozenset({
    "", ".cmake", ".def", ".in", ".ini", ".json", ".ld", ".py", ".sh",
    ".toml", ".yaml", ".yml",
})
_SYMBOL_INDEX_NAMES = frozenset({"CMakeLists.txt", "justfile"})
# Names libraries, toolchains and runtimes own; a chain rooted at one, or a
# name with one of the prefixes, is never looked up.
EXTERNAL_SYMBOL_ROOTS = frozenset({
    "Array", "Atomics", "JSON", "Math", "Number", "Object", "Promise",
    "WebAssembly", "console", "document", "emscripten", "navigator",
    "performance", "std", "window",
})
EXTERNAL_SYMBOL_PREFIXES = ("__",)
# Single external names the code never spells.
EXTERNAL_SYMBOLS = frozenset({
    "seconds16",  # FastLED
})

_SCRIPT_LEXEME_RE = re.compile(
    r"(?P<comment>//[^\n]*|/\*.*?\*/)"
    r"|\"(?:\\.|[^\"\\\n])*\"|'(?:\\.|[^'\\\n])*'"
    r"|`(?:\\.|[^`\\])*`"
    # A slash after an operator or opening bracket starts a regex literal.
    r"|(?<=[(,=:\[!&|?{};])[ \t]*/(?![/*])"
    r"(?:\\.|\[(?:\\.|[^\]\\\n])*\]|[^/\\\n\[])+/", re.DOTALL)
_WORD_RE = re.compile(r"[A-Za-z_$][\w$]*")
_SPAN_STRING_RE = re.compile(r"\"(?:\\.|[^\"\\])*\"|'(?:\\.|[^'\\])*'")
_SYMBOL_CHAIN_RE = re.compile(
    r"(?<![\w$])~?[A-Za-z_]\w*(?:(?:::|\.|->)~?[A-Za-z_]\w*)*")
_SYMBOL_PART_RE = re.compile(r"[A-Za-z_]\w*")
_CAMEL_RE = re.compile(r"[a-z][a-z0-9]*(?:[A-Z][a-z0-9]*)+")
_PASCAL_RE = re.compile(r"[A-Z][a-z0-9]+(?:[A-Z][a-z0-9]*)*")
_SCREAMING_RE = re.compile(r"[A-Z][A-Z0-9_]*[A-Z0-9]")
# A spaced binary operator makes a span an expression.
_SPAN_EXPRESSION_RE = re.compile(r"\s(?:[-+*/%^<>=]|[=!<>]=|&&|\|\||<<|>>)\s")
_COMMENT_PATH_RE = re.compile(r"^[\w.\-]+(?:/[\w.\-]+)+/?$")


def split_source(text: str, script: bool) -> tuple[str, list[tuple[int, str]]]:
    """Separates code from comments: the code text with every comment
    removed, and each comment's text with the line it starts on."""
    lexemes = _SCRIPT_LEXEME_RE if script else CPP_LEXEMES
    code = []
    comments = []
    position = 0
    line = 1
    for match in lexemes.finditer(text):
        if match.group("comment") is None:
            continue
        code.append(text[position:match.start()])
        line += text.count("\n", position, match.start())
        comments.append((line, match.group("comment")))
        line += match.group("comment").count("\n")
        code.append("\n")
        position = match.end()
    code.append(text[position:])
    return "".join(code), comments


def is_symbol_like(name: str) -> bool:
    """Whether a backticked word is spelled as code rather than as prose:
    snake, SCREAMING, camel or Pascal case, or an acronym."""
    if name.startswith(EXTERNAL_SYMBOL_PREFIXES) or name in EXTERNAL_SYMBOLS:
        return False
    return bool("_" in name.strip("_") or _CAMEL_RE.fullmatch(name)
                or _PASCAL_RE.fullmatch(name) or _SCREAMING_RE.fullmatch(name))


def span_symbols(span: str) -> list[str]:
    """The code-spelled names a backticked comment span claims exist.

    An expression's operands and a call's arguments are placeholders, not
    claims, so neither is checked; the called name is, whatever its case.
    """
    span = _SPAN_STRING_RE.sub(" ", span)
    if _SPAN_EXPRESSION_RE.search(span):
        return []
    names = []
    for chain in _SYMBOL_CHAIN_RE.finditer(span):
        prefix = span[:chain.start()]
        if sum(prefix.count(open_) - prefix.count(close)
               for open_, close in ("()", "[]", "{}")) > 0:
            continue
        parts = _SYMBOL_PART_RE.findall(chain.group())
        if parts[0] in EXTERNAL_SYMBOL_ROOTS:
            continue
        called = span.startswith("(", chain.end())
        names.extend(part for part in parts
                     if is_symbol_like(part) or (
                         called and part == parts[-1]
                         and part not in EXTERNAL_SYMBOLS))
    return names


def _read_tracked(root: Path, paths: list[PurePosixPath]) -> dict[PurePosixPath, str]:
    """Tracked text by path from the working tree."""
    texts = {}
    for relative in paths:
        try:
            texts[relative] = root.joinpath(*relative.parts).read_text(
                encoding="utf-8-sig", errors="replace")
        except OSError:
            continue
    return texts


def symbol_sources(root: Path, entries: set[PurePosixPath]) -> dict[PurePosixPath, str]:
    """The tracked files whose words count as code, read from root."""
    directories = {parent for entry in entries for parent in entry.parents}
    return _read_tracked(root, sorted(
        entry for entry in entries - directories
        if entry.suffix in SYMBOL_COMMENT_SUFFIXES | SCRIPT_SUFFIXES
        | _SYMBOL_INDEX_SUFFIXES or entry.name in _SYMBOL_INDEX_NAMES))


def _comment_paragraphs(text: str, comments: list[tuple[int, str]]
                        ) -> Iterator[tuple[int, str]]:
    """Yields comment paragraphs with their opening line numbers."""
    source_lines = text.split("\n")
    lines = []
    start = 0
    previous_line = 0
    previous_standalone = False
    for line, comment in comments:
        line_comment = comment.startswith("//")
        standalone = line_comment and source_lines[line - 1].lstrip().startswith("//")
        if lines and not (standalone and previous_standalone and line == previous_line + 1):
            yield start, "\n".join(lines)
            lines.clear()
        body = (comment[2:].removeprefix("/") if line_comment else comment[2:-2])
        for offset, raw in enumerate(body.split("\n")):
            content = raw.strip()
            if not line_comment:
                content = content.removeprefix("*").lstrip()
            if content:
                if not lines:
                    start = line + offset
                lines.append(content)
            elif lines:
                yield start, "\n".join(lines)
                lines.clear()
        previous_standalone = standalone
        previous_line = line
    if lines:
        yield start, "\n".join(lines)


def scan_symbols(sources: dict[PurePosixPath, str]
                 ) -> tuple[set[str], list[tuple[PurePosixPath, int, str]]]:
    """Code words and comment spans of sources.

    The words are every word outside the comments of C/C++ and script
    sources, and every word of any other source. The spans are the backticked
    spans in the comments of scanned C/C++ sources, by line.
    """
    words: set[str] = set()
    spans = []
    for relative, text in sources.items():
        if relative.suffix not in SYMBOL_COMMENT_SUFFIXES | SCRIPT_SUFFIXES:
            words.update(_WORD_RE.findall(text))
            continue
        code, found = split_source(text, relative.suffix in SCRIPT_SUFFIXES)
        words.update(_WORD_RE.findall(code))
        if (relative.suffix not in SYMBOL_COMMENT_SUFFIXES
                or SYMBOL_COMMENT_EXCLUDED_RE.search(relative.as_posix())):
            continue
        for line, paragraph in _comment_paragraphs(text, found):
            spans.extend((relative, line + paragraph.count("\n", 0, start),
                          span.replace("\n", " "))
                         for start, _, span in code_span_ranges(paragraph))
    return words, spans


def _scoped_path_exists(source: PurePosixPath, candidate: str,
                        entries: set[PurePosixPath]) -> bool | None:
    """Whether a scoped repo path is tracked; None outside tracked roots."""
    in_scope = False
    for base in (PurePosixPath(""), _IMPLICIT_PATH_ROOT, source.parent):
        resolved = PurePosixPath(posixpath.normpath(
            posixpath.join(base.as_posix(), candidate)))
        common = 0
        for resolved_part, base_part in zip(resolved.parts, base.parts):
            if resolved_part != base_part:
                break
            common += 1
        scope = PurePosixPath(*resolved.parts[:common + 1])
        if scope not in entries:
            continue
        in_scope = True
        if resolved in entries:
            return True
    return False if in_scope else None


def _comment_path_exists(source: PurePosixPath, candidate: str,
                         entries: set[PurePosixPath]) -> bool | None:
    """Whether a comment path is tracked; None when its root is untracked."""
    candidate = candidate.rstrip("/")
    if "/" not in candidate:
        return any(entry.name == candidate for entry in entries)
    return _scoped_path_exists(source, candidate, entries)


def symbol_reference_issues(spans: list[tuple[PurePosixPath, int, str]],
                            words: set[str],
                            entries: set[PurePosixPath]) -> list[Issue]:
    """Reports untracked comment paths and names absent from the code."""
    issues = []
    for source, line, span in spans:
        path = _PATH_SPAN_RE.match(span)
        if path and (_COMMENT_PATH_RE.match(path.group(1)) or PurePosixPath(
                path.group(1)).suffix in _SOURCE_SUFFIXES):
            if span != path.group(1):
                issues.append(Issue(source.as_posix(), line,
                                    f"comment path {span!r} pins a line number in "
                                    f"{path.group(1)!r}, which any edit above it moves; "
                                    "name the file and symbol"))
                continue
            exists = _comment_path_exists(source, path.group(1), entries)
            if exists is False:
                issues.append(Issue(source.as_posix(), line,
                                    f"comment names path {path.group(1)!r}, "
                                    "which is not tracked"))
            if exists is not None:
                continue
        issues.extend(Issue(source.as_posix(), line,
                            f"comment names `{name}`, which no code spells")
                      for name in span_symbols(span) if name not in words)
    return issues


def check_text(source: PurePosixPath, text: str,
               entries: set[PurePosixPath],
               anchors: dict[PurePosixPath, set[str]] | None = None,
               used: set[str] | None = None,
               checkouts: dict[str, set[PurePosixPath]] | None = None,
               skipped: set[str] | None = None,
               seen_trees: set[tuple[PurePosixPath, TreeDirective]] | None = None,
               sibling_anchors: SiblingAnchors | None = None) -> list[Issue]:
    visible, fences, issues = visible_lines(source, text)
    issues.extend(_tree_issues(source, fences, entries, used, checkouts, skipped,
                               seen_trees))
    # The source's own anchors always resolve; cross-document ones need the
    # repository-wide map check_repository builds.
    anchors = dict(anchors or {})
    anchors[source] = collect_anchors(visible)

    definitions: dict[str, tuple[str, int]] = {}
    body_lines = []
    for line in visible:
        for span in line.spans:
            issue = _path_span_issue(source, line.number, span, entries, used)
            if issue:
                issues.append(issue)
        match = REFERENCE_DEFINITION_RE.match(line.masked)
        if not match:
            body_lines.append((line.number, line.masked))
            continue
        target = link_destination(match.group(2))
        if target is not None:
            definitions.setdefault(
                normalize_label(match.group(1)), (target, line.number))

    for target, line_number in definitions.values():
        issue = _link_issue(source, line_number, target, entries, anchors,
                            checkouts, skipped, sibling_anchors)
        if issue:
            issues.append(issue)

    for start, paragraph in link_paragraphs(body_lines):
        destinations, references = inline_links(paragraph, start)
        for line_number, target in destinations:
            issue = _link_issue(source, line_number, target, entries, anchors,
                                checkouts, skipped, sibling_anchors)
            if issue:
                issues.append(issue)
        for line_number, reference in references:
            if reference not in definitions:
                issues.append(Issue(source.as_posix(), line_number,
                                    f"undefined reference link [{reference}]"))
    return sorted(issues)


def tracked_entries(root: Path, revision: str | None = None
                     ) -> tuple[list[PurePosixPath], set[PurePosixPath]]:
    listing = (["ls-tree", "-r", "--name-only", "-z", revision]
               if revision else ["ls-files", "-z"])
    files = [PurePosixPath(name) for name in git_nul_list(root, *listing)]
    entries = set(files)
    for file_path in files:
        entries.update(parent for parent in file_path.parents
                       if parent != PurePosixPath("."))
    markdown = sorted(path for path in files
                      if path.suffix.casefold() in MARKDOWN_SUFFIXES)
    return markdown, entries


def _checkout_anchors(root: Path, revision: str | None,
                      path: PurePosixPath) -> set[str]:
    """Anchors of one checkout document, at `revision` or in the worktree."""
    if revision:
        data = subprocess.run(
            git_command(root, "show", f"{revision}:{path.as_posix()}"),
            check=True, stdout=subprocess.PIPE,
            timeout=GIT_TIMEOUT_SECONDS).stdout
    else:
        data = root.joinpath(*path.parts).read_bytes()
    return collect_anchors(visible_lines(path, data.decode("utf-8-sig"))[0])


def check_repository(
        root: Path, checkout_roots: dict[str, Path] | None = None,
        skipped: set[str] | None = None,
        checkout_revisions: dict[str, str] | None = None
) -> tuple[list[PurePosixPath], list[Issue], list[str]]:
    markdown, entries = tracked_entries(root)
    checkouts = {name: tracked_entries(path, (checkout_revisions or {}).get(name))[1]
                 for name, path in (checkout_roots or {}).items()}
    issues = []
    used: set[str] = set()
    sources: dict[PurePosixPath, str] = {}
    for relative in markdown:
        path = root.joinpath(*relative.parts)
        try:
            # utf-8-sig: a leading BOM would otherwise ride on the first line
            # and hide a directive or a fence.
            sources[relative] = path.read_text(encoding="utf-8-sig")
        except (OSError, UnicodeError) as error:
            issues.append(Issue(relative.as_posix(), 1,
                                f"cannot read tracked Markdown as UTF-8: {error}"))

    # Anchors first: a link may point at a heading in any other tracked document.
    anchors = {relative: collect_anchors(visible_lines(relative, text)[0])
               for relative, text in sources.items()}
    seen_trees: set[tuple[PurePosixPath, TreeDirective]] = set()

    @functools.cache
    def sibling_anchors(name: str, path: PurePosixPath) -> set[str]:
        return _checkout_anchors(checkout_roots[name],
                                 (checkout_revisions or {}).get(name), path)

    for relative, text in sources.items():
        issues.extend(check_text(relative, text, entries, anchors, used,
                                 checkouts, skipped, seen_trees,
                                 sibling_anchors))
    if sources:
        for source, directive in sorted(
                _REQUIRED_TREES - seen_trees,
                key=lambda item: (item[0], item[1].checkout,
                                  item[1].exhaustive)):
            tag = " ".join(filter(None, (
                _TREE_TAG, directive.checkout,
                _TREE_EXHAUSTIVE if directive.exhaustive else "")))
            issues.append(Issue(
                source.as_posix(), 1,
                f"required docs-check directive {tag!r} is missing, so its "
                "tree goes unchecked"))
    readme_text = sources.get(_README, "")
    roster_claimed = bool(
        EFFECTS_ROW_RE.search(readme_text)
        or EFFECTS_DIAGRAM_RE.search(readme_text)
        or any(macro == "HS_EFFECT_LIST"
               and pattern.search(sources.get(PurePosixPath(document), ""))
               for document, pattern, macro, _ in CARDINALITY_CLAIMS))
    if EFFECT_ROSTER_SOURCE in entries:
        try:
            header = root.joinpath(
                *EFFECT_ROSTER_SOURCE.parts).read_text(encoding="utf-8")
        except (OSError, UnicodeError):
            header = ""
        roster = effect_roster(header)
        issues.extend(effects_row_issues(
            readme_text, entries, roster or None))
        try:
            playlist_header = root.joinpath(
                *PHANTASM_PLAYLIST_SOURCE.parts).read_text(encoding="utf-8")
        except (OSError, UnicodeError):
            playlist_header = ""
        products = shader_product_group(header)
        issues.extend(roster_claim_issues(
            sources, roster, phantasm_roster(playlist_header), products))
        if products:
            issues.extend(composed_roster_issues(
                root, sources.get(PurePosixPath(_EFFECTS_REFERENCE), ""),
                entries, products))
    elif roster_claimed:
        issues.append(Issue(
            EFFECT_ROSTER_SOURCE.as_posix(), 1,
            "tracked documentation states effect-roster cardinalities, but "
            f"{EFFECT_ROSTER_SOURCE} is not tracked"))
    if _README in sources:
        bindings = {}
        visible, _, _ = visible_lines(_README, sources[_README])
        bridge_expected = (any(_BRIDGE_HEADING.match(line.masked) for line in visible)
                           or any(path in entries for path in _BRIDGE_BINDINGS.values()))
        for cls, relative in _BRIDGE_BINDINGS.items():
            if relative not in entries:
                if bridge_expected:
                    issues.append(Issue(relative.as_posix(), 1,
                                        f"{cls} binding header is not tracked"))
                continue
            try:
                bindings[cls] = root.joinpath(*relative.parts).read_text(encoding="utf-8")
            except (OSError, UnicodeError) as error:
                issues.append(Issue(relative.as_posix(), 1, f"cannot read as UTF-8: {error}"))
        if bindings:
            issues.extend(bridge_method_issues(sources[_README], bindings))
    if _DOXYFILE in entries:
        try:
            doxyfile = root.joinpath(*_DOXYFILE.parts).read_text(encoding="utf-8")
        except (OSError, UnicodeError) as error:
            issues.append(Issue(_DOXYFILE.as_posix(), 1,
                                f"cannot read as UTF-8: {error}"))
        else:
            predefined = doxyfile_predefined(doxyfile)
            issues.extend(doxyfile_predefined_issues(
                predefined,
                unreferenced_predefined(
                    root,
                    sorted(entry for entry in entries
                           if entry.suffix in _DOXYGEN_SOURCE_SUFFIXES),
                    {name for _, name in predefined})))
    issues.extend(repository_symbol_issues(root, entries))
    return markdown, sorted(issues), _stale_allowances(entries, used, checkouts)


def repository_symbol_issues(root: Path, entries: set[PurePosixPath]) -> list[Issue]:
    """Checks this repository's comment names against its own code."""
    sources = symbol_sources(root, entries)
    selected = [relative for relative in sources
                if relative.suffix in SYMBOL_COMMENT_SUFFIXES]
    if selected and not any(
            not SYMBOL_COMMENT_EXCLUDED_RE.search(relative.as_posix())
            for relative in selected):
        return [Issue(selected[0].as_posix(), 1,
                      "every tracked C/C++ source is excluded from the comment "
                      "symbol scan, so its references go unchecked")]
    words, spans = scan_symbols(sources)
    return symbol_reference_issues(spans, words, entries)


def retired_term_issues(root: Path, terms: list[str]) -> list[Issue]:
    """Locate retired wording across wrapped prose and comments in tracked UTF-8 text."""
    separator = r"(?:\s*\n[ \t]*(?:[/*#>]+[ \t]+)+|\s+)"
    patterns = [(term, re.compile(separator.join(map(re.escape, term.casefold().split()))))
                for term in terms]
    _, entries = tracked_entries(root)
    issues = []
    for relative in sorted(entries):
        path = root.joinpath(*relative.parts)
        if not path.is_file():
            continue
        data = path.read_bytes()
        if b"\0" in data:
            continue
        try:
            text = data.decode("utf-8-sig")
        except UnicodeDecodeError:
            continue
        lines = text.splitlines()
        folded = "\n".join(lines).casefold()
        for term, pattern in patterns:
            number, position = 1, 0
            for match in pattern.finditer(folded):
                number += folded.count("\n", position, match.start())
                position = match.start()
                issues.append(Issue(relative.as_posix(), number,
                                    f"retired wording {term!r}: {lines[number - 1].strip()}"))
    return sorted(issues)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Check tracked Markdown fences and repository links.")
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--sync", action="store_true",
                        help="refresh repository maps and derived counts before checking")
    parser.add_argument("--retired-term", action="append", default=[], metavar="TEXT",
                        help="reject literal old behavior wording in tracked text; repeat for each phrase")
    parser.add_argument("--auto-checkout", action="store_true",
                        help="use locally available pinned Daydream; fail if unavailable (pass --checkout or --skip-checkout daydream)")
    parser.add_argument(
        "--checkout", action="append", default=[], metavar="NAME=PATH",
        help="root of a sibling checkout a `tree <NAME>` fence draws")
    parser.add_argument(
        "--skip-checkout", action="append", default=[], metavar="NAME",
        help="accept `tree <NAME>` fences unvalidated; without it a fence "
             "naming a checkout given no --checkout root fails")
    args = parser.parse_args(argv)
    if any(not term.strip() for term in args.retired_term):
        parser.error("--retired-term must contain non-whitespace text")

    checkout_roots = {}
    for option in args.checkout:
        name, separator, path = option.partition("=")
        if not separator or not name or not path:
            parser.error(f"--checkout expects NAME=PATH, got {option!r}")
        checkout_root = Path(path).resolve()
        if not checkout_root.is_dir():
            parser.error(f"--checkout root for {name!r} is not a directory: "
                         f"{checkout_root}")
        checkout_roots[name] = checkout_root

    skipped: set[str] = set()
    try:
        revisions = {}
        if args.sync or args.auto_checkout or checkout_roots:
            import docs_sync
            if (args.auto_checkout and "daydream" not in checkout_roots
                    and "daydream" not in args.skip_checkout):
                checkout = docs_sync.discover_daydream(args.root.resolve())
                if checkout is None:
                    raise ValueError("pinned daydream checkout unavailable; supply --checkout daydream=PATH")
                else:
                    checkout_roots["daydream"] = checkout
            revisions = docs_sync.checkout_revisions(checkout_roots)
            if args.sync:
                docs_sync.sync_repository(args.root.resolve(), checkout_roots, revisions)
        markdown, issues, stale = check_repository(
            args.root.resolve(), checkout_roots, skipped, revisions)
        if args.retired_term:
            issues.extend(retired_term_issues(args.root.resolve(), args.retired_term))
    except (OSError, subprocess.SubprocessError, UnicodeError, ValueError) as error:
        print(f"[docs-check] tooling error: {error}", file=sys.stderr)
        return 2
    # An unvalidated tree fence or sibling link is not a pass unless
    # --skip-checkout names its checkout; the verdict line says so either way.
    unvalidated = skipped - set(args.skip_checkout)
    # Warning only: a name that skips nothing is a stale exemption.
    unused_skips = sorted(set(args.skip_checkout) - skipped)
    if unused_skips:
        print(f"::warning::--skip-checkout names no unvalidated tree fence "
              f"or link: {', '.join(unused_skips)}")
    if skipped:
        print(f"::{'error' if unvalidated else 'warning'}::tree fences and "
              f"sibling links NOT validated - no --checkout root for: "
              f"{', '.join(sorted(skipped))}")
    # Warning only: stale allowlist entries.
    if markdown and stale:
        print("::warning::allowlists in tools/docs_check.py are stale - "
              f"drop these entries: {', '.join(stale)}")
    if issues:
        for issue in issues:
            print(issue)
        print(f"[docs-check] FAIL - {len(issues)} issue(s)", file=sys.stderr)
        return 1
    # Zero tracked Markdown (wrong --root, no git) would certify nothing.
    if not markdown:
        print(f"[docs-check] tooling error: no tracked Markdown under "
              f"{args.root.resolve()}", file=sys.stderr)
        return 2
    if unvalidated:
        print(f"[docs-check] FAIL - checkouts unvalidated: "
              f"{', '.join(sorted(unvalidated))} - pass --checkout NAME=PATH, or "
              f"--skip-checkout NAME to accept them unvalidated", file=sys.stderr)
        return 1
    note = (f"; checkouts NOT validated: {', '.join(sorted(skipped))}"
            if skipped else "")
    print(f"[docs-check] PASS - {len(markdown)} tracked Markdown file(s){note}")
    return 0


if __name__ == "__main__":
    sys.stdout.reconfigure(errors="replace")
    raise SystemExit(main())
