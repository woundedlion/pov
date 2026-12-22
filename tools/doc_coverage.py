#!/usr/bin/env python3
"""Fail when a Doxygen input symbol has no documentation comment.

The published Doxyfile sets EXTRACT_ALL, which silences doxygen's
undocumented-member warnings. This gate reruns doxygen with EXTRACT_ALL off,
drops the exempt symbol classes below, and reports each remaining source
location once (a template's member warns once per instantiation). Among
private members, Doxygen extracts documented virtual methods only. It skips
global symbols in files with no `@file` block, so the gate checks file blocks.
A source scan checks empty structs and concepts for a preceding doc comment.
The XML output identifies user-written no-argument constructors omitted from the
warning log. Enumerator descriptions require source review.
"""

from __future__ import annotations

import argparse
import fnmatch
import html
import os
import re
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET
from dataclasses import dataclass
from pathlib import Path

from git_files import git_nul_list

ROOT = Path(__file__).resolve().parents[1]

_WARNING_RE = re.compile(
    r"^(?P<path>.+?):(?P<line>\d+): warning: "
    r"(?:Member (?P<member>.+?) \((?P<kind>[\w ]+)\) of (?:\w+ )+(?P<scope>.+?)"
    r"|Compound (?P<compound>.+?)) is not documented\.$")
_ANY_WARNING_RE = re.compile(r"^(?P<path>.+?):(?P<line>\d+): warning: (?P<text>.*)$")

# Members every Pullback::Interp::Op operator model declares; the contract is
# documented once on the namespace.
OPERATOR_CONTRACT = frozenset({
    "ID", "NAME", "Input", "Output", "Params", "Prepared", "State",
    "TOPOLOGY", "FIELDS", "EDGE_DISTANCE_AVAILABLE", "ORACLE", "METRICS",
    "APPROXIMATE", "init", "prepare", "run", "advance", "validate_frame",
    "project",
})

# `Pullback::Spec` fields an effect's spec overrides; documented on the base.
SPEC_FIELDS = frozenset({
    "PROJECTION", "TRANSFER", "COVERAGE", "FIELD_COVERAGE", "HARMONY", "HUE",
    "BRIGHTNESS", "PROJECTION_MOTION", "SURFACE_PLACEMENT", "LensPolicy",
    "MODULATION", "MODULATION_EVALUATION", "TEMPORAL", "DODECAHEDRAL_CACHE",
})

CONTAINER_ALIASES = frozenset({
    "value_type", "size_type", "difference_type", "reference",
    "const_reference", "pointer", "const_pointer", "iterator",
    "const_iterator",
})

_DEFAULTED_RE = re.compile(r"=\s*(?:default|delete)\s*$")
# Test-module entry point boilerplate.
_MODULE_ENTRY_RE = re.compile(r"run_\w+_tests")


@dataclass(frozen=True)
class Undocumented:
    """One undocumented-symbol warning."""

    path: str  # Repository-relative POSIX path.
    line: int  # 1-based source line.
    name: str  # Member signature or compound name.
    kind: str  # Doxygen member kind, "compound", or "warning".
    scope: str  # Enclosing scope; empty for a compound.


def relative_source(path: str, prefix: str) -> str:
    """Strip the repository prefix from a Doxygen source path."""
    path = path.replace(chr(92), "/")
    return path[len(prefix):] if path.lower().startswith(prefix.lower()) else path


def parse(text: str, root: Path) -> list[Undocumented]:
    """Return the source-file warnings in a doxygen warning log.

    A warning other than an undocumented symbol (a missing or unknown
    `@param`, say) has kind "warning" and its full text as the name.
    """
    prefix = root.resolve().as_posix().rstrip("/") + "/"
    found: list[Undocumented] = []
    for raw in text.splitlines():
        if raw[:1].isspace() and found and found[-1].kind == "warning":
            last = found.pop()
            found.append(Undocumented(last.path, last.line,
                                      f"{last.name} {raw.strip()}", "warning",
                                      ""))
            continue
        line = raw.strip().replace("\\", "/")
        match = _WARNING_RE.match(line)
        other = None if match else _ANY_WARNING_RE.match(line)
        if not match and not other:
            continue
        path = relative_source((match or other)["path"], prefix)
        if other:
            found.append(Undocumented(path, int(other["line"]), other["text"],
                                      "warning", ""))
        elif match["compound"] is not None:
            found.append(Undocumented(path, int(match["line"]),
                                      match["compound"], "compound", ""))
        else:
            found.append(Undocumented(path, int(match["line"]), match["member"],
                                      match["kind"], match["scope"]))
    return found


def _base_name(signature: str) -> str:
    return re.split(r"[\s(<]", signature, maxsplit=1)[0]


_UNDEF_RE = re.compile(r"^\s*#\s*undef\s+(\w+)", re.M)


_QUOTED_INCLUDE_RE = re.compile(r'^\s*#\s*include\s+"([^"]+)"', re.M)


def undefined_macros(text: str) -> frozenset[str]:
    """Return the macros a source file `#undef`s."""
    return frozenset(_UNDEF_RE.findall(text))


def scaffold_macros(path: Path, root: Path) -> frozenset[str]:
    """Return the macros `path` or a quoted header it includes `#undef`s.

    An X-macro rows header that undefines its row macros makes each including
    file's definition of them local scaffolding. Includes resolve against
    `root` and then the including file's directory.
    """
    def read(source: Path) -> str:
        return source.read_text(encoding="utf-8", errors="replace")

    if not path.is_file():
        return frozenset()
    text = read(path)
    names = set(undefined_macros(text))
    for header in _QUOTED_INCLUDE_RE.findall(text):
        for candidate in (root / header, path.parent / header):
            if candidate.is_file():
                names |= undefined_macros(read(candidate))
                break
    return frozenset(names)


def exempt(item: Undocumented, local_macros: frozenset[str] = frozenset()
           ) -> bool:
    """Whether the symbol belongs to a class that needs no comment of its own.

    `local_macros` names the macros the item's file or its rows header
    `#undef`s; such a macro is file-local scaffolding (an X-macro helper, say).
    """
    name = _base_name(item.name)
    if item.kind == "macro definition" and name in local_macros:
        return True
    if item.kind == "function" and (_DEFAULTED_RE.search(item.name)
                                    or name == "operator="
                                    or _MODULE_ENTRY_RE.fullmatch(name)):
        return True
    if item.kind == "typedef" and name in CONTAINER_ALIASES:
        return True
    scope = item.scope
    if (scope.startswith("Pullback::Interp::Op::")
            and "::" not in scope[len("Pullback::Interp::Op::"):]
            and name in OPERATOR_CONTRACT):
        return True
    if scope.endswith("Spec") and scope != "Pullback::Spec" \
            and name in SPEC_FIELDS:
        return True
    # A trait specialization's `Type` result; the primary template is documented.
    if item.kind == "typedef" and name == "Type" and scope.endswith(">"):
        return True
    return False


def locations(items: list[Undocumented], root: Path | None = None
              ) -> list[Undocumented]:
    """Drop exempt items and keep one item per source location."""
    macros: dict[str, frozenset[str]] = {}

    def local_macros(path: str) -> frozenset[str]:
        if root is None:
            return frozenset()
        if path not in macros:
            macros[path] = scaffold_macros(root / path, root)
        return macros[path]

    seen: dict[tuple[str, int], Undocumented] = {}
    for item in items:
        if not exempt(item, local_macros(item.path)):
            seen.setdefault((item.path, item.line), item)
    return sorted(seen.values(), key=lambda i: (i.path, i.line))


def doxyfile_entries(text: str, key: str) -> list[tuple[int, str]]:
    """Return quote-aware Doxyfile values with their source line numbers."""
    entries: list[tuple[int, str]] = []
    lines = iter(enumerate(text.splitlines(), 1))
    for number, line in lines:
        name, sep, value = line.partition("=")
        if not sep or name.strip().rstrip("+").strip() != key:
            continue
        if not name.strip().endswith("+"):
            entries = []
        while value.rstrip().endswith("\\"):
            entries += [(number, entry) for entry in re.findall(
                r'"[^"]*"|\S+', value.rstrip()[:-1])]
            number, value = next(lines, (number, ""))
        entries += [(number, entry) for entry in re.findall(r'"[^"]*"|\S+', value)]
    return entries


def doxyfile_setting(text: str, key: str) -> list[str]:
    """Return the unquoted values of a Doxyfile setting."""
    return [entry.strip('"') for _, entry in doxyfile_entries(text, key)]


def source_files(root: Path, paths: list[str]) -> list[str]:
    """Return the tracked Doxygen source inputs under `paths` or INPUT."""
    config = (root / "Doxyfile").read_text(encoding="utf-8")
    patterns = doxyfile_setting(config, "FILE_PATTERNS")
    excluded = [e.rstrip("/") for e in doxyfile_setting(config, "EXCLUDE")]
    inputs = paths or doxyfile_setting(config, "INPUT")
    listed = git_nul_list(root, "ls-files", "-z", "--", *inputs, timeout=None)
    return [
        path for path in listed
        if any(fnmatch.fnmatch(Path(path).name, p) for p in patterns)
        and not any(path == e or path.startswith(e + "/") for e in excluded)
    ]


_FILE_COMMAND_RE = re.compile(r"[@\\]file\b")
CPP_LEXEMES = re.compile(
    r'R"(?P<delimiter>[^ ()\\\t\r\n]{0,16})\(.*?\)(?P=delimiter)"'
    r'|"(?:\\.|[^"\\\n])*"'
    r"|(?<![0-9A-Fa-f])'(?:\\.|[^'\\\n])*'"
    r'|(?P<comment>(?P<doc>/\*[*!].*?\*/|//[/!][^\n]*)|/\*.*?\*/|//[^\n]*)',
    re.S)


def splice_cpp_lines(source: str) -> tuple[str, list[int]]:
    """Return C++ source without continuations and their offsets in the result."""
    offsets = []
    removed = 0
    for match in re.finditer(r"\\\r?\n", source):
        offsets.append(match.start() - removed)
        removed += len(match.group())
    return re.sub(r"\\\r?\n", "", source), offsets


def read_source(root: Path, path: str) -> str:
    """Read a source with a path-qualified tooling diagnostic."""
    try:
        return (root / path).read_text(encoding="utf-8", errors="replace")
    except OSError as exc:
        raise OSError(f"{path}:1: cannot read source ({exc})") from exc


def missing_file_blocks(root: Path, files: list[str]) -> list[str]:
    """Return the files without an `@file` documentation block."""
    return [path for path in files if not any(
        _FILE_COMMAND_RE.search(match["doc"] or "")
        for match in CPP_LEXEMES.finditer(read_source(root, path)))]


_SILENT_DECL_RE = re.compile(
    r"(?:template\s*<[^;{}]*?>\s*)?(?:"
    r"(?:struct|class)\s+(?P<struct>\w+)\s*(?:final\s*)?(?::[^{};]*)?"
    r"\{\s*\}\s*;|concept\s+(?P<concept>\w+)\s*=)")
_OP_NAMESPACE_RE = re.compile(r"\bnamespace\s+(?:\w+::)*Op\b")


def silent_declarations(path: str, text: str) -> list[Undocumented]:
    """Return the undocumented empty structs and concepts in a source file.

    A declaration is documented by a `/**`, `/*!`, `///` or `//!` comment
    directly above it (or above its template header), or by a trailing
    `///<`. An empty operator-contract member in a file that opens an `Op`
    namespace is exempt.
    """
    masked = CPP_LEXEMES.sub(lambda m: re.sub(r"[^\n]", " ", m[0]), text)
    in_op = bool(_OP_NAMESPACE_RE.search(masked))
    found: list[Undocumented] = []
    for match in _SILENT_DECL_RE.finditer(masked):
        group = "struct" if match["struct"] else "concept"
        name = match[group]
        if group == "struct" and in_op and name in OPERATOR_CONTRACT:
            continue
        before = text[:match.start()].rstrip()
        last = before.rpartition("\n")[2].lstrip()
        gap = text[len(before):match.start()]
        if gap.count("\n") <= 1:
            if before.endswith("*/"):
                opener = before[before.rfind("/*"):]
                if opener.startswith(("/**", "/*!")) and opener[3:4] != "<":
                    continue
            elif last.startswith(("///", "//!")) and last[3:4] != "<":
                continue
        trailing = text[match.end():].partition("\n")[0]
        if "///<" in trailing or "//!<" in trailing:
            continue
        line = text.count("\n", 0, match.start(group)) + 1
        kind = "empty struct" if group == "struct" else "concept"
        found.append(Undocumented(path, line, name, kind, ""))
    return found


def read_allowlist(path: Path) -> list[str]:
    """Return the repository paths an allowlist file names.

    One path per line; blank lines and `#` comments are ignored.
    """
    entries = []
    for raw in path.read_text(encoding="utf-8").splitlines():
        entry = raw.partition("#")[0].strip()
        if entry:
            entries.append(entry)
    return entries


def linker_filter_setting() -> str:
    """Return the Doxygen linker filter using this Python interpreter."""
    interpreter = Path(sys.executable).as_posix().replace('"', '\\"')
    prefix = "call " if os.name == "nt" else ""
    return f'FILTER_PATTERNS = "*.ld={prefix}\\"{interpreter}\\" tools/doc_coverage.py --linker-source"'


def _class_name(scope: str) -> str:
    """Return the unqualified class name without specialization arguments."""
    if scope.endswith(">"):
        depth = 0
        for i in reversed(range(len(scope))):
            if scope[i] == ">":
                depth += 1
            elif scope[i] == "<":
                depth -= 1
                if depth == 0:
                    scope = scope[:i].rstrip()
                    break
    return scope.rsplit("::", 1)[-1]


def undocumented_constructors(xml_dir: Path, root: Path) -> list[Undocumented]:
    """Return undocumented public constructors with a user-written no-argument body."""
    prefix = root.resolve().as_posix().rstrip("/") + "/"
    found = []
    for compound in ET.parse(xml_dir / "index.xml").getroot().findall("compound"):
        if compound.get("kind") not in ("class", "struct", "union"):
            continue
        document = ET.parse(xml_dir / f"{compound.attrib['refid']}.xml")
        definition = document.find("compounddef")
        if definition is None or definition.get("prot") in ("private", "protected"):
            continue
        for member in definition.findall("sectiondef/memberdef[@kind='function']"):
            scope, _, name = member.findtext("qualifiedname", "").rpartition("::")
            args = member.findtext("argsstring", "")
            location = member.find("location")
            if (member.get("prot") != "public" or not scope or name != _class_name(scope)
                    or re.match(r"\(\s*(?:void\s*)?\)", args) is None or _DEFAULTED_RE.search(args)
                    or location is None or "bodystart" not in location.attrib
                    or member.find("briefdescription/*") is not None
                    or member.find("detaileddescription/*") is not None):
                continue
            found.append(Undocumented(relative_source(location.attrib["file"], prefix),
                                      int(location.attrib["line"]), name + args, "function", scope))
    return found


def run_doxygen(doxygen: str, root: Path, paths: list[str]) -> list[Undocumented]:
    """Run Doxygen and collect its warnings and silent constructor findings."""
    with tempfile.TemporaryDirectory() as scratch:
        log = Path(scratch) / "warnings.txt"
        xml_dir = Path(scratch) / "xml"
        overlay = [
            linker_filter_setting(),
            "EXTRACT_ALL = NO",
            "WARN_IF_UNDOCUMENTED = YES",
            "WARN_NO_PARAMDOC = YES",
            "WARN_IF_INCOMPLETE_DOC = YES",
            "WARN_AS_ERROR = NO",
            "GENERATE_HTML = NO",
            "GENERATE_LATEX = NO",
            "GENERATE_XML = YES",
            "XML_OUTPUT = xml",
            "XML_PROGRAMLISTING = NO",
            "HAVE_DOT = NO",
            f'OUTPUT_DIRECTORY = "{Path(scratch).as_posix()}"',
            f'WARN_LOGFILE = "{log.as_posix()}"',
        ]
        if paths:
            overlay.append("INPUT = " + " ".join(f'"{path}"' for path in paths))
        config = (root / "Doxyfile").read_text(encoding="utf-8")
        config += "\n" + "\n".join(overlay) + "\n"
        subprocess.run([doxygen, "-"], input=config, text=True, cwd=root,
                       check=True, stdout=subprocess.DEVNULL)
        return (parse(log.read_text(encoding="utf-8", errors="replace"), root)
                + undocumented_constructors(xml_dir, root))


def linker_documentation(path: Path) -> str:
    """Render GNU linker input as a comment-only Doxygen file."""
    source = html.escape(path.read_text(encoding="utf-8")).encode(
        "ascii", "xmlcharrefreplace").decode("ascii")
    source = source.replace("*", "&#42;").replace("@", "&#64;").replace("\t", "&#9;")
    return (f"/** @file {path.name}\n@brief GNU linker script.\n"
            f"@htmlonly\n<pre>{source}</pre>\n@endhtmlonly\n*/\n")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("paths", nargs="*",
                        help="limit the scan to these inputs (default: Doxyfile INPUT)")
    parser.add_argument("--doxygen", default=os.environ.get("DOXYGEN", "doxygen"),
                        help="doxygen executable (default: $DOXYGEN or doxygen)")
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--allowlist", type=Path,
                        help="file of paths whose findings are tolerated; a "
                             "listed path with no findings fails")
    parser.add_argument("--linker-source", type=Path,
                        help="emit a linker script as verbatim Doxygen input")
    parser.add_argument("--linker-filter", action="store_true",
                        help="emit the Doxygen linker-filter setting for this interpreter")
    args = parser.parse_args(argv)
    if args.linker_filter:
        print(linker_filter_setting())
        return 0
    if args.linker_source is not None:
        print(linker_documentation(args.linker_source), end="")
        return 0
    try:
        sources = source_files(args.root, args.paths)
        if not sources:
            print("[doc-coverage] no source files selected", file=sys.stderr)
            return 2
        files = missing_file_blocks(args.root, sources)
        found = run_doxygen(args.doxygen, args.root, args.paths)
        for path in sources:
            found += silent_declarations(path, read_source(args.root, path))
        items = locations(found, args.root)
        if args.paths:
            selected = set(sources)
            items = [item for item in items if item.path in selected]
        allowed = (read_allowlist(args.root / args.allowlist)
                   if args.allowlist is not None else [])
    except (OSError, subprocess.CalledProcessError, ET.ParseError) as exc:
        print(f"[doc-coverage] tooling error: {exc}", file=sys.stderr)
        return 2
    failing = set(files) | {item.path for item in items}
    scopes = [Path(path).as_posix() for path in args.paths]
    stale = sorted(
        path for path in set(allowed) - failing
        if not scopes or any(scope == "." or path == scope
                             or path.startswith(scope + "/") for scope in scopes))
    files = [path for path in files if path not in allowed]
    items = [item for item in items if item.path not in allowed]
    for path in stale:
        print(f"{path}:1: allowlisted but has no findings; remove its "
              f"{args.allowlist.as_posix()} entry")
    for path in files:
        print(f"{path}:1: missing @file block")
    for item in items:
        where = f"{item.path}:{item.line}"
        if item.kind == "warning":
            print(f"{where}: {item.name}")
            continue
        what = item.name if not item.scope else f"{item.scope}::{item.name}"
        print(f"{where}: undocumented {item.kind} {what}")
    if files or items or stale:
        print(f"[doc-coverage] FAIL - {len(files)} file(s) without @file, "
              f"{len(items)} undocumented or incomplete symbol(s), "
              f"{len(stale)} stale allowlist entr(ies)", file=sys.stderr)
        return 1
    suffix = f" ({len(allowed)} allowlisted file(s))" if allowed else ""
    print(f"[doc-coverage] PASS{suffix}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
