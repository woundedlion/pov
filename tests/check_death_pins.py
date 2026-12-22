#!/usr/bin/env python3
# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Check death-case registration, literal death-pin uniqueness and
cross-directory breadcrumb aliases, and reject raw assert() in guard sources.

With --new-guards BASE TIP, require a death case or waiver for each additional
always-on guard site. A guard moved from BASE counts once.
"""

import argparse
import ast
from collections import Counter
from pathlib import Path
import re
import subprocess

STRING = r'"(?:[^"\\]|\\.)*"'
CHAR = r"'(?:[^'\\\n]|\\.)+'"
TOKEN = re.compile(CHAR + "|" + STRING + r"|//[^\n]*|/\*.*?\*/|[(),]|[^(),\"/']+|[/']", re.S)


def literals(text):
    """Decode adjacent C++ string literals."""
    return "".join(ast.literal_eval(s) for s in re.findall(STRING, text))


def blank_comments(text):
    # Blank comments in place so match offsets still index the original text.
    return re.sub(CHAR + r"|" + STRING + r"|//[^\n]*|/\*.*?\*/",
                  lambda m: m[0] if m[0][0] in "\"'" else re.sub(r"[^\n]", " ", m[0]),
                  text, flags=re.S)


def pins(text):
    """Read the literal fields of the death-case table."""
    pattern = (r'\{\s*"([^"\n]+)"\s*,\s*(\w+)\s*,\s*'
               r'"([^"\n]+)"\s*,\s*((?:' + STRING + r'\s*)+)'
               r'(?:,\s*(?:true|false)\s*)?'
               r'(?:,\s*(?:' + STRING + r'|ADMITTED_MARKER|nullptr)\s*)?\}')
    rows = []
    for match in re.finditer(pattern, text):
        name, function, file, message = match.groups()
        if function != "case_" + name:
            raise ValueError(f"{name}: expected case_{name}, found {function}")
        rows.append((name, file, literals(message)))
    heads = re.findall(r'\{\s*"[^"\n]+"\s*,\s*\w+\s*,', text)
    if len(rows) != len(heads):
        raise ValueError(f"parsed {len(rows)} of {len(heads)} death-case rows")
    return rows


def guard_texts(text):
    """Read macro condition/message pairs with balanced parentheses."""
    for _, guard in guard_sites(text):
        yield guard


AUDIT_GUARDS = ("HS_AUDIT_CHECK", "HS_ASSERT_BLOCK_ALIVE")


def guard_sites(text):
    """Yield (offset into text, condition/message pair) for each guard."""
    text = blank_comments(text)
    for match in re.finditer(r"(HS_(?:CHECK|AUDIT_CHECK|ASSERT_BLOCK_ALIVE))\s*\(", text):
        depth = 1
        block_check = match[1] == "HS_ASSERT_BLOCK_ALIVE"
        fields = [[]]
        for token in TOKEN.finditer(text, match.end()):
            value = token[0]
            if value == "(":
                depth += 1
            elif value == ")":
                depth -= 1
                if depth == 0:
                    break
            elif value == "," and depth == 1:
                if len(fields) == (4 if block_check else 2):
                    break
                fields.append([])
                continue
            fields[-1].append(value)
        args = ["".join(field).strip() for field in fields]
        if block_check:
            if len(args) != 4 or not args[3].startswith('"'):
                continue
            stamp, ptr, size, owner = args
            yield match.start(), f"(({stamp}).block_alive({ptr}, {size})) {literals(owner)} use-after-free!"
        else:
            message = literals(args[1]) if len(args) > 1 else ""
            yield match.start(), f"({args[0]}) {message}"
    direct = r"(?:hs::)?check_fail\s*\(\s*HS_CHECK_SITE\s*\(\s*(" + STRING + r")\s*\)\s*,\s*((?:" + STRING + r"\s*)+)"
    for match in re.finditer(direct, text):
        yield match.start(), "(" + literals(match[1]) + ") " + literals(match[2])


RAW_ASSERT = re.compile(r"(?<!\w)assert\s*\(|#\s*include\s*<(?:cassert|assert\.h)>")


def raw_assert_lines(text):
    """Line numbers of raw assert() calls and <cassert> includes outside comments and strings."""
    code = re.sub(CHAR + r"|" + STRING + r"|//[^\n]*|/\*.*?\*/", lambda m: re.sub(r"[^\n]", " ", m[0]), text,
                  flags=re.S)
    return [code.count("\n", 0, m.start()) + 1 for m in RAW_ASSERT.finditer(code)]


def compact(text):
    return re.sub(r"\s+", "", text)


PRINTF_FIELD = re.compile(
    r"%%|%[-+ #0]*(?:\d+|\*)?(?:\.(?:\d+|\*))?(?:hh|ll|[hljztL])?([diuoxXfFeEgGaAcsp])"
)
PRINTF_EXPANSIONS = {
    **dict.fromkeys("di", r"[+-]?\d*"),
    "u": r"\d*", "o": r"[0-7]*",
    "x": r"(?:0x)?[0-9a-f]*", "X": r"(?:0X)?[0-9A-F]*",
    **dict.fromkeys("fFeEgG", r"[+-]?(?:\d*(?:\.\d*)?(?:[eE][+-]?\d+)?|[iI][nN][fF]|[nN][aA][nN])"),
    **dict.fromkeys("aA", r"[+-]?(?:0[xX][0-9a-fA-F]*(?:\.[0-9a-fA-F]*)?[pP][+-]?\d+|[iI][nN][fF]|[nN][aA][nN])"),
    "c": r".?", "s": r".*?", "p": r"(?:0[xX][0-9a-fA-F]+|\(nil\)|[0-9a-fA-F]+)",
}


def guard_matches(guard, pin):
    """Match a literal breadcrumb prefix against a guard's printf message."""
    pin = compact(pin)
    depth = 0
    message_start = 0
    for token in TOKEN.finditer(guard):
        if token[0] == "(":
            depth += 1
        elif token[0] == ")":
            depth -= 1
            if depth == 0:
                message_start = token.end()
                break

    pieces = []
    literal = guard[:message_start]
    start = message_start
    for field in PRINTF_FIELD.finditer(guard, message_start):
        literal += guard[start:field.start()]
        start = field.end()
        conversion = field[1]
        if conversion is None:
            literal += "%"
            continue
        pieces.append(compact(literal))
        pieces.append(PRINTF_EXPANSIONS[conversion])
        literal = ""
    pieces.append(compact(literal + guard[start:]))

    pattern = ""
    for index, piece in enumerate(pieces):
        if index % 2:
            pattern += piece
            continue
        if not pattern:
            if piece.startswith(pin):
                return True
        elif any(re.fullmatch(pattern + re.escape(piece[:end]), pin)
                 for end in range(len(piece) + 1)):
            return True
        pattern += re.escape(piece)
    return False


# Temporary aliases expire once their rename reaches upstream.
GUARD_RENAME_PINS = (
    ("core/mesh/conway.h",
     "(orbit_count < (int)I) vertex orbit overflow",
     "(orbit_count < (int)index_count) vertex orbit overflow"),
    ("core/mesh/conway.h",
     "(static_cast<size_t>(faces[offset + k]) < v) kis: face vertex index out of range",
     "(static_cast<size_t>(faces[offset + k]) < vertex_count) kis: face vertex index out of range"),
    ("core/mesh/conway.h",
     "(v <= UINT16_MAX) reconcile_vertices: endpoint exceeds index capacity",
     "(vertex_count <= UINT16_MAX) reconcile_vertices: endpoint exceeds index capacity"),
    ("core/mesh/hankin.h",
     "(count + 2 <= (int)(2 * i_value)) Hankin rosette winding overflow",
     "(count + 2 <= (int)(2 * index_count)) Hankin rosette winding overflow"),
    ("core/mesh/hankin.h",
     "((i_value / 2) + i_value <= MeshLimits::MAX_VERTICES) "
     "Hankin output vertex count exceeds int16_t index range (oversized source mesh?)",
     "((index_count / 2) + index_count <= MeshLimits::MAX_VERTICES) "
     "Hankin output vertex count exceeds int16_t index range (oversized source mesh?)"),
)


SOURCE_SUFFIXES = (".h", ".cpp", ".ino")
WAIVER = re.compile(r"//[ \t]*no death case:[ \t]*\S")


def git(repo, *args):
    return subprocess.run(["git", "-C", str(repo), *args], check=True,
                          capture_output=True, text=True, encoding="utf-8").stdout


def blobs(repo, commit, paths):
    """Read paths as of commit in one batch; missing paths are omitted."""
    if not paths:
        return {}
    request = "".join(f"{commit}:{path}\n" for path in paths).encode("utf-8")
    out = subprocess.run(["git", "-C", str(repo), "cat-file", "--batch"],
                         input=request, check=True, capture_output=True).stdout
    found = {}
    offset = 0
    for path in paths:
        end = out.index(b"\n", offset)
        header = out[offset:end].split()
        offset = end + 1
        if header[-1] == b"missing":
            continue
        size = int(header[2])
        found[path] = out[offset:offset + size].decode("utf-8")
        offset += size + 1
    return found


def waived(text, offset):
    """Accept a trailing waiver or a comment-only waiver on the preceding line."""
    start = text.rfind("\n", 0, offset) + 1
    above = text.rfind("\n", 0, max(start - 1, 0)) + 1
    end = text.find("\n", offset)
    own = text[start:end if end >= 0 else len(text)]
    previous = text[above:start].lstrip(" \t")
    return WAIVER.search(own) is not None or WAIVER.match(previous) is not None


def renamed_guards(before, after, file):
    """Match explicit identifier-only census pins at unchanged guard positions."""
    old_guards = list(guard_texts(before))
    new_guards = list(guard_texts(after))
    if len(old_guards) != len(new_guards):
        return set()
    aliases = {(compact(old), compact(new)) for path, old, new in GUARD_RENAME_PINS if path == file}
    matched = set()
    token = re.compile(STRING + "|" + CHAR + r"|(?:0[xX][0-9a-fA-F]+|[0-9]+)(?:\.[0-9]*)?(?:[eEpP][+-]?[0-9]+)?[uUlLfF]*|[A-Za-z_][A-Za-z_0-9]*|[^\s]")
    identifier = re.compile(r"[A-Za-z_][A-Za-z_0-9]*")
    for old, new in zip(old_guards, new_guards):
        if (compact(old), compact(new)) not in aliases:
            continue
        def parts(guard):
            depth = 0
            for match in TOKEN.finditer(guard):
                if match[0] == "(":
                    depth += 1
                elif match[0] == ")":
                    depth -= 1
                    if depth == 0:
                        return token.findall(guard[:match.end()]), guard[match.end():]
            return [], guard
        old_tokens, old_message = parts(old)
        new_tokens, new_message = parts(new)
        if old_message != new_message or len(old_tokens) != len(new_tokens):
            continue
        changes = [(a, b) for a, b in zip(old_tokens, new_tokens) if a != b]
        mapping = dict(changes)
        if (changes and all(identifier.fullmatch(a) and identifier.fullmatch(b) for a, b in changes)
                and len(set(mapping.values())) == len(mapping)
                and [mapping.get(a, a) for a in old_tokens] == new_tokens):
            matched.add(compact(new))
    return matched


def death_registration_text(read):
    pending = ["tests/test_death.h"]
    seen = set()
    sources = []
    while pending:
        path = pending.pop()
        if path in seen:
            continue
        seen.add(path)
        text = blank_comments(read(path))
        sources.append(text)
        pending.extend(re.findall(r'^#include "(tests/death/[a-zA-Z0-9_/]+\.h(?:pp)?)"', text, re.MULTILINE))
    return "\n".join(sources)


def new_guards(repo, base, tip):
    """List "path:line: guard" for each guard tip adds over base that no case pins."""
    directories = blobs(repo, tip, ["tests/guard_directories.txt"])[
        "tests/guard_directories.txt"].split()
    changed = [path for path in git(repo, "diff", "--name-only", "--no-renames", "--diff-filter=AMD",
                                    base, tip, "--", *directories).splitlines()
               if path.endswith(SOURCE_SUFFIXES)]
    if not changed:
        return []
    base_sources = blobs(repo, base, changed)
    tip_sources = blobs(repo, tip, changed)
    removed = Counter()
    added = []
    for path in changed:
        before = base_sources.get(path, "")
        after = tip_sources.get(path, "")
        existing = Counter(compact(guard) for offset, guard in guard_sites(before)
                           if not before.startswith(AUDIT_GUARDS, offset))
        for offset, guard in guard_sites(after):
            if after.startswith(AUDIT_GUARDS, offset):
                continue
            key = compact(guard)
            if existing[key]:
                existing[key] -= 1
            else:
                added.append((path, offset, guard))
        removed.update(existing)

    case_pins = pins(death_registration_text(lambda path: blobs(repo, tip, [path])[path]))
    missing = []
    renames = {}
    for path, offset, guard in added:
        key = compact(guard)
        if removed[key]:
            removed[key] -= 1
            continue
        text = tip_sources[path]
        if path not in renames:
            renames[path] = renamed_guards(base_sources.get(path, ""), text, path)
        if key in renames[path] or waived(text, offset):
            continue
        if any(file == path and guard_matches(guard, pin) for _, file, pin in case_pins):
            continue
        missing.append(f"{path}:{text.count(chr(10), 0, offset) + 1}: {guard}")
    return missing


def check_new_guards(repo, base, tip):
    missing = new_guards(repo, base, tip)
    for site in missing:
        print(f"new guard without a death case: {site}")
    if missing:
        raise SystemExit(f"{len(missing)} new guard(s) need a death case in tests/death/registry.h "
                         "or a `// no death case: <reason>` comment")
    print("death pins: every new guard has a death case")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--new-guards", nargs=2, metavar=("BASE", "TIP"))
    args = parser.parse_args()
    if args.new_guards:
        check_new_guards(args.root, *args.new_guards)
        return
    root = args.root
    registration = death_registration_text(lambda path: (root / path).read_text(encoding="utf-8"))
    case_pins = pins(registration)
    definitions = set(re.findall(r"^(?:inline\s+)?void\s+(case_\w+)\s*\(", registration, re.M))
    registered = {"case_" + name for name, _, _ in case_pins}
    unregistered = sorted(definitions - registered)
    if unregistered:
        raise SystemExit("death cases missing from tests/death/registry.h: " + ", ".join(unregistered))
    pinned_names = {Path(file).name for _, file, _ in case_pins}
    sources = {}
    asserts = []
    directories = (root / "tests/guard_directories.txt").read_text(encoding="utf-8").splitlines()
    for directory in directories:
        for path in (root / directory).rglob("*"):
            if not path.is_file() or not path.name.endswith(SOURCE_SUFFIXES):
                continue
            text = path.read_text(encoding="utf-8")
            name = path.relative_to(root).as_posix()
            asserts += [f"{name}:{line}" for line in raw_assert_lines(text)]
            if path.name in pinned_names:
                sources[name] = list(guard_texts(text))
    if asserts:
        raise SystemExit("raw assert vanishes under NDEBUG on device; use HS_CHECK, or HS_AUDIT_CHECK "
                         "on hot paths:\n  " + "\n  ".join(asserts))
    for name, file, text in case_pins:
        for other, candidates in sources.items():
            if other == file or Path(other).name != Path(file).name:
                continue
            if any(guard_matches(guard, text) for guard in candidates):
                raise SystemExit(f"{name}: breadcrumb for {file} also matches {other}")
    checked = 0
    for name, file, text in case_pins:
        matches = sum(guard_matches(guard, text) for guard in sources.get(file, []))
        if matches != 1:
            raise SystemExit(f"{name}: pin identifies {matches} guard sites in {file}, expected 1")
        checked += 1
    if checked == 0:
        raise SystemExit("no literal death pins found")
    print(f"death pins: {checked} literal cases each identify one guard site")


if __name__ == "__main__":
    main()
