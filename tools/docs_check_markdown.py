"""Markdown visibility, inline links and GitHub-style anchor parsing."""

from __future__ import annotations

import re
from collections.abc import Iterator
from pathlib import PurePosixPath

from docs_check_types import Fence, Issue, VisibleLine


_FENCE_RE = re.compile(r"^ {0,3}(`{3,}|~{3,})(.*)$")


REFERENCE_DEFINITION_RE = re.compile(r"^ {0,3}\[(?!\^)([^]]+)\]:[ \t]*(.*)$")


MARKDOWN_ESCAPE_RE = re.compile(r"\\([!\"#$%&'()*+,\-./:;<=>?@\[\\\]^_`{|}~])")


_ATX_HEADING_RE = re.compile(r"^ {0,3}#{1,6}(?:[ \t]+(.*?))?[ \t]*$")


_LIST_ITEM_RE = re.compile(r"^ {0,3}(?:[-+*]|[0-9]{1,9}[.)])(?= |$)")


_HTML_ANCHOR_RE = re.compile(
    r"<a\b[^>]*?\b(?:id|name)[ \t]*=[ \t]*[\"']([^\"']+)[\"']", re.IGNORECASE)


_HTML_TAG_RE = re.compile(r"<[^>]*>")


_INLINE_LINK_TEXT_RE = re.compile(r"!?\[([^\]]*)\]\([^)]*\)|!?\[([^\]]*)\]\[[^\]]*\]")


_SLUG_DROP_RE = re.compile(r"[^\w\- ]", re.UNICODE)


_DIRECTIVE_RE = re.compile(r"^ {0,3}<!--[ \t]*docs-check:[ \t]*(.*?)[ \t]*-->[ \t]*$")


def normalize_label(label: str) -> str:
    return " ".join(label.split()).casefold()


def _is_escaped(text: str, index: int) -> bool:
    backslashes = 0
    index -= 1
    while index >= 0 and text[index] == "\\":
        backslashes += 1
        index -= 1
    return backslashes % 2 == 1


def code_span_ranges(line: str) -> Iterator[tuple[int, int, str]]:
    """Yields the start, exclusive end and body of each code span."""
    index = 0
    while index < len(line):
        if line[index] != "`" or _is_escaped(line, index):
            index += 1
            continue
        end_run = index
        while end_run < len(line) and line[end_run] == "`":
            end_run += 1
        marker = line[index:end_run]
        close = re.compile(r"(?<!`)" + marker + r"(?!`)").search(line, end_run)
        if close is None:
            index = end_run
            continue
        yield index, close.end(), line[end_run:close.start()].strip()
        index = close.end()


def _mask_block(lines: list[tuple[int, str]]) -> Iterator[VisibleLine]:
    """Masks inline code across soft breaks and assigns spans to their opening lines."""
    text = " ".join(raw for _, raw in lines)
    masked = list(text)
    ranges = code_span_ranges(text)
    span = next(ranges, None)
    offset = 0
    for number, raw in lines:
        limit = offset + len(raw)
        bodies = []
        while span and span[0] < limit:
            start, end, body = span
            bodies.append(body)
            masked[start:end] = " " * (end - start)
            span = next(ranges, None)
        yield VisibleLine(number, raw, "".join(masked[offset:limit]), tuple(bodies))
        offset = limit + 1


def _is_fence_close(line: str, marker: str) -> bool:
    stripped = line.lstrip(" ")
    if len(line) - len(stripped) > 3 or not stripped.startswith(marker[0]):
        return False
    run = len(stripped) - len(stripped.lstrip(marker[0]))
    return run >= len(marker) and not stripped[run:].strip()


def visible_lines(path: PurePosixPath,
                   text: str) -> tuple[list[VisibleLine], list[Fence], list[Issue]]:
    visible = []
    fences = []
    issues = []
    fence: tuple[str, int, str] | None = None
    body: list[tuple[int, str]] = []
    block: list[tuple[int, str]] = []
    content_columns = [0]
    pending = ""

    def flush_block():
        if block:
            visible.extend(_mask_block(block))
            block.clear()

    for line_number, line in enumerate(text.splitlines(), 1):
        # Both fence markers are relative to the enclosing list item's content column.
        expanded = line.expandtabs(4)
        if expanded.strip():
            indent = len(expanded) - len(expanded.lstrip(" "))
            if fence and indent < content_columns[-1]:
                issues.append(Issue(path.as_posix(), fence[1], "unclosed fenced code block"))
                fence = None
                body = []
            while indent < content_columns[-1]:
                content_columns.pop()
        content = expanded[content_columns[-1]:]
        if fence:
            if _is_fence_close(content, fence[0]):
                fences.append(Fence(fence[2], fence[1], tuple(body)))
                fence = None
                body = []
            else:
                body.append((line_number, line))
            continue
        item = _LIST_ITEM_RE.match(content)
        if item:
            rest = content[item.end():]
            padding = len(rest) - len(rest.lstrip(" "))
            width = item.end() + (padding if 1 <= padding <= 4 and rest.strip() else 1)
            content_columns.append(content_columns[-1] + width)
            content = content[width:]
        match = _FENCE_RE.match(content)
        if match and not (match.group(1)[0] == "`" and "`" in match.group(2)):
            flush_block()
            fence = (match.group(1), line_number, pending)
            pending = ""
            continue
        directive = _DIRECTIVE_RE.match(line)
        if directive:
            # A directive carries to the next fence across blank lines only.
            pending = directive.group(1)
        elif line.strip():
            pending = ""
        standalone = not line.strip() or _ATX_HEADING_RE.match(line) or line.lstrip().startswith("|")
        if standalone or item:
            flush_block()
        block.append((line_number, line))
        if standalone:
            flush_block()
    flush_block()
    if fence:
        issues.append(Issue(path.as_posix(), fence[1], "unclosed fenced code block"))
    return visible, fences, issues


def heading_slug(heading: str) -> str:
    """Slugifies heading text the way GitHub derives its anchor ids."""
    text = _INLINE_LINK_TEXT_RE.sub(lambda m: m.group(1) or m.group(2) or "", heading)
    text = re.sub(r"(`+)(.*?)\1", lambda m: m.group(2).replace("<", "").replace(">", ""), text)
    text = _HTML_TAG_RE.sub("", text).replace("`", "")
    text = MARKDOWN_ESCAPE_RE.sub(r"\1", text)
    text = re.sub(r"[*~]", "", text).strip().casefold()
    return _SLUG_DROP_RE.sub("", text).replace(" ", "-")


def collect_anchors(visible: list[VisibleLine]) -> set[str]:
    """Collects every fragment a link may target: heading slugs and HTML ids."""
    found: set[str] = set()
    seen: dict[str, int] = {}
    for line in visible:
        found.update(name.casefold() for name in _HTML_ANCHOR_RE.findall(line.masked))
        match = _ATX_HEADING_RE.match(line.raw)
        if not match:
            continue
        heading = (match.group(1) or "").rstrip("#").rstrip()
        slug = heading_slug(heading)
        if not slug:
            continue
        # Repeated headings get GitHub's -1, -2, ... disambiguating suffix.
        count = seen.get(slug, 0)
        seen[slug] = count + 1
        found.add(slug if count == 0 else f"{slug}-{count}")
    return found


def _find_closing_bracket(text: str, start: int) -> int:
    depth = 1
    for index in range(start + 1, len(text)):
        if _is_escaped(text, index):
            continue
        if text[index] == "[":
            depth += 1
        elif text[index] == "]":
            depth -= 1
            if depth == 0:
                return index
    return -1


def _find_unescaped(text: str, marker: str, start: int) -> int:
    index = text.find(marker, start)
    while index != -1 and _is_escaped(text, index):
        index = text.find(marker, index + 1)
    return index


def _find_closing_parenthesis(text: str, start: int) -> int:
    first = start + 1
    while first < len(text) and text[first].isspace():
        first += 1
    depth = 1
    index = first
    while index < len(text):
        char = text[index]
        if char == "\\":
            index += 2
            continue
        if index == first and char == "<":
            index = _find_unescaped(text, ">", index + 1)
        elif depth == 1 and index > first and text[index - 1].isspace() and char in "\"'":
            index = _find_unescaped(text, char, index + 1)
        elif char == "(":
            depth += 1
        elif char == ")":
            depth -= 1
            if depth == 0:
                return index
        if index == -1:
            return -1
        index += 1
    return -1


def link_destination(body: str) -> str | None:
    body = body.lstrip()
    if not body:
        return ""
    if body.startswith("<"):
        close = _find_unescaped(body, ">", 1)
        return None if close == -1 else body[1:close]

    depth = 0
    end = 0
    while end < len(body):
        char = body[end]
        if char == "\\" and end + 1 < len(body):
            end += 2
            continue
        if char.isspace() and depth == 0:
            break
        if char == "(":
            depth += 1
        elif char == ")" and depth:
            depth -= 1
        end += 1
    return body[:end]


def link_paragraphs(lines: list[tuple[int, str]]):
    paragraph = []
    start = 0
    for number, line in lines:
        if paragraph and (number != start + len(paragraph) or not line.strip()):
            yield start, "\n".join(paragraph)
            paragraph = []
        if line.strip():
            if not paragraph:
                start = number
            paragraph.append(line)
    if paragraph:
        yield start, "\n".join(paragraph)


def inline_links(line: str, first_line: int) -> tuple[list[tuple[int, str]], list[tuple[int, str]]]:
    destinations = []
    references = []
    index = 0
    while index < len(line):
        if line[index] != "[" or _is_escaped(line, index):
            index += 1
            continue
        close = _find_closing_bracket(line, index)
        if close == -1:
            index += 1
            continue
        number = first_line + line.count("\n", 0, index)
        label = line[index + 1:close]
        next_index = close + 1
        if next_index < len(line) and line[next_index] == "(":
            end = _find_closing_parenthesis(line, next_index)
            if end != -1:
                destination = link_destination(line[next_index + 1:end])
                if destination is not None:
                    destinations.append((number, destination))
                nested_destinations, nested_references = inline_links(label, number)
                destinations.extend(nested_destinations)
                references.extend(nested_references)
                index = end + 1
                continue
        elif next_index < len(line) and line[next_index] == "[":
            ref_close = _find_closing_bracket(line, next_index)
            if ref_close != -1:
                reference = line[next_index + 1:ref_close] or label
                references.append((number, normalize_label(reference)))
                nested_destinations, nested_references = inline_links(label, number)
                destinations.extend(nested_destinations)
                references.extend(nested_references)
                index = ref_close + 1
                continue
        index += 1
    return destinations, references
