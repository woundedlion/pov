# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Placement and inlining annotation contracts."""

from bisect import bisect_right
from pathlib import Path
import re
import sys
import unittest

TOOLS = Path(__file__).resolve().parents[1]
ROOT = TOOLS.parent
sys.path.insert(0, str(TOOLS))

from doc_coverage import CPP_LEXEMES, splice_cpp_lines  # noqa: E402
from git_files import git_nul_list  # noqa: E402


CONDITIONAL = re.compile(r"(?m)^[ \t]*#[ \t]*(if|ifdef|ifndef|elif|elifdef|elifndef|else|endif)\b")


def branch_choices(source: str, position: int) -> dict[int, int]:
    """Map each enclosing conditional to the arm containing this position."""
    active = []
    for directive in CONDITIONAL.finditer(source, 0, position):
        kind = directive[1]
        if kind in {"if", "ifdef", "ifndef"}:
            active.append((directive.start(), directive.start()))
        elif kind == "endif":
            active.pop()
        else:
            active[-1] = (active[-1][0], directive.start())
    return dict(active)


def inline_conflicts(source: str) -> list[int]:
    """Return lines combining placement or noinline attributes with forced inlining."""
    source, continuations = splice_cpp_lines(source)
    masked = CPP_LEXEMES.sub(lambda m: re.sub(r"[^\n]", " ", m.group()), source)
    directives = re.compile(r"(?m)^[ \t]*#[^\n]*")
    declarations = [(m.start(), m.group()) for m in directives.finditer(masked)
                    if re.match(r"[ \t]*#[ \t]*define\b", m.group())]
    code = directives.sub(lambda m: " " * len(m.group()), masked)
    declarations.extend((m.start(), m.group()) for m in re.finditer(r"[^;{}]+", code))
    conflicts = []
    for offset, declaration in declarations:
        tokens = list(re.finditer(
            r"\b(?:(?P<placement>HS_FLASH_INLINE|HS_FLASH_MEMBER|HS_SIZE_FLASH_MEMBER"
            r"|HS_COLD|HS_HOT_FLASH_MEMBER|HS_LATE_FLASH_MEMBER|HS_HOT_ITCM_MEMBER"
            r"|HS_ITCM_MEMBER|HS_NOINLINE_NOCLONE|FASTRUN|FLASHMEM|(?:__)?noinline(?:__)?)"
            r"|(?P<inline>HS_HOT_INLINE|(?:__)?always_inline(?:__)?))\b",
            declaration))
        if {token.lastgroup for token in tokens} == {"placement", "inline"}:
            placements, inlines = [], []
            for token in tokens:
                position = offset + token.start()
                annotation = (position, branch_choices(masked, position))
                if token.lastgroup == "placement":
                    placements.append(annotation)
                else:
                    inlines.append(annotation)
            # Two arms of the same conditional cannot appear together.
            position = min(
                (min(placed_at, inlined_at)
                 for placed_at, placement in placements
                 for inlined_at, inline in inlines
                 if all(inline.get(group, arm) == arm for group, arm in placement.items())),
                default=None)
            if position is None:
                continue
            conflicts.append(source.count("\n", 0, position) + 1 +
                             bisect_right(continuations, position))
    return sorted(set(conflicts))


class InlineAttributeTests(unittest.TestCase):
    def test_rejects_stacked_attributes(self):
        for source in (
            "HS_FLASH_INLINE HS_HOT_INLINE static void f();",
            "HS_HOT_INLINE\nHS_FLASH_INLINE static void f() {}",
            "HS_FLASH_INLINE /* placement */ HS_HOT_INLINE void f();",
            "#define COMBINED HS_FLASH_INLINE \\\nHS_HOT_INLINE\n",
            "HS_FLASH_INLINE __attribute__((always_inline)) void f();",
            "[[gnu::always_inline]] HS_FLASH_INLINE void f() {}",
            "HS_FLASH_INLINE __attribute__((__always_inline__)) void f();",
            "HS_FLASH_MEMBER HS_HOT_INLINE void f();",
            "HS_SIZE_FLASH_MEMBER HS_HOT_INLINE void f();",
            "HS_FLASH_MEMBER [[gnu::always_inline]] void f();",
            "HS_SIZE_FLASH_MEMBER __attribute__((always_inline)) void f();",
            "HS_COLD HS_HOT_INLINE void f();",
            "HS_HOT_FLASH_MEMBER HS_HOT_INLINE void f();",
            "HS_LATE_FLASH_MEMBER HS_HOT_INLINE void f();",
            "HS_HOT_ITCM_MEMBER HS_HOT_INLINE void f();",
            "HS_ITCM_MEMBER HS_HOT_INLINE void f();",
            "HS_NOINLINE_NOCLONE HS_HOT_INLINE void f();",
            "HS_HOT_INLINE __attribute__((noinline)) void f();",
            "[[gnu::noinline]] HS_HOT_INLINE void f();",
            "__attribute__((__noinline__)) HS_HOT_INLINE void f();",
            "FASTRUN HS_HOT_INLINE void f();",
            "FLASHMEM __attribute__((always_inline)) void f();",
        ):
            with self.subTest(source=source):
                self.assertTrue(inline_conflicts(source))

    def test_every_placement_macro_conflicts_with_forced_inlining(self):
        source, _ = splice_cpp_lines(
            (ROOT / "core/platform/attributes.h").read_text(encoding="utf-8"))
        placements = {
            name for name, body in re.findall(r"(?m)^[ \t]*#[ \t]*define[ \t]+(HS_\w+)(.*)$", source)
            if re.search(r"noinline|\bcold\b|FASTRUN|FLASHMEM", body)}
        self.assertTrue(placements)
        for name in sorted(placements):
            with self.subTest(name=name):
                self.assertTrue(inline_conflicts(f"{name} HS_HOT_INLINE void f();"))

    def test_conflict_line_keeps_preceding_macro_continuations(self):
        for newline in ("\n", "\r\n"):
            source = newline.join([
                "#define ROWS \\", "  first \\", "  second", "",
                "HS_FLASH_INLINE HS_HOT_INLINE void f();"])
            with self.subTest(newline=newline):
                self.assertEqual(inline_conflicts(source), [5])

    def test_accepts_distinct_declarations(self):
        self.assertEqual(inline_conflicts(
            "HS_FLASH_INLINE void setup(); HS_FLASH_MEMBER void init(); "
            "HS_SIZE_FLASH_MEMBER void start(); HS_O3_FN HS_HOT_INLINE void shade() {} "
            "FASTRUN void hot(); FLASHMEM void cold();"), [])

    def test_ignores_comments_strings_and_preprocessor_conditions(self):
        self.assertEqual(inline_conflicts(
            '// HS_FLASH_INLINE HS_HOT_INLINE\n'
            '/* HS_FLASH_INLINE HS_HOT_INLINE */\n'
            'auto s = "HS_FLASH_INLINE HS_HOT_INLINE";\n'
            'auto raw = R"tag(HS_FLASH_INLINE HS_HOT_INLINE)tag";\n'
            '#if defined(HS_FLASH_INLINE) && defined(HS_HOT_INLINE)\n'
            '#endif\n'), [])

    def test_macro_definitions_are_separate(self):
        self.assertEqual(inline_conflicts(
            '#define HS_FLASH_INLINE __attribute__((cold))\n'
            '#define HS_HOT_INLINE __attribute__((always_inline))\n'), [])

    def test_accepts_attributes_in_alternative_preprocessor_arms(self):
        self.assertEqual(inline_conflicts(
            '#if defined(__EMSCRIPTEN__)\n'
            'HS_NOINLINE_NOCLONE\n'
            '#else\n'
            '#if defined(__OPTIMIZE__)\n'
            'HS_HOT_INLINE\n'
            '#endif\n'
            '#endif\n'
            'void draw();\n'), [])
        self.assertEqual(inline_conflicts(
            '#if defined(__EMSCRIPTEN__)\n'
            '__attribute__((noinline))\n'
            '#else\n'
            '[[gnu::always_inline]]\n'
            '#endif\n'
            'void draw();\n'), [])

    def test_rejects_attributes_that_can_appear_together(self):
        self.assertEqual(inline_conflicts(
            '#if defined(__EMSCRIPTEN__)\n'
            'HS_NOINLINE_NOCLONE\n'
            '#endif\n'
            '#ifdef __OPTIMIZE__\n'
            'HS_HOT_INLINE\n'
            '#endif\n'
            'void draw();\n'), [2])

    def test_first_party_declarations_keep_annotations_exclusive(self):
        paths = [path for path in git_nul_list(
                     ROOT, 'ls-files', '-z', '--', '*.h', '*.hpp', '*.cpp', '*.cc', '*.inl', '*.ino')
                 if not path.startswith('core/vendor/') and (ROOT / path).is_file()]
        self.assertTrue(paths)
        for path in paths:
            with self.subTest(path=path):
                self.assertEqual(inline_conflicts((ROOT / path).read_text(encoding='utf-8')), [])


if __name__ == '__main__':
    unittest.main()
