"""Tests for the death-pin checker (tests/check_death_pins.py)."""

import contextlib
import io
from pathlib import Path
import os
import sys
import tempfile
import unittest
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tests"))
import check_death_pins as checker

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from git_test_env import git_run, isolated_env


class DeathPinUniqueness(unittest.TestCase):
    def check_fixture(self, source, pin, *, extra_sources=None, table=None):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / "tests").mkdir()
            (root / "core").mkdir()
            (root / "tests/guard_directories.txt").write_text("core\n", encoding="utf-8")
            (root / "tests/test_death.h").write_text(
                table if table is not None else
                '{"ordinary_case", case_ordinary_case, "core/guard.h", "' + pin + '"}',
                encoding="utf-8")
            (root / "core/guard.h").write_text(source, encoding="utf-8")
            for name, text in (extra_sources or {}).items():
                path = root / name
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text(text, encoding="utf-8")
            with mock.patch.object(sys, "argv", ["check", str(root)]), contextlib.redirect_stdout(io.StringIO()) as out:
                checker.main()
            return out.getvalue()

    def test_duplicate_guard_is_rejected(self):
        source = 'void first() { HS_CHECK(value > 0, "probe: positive"); }'
        pin = "(value > 0) probe: positive"
        self.assertIn("1 literal cases", self.check_fixture(source, pin))
        duplicate = source + 'void second() { HS_CHECK(value > 0, "probe: positive"); }'
        with self.assertRaisesRegex(SystemExit, "ordinary_case: pin identifies 2 guard sites"):
            self.check_fixture(duplicate, pin)

    def test_block_alive_uses_the_expanded_breadcrumb(self):
        source = 'HS_ASSERT_BLOCK_ALIVE(stamp, at(x, y), N * sizeof(Item), "probe");'
        pin = "((stamp).block_alive(at(x, y), N * sizeof(Item))) probe use-after-free!"
        self.assertIn("1 literal cases", self.check_fixture(source, pin))

    def test_registration_header_is_followed(self):
        source = 'HS_CHECK(value > 0, "probe: positive");'
        pin = "(value > 0) probe: positive"
        table = '{"ordinary_case", case_ordinary_case, "core/guard.h", "' + pin + '"}'
        self.assertIn("1 literal cases", self.check_fixture(
            source, pin, table='#include "tests/death/registry.h"',
            extra_sources={"tests/death/registry.h": table}))

    def test_missing_guard_is_rejected(self):
        pin = "(value > 0) probe: positive"
        self.check_fixture('HS_CHECK(value > 0, "probe: positive");', pin)
        with self.assertRaisesRegex(SystemExit, "pin identifies 0 guard sites"):
            self.check_fixture("", pin)

    def test_unregistered_death_definition_is_rejected(self):
        source = 'HS_CHECK(value > 0, "probe: positive");'
        pin = "(value > 0) probe: positive"
        table = '{"ordinary_case", case_ordinary_case, "core/guard.h", "' + pin + '"}'
        self.check_fixture(source, pin, table=table + '\ninline void case_ordinary_case() {}')
        with self.assertRaisesRegex(SystemExit, "missing from tests/death/registry.h: case_unregistered"):
            self.check_fixture(source, pin, table=table + '\ninline void case_unregistered() {}')

    def test_character_literals_preserve_guard_delimiters(self):
        source = '''HS_CHECK(c != ',' && c != '"' && c != '(' && c != ')', "msg");'''
        expected = '''(c != ',' && c != '"' && c != '(' && c != ')') msg'''
        self.assertEqual(list(checker.guard_texts(source)), [expected])
        pin = expected.replace('"', r'\"')
        self.assertIn("1 literal cases", self.check_fixture(source, pin))

    def test_formatted_guard_is_unique_for_concrete_and_prefix_pins(self):
        source = 'HS_CHECK(index < count, "index %lu outside [0, %lu)", index, count);'
        for pin in ("(index < count) index 5 outside [0, 2)", "(index < count) index ",
                    "(index < count) index 5 outside [0, "):
            with self.subTest(pin=pin):
                self.check_fixture(source, pin)
                with self.assertRaisesRegex(SystemExit, "pin identifies 2 guard sites"):
                    self.check_fixture(source + source, pin)

    def test_modulo_condition_is_not_a_printf_conversion(self):
        source = 'HS_CHECK(size % ALIGN == 0, "aligned %lu bytes", size);'
        self.check_fixture(source, "(size % ALIGN == 0) aligned ")
        self.assertFalse(checker.guard_matches("(size % ALIGN == 0) aligned %lu bytes", "(size % OTHER == 0) aligned 4 bytes"))

    def test_formatted_guard_rejects_longer_pin(self):
        guard = "(index < count) index %lu outside [0, %lu)"
        self.assertFalse(checker.guard_matches(guard, "(index < count) index 5 outside [0, 2) extra"))

    def test_format_scan_preserves_literal_percent_and_condition_tokens(self):
        guard = "(c != '(' && size % d == 0) aligned %lu, 100%%"
        self.assertTrue(checker.guard_matches(guard, "(c != '(' && size % d == 0) aligned 4, 100%"))
        self.assertFalse(checker.guard_matches(guard, "(c != '(' && size % d == 0) aligned bad, 100%"))

    def test_direct_cold_failure_is_counted(self):
        source = 'hs::check_fail(HS_CHECK_SITE("false"), "allocation failed");'
        pin = "(false) allocation failed"
        self.check_fixture(source, pin)
        with self.assertRaisesRegex(SystemExit, "pin identifies 2 guard sites"):
            self.check_fixture(source + source.replace("hs::", ""), pin)

    def test_path_suffix_alias_is_rejected(self):
        source = 'HS_CHECK(value > 0, "probe: positive");'
        pin = "(value > 0) probe: positive"
        with self.assertRaisesRegex(SystemExit, "also matches core/core/guard.h"):
            self.check_fixture(source, pin, extra_sources={"core/core/guard.h": source})

    def test_same_named_guard_in_another_directory_is_distinct(self):
        source = 'HS_CHECK(value > 0, "probe: positive");'
        pin = "(value > 0) probe: positive"
        table = '{"ordinary_case", case_ordinary_case, "core/a/guard.h", "' + pin + '"}'
        self.check_fixture("", pin, table=table, extra_sources={
            "core/a/guard.h": source, "core/b/guard.h": source})

    def test_admission_marker_detail_keeps_the_literal_guard(self):
        row = '{"sample", case_sample, "core/guard.h", "guard", false, ADMITTED_MARKER}'
        self.assertEqual(checker.pins(row), [("sample", "core/guard.h", "guard")])
        with self.assertRaisesRegex(ValueError, "parsed 0 of 1 death-case rows"):
            checker.pins(row.replace("ADMITTED_MARKER", "UNKNOWN_MARKER"))

    def test_malformed_row_is_rejected(self):
        source = 'HS_CHECK(value > 0, "probe: positive");'
        pin = "(value > 0) probe: positive"
        self.check_fixture(source, pin)
        with self.assertRaisesRegex(ValueError, "parsed 0 of 1 death-case rows"):
            self.check_fixture(source, pin, table='{"ordinary_case", case_ordinary_case, "core/guard.h", nullptr}')

    def test_row_with_a_function_expression_is_rejected(self):
        for function in ("case_probe<1>", "case_probe<1, 2>", "&case_probe"):
            with self.subTest(function=function), \
                    self.assertRaisesRegex(ValueError, "parsed 0 of 1 death-case rows"):
                checker.pins('{"probe", ' + function + ', "core/guard.h", "(value > 0) probe"}')
        self.assertEqual(checker.pins('Field{"count", &Values::count, "Count", {.max = 1}}'), [])

    def test_raw_assert_is_rejected(self):
        pin = "(value > 0) probe: positive"
        guard = 'HS_CHECK(value > 0, "probe: positive");\n'
        self.check_fixture(guard + '// assert(x)\nstatic_assert(true);\nauto s = "assert(x)";\n', pin)
        for raw in ("assert(value);\n", "#include <cassert>\n", "#include <assert.h>\n"):
            with self.subTest(raw=raw), self.assertRaisesRegex(SystemExit, r"core/guard.h:2"):
                self.check_fixture(guard + raw, pin)
        with self.assertRaisesRegex(SystemExit, r"core/guard.h:3"):
            self.check_fixture(guard + "auto quote = '\"';\nassert(value);\n", pin)

    def test_empty_table_is_rejected(self):
        source = 'HS_CHECK(value > 0, "probe: positive");'
        pin = "(value > 0) probe: positive"
        self.check_fixture(source, pin)
        with self.assertRaisesRegex(SystemExit, "no literal death pins found"):
            self.check_fixture(source, pin, table="")


class NewGuardsNeedACase(unittest.TestCase):
    GUARD = 'HS_CHECK(value > 0, "probe: positive");\n'
    PIN = '{"probe_case", case_probe_case, "core/guard.h", "(value > 0) probe: positive"}'
    OTHER = '{"other_case", case_other_case, "core/other.h", "(true) other"}'

    def setUp(self):
        tmp = tempfile.TemporaryDirectory(ignore_cleanup_errors=True)
        self.addCleanup(tmp.cleanup)
        self.repo = Path(tmp.name)
        self.git("init", "--quiet")
        self.commit({"tests/guard_directories.txt": "core\n",
                     "tests/test_death.h": self.OTHER,
                     "core/other.h": 'HS_CHECK(true, "other");\n'})
        self.base = self.git("rev-parse", "HEAD")

    def git(self, *args):
        return git_run(self.repo, *args).stdout.strip()

    def commit(self, files):
        for name, text in files.items():
            path = self.repo / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(text, encoding="utf-8", newline="\n")
        self.git("add", "-A")
        self.git("commit", "--quiet", "-m", "change")
        return self.git("rev-parse", "HEAD")

    def missing(self, files):
        tip = self.commit(files)
        with mock.patch.dict(os.environ, isolated_env(), clear=True):
            return checker.new_guards(self.repo, self.base, tip)

    def test_added_guard_without_a_case_is_reported(self):
        self.assertEqual(self.missing({"core/guard.h": self.GUARD}),
                         ["core/guard.h:1: (value > 0) probe: positive"])

    def test_added_guard_with_a_case_passes(self):
        self.assertEqual(self.missing({"core/guard.h": self.GUARD,
                                       "tests/test_death.h": self.OTHER + "\n" + self.PIN}), [])

    def test_block_commented_pin_does_not_cover_added_guard(self):
        self.assertEqual(self.missing({"core/guard.h": self.GUARD,
                                       "tests/test_death.h": self.OTHER + "\n/*\n" + self.PIN + "\n*/"}),
                         ["core/guard.h:1: (value > 0) probe: positive"])

    def test_direct_failure_without_a_literal_message_is_reported(self):
        for arguments in ('HS_CHECK_SITE("p != nullptr")', 'HS_CHECK_SITE("p != nullptr"), message'):
            with self.subTest(arguments=arguments):
                self.assertEqual(self.missing({"core/guard.h": f"hs::check_fail({arguments});\n"}),
                                 ["core/guard.h:1: (p != nullptr) "])

    def test_guard_text_already_in_the_base_passes_when_moved(self):
        self.base = self.commit({"core/old.h": self.GUARD})
        (self.repo / "core/old.h").unlink()
        self.assertEqual(self.missing({"core/guard.h": self.GUARD}), [])

    def test_guard_copied_from_an_unchanged_file_needs_a_case(self):
        self.base = self.commit({"core/old.h": self.GUARD})
        self.assertEqual(self.missing({"core/guard.h": self.GUARD}),
                         ["core/guard.h:1: (value > 0) probe: positive"])

    def test_guard_retained_in_a_modified_file_cannot_cover_a_copy(self):
        self.base = self.commit({"core/old.h": self.GUARD})
        self.assertEqual(self.missing({"core/old.h": "\n" + self.GUARD, "core/guard.h": self.GUARD}),
                         ["core/guard.h:1: (value > 0) probe: positive"])

    def test_moved_guard_covers_only_one_new_site(self):
        self.base = self.commit({"core/old.h": self.GUARD})
        self.assertEqual(self.missing({"core/old.h": "", "core/guard.h": self.GUARD * 2}),
                         ["core/guard.h:2: (value > 0) probe: positive"])

    def test_guard_copied_in_the_same_file_needs_a_case(self):
        self.base = self.commit({"core/guard.h": self.GUARD})
        self.assertEqual(self.missing({"core/guard.h": self.GUARD * 2}),
                         ["core/guard.h:2: (value > 0) probe: positive"])

    def test_waiver_needs_a_reason(self):
        self.assertEqual(self.missing({"core/guard.h": "// no death case: device-only\n" + self.GUARD}), [])
        self.assertEqual(len(self.missing({"core/guard.h": "// no death case:\n" + self.GUARD})), 1)

    def test_trailing_waiver_applies_only_to_its_guard(self):
        waived = self.GUARD.rstrip("\n") + " // no death case: device-only\n"
        self.assertEqual(self.missing({"core/guard.h": waived}), [])
        next_guard = 'HS_CHECK(other > 0, "probe: other positive");\n'
        self.assertEqual(self.missing({"core/guard.h": waived + next_guard}),
                         ["core/guard.h:2: (other > 0) probe: other positive"])

    def test_audit_check_needs_no_case(self):
        self.assertEqual(self.missing({"core/guard.h": self.GUARD.replace("HS_CHECK", "HS_AUDIT_CHECK")}), [])

    def test_block_alive_needs_no_case_until_promoted(self):
        audit = 'HS_ASSERT_BLOCK_ALIVE(stamp, ptr, size, "probe");'
        self.assertEqual(self.missing({"core/guard.h": audit}), [])
        self.base = self.git("rev-parse", "HEAD")
        guard = 'HS_CHECK((stamp).block_alive(ptr, size), "probe use-after-free!");'
        self.assertEqual(self.missing({"core/guard.h": guard}),
                         ["core/guard.h:1: ((stamp).block_alive(ptr, size)) probe use-after-free!"])

    def test_promoting_an_audit_guard_needs_a_case(self):
        self.base = self.commit({"core/guard.h": self.GUARD.replace("HS_CHECK", "HS_AUDIT_CHECK")})
        self.assertEqual(self.missing({"core/guard.h": self.GUARD}),
                         ["core/guard.h:1: (value > 0) probe: positive"])
        self.assertEqual(self.missing({"tests/test_death.h": '#include "tests/death/registry.hpp"\n',
                                       "tests/death/registry.hpp": self.PIN}), [])

    def test_reworded_guard_counts_as_new(self):
        self.base = self.commit({"core/guard.h": self.GUARD})
        self.assertEqual(len(self.missing({"core/guard.h": self.GUARD.replace("positive", "above zero")})), 1)

    def test_explicit_rename_of_existing_guard_passes(self):
        self.base = self.commit({"core/guard.h": self.GUARD})
        aliases = [("core/guard.h", "(value > 0) probe: positive",
                    "(renamed_value > 0) probe: positive")]
        with mock.patch.object(checker, "GUARD_RENAME_PINS", aliases):
            self.assertEqual(self.missing({"core/guard.h": self.GUARD.replace("value", "renamed_value")}), [])

    def test_command_line_fails_on_a_missing_case(self):
        tip = self.commit({"core/guard.h": self.GUARD})
        with mock.patch.dict(os.environ, isolated_env(), clear=True), \
                mock.patch.object(sys, "argv", ["check", str(self.repo), "--new-guards", self.base, tip]), \
                contextlib.redirect_stdout(io.StringIO()) as out, \
                self.assertRaisesRegex(SystemExit, "1 new guard"):
            checker.main()
        self.assertIn("core/guard.h:1:", out.getvalue())


class GuardRenamePins(unittest.TestCase):
    def match(self, old, new, before=None, after=None):
        file = 'core/guard.h'
        with mock.patch.object(checker, 'GUARD_RENAME_PINS', [(file, old, new)]):
            return checker.renamed_guards(
                before if before is not None else 'HS_CHECK' + old.replace(') positive', ', "positive");'),
                after if after is not None else 'HS_CHECK' + new.replace(') positive', ', "positive");'), file)

    def test_identifier_rename(self):
        self.assertEqual(self.match('(VALUE > 0) positive', '(value > 0) positive'), {'(value>0)positive'})

    def test_missing_base_guard(self):
        self.assertEqual(self.match('(VALUE > 0) positive', '(value > 0) positive', before=''), set())

    def test_unlisted_guard(self):
        with mock.patch.object(checker, 'GUARD_RENAME_PINS', []):
            self.assertEqual(checker.renamed_guards('HS_CHECK(VALUE > 0, "positive");',
                                                   'HS_CHECK(value > 0, "positive");', 'core/guard.h'), set())

    def test_added_guard(self):
        self.assertEqual(self.match('(VALUE > 0) positive', '(value > 0) positive',
                                   after='HS_CHECK(value > 0, "positive"); HS_CHECK(true, "extra");'), set())

    def test_operator_number_or_message_change(self):
        for new in ('(value >= 0) positive', '(value > 1) positive', '(value > 0) changed'):
            with self.subTest(new=new):
                self.assertEqual(self.match('(VALUE > 0) positive', new,
                                           after='HS_CHECK' + new.replace(') positive', ', "positive");').replace(') changed', ', "changed");')), set())

    def test_inconsistent_identifier_mapping(self):
        self.assertEqual(self.match('(VALUE > 0 && VALUE < 4) positive',
                                    '(lower > 0 && upper < 4) positive'), set())



if __name__ == "__main__":
    unittest.main()
