import contextlib
import io
import re
import subprocess
from unittest import mock
import sys
import tempfile
import unittest
from pathlib import Path

TOOLS = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(TOOLS))

import doc_coverage as cov  # noqa: E402

ROOT = Path(tempfile.gettempdir()).resolve() / "repo"
PREFIX = ROOT.as_posix()


def warning(path, line, body):
    return f"{PREFIX}/{path}:{line}: warning: {body} is not documented."


def item(name, kind, scope):
    return cov.Undocumented("a.h", 1, name, kind, scope)


class TestParse(unittest.TestCase):
    def test_member_warning_yields_name_kind_and_scope(self):
        (found,) = cov.parse(warning(
            "core/a.h", 12,
            "Member edge_offset(const Point &p, int &axis) const (function) "
            "of struct SDF::WireLattice"), ROOT)
        self.assertEqual(found, cov.Undocumented(
            "core/a.h", 12, "edge_offset(const Point &p, int &axis) const",
            "function", "SDF::WireLattice"))

    def test_normalizes_path_and_preserves_command_backslashes(self):
        path = f"{PREFIX}/core/a.h".replace("/", "\\")
        message = r"Unknown command \foo"
        self.assertEqual(cov.parse(f"{path}:12: warning: {message}", ROOT), [
            cov.Undocumented("core/a.h", 12, message, "warning", "")])

    def test_incomplete_warning_keeps_continuation(self):
        text = (f"{PREFIX}/core/a.h:12: warning: The following parameter of "
                "f(int x) is not documented:\n  parameter 'x'\n")
        self.assertEqual(cov.parse(text, ROOT), [cov.Undocumented(
            "core/a.h", 12, "The following parameter of f(int x) is not "
            "documented: parameter 'x'", "warning", "")])


class TestExempt(unittest.TestCase):
    def test_ordinary_operator_is_not_exempt(self):
        self.assertFalse(cov.exempt(item(
            "operator+(const Vec &b) const", "function", "Vec")))
        self.assertFalse(cov.exempt(item(
            "operator==(const Vec &b) const", "function", "Vec")))

    def test_module_entry_point_is_exempt(self):
        self.assertTrue(cov.exempt(item(
            "run_sdf_tests()", "function", "hs_test::sdf_tests")))
        self.assertFalse(cov.exempt(item(
            "run_sdf_cases()", "function", "hs_test::sdf_tests")))

    def test_spec_exemption_covers_only_fields_the_base_declares(self):
        source = (TOOLS.parent / "core/render/pullback/composed_policies.h").read_text(encoding="utf-8")
        body = source.split("\nstruct Spec {\n", 1)[1].split("\n};", 1)[0]
        declared = set(re.findall(r"^  static constexpr \w+ (\w+)\b", body, re.M))
        self.assertIn("SOURCE_MORPH", declared)
        self.assertLessEqual(cov.SPEC_FIELDS, declared)
        for name, exempt in (("TEMPORAL", True), ("BRIGHTNESS", False)):
            self.assertEqual(cov.exempt(item(name, "variable", "Demo::DemoSpec")), exempt)
        self.assertFalse(cov.exempt(item("TEMPORAL", "variable", "Pullback::Spec")))


class TestScaffoldMacros(unittest.TestCase):
    def test_macro_undefined_by_an_included_rows_header_is_exempt(self):
        row = cov.Undocumented("t/a.h", 3, "ROW(name)", "macro definition", "a.h")
        other = cov.Undocumented("t/a.h", 5, "KEEP(name)", "macro definition", "a.h")
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / "t").mkdir()
            (root / "t/rows.h").write_text("ROW(x)\n#undef ROW\n", encoding="utf-8")
            (root / "t/a.h").write_text(
                '#define ROW(name) #name,\n#include "t/rows.h"\n'
                "#define KEEP(name) name\n", encoding="utf-8")
            self.assertEqual(cov.locations([row, other], root), [other])
            (root / "t/a.h").write_text(
                '#define ROW(name) #name,\n#include "rows.h"\n', encoding="utf-8")
            self.assertEqual(cov.locations([row], root), [])
            (root / "t/rows.h").write_text("ROW(x)\n", encoding="utf-8")
            self.assertEqual(cov.locations([row], root), [row])


class TestMain(unittest.TestCase):
    def test_doxygen_receives_utf8_config(self):
        with mock.patch.object(cov.subprocess, "run", side_effect=FileNotFoundError) as run:
            with self.assertRaises(FileNotFoundError):
                cov.run_doxygen("doxygen", TOOLS.parent, ["core"])
        self.assertEqual(run.call_args.kwargs.get("encoding"), "utf-8")

    def test_tool_errors_are_distinct_from_coverage_failures(self):
        for error in (OSError("missing executable"), subprocess.CalledProcessError(1, "git")):
            with self.subTest(error=error), \
                 mock.patch.object(cov, "source_files", side_effect=error), \
                 contextlib.redirect_stderr(io.StringIO()) as errors:
                self.assertEqual(cov.main([]), 2)
                self.assertIn("tooling error", errors.getvalue())
        with mock.patch.object(cov, "source_files", return_value=["a.h"]), \
             mock.patch.object(cov, "missing_file_blocks", return_value=[]), \
             mock.patch.object(cov, "run_doxygen", side_effect=FileNotFoundError("doxygen")), \
             contextlib.redirect_stderr(io.StringIO()) as errors:
            self.assertEqual(cov.main([]), 2)
        self.assertIn("doxygen", errors.getvalue())

    def test_incomplete_parameter_warning_fails(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / "a.h").write_text("/** @file */", encoding="utf-8")
            text = (f"{root.as_posix()}/a.h:12: warning: The following parameter "
                    "of f(int x) is not documented:\n  parameter 'x'\n")
            with mock.patch.object(cov, "source_files", return_value=["a.h"]), \
                 mock.patch.object(cov, "run_doxygen", return_value=cov.parse(text, root)), \
                 contextlib.redirect_stdout(io.StringIO()) as output, \
                 contextlib.redirect_stderr(io.StringIO()):
                self.assertEqual(cov.main(["--root", str(root)]), 1)
            self.assertIn("parameter 'x'", output.getvalue())

    def test_complete_input_passes_and_missing_file_block_fails(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / "a.h").write_text("/** @file */", encoding="utf-8")
            with mock.patch.object(cov, "source_files", return_value=["a.h"]), \
                 mock.patch.object(cov, "run_doxygen", return_value=[]), \
                 contextlib.redirect_stdout(io.StringIO()), \
                 contextlib.redirect_stderr(io.StringIO()):
                self.assertEqual(cov.main(["--root", str(root)]), 0)
                (root / "a.h").write_text("", encoding="utf-8")
                self.assertEqual(cov.main(["--root", str(root)]), 1)


class TestAllowlist(unittest.TestCase):
    def run_main(self, root, sources, text, allowed, paths=()):
        (root / "allow.txt").write_text(
            "# comment\n" + "".join(f"{path}\n" for path in allowed),
            encoding="utf-8")
        with mock.patch.object(cov, "source_files", return_value=sources), \
             mock.patch.object(cov, "run_doxygen", return_value=cov.parse(text, root)), \
             contextlib.redirect_stdout(io.StringIO()) as output, \
             contextlib.redirect_stderr(io.StringIO()):
            status = cov.main(["--root", str(root), "--allowlist", "allow.txt",
                               *paths])
        return status, output.getvalue()

    def test_listed_findings_pass_and_unlisted_or_stale_entries_fail(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            for name in ("a.h", "b.h"):
                (root / name).write_text("/** @file */", encoding="utf-8")
            text = (f"{root.as_posix()}/a.h:3: warning: Member f() (function) "
                    "of namespace n is not documented.")
            self.assertEqual(
                self.run_main(root, ["a.h", "b.h"], text, ["a.h"])[0], 0)
            status, output = self.run_main(root, ["a.h", "b.h"], text, [])
            self.assertEqual(status, 1)
            self.assertIn("a.h:3", output)
            status, output = self.run_main(root, ["a.h", "b.h"], text,
                                           ["a.h", "b.h"])
            self.assertEqual(status, 1)
            self.assertIn("b.h:1: allowlisted but has no findings", output)

    def test_scoped_run_ignores_findings_outside_its_inputs(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / "a.h").write_text("/** @file */", encoding="utf-8")
            text = (f"{root.as_posix()}/core/b.h:3: warning: Member f() "
                    "(function) of namespace n is not documented.")
            self.assertEqual(
                self.run_main(root, ["a.h"], text, [], ["a.h"])[0], 0)
            self.assertEqual(self.run_main(root, ["a.h"], text, [])[0], 1)



class TestUndocumentedConstructors(unittest.TestCase):
    def test_doxygen_xml_distinguishes_user_written_undocumented_default_ctors(self):
        def member(scope, args, line, *, name=None, doc="", body=True, access="public"):
            name = name or scope
            body_start = f' bodystart="{line}"' if body else ""
            return f"""
                <memberdef kind="function" prot="{access}">
                  <qualifiedname>{scope}::{name}</qualifiedname>
                  <argsstring>{args}</argsstring>
                  <briefdescription>{doc}</briefdescription>
                  <location file="{PREFIX}/core/probe.h" line="{line}"{body_start}/>
                </memberdef>
            """

        with tempfile.TemporaryDirectory() as directory:
            xml_dir = Path(directory)
            scopes = ["CtorProbe", "Documented", "Defaulted", "Deleted", "Declared", "Specialized", "Nested"]
            index = "".join(f'<compound kind="struct" refid="{scope}"/>' for scope in scopes)
            (xml_dir / "index.xml").write_text(f"<doxygenindex>{index}</doxygenindex>", encoding="utf-8")
            members = {
                "CtorProbe": (member("CtorProbe", "() noexcept", 3)
                              + member("CtorProbe", "(int)", 4)
                              + member("CtorProbe", "()", 5, name="method")
                              + member("CtorProbe", "()", 6, name="~CtorProbe")
                              + member("CtorProbe", "()", 7, access="private")),
                "Documented": member("Documented", "()", 11, doc="<para>Initialize.</para>"),
                "Defaulted": member("Defaulted", "()=default", 14, body=False),
                "Deleted": member("Deleted", "()=delete", 17, body=False),
                "Declared": member("Declared", "()", 20, body=False),
                "Specialized": (member("Foo&lt; int &gt;", "()", 23, name="Foo")
                                + member("Foo&lt; int &gt;", "()", 24, name="method")),
                "Nested": member("Foo&lt; int &gt;::Bar&lt; ns::T&lt; int &gt; &gt;", "()", 28, name="Bar"),
            }
            for scope, declarations in members.items():
                (xml_dir / f"{scope}.xml").write_text(
                    f"<doxygen><compounddef><sectiondef>{declarations}"
                    "</sectiondef></compounddef></doxygen>", encoding="utf-8")

            self.assertEqual(cov.undocumented_constructors(xml_dir, ROOT), [
                cov.Undocumented("core/probe.h", 3, "CtorProbe() noexcept",
                                 "function", "CtorProbe"),
                cov.Undocumented("core/probe.h", 23, "Foo()", "function", "Foo< int >"),
                cov.Undocumented("core/probe.h", 28, "Bar()", "function", "Foo< int >::Bar< ns::T< int > >")])


class TestSilentDeclarations(unittest.TestCase):
    def test_undocumented_empty_struct_and_concept_are_reported(self):
        self.assertEqual([(i.line, i.name, i.kind) for i in cov.silent_declarations(
            "a.h",
            "struct Tag {};\n"
            "template <typename T>\nconcept C = true;\n"
            "struct Base : std::false_type {};\n")], [
            (1, "Tag", "empty struct"), (3, "C", "concept"),
            (4, "Base", "empty struct")])


    def test_only_attached_doxygen_comments_exempt_declarations(self):
        found = cov.silent_declarations(
            "a.h",
            "// plain\nstruct PlainLine {};\n"
            "/* plain */\nstruct PlainBlock {};\n"
            "/// Detached doc.\n\nstruct Detached {};\n"
            "int a; /**< Member. */\nstruct AfterBlock {};\n"
            "int b; /*!< Member. */\nstruct AfterBangBlock {};\n"
            "int c;\n///< Member.\nstruct AfterLine {};\n"
            "int d;\n//!< Member.\ntemplate <typename T>\nconcept AfterBangLine = true;\n"
            "/// Attached doc.\nstruct DocumentedLine {};\n"
            "//! Attached doc.\ntemplate <typename T>\nconcept DocumentedConcept = true;\n"
            "/** Attached doc. */\nstruct DocumentedBlock {};\n"
            "/*! Attached doc. */\nstruct DocumentedBangBlock {};\n"
            "struct Trailing {}; ///< Attached doc.\n"
            "struct TrailingBang {}; //!< Attached doc.\n",
        )
        self.assertEqual([item.name for item in found], [
            "PlainLine", "PlainBlock", "Detached", "AfterBlock", "AfterBangBlock",
            "AfterLine", "AfterBangLine",
        ])

    def test_operator_contract_members_are_exempt_in_op_namespaces(self):
        declaration = "struct Params {};"
        self.assertEqual([item.name for item in cov.silent_declarations("a.h", declaration)],
                         ["Params"])
        self.assertEqual(cov.silent_declarations("a.h", f"namespace Pullback::Interp::Op {{ {declaration} }}"), [])


if __name__ == "__main__":
    unittest.main()
