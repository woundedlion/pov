import contextlib
import io
import re
import sys
import tempfile
import unittest
from pathlib import Path, PurePosixPath

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import build_pins
import docs_check
import docs_sync
import engine_source_state
from git_test_env import git_run


class EngineSourceState(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.git("init", "-q")
        self.git("config", "user.name", "Source state test")
        self.git("config", "user.email", "source-state@example.invalid")
        self.git("config", "core.autocrlf", "false")
        self.git("config", "core.hooksPath", ".no-hooks")
        self.original = "Authored explanation.\n\n<!-- docs-check: tree exhaustive -->\n```\n├── absent.txt  Stale entry\n├── old.txt  Existing description\n└── new.txt  New source\n```\n"
        self.write("README.md", self.original)
        self.write("old.txt", "source")
        self.write("new.txt", "added source")
        self.git("add", "README.md", "old.txt", "new.txt")
        self.git("commit", "-qm", "fixture")

    def git(self, *arguments):
        return git_run(self.root, *arguments)

    def write(self, name, text):
        (self.root / name).write_text(text, encoding="utf-8", newline="\n")

    def generate(self):
        _, entries = docs_check.tracked_entries(self.root)
        with contextlib.redirect_stdout(io.StringIO()):
            generated = docs_sync.sync_text(
                PurePosixPath("README.md"), self.original, entries, {}, {})
        self.assertNotIn("absent.txt", generated)
        self.assertNotEqual(generated, self.original)
        self.write("README.md", generated)
        return generated

    def test_generated_documentation_edits_are_dirty(self):
        self.assertEqual(engine_source_state.changed_sources(self.root), [])
        self.generate()
        self.assertEqual(engine_source_state.changed_sources(self.root), ["README.md"])
        self.git("add", "README.md")
        self.assertEqual(engine_source_state.changed_sources(self.root), ["README.md"])

    def test_authored_prose_change_remains_dirty(self):
        generated = self.generate()
        self.git("add", "README.md")
        self.git("commit", "-qm", "generated documentation")
        self.assertEqual(engine_source_state.changed_sources(self.root), [])
        self.write("README.md", generated.replace("Authored explanation", "Edited explanation"))
        self.assertEqual(engine_source_state.changed_sources(self.root), ["README.md"])

    def test_untracked_sources_remain_dirty(self):
        self.write("new.shader.json", "{}")
        self.assertEqual(engine_source_state.changed_sources(self.root), ["new.shader.json"])

    def test_source_edits_remain_dirty_with_generated_docs(self):
        self.generate()
        self.write("old.txt", "changed source")
        self.assertIn("old.txt", engine_source_state.changed_sources(self.root))

    def test_deleted_and_new_documents_remain_dirty(self):
        (self.root / "README.md").unlink()
        self.assertIn("README.md", engine_source_state.changed_sources(self.root))
        self.write("README.md", self.original)
        self.write("new.md", "New prose\n")
        self.git("add", "new.md")
        self.assertIn("new.md", engine_source_state.changed_sources(self.root))

    def test_unshipped_docs_do_not_dirty_source_provenance(self):
        (self.root / "docs/specs").mkdir(parents=True)
        self.write("docs/specs/README.md", "Specs\n")
        self.git("add", "docs/specs/README.md")
        self.git("commit", "-qm", "specs index")
        self.write("docs/specs/README.md", "Specs\n\n| new row |\n")
        self.write("docs/specs/proposal.md", "Draft\n")
        self.assertEqual(engine_source_state.changed_sources(self.root), [])

    def test_board_files_are_excluded_but_hardware_headers_ship(self):
        (self.root / "hardware/phantasm").mkdir(parents=True)
        self.write("hardware/phantasm/board.kicad_pcb", "board")
        self.assertEqual(engine_source_state.changed_sources(self.root), [])
        self.write("hardware/x.h", "#pragma once\n")
        self.assertEqual(engine_source_state.changed_sources(self.root), ["hardware/x.h"])

    def test_rename_into_unshipped_docs_reports_the_old_path(self):
        (self.root / "docs/specs").mkdir(parents=True)
        self.git("mv", "old.txt", "docs/specs/old.txt")
        self.assertEqual(engine_source_state.changed_sources(self.root), ["old.txt"])

    def test_shipped_screenshots_remain_dirty(self):
        (self.root / "docs/screenshots").mkdir(parents=True)
        (self.root / "docs/screenshots/Effect.png").write_bytes(b"png")
        self.assertEqual(engine_source_state.changed_sources(self.root),
                         ["docs/screenshots/Effect.png"])

    def test_every_installed_source_ships(self):
        installed = build_pins.installed_sources()
        self.assertTrue(installed)
        for path in installed:
            with self.subTest(path=path):
                self.assertTrue(engine_source_state.ships(path))

    def test_wasm_ci_caches_do_not_dirty_source_provenance(self):
        project = Path(__file__).resolve().parents[2]
        workflow = (project / ".github/workflows/ci.yml").read_text(encoding="utf-8")
        job = re.split(r"^  [a-z][a-z-]*:", workflow.split("  wasm:\n", 1)[1],
                       maxsplit=1, flags=re.MULTILINE)[0]
        cache_paths = [
            re.search(r"CCACHE_DIR: (.+)", job).group(1),
            re.search(r"actions-cache-folder: (.+)", job).group(1),
        ]
        self.write(".gitignore", (project / ".gitignore").read_text(encoding="utf-8"))
        self.git("add", ".gitignore")
        self.git("commit", "-qm", "build output exclusions")
        for value in cache_paths:
            relative = value.replace("${{ github.workspace }}/", "").replace(
                "${{ steps.pins.outputs.emsdk }}", "5.0.0")
            cache = self.root / relative
            cache.mkdir(parents=True)
            (cache / "toolchain-cache.bin").write_bytes(b"cached compiler output")
        self.assertEqual(engine_source_state.changed_sources(self.root), [])
        self.write("untracked.cpp", "int source;\n")
        self.assertEqual(engine_source_state.changed_sources(self.root), ["untracked.cpp"])


if __name__ == "__main__":
    unittest.main()
