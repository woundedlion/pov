import contextlib
import io
import sys
import tempfile
import unittest
import unittest.mock
from pathlib import Path

TOOLS = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(TOOLS))

import docs_images as di  # noqa: E402
from git_test_env import git_run  # noqa: E402


class TestDocsImagesStage(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.repo = Path(self.tmp.name) / "repo"
        self.html = self.repo / "build" / "docs" / "html"
        self.html.mkdir(parents=True)
        self.addCleanup(self.tmp.cleanup)

    def write_page(self, body, name="index.html"):
        (self.html / name).write_text(body, encoding="utf-8")

    def write_asset(self, relative, data=b"png"):
        path = self.repo / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
        return path

    def test_repo_relative_image_is_staged_into_the_artifact(self):
        self.write_page('<img src="docs/screenshots/IslamicStars.png" width="640">')
        self.write_asset("docs/screenshots/IslamicStars.png", b"pixels")
        errors, staged, checked = di.stage(self.html, self.repo)
        self.assertEqual(errors, [])
        self.assertEqual((staged, checked), (1, 1))
        copied = self.html / "docs" / "screenshots" / "IslamicStars.png"
        self.assertEqual(copied.read_bytes(), b"pixels")

    def test_stage_refreshes_a_changed_repository_image(self):
        self.write_page('<img src="docs/A.png">')
        source = self.write_asset("docs/A.png", b"old")
        self.assertEqual(di.stage(self.html, self.repo), ([], 1, 1))
        source.write_bytes(b"new")
        self.assertEqual(di.stage(self.html, self.repo), ([], 1, 1))
        self.assertEqual((self.html / "docs/A.png").read_bytes(), b"new")

    def test_stage_uses_the_displayed_image(self):
        self.write_page('<img data-src="preview.png" alt=\'src="text.png"\' src\n = "full.png">')
        self.write_asset("full.png", b"full")
        self.assertEqual(di.stage(self.html, self.repo), ([], 1, 1))
        self.assertEqual((self.html / "full.png").read_bytes(), b"full")

    def test_image_already_in_the_artifact_is_not_restaged(self):
        self.write_page('<img src="inherit_graph_0.png" alt="">')
        (self.html / "inherit_graph_0.png").write_bytes(b"generated")
        errors, staged, checked = di.stage(self.html, self.repo)
        self.assertEqual((errors, staged, checked), ([], 0, 0))

    def test_noncanonical_artifact_root_is_resolved(self):
        self.write_page('<img src="docs/A.png">')
        self.write_asset("docs/A.png", b"pixels")
        self.assertEqual(di.stage(self.html / ".." / "html", self.repo), ([], 1, 1))

    def test_reference_missing_everywhere_is_reported(self):
        self.write_page('<img alt="gone" src="docs/screenshots/Gone.png">')
        errors, staged, _ = di.stage(self.html, self.repo)
        self.assertEqual(staged, 0)
        self.assertEqual(len(errors), 1)
        self.assertIn("docs/screenshots/Gone.png", errors[0])

    def test_absolute_and_data_sources_are_left_alone(self):
        self.write_page('<img src="https://example.com/a.png">'
                        '<img src="//example.com/b.png">'
                        '<IMG SRC="data:image/png;base64,AAAA">')
        self.assertEqual(di.stage(self.html, self.repo), ([], 0, 0))

    def test_reference_escaping_the_artifact_is_reported(self):
        self.write_page('<img src="../../../secrets/key.png">')
        self.write_asset("secrets/key.png")
        errors, _, _ = di.stage(self.html, self.repo)
        self.assertEqual(len(errors), 1)
        self.assertIn("outside the artifact", errors[0])

    def test_query_and_fragment_are_stripped_before_resolving(self):
        self.write_page('<img src="docs/screenshots/A.png?v=2#top">')
        self.write_asset("docs/screenshots/A.png")
        self.assertEqual(di.stage(self.html, self.repo), ([], 1, 1))

    def test_percent_escapes_are_decoded(self):
        self.write_page('<img src="docs/screenshots/Ring%20Spin.png">')
        self.write_asset("docs/screenshots/Ring Spin.png")
        self.assertEqual(di.stage(self.html, self.repo), ([], 1, 1))

    def test_nested_pages_resolve_against_their_own_directory(self):
        (self.html / "sub").mkdir()
        self.write_page('<img src="../docs/screenshots/B.png">', name="sub/page.html")
        self.write_asset("docs/screenshots/B.png")
        self.assertEqual(di.stage(self.html, self.repo), ([], 1, 1))

    def test_empty_source_is_reported(self):
        self.write_page('<img src="">')
        errors, _, _ = di.stage(self.html, self.repo)
        self.assertEqual(len(errors), 1)
        self.assertIn("no path component", errors[0])

    def test_an_artifact_with_no_image_reference_is_a_tooling_error(self):
        # A gallery-less artifact is the vacuous pass --stage must refuse.
        self.write_page("<p>no images here</p>")
        with contextlib.redirect_stderr(io.StringIO()) as err:
            status = di.main(["--stage", str(self.html),
                              "--root", str(self.repo)])
        self.assertEqual(status, 2)
        self.assertIn("tooling error", err.getvalue())

    def test_doxygen_footer_cannot_certify_a_galleryless_artifact(self):
        footer = '<img class="footer" src="doxygen.svg" alt="doxygen">'
        self.write_page(footer)
        (self.html / "doxygen.svg").write_bytes(b"generated")
        with contextlib.redirect_stderr(io.StringIO()) as err:
            status = di.main(["--stage", str(self.html), "--root", str(self.repo)])
        self.assertEqual(status, 2)
        self.assertIn("no repository-relative image references", err.getvalue())
        self.write_asset("docs/gallery.png")
        self.write_page(footer + '<img src="docs/gallery.png">')
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(di.main(["--stage", str(self.html),
                                      "--root", str(self.repo)]), 0)
            self.assertEqual(di.main(["--stage", str(self.html),
                                      "--root", str(self.repo)]), 0)
        self.assertEqual(di.stage(self.html, self.repo), ([], 0, 1))


class TestDocsImagesVerify(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.repo = Path(self.tmp.name) / "repo"
        self.repo.mkdir(parents=True)
        self.addCleanup(self.tmp.cleanup)
        self.git("init", "-q")

    def git(self, *args):
        git_run(self.repo, *args)

    def track(self, relative, data):
        path = self.repo / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        if isinstance(data, bytes):
            path.write_bytes(data)
        else:
            path.write_text(data, encoding="utf-8")
        self.git("add", "--", relative)

    def test_preview_cannot_satisfy_a_missing_displayed_image(self):
        self.track("README.md", '<img data-src="preview.png" src\n = "full.png">')
        self.track("preview.png", b"preview")
        errors, checked = di.verify(self.repo)
        self.assertEqual(checked, 1)
        self.assertEqual(len(errors), 1)
        self.assertIn("full.png", errors[0])

    def test_tracked_reference_to_a_tracked_image_resolves(self):
        self.track("docs/screenshots/A.png", b"pixels")
        self.track("README.md", '<img src="docs/screenshots/A.png" width="640">')
        self.assertEqual(di.verify(self.repo), ([], 1))

    def test_readme_image_outside_the_daydream_mirror_is_rejected(self):
        self.track("docs/pinout.png", b"pixels")
        self.track("README.md", '<img src="docs/pinout.png">')
        self.track("CONTRIBUTING.md", '<img src="docs/pinout.png">')
        self.track("docs/README.md", '<img src="pinout.png">')
        errors, checked = di.verify(self.repo)
        self.assertEqual(checked, 3)
        self.assertEqual(len(errors), 1)
        self.assertTrue(errors[0].startswith("README.md: "), errors[0])
        self.assertIn("not mirrored into daydream", errors[0])

    def test_wrong_case_image_is_rejected(self):
        self.track("docs/A.png", b"pixels")
        self.track("README.md", '<img src="docs/a.png">')
        errors, checked = di.verify(self.repo)
        self.assertEqual(checked, 1)
        self.assertEqual(len(errors), 1)
        self.assertIn("names no file", errors[0])

    def test_noncanonical_repository_root_is_resolved(self):
        self.track("docs/screenshots/A.png", b"pixels")
        self.track("README.md", '<img src="docs/screenshots/A.png">')
        self.assertEqual(di.verify(self.repo / ".." / "repo"), ([], 1))

    def test_untracked_image_is_rejected(self):
        self.track("README.md", '<img src="untracked.png">')
        (self.repo / "untracked.png").write_bytes(b"pixels")
        errors, checked = di.verify(self.repo)
        self.assertEqual(checked, 1)
        self.assertEqual(len(errors), 1)

    def test_missing_image_is_reported_and_not_created(self):
        self.track("README.md", '<img src="docs/screenshots/Gone.png">')
        errors, checked = di.verify(self.repo)
        self.assertEqual(checked, 1)
        self.assertEqual(len(errors), 1)
        self.assertIn("names no file", errors[0])
        self.assertFalse((self.repo / "docs/screenshots/Gone.png").exists())

    def test_missing_git_is_reported_without_a_traceback(self):
        with unittest.mock.patch.object(
                di.subprocess, "run", side_effect=FileNotFoundError("git")):
            errors, checked = di.verify(self.repo)
        self.assertEqual(checked, 0)
        self.assertEqual(len(errors), 1)
        self.assertIn("git ls-files failed", errors[0])

    def test_tracked_markdown_missing_from_the_working_tree_is_reported(self):
        self.track("README.md", '<img src="docs/screenshots/A.png">')
        (self.repo / "README.md").unlink()
        errors, checked = di.verify(self.repo)
        self.assertEqual(checked, 0)
        self.assertEqual(len(errors), 1)
        self.assertIn("tracked Markdown is unreadable", errors[0])

    def test_untracked_markdown_is_not_scanned(self):
        (self.repo / "notes.md").write_text('<img src="nope.png">', encoding="utf-8")
        self.assertEqual(di.verify(self.repo), ([], 0))

    def test_reference_resolves_against_its_own_document(self):
        self.track("docs/pinout.png", b"pixels")
        self.track("docs/hardware.md", '<img src="pinout.png">')
        self.assertEqual(di.verify(self.repo), ([], 1))

    def test_remote_sources_are_left_alone(self):
        self.track("README.md",
                   '<img src="https://example.com/a.png">'
                   '<img src="//example.com/b.png">'
                   '<IMG SRC="data:image/png;base64,AAAA">')
        self.assertEqual(di.verify(self.repo), ([], 0))

    def test_reference_escaping_the_repository_is_reported(self):
        self.track("README.md", '<img src="../outside/key.png">')
        errors, _ = di.verify(self.repo)
        self.assertEqual(len(errors), 1)
        self.assertIn("outside the repository", errors[0])

    def test_percent_escapes_are_decoded(self):
        self.track("docs/screenshots/Ring Spin.png", b"pixels")
        self.track("README.md", '<img src="docs/screenshots/Ring%20Spin.png?v=2#top">')
        self.assertEqual(di.verify(self.repo), ([], 1))

    def test_root_relative_source_is_rejected(self):
        self.track("docs/pinout.png", b"pixels")
        self.track("README.md", '<img src="/docs/pinout.png">')
        errors, checked = di.verify(self.repo)
        self.assertEqual(checked, 1)
        self.assertEqual(len(errors), 1)
        self.assertIn("root-relative src", errors[0])

    def test_empty_source_is_reported(self):
        self.track("README.md", '<img src="">')
        errors, _ = di.verify(self.repo)
        self.assertEqual(len(errors), 1)
        self.assertIn("no path component", errors[0])

    def test_an_absent_html_tree_is_a_tooling_error(self):
        # --stage pointed at no built tree cannot certify an artifact.
        with contextlib.redirect_stderr(io.StringIO()) as err:
            status = di.main(["--stage", str(self.repo / "nowhere"),
                              "--root", str(self.repo)])
        self.assertEqual(status, 2)
        self.assertIn("no generated HTML", err.getvalue())

    def test_a_reference_set_with_nothing_to_resolve_is_a_tooling_error(self):
        # Nothing to resolve means the checker was pointed away from the
        # repository; certifying that is the vacuous pass.
        self.track("README.md", "no images here")
        with contextlib.redirect_stderr(io.StringIO()) as err:
            status = di.main(["--root", str(self.repo)])
        self.assertEqual(status, 2)
        self.assertIn("tooling error", err.getvalue())


if __name__ == "__main__":
    unittest.main()
