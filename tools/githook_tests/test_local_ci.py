#!/usr/bin/env python3
"""Tests for the local CI job table and the pre-push hook that drives it."""

import os
import shutil
import subprocess
import sys
import tempfile
import textwrap
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from build_pins import INLINE_PINS
from git_test_env import git_run, isolated_env, require_tool
from teensy_size_trail import BUILD_INPUTS

REPO = Path(__file__).resolve().parents[2]
LOCAL_CI = REPO / "tools" / "local_ci.sh"
PRE_PUSH = REPO / ".githooks" / "pre-push"


class JobTable(unittest.TestCase):
    def setUp(self):
        self.bash = require_tool(self, "bash")

    def local_ci(self, *args: str, **env: str) -> subprocess.CompletedProcess[str]:
        return subprocess.run([self.bash, LOCAL_CI.as_posix(), *args], cwd=REPO,
                              env=dict(isolated_env(), **env),
                              capture_output=True, text=True, check=False)

    def test_github_only_jobs_are_rejected_with_the_reason(self):
        for job, reason in (("sanitizers", "ASan and UBSan runtimes"),
                            ("thread-sanitizer", "TSan runs on GitHub"),
                            ("code-coverage", "instrumented coverage runs on GitHub")):
            for args in ((job,), ("--commit", "HEAD", "--", job)):
                with self.subTest(args=args):
                    done = self.local_ci(*args)
                    self.assertEqual(done.returncode, 2, done.stdout + done.stderr)
                    self.assertIn(f"{job}: {reason}", done.stderr)

    def test_the_table_names_every_workflow_job(self):
        done = self.local_ci("--check")
        self.assertEqual(done.returncode, 0, done.stdout + done.stderr)

    def test_empty_job_list_reports_a_parse_failure(self):
        with tempfile.TemporaryDirectory() as directory:
            workflow = Path(directory) / "ci.yml"
            for jobs in ("", "  ci-green:\n"):
                with self.subTest(jobs=jobs):
                    workflow.write_text("jobs:\n" + jobs, encoding="utf-8")
                    done = self.local_ci("--check", HS_CI_WORKFLOW=str(workflow))
                    self.assertNotEqual(done.returncode, 0)
                    self.assertIn("no jobs parsed", done.stderr)

    def test_a_workflow_job_missing_from_the_table_fails_the_check(self):
        with tempfile.TemporaryDirectory() as directory:
            workflow = Path(directory) / "ci.yml"
            original = (REPO / ".github/workflows/ci.yml").read_text(encoding="utf-8")
            for key in ("brand-new-job", "'brand-new-job'", '"brand-new-job"', "bad.key"):
                with self.subTest(key=key):
                    workflow.write_text(original + f"# section\n  {key}:\n    runs-on: ubuntu-24.04\n",
                                        encoding="utf-8")
                    done = self.local_ci("--check", HS_CI_WORKFLOW=str(workflow))
                    self.assertNotEqual(done.returncode, 0)
                    expected = "Unsupported workflow job entry" if key == "bad.key" else "reason: brand-new-job"
                    self.assertIn(expected, done.stderr)

    def test_only_local_only_table_jobs_may_be_absent_from_the_workflow(self):
        with tempfile.TemporaryDirectory() as directory:
            workflow = Path(directory) / "ci.yml"
            workflow.write_text(
                (REPO / ".github/workflows/ci.yml").read_text(encoding="utf-8")
                .replace("\n  lint:\n", "\n  renamed-lint:\n"),
                encoding="utf-8")
            done = self.local_ci("--check", HS_CI_WORKFLOW=str(workflow))
        self.assertNotEqual(done.returncode, 0)
        self.assertIn("table jobs absent from ci.yml: lint", done.stderr)
        self.assertNotIn("windows-tests", done.stderr)


    def test_guard_base_uses_the_last_successful_push_only_for_descendants(self):
        workflow = (REPO / ".github/workflows/ci.yml").read_text(encoding="utf-8")
        step = workflow.split("- name: Check new always-on guards", 1)[1]
        script = textwrap.dedent(step.split("run: |\n", 1)[1].split("\n\n", 1)[0])
        stubs = """
gh() { case "$*" in *branch=master*event=push*status=success*) echo green;; *) return 1;; esac; }
git() { [ "$*" = "merge-base --is-ancestor green descendant" ]; }
python() { echo "$4"; }
"""
        for event, head, expected in (("push", "descendant", "green"), ("push", "other", "base"),
                                      ("pull_request", "descendant", "base")):
            with self.subTest(event=event, head=head):
                env = dict(isolated_env(), BASE="base", GITHUB_EVENT_NAME=event, GITHUB_SHA=head,
                           GITHUB_REPOSITORY="fixture/engine")
                done = subprocess.run([self.bash, "-ec", stubs + script], cwd=REPO, env=env,
                                      capture_output=True, text=True, check=True)
                self.assertEqual(done.stdout.strip(), expected)


class PCBInputDetection(unittest.TestCase):
    def detect(self, git_body):
        bash = require_tool(self, "bash")
        workflow = (REPO / ".github/workflows/ci.yml").read_text(encoding="utf-8")
        step = workflow.split("- name: Detect PCB input changes", 1)[1]
        script = textwrap.dedent(step.split("run: |\n", 1)[1].split("\n      - uses:", 1)[0])
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            tools = root / "tools" / "ci"
            tools.mkdir(parents=True)
            shutil.copyfile(REPO / "tools/ci/common.sh", tools / "common.sh")
            binary = root / "bin"
            binary.mkdir()
            stubs = {
                "gh": 'case "$*" in *event=push*) echo green-push;; *) echo green-fork;; esac',
                "git": git_body,
            }
            for name, body in stubs.items():
                path = binary / name
                path.write_text("#!/bin/sh\n" + body + "\n", encoding="utf-8")
                path.chmod(0o755)
            output = root / "output"
            env = dict(isolated_env(), EVENT="push", BASE="failed-push",
                       GITHUB_REPOSITORY="fixture/engine", GITHUB_OUTPUT=output.as_posix())
            done = subprocess.run([bash, "-c", 'PATH="$PWD/bin:$PATH"; export PATH\n' + script], cwd=root, env=env,
                                  capture_output=True, text=True, check=False)
            self.assertEqual(done.returncode, 0, done.stdout + done.stderr)
            return output.read_text(encoding="utf-8")

    def test_push_ignores_green_fork_runs_when_selecting_the_pcb_base(self):
        self.assertEqual(self.detect('if [ "$1" = diff ] && [ "$4" = green-push ]; then '
                                     'echo hardware/phantasm/changed; fi; exit 0'), "run=true\n")

    def test_quoted_paths_run_the_pcb_suite_and_unrelated_paths_skip_it(self):
        quoted = r"""if [ "$1" = diff ]; then echo '"hardware/phantasm/caf\303\251.kicad_pcb"'; fi"""
        self.assertEqual(self.detect(quoted), "run=true\n")
        self.assertEqual(self.detect('if [ "$1" = diff ]; then echo docs/guide.md; fi'), "run=false\n")

    def test_a_failed_diff_runs_the_pcb_suite(self):
        self.assertEqual(self.detect('[ "$1" = diff ] && exit 1; exit 0'), "run=true\n")


class CommitJobs(unittest.TestCase):
    def setUp(self):
        self.bash = require_tool(self, "bash")
        tmp = tempfile.TemporaryDirectory(ignore_cleanup_errors=True)
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.repo = self.root / "main"
        self.repo.mkdir()
        self.tree = self.root / "ci"
        self.env = dict(isolated_env(), HS_LOCAL_CI_DIR=self.tree.as_posix())
        git_run(self.repo, "init", "--quiet", env=self.env)
        (self.repo / "tools").mkdir()
        shutil.copyfile(LOCAL_CI, self.repo / "tools/local_ci.sh")
        shutil.copyfile(REPO / "tools/owned_worktree.sh", self.repo / "tools/owned_worktree.sh")
        shutil.copyfile(REPO / "tools/device_lock_guard.py", self.repo / "tools/device_lock_guard.py")
        (self.repo / "tools/ci").mkdir()
        shutil.copyfile(REPO / "tools/ci/common.sh", self.repo / "tools/ci/common.sh")
        workflow = self.repo / ".github/workflows"
        workflow.mkdir(parents=True)
        shutil.copyfile(REPO / ".github/workflows/ci.yml", workflow / "ci.yml")
        (self.repo / ".gitignore").write_text(".pio/\nbuild/\n", encoding="utf-8")
        (self.repo / "package-lock.json").write_text("{}\n", encoding="utf-8")
        git_run(self.repo, "add", "tools/device_lock_guard.py", "tools/local_ci.sh",
                "tools/owned_worktree.sh", "tools/ci/common.sh", ".github/workflows/ci.yml",
                ".gitignore", "package-lock.json", env=self.env)
        git_run(self.repo, "commit", "--quiet", "-m", "fixture", env=self.env)
        self.sha = git_run(self.repo, "rev-parse", "HEAD", env=self.env).stdout.strip()
        git_run(self.repo, "worktree", "add", "--quiet", "--detach", str(self.tree),
                self.sha, env=self.env)
        admin = Path(git_run(self.tree, "rev-parse", "--absolute-git-dir", env=self.env).stdout.strip())
        canonical = subprocess.check_output([self.bash, "-c", 'realpath "$1"', "fixture", self.tree.as_posix()],
                                            text=True).strip()
        self.owner = admin / "hs-local-ci-owner"
        self.owner.write_text(canonical + "\n", encoding="utf-8")
        stamp = self.tree / "build/local-ci/package-lock.blob"
        stamp.parent.mkdir(parents=True)
        stamp.write_text(git_run(self.repo, "rev-parse", "HEAD:package-lock.json",
                                 env=self.env).stdout, encoding="utf-8")
        self.passed = self.repo / ".git/hs-local-ci-passed"
        bin_dir = self.root / "bin"
        bin_dir.mkdir()
        just = bin_dir / "just"
        just.write_text('#!/usr/bin/env bash\n'
                        'if [ "$1" = docs-coverage ]; then echo "undocumented member"; exit 1; fi\n'
                        '[ "$1" = lint ] || exit 1\n'
                        'git rev-parse HEAD > build/ran-job\n', encoding="utf-8", newline="\n")
        just.chmod(0o755)
        self.env["PATH"] = str(bin_dir) + os.pathsep + self.env["PATH"]

    def run_ci(self, *args):
        return subprocess.run([self.bash, "tools/local_ci.sh", "--commit", *args],
                              cwd=self.repo, env=self.env, capture_output=True,
                              text=True, check=False)

    def commit(self, message, *paths):
        git_run(self.repo, "add", "--", *paths, env=self.env)
        git_run(self.repo, "commit", "--quiet", "-m", message, env=self.env)

    def run_job(self, job, default=None):
        env = self.env if default is None else dict(self.env, HS_LOCAL_CI_DEFAULT=str(default))
        return subprocess.run([self.bash, "tools/local_ci.sh", "--run-one", job],
                              cwd=self.repo, env=env, capture_output=True,
                              text=True, check=False)

    def job_output(self, job, default, status=0):
        done = self.run_job(job, default)
        self.assertEqual(done.returncode, status, done.stdout + done.stderr)
        return done.stdout

    def test_failed_install_invalidates_the_previous_lock_stamp(self):
        npm = self.root / "bin/npm"
        npm.write_text('#!/bin/sh\necho "$@"\nexit 17\n', encoding="utf-8", newline="\n")
        npm.chmod(0o755)
        (self.repo / "package-lock.json").write_text('{"name":"other"}\n', encoding="utf-8")
        self.commit("change lock", "package-lock.json")
        done = self.run_ci("HEAD", "--", "lint")
        self.assertEqual(done.returncode, 17, done.stdout + done.stderr)
        self.assertIn("--ignore-scripts", done.stdout.split())
        self.assertFalse((self.tree / "build/local-ci/package-lock.blob").exists())

    def test_new_branch_guards_require_a_tracking_base(self):
        tests = self.repo / "tests"
        tests.mkdir()
        shutil.copyfile(REPO / "tests/check_death_pins.py", tests / "check_death_pins.py")
        (tests / "guard_directories.txt").write_text("core\n", encoding="utf-8")
        self.commit("guard fixture", "tests/guard_directories.txt")

        def check():
            return subprocess.run([self.bash, "tools/local_ci.sh", "--new-guards", "HEAD", "0" * 40],
                                  cwd=self.repo, env=self.env, capture_output=True, text=True)

        missing = check()
        self.assertNotEqual(missing.returncode, 0)
        self.assertIn("git fetch origin", missing.stderr)
        git_run(self.repo, "update-ref", "refs/remotes/origin/master", self.sha, env=self.env)
        available = check()
        self.assertEqual(available.returncode, 0, available.stderr)
        self.assertIn("death pins:", available.stdout)

    def test_default_plan_limits_platform_builds_to_matching_inputs(self):
        platform_jobs = {"windows-smoke", "teensy-phantasm", "physical-display"}
        for relative, expected in (
            ("docs/guide.md", set()),
            ("scripts/engine_catalog.json", set()),
            ("tests/CMakeLists.txt", {"windows-smoke", "physical-display"}),
            ("tests/test_targets.cmake", {"windows-smoke", "physical-display"}),
            ("tests/test_plot_scan.h", {"windows-smoke", "physical-display"}),
            ("tests/temporal_oracle.h", {"windows-smoke", "physical-display"}),
            ("tests/branch_configs.h", {"windows-smoke", "physical-display"}),
            ("tests/volume_reference.h", {"windows-smoke", "physical-display"}),
            ("tests/prepared_face_test_access.h", {"windows-smoke", "physical-display"}),
            ("tests/probe_test_util.h", {"windows-smoke", "physical-display"}),
            ("targets/wasm/engine_types.d.ts", set()),
            ("targets/wasm/branch_growth_sim.h", {"windows-smoke"}),
            ("targets/wasm/wasm.cpp", set()),
            ("targets/Phantasm/Phantasm.ino", {"teensy-phantasm"}),
            ("tools/profile_clock.h", {"windows-smoke"}),
            ("tools/profile_capture.py", set()),
            ("tools/ci/teensy_size.sh", set()),
            ("tools/ci/native_suite.sh", set()),
            ("tools/ci/common.sh", set()),
            ("tools/gen_chain_capture_fixtures.py", set()),
            ("tools/generate_pullback_manifest_header.py", set()),
            ("platformio.ini", {"teensy-phantasm"}),
            ("cmake/engine_sources.ini", platform_jobs),
            ("targets/Phantasm/phantasm_playlist.def", {"teensy-phantasm"}),
            ("tools/pio_ccache.py", {"teensy-phantasm"}),
            ("tools/layout_cache.py", {"teensy-phantasm"}),
            *((entry, {"teensy-phantasm"}) for entry in BUILD_INPUTS if entry.endswith(".py")),
            ("tools/phantasm_layout.json", {"teensy-phantasm"}),
            ("core/render/scan/plot.h", platform_jobs),
            ("core/color/pixel.h", platform_jobs),
            ("core/animation/orientation.h", platform_jobs),
            ("core/containers/static_circular_buffer.h", platform_jobs),
            ("core/memory.cpp", platform_jobs),
            ("core/memory/arena.h", platform_jobs),
            ("core/control/params.h", platform_jobs),
        ):
            with self.subTest(path=relative):
                git_run(self.repo, "update-ref", "refs/remotes/origin/master", "HEAD", env=self.env)
                path = self.repo / relative
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text("changed\n", encoding="utf-8")
                self.commit("input change", relative)
                done = subprocess.run([self.bash, "tools/local_ci.sh", "--plan"],
                                      cwd=self.repo, env=self.env, capture_output=True,
                                      text=True, check=False)
                self.assertEqual(done.returncode, 0, done.stdout + done.stderr)
                jobs = set(done.stdout.splitlines())
                self.assertIn("wasm-catalog", jobs)
                self.assertIn("docs-coverage", jobs)
                self.assertIn("tangent-field-provenance", jobs)
                self.assertEqual(jobs & platform_jobs, expected)
                self.assertTrue(jobs.isdisjoint(
                    {"windows-tests", "teensy-size", "docs-doxygen", "wasm-smoke",
                     "thread-sanitizer", "code-coverage"}))

    def test_default_pcb_job_runs_for_pcb_inputs_and_leaves_workflow_changes_to_ci(self):
        git_run(self.repo, "update-ref", "refs/remotes/origin/master", "HEAD", env=self.env)
        workflow = self.repo / ".github/workflows/ci.yml"
        with workflow.open("a", encoding="utf-8") as out:
            out.write("\n# Workflow change\n")
        self.commit("workflow change", ".github/workflows/ci.yml")
        (self.repo / "tools/ci/kicad_config.py").write_text("pass\n", encoding="utf-8")
        (self.repo / "tools/run_python_tests.py").write_text(
            'import sys\nprint("ran PCB tests", *sys.argv[1:])\n', encoding="utf-8")

        self.assertIn("No PCB inputs changed", self.job_output("job_pcb_tests", 1, status=77))
        remote_check = self.job_output("job_pcb_tests", 0)
        self.assertIn("ran PCB tests", remote_check)
        self.assertNotIn("--only", remote_check)
        changed_test = self.repo / "hardware/phantasm/gen/tests/test_fixture.py"
        changed_test.parent.mkdir(parents=True)
        changed_test.write_text("pass\n", encoding="utf-8")
        self.commit("board test change", "hardware/phantasm/gen/tests/test_fixture.py")
        self.assertIn("--only test_fixture.py", self.job_output("job_pcb_tests", 1))
        board = self.repo / "hardware/phantasm/café.kicad_pcb"
        board.write_text("board change\n", encoding="utf-8")
        self.commit("board change", "hardware/phantasm/café.kicad_pcb")
        full_check = self.job_output("job_pcb_tests", 1)
        self.assertIn("ran PCB tests", full_check)
        self.assertNotIn("--only", full_check)

    def test_default_gamut_job_only_regenerates_when_table_inputs_change(self):
        generator = self.repo / "tools/gen_gamut_lut.py"
        generator.write_text(textwrap.dedent("""\
            def check_angle_roundtrip():
                print("angles")
                return True

            def check_mirrors(color, math):
                print(color, math)
                return True

            if __name__ == "__main__":
                print("regenerate")
            """), encoding="utf-8")
        self.commit("gamut fixture", "tools/gen_gamut_lut.py")
        git_run(self.repo, "update-ref", "refs/remotes/origin/master", "HEAD", env=self.env)

        color_space = self.repo / "core/color/color_space.h"
        color_space.parent.mkdir(parents=True, exist_ok=True)
        color_space.write_text("mirror fixture\n", encoding="utf-8")
        self.commit("mirror change", "core/color/color_space.h")
        mirrors = self.job_output("job_gamut_lut_provenance", 1)
        self.assertIn("angles", mirrors)
        self.assertIn("core/color/color_space.h core/math/fast_math.h", mirrors)
        self.assertNotIn("regenerate", mirrors)
        self.assertIn("regenerate", self.job_output("job_gamut_lut_provenance", 0))

        with generator.open("a", encoding="utf-8") as out:
            out.write("\n# generator change\n")
        self.commit("generator change", "tools/gen_gamut_lut.py")
        self.assertIn("regenerate", self.job_output("job_gamut_lut_provenance", 1))

        git_run(self.repo, "update-ref", "refs/remotes/origin/master", "HEAD", env=self.env)
        (self.repo / "tools/generated_check.py").write_text("# helper change\n", encoding="utf-8")
        self.commit("helper change", "tools/generated_check.py")
        self.assertIn("regenerate", self.job_output("job_gamut_lut_provenance", 1))

    def test_default_tangent_field_job_checks_tangent_constants_when_inputs_change(self):
        generator = self.repo / "tools/gen_tangent_field_constants.py"
        generator.write_text(
            'import sys\nprint("checked", *sys.argv[1:])\n', encoding="utf-8")
        self.commit("tangent fixture", "tools/gen_tangent_field_constants.py")
        git_run(self.repo, "update-ref", "refs/remotes/origin/master", "HEAD", env=self.env)

        unrelated = self.repo / "docs/note.md"
        unrelated.parent.mkdir(parents=True, exist_ok=True)
        unrelated.write_text("note\n", encoding="utf-8")
        self.commit("unrelated change", "docs/note.md")
        skipped = self.job_output("job_tangent_field_provenance", 1, status=77)
        self.assertIn("inputs are unchanged", skipped)
        self.assertNotIn("checked", skipped)
        self.assertIn("checked --check", self.job_output("job_tangent_field_provenance", 0))

        with generator.open("a", encoding="utf-8") as out:
            out.write("# generator change\n")
        self.commit("generator change", "tools/gen_tangent_field_constants.py")
        self.assertIn("checked --check", self.job_output("job_tangent_field_provenance", 1))

        git_run(self.repo, "update-ref", "refs/remotes/origin/master", "HEAD", env=self.env)
        (self.repo / "tools/generated_check.py").write_text("# helper change\n", encoding="utf-8")
        self.commit("helper change", "tools/generated_check.py")
        self.assertIn("checked --check", self.job_output("job_tangent_field_provenance", 1))

    def test_named_jobs_ignore_passed_record_and_fill_missing_libdeps(self):
        self.passed.write_text(self.sha + "\n", encoding="utf-8")
        for tree, env_name, content in ((self.repo, "existing", "main"),
                                       (self.repo, "missing", "copied"),
                                       (self.tree, "existing", "retained")):
            directory = tree / ".pio/libdeps" / env_name
            directory.mkdir(parents=True)
            (directory / "library").write_text(content, encoding="utf-8")
        (self.tree / "dirty").write_text("clean me", encoding="utf-8")
        done = self.run_ci(self.sha, "--", "lint")
        self.assertEqual(done.returncode, 0, done.stdout + done.stderr)
        self.assertEqual((self.tree / "build/ran-job").read_text().strip(), self.sha)
        self.assertFalse((self.tree / "dirty").exists())
        self.assertEqual((self.tree / ".pio/libdeps/missing/library").read_text(), "copied")
        self.assertEqual((self.tree / ".pio/libdeps/existing/library").read_text(), "retained")
        self.assertEqual(self.passed.read_text(), self.sha + "\n")

    def test_failed_libdeps_copy_is_retried_without_stale_files(self):
        source = self.repo / ".pio/libdeps/board"
        target = self.tree / ".pio/libdeps/board"
        source.mkdir(parents=True)
        (source / "stale").touch()
        stub = self.root / "fail-copy.sh"
        stub.write_text('cp() { command cp "$@" && return 17; }\n', encoding="utf-8", newline="\n")
        self.env["BASH_ENV"] = stub.as_posix()
        failed = self.run_ci(self.sha, "--", "lint")
        self.assertEqual(failed.returncode, 17, failed.stdout + failed.stderr)
        self.assertFalse(target.exists())

        del self.env["BASH_ENV"]
        (source / "stale").unlink()
        (source / "library").touch()
        retry = self.run_ci(self.sha, "--", "lint")
        self.assertEqual(retry.returncode, 0, retry.stdout + retry.stderr)
        self.assertEqual(list(target.iterdir()), [target / "library"])

    def test_named_jobs_run_each_commit_without_creating_passed_record(self):
        (self.repo / "marker").write_text("next", encoding="utf-8")
        self.commit("next", "marker")
        tip = git_run(self.repo, "rev-parse", "HEAD", env=self.env).stdout.strip()
        done = self.run_ci(self.sha, tip, "--", "lint")
        self.assertEqual(done.returncode, 0, done.stdout + done.stderr)
        self.assertEqual(done.stdout.count("PASS lint"), 2)
        self.assertEqual((self.tree / "build/ran-job").read_text().strip(), tip)
        self.assertFalse(self.passed.exists())

    def test_deleted_checkout_is_recreated_for_named_jobs(self):
        npm = self.root / "bin/npm"
        npm.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8", newline="\n")
        npm.chmod(0o755)
        shutil.rmtree(self.tree)
        done = self.run_ci(self.sha, "--", "lint")
        self.assertEqual(done.returncode, 0, done.stdout + done.stderr)
        self.assertEqual((self.tree / "build/ran-job").read_text().strip(), self.sha)
        admin = git_run(self.tree, "rev-parse", "--absolute-git-dir", env=self.env).stdout.strip()
        self.assertTrue((Path(admin) / "hs-local-ci-owner").is_file())

    def test_deleted_locked_checkout_is_not_recreated(self):
        git_run(self.repo, "worktree", "lock", str(self.tree), env=self.env)
        shutil.rmtree(self.tree)
        done = self.run_ci(self.sha, "--", "lint")
        self.assertNotEqual(done.returncode, 0)
        self.assertFalse(self.tree.exists())

    def test_unowned_checkouts_retain_tracked_and_untracked_files(self):
        self.owner.unlink()
        for checkout in (self.tree, self.repo):
            with self.subTest(checkout=checkout):
                tracked = checkout / "package-lock.json"
                untracked = checkout / "untracked"
                tracked.write_text("local edit")
                untracked.write_text("local file")
                self.env["HS_LOCAL_CI_DIR"] = checkout.as_posix()
                result = self.run_ci(self.sha, "--", "lint")
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("refusing to reuse", result.stderr)
                self.assertEqual(tracked.read_text(), "local edit")
                self.assertEqual(untracked.read_text(), "local file")

    def test_empty_default_plan_cannot_record_a_pass(self):
        script = self.repo / "tools/local_ci.sh"
        script.write_text(LOCAL_CI.read_text(encoding="utf-8").replace(
            "default_jobs() {", "default_jobs() {\n  return 1"), encoding="utf-8", newline="\n")
        self.commit("fail planning", "tools/local_ci.sh")

        done = self.run_ci("HEAD")

        self.assertEqual(done.returncode, 2, done.stdout + done.stderr)
        self.assertIn("no jobs selected", done.stderr)
        self.assertFalse(self.passed.exists())

    def test_catalog_failure_stops_default_ci_before_lint(self):
        cmake = self.root / "bin" / "cmake"
        cmake.write_text("#!/bin/sh\nexit 1\n", encoding="utf-8", newline="\n")
        cmake.chmod(0o755)

        done = self.run_ci(self.sha)

        self.assertNotEqual(done.returncode, 0)
        self.assertIn("FAIL wasm-catalog", done.stdout + done.stderr)
        self.assertFalse((self.tree / "build/ran-job").exists())

    def test_documentation_coverage_failure_stops_ci_before_lint(self):
        done = self.run_ci(self.sha, "--", "docs-coverage", "lint")

        self.assertNotEqual(done.returncode, 0)
        self.assertIn("FAIL docs-coverage", done.stdout + done.stderr)
        self.assertIn("undocumented member", done.stdout)
        self.assertFalse((self.tree / "build/ran-job").exists())

    def test_full_runs_still_skip_passed_commits(self):
        self.passed.write_text(self.sha + "\n", encoding="utf-8")
        done = self.run_ci(self.sha)
        self.assertEqual(done.returncode, 0, done.stdout + done.stderr)
        self.assertIn("hs-local-ci.lock", done.stderr)
        self.assertIn("already passed local CI", done.stdout)
        self.assertFalse((self.tree / "build/ran-job").exists())

    def test_head_is_resolved_in_the_callers_checkout(self):
        (self.repo / "marker").write_text("next", encoding="utf-8")
        self.commit("next", "marker")
        tip = git_run(self.repo, "rev-parse", "HEAD", env=self.env).stdout.strip()
        done = self.run_ci("HEAD", "--", "lint")
        self.assertEqual(done.returncode, 0, done.stdout + done.stderr)
        self.assertEqual((self.tree / "build/ran-job").read_text().strip(), tip)

    def test_head_uses_the_resolved_commit_in_the_passed_record(self):
        self.passed.write_text(self.sha + "\n", encoding="utf-8")
        done = self.run_ci("HEAD")
        self.assertEqual(done.returncode, 0, done.stdout + done.stderr)
        self.assertIn(f"{self.sha} already passed local CI", done.stdout)
        self.assertFalse((self.tree / "build/ran-job").exists())

    def test_invalid_revision_is_refused_before_checkout(self):
        done = self.run_ci("not-a-revision", "--", "lint")
        self.assertEqual(done.returncode, 2, done.stdout + done.stderr)
        self.assertEqual(git_run(self.tree, "rev-parse", "HEAD", env=self.env).stdout.strip(),
                         self.sha)

    def test_teensy_size_compiles_profile_variants_only_without_the_cold_build(self):
        stubs = self.repo / "tools/ci"
        for script in ("device_lock.sh", "find_python.sh"):
            shutil.copyfile(REPO / "tools" / script, self.repo / "tools" / script)
        with (self.repo / ".gitignore").open("a", encoding="utf-8") as ignore:
            ignore.write("/.profile-lock.guard\n")
        (stubs / "teensy_size.sh").write_text(
            'test -f .profile-lock/info || exit 9\necho "$#" > build/teensy-size-args\n',
            encoding="utf-8", newline="\n")
        (stubs / "teensy_warnings.sh").write_text(
            "test ! -d .profile-lock\n", encoding="utf-8", newline="\n")
        (self.repo / "tools/teensy_size_table.py").write_text(
            'import sys\nfrom pathlib import Path\n'
            'sys.exit(sys.argv[1:] != ["phantasm"] or not Path(".profile-lock/info").is_file())\n',
            encoding="utf-8")
        self.commit("stubs", "tools/ci", "tools/device_lock.sh", "tools/find_python.sh", "tools/teensy_size_table.py", ".gitignore")
        tip = git_run(self.repo, "rev-parse", "HEAD", env=self.env).stdout.strip()
        for jobs, variant_args in ((("teensy-phantasm", "teensy-size"), "1"),
                                   (("teensy-size", "teensy-warnings"), "0")):
            with self.subTest(jobs=jobs):
                done = self.run_ci(tip, "--", *jobs)
                self.assertEqual(done.returncode, 0, done.stdout + done.stderr)
                self.assertFalse((self.tree / ".profile-lock").exists())
                self.assertEqual(
                    (self.tree / "build/teensy-size-args").read_text().strip(), variant_args)

    def test_unchanged_jobs_report_skips_and_continue_the_lane(self):
        git_run(self.repo, "update-ref", "refs/remotes/origin/master", "HEAD", env=self.env)
        self.env["HS_LOCAL_CI_DEFAULT"] = "1"
        jobs = ("python-tests", "pcb-tests", "tangent-field-provenance")
        done = self.run_ci(self.sha, "--", *jobs, "lint")
        self.assertEqual(done.returncode, 0, done.stdout + done.stderr)
        for job in jobs:
            self.assertRegex(done.stdout, rf"SKIP {job}: .*since origin/master")
            self.assertNotIn(f"PASS {job}", done.stdout)
        self.assertIn("PASS lint", done.stdout)

    def test_tool_failure_with_skip_status_still_fails_the_lane(self):
        script = self.repo / "tools/ci/python_tests.sh"
        script.write_text("exit 77\n", encoding="utf-8", newline="\n")
        self.commit("suite failure", "tools/ci/python_tests.sh")
        done = self.run_ci("HEAD", "--", "python-tests")
        self.assertNotEqual(done.returncode, 0)
        self.assertIn("FAIL python-tests", done.stdout)

    def test_interrupted_commit_stops_the_lane_before_unlocking(self):
        script = self.repo / "tools/ci/python_tests.sh"
        script.write_text(
            'on_term() {\n'
            '  python tools/device_lock_guard.py try-hold "$CI_TEST_LOCK" </dev/null\n'
            '  echo "$?" > build/lock-status\n'
            '  exit 0\n'
            '}\n'
            'trap on_term TERM\n'
            'echo "$$" > build/lane-pid\n'
            'kill -TERM "$CI_TEST_PID"\n'
            'sleep 5\n', encoding="utf-8", newline="\n")
        self.commit("interrupt local CI", "tools/ci/python_tests.sh")
        lock = self.repo / ".git/hs-local-ci.lock"
        done = subprocess.run(
            [self.bash, "-c", 'export CI_TEST_PID=$$; exec bash tools/local_ci.sh --commit HEAD -- python-tests'],
            cwd=self.repo, env=dict(self.env, CI_TEST_LOCK=lock.as_posix()),
            capture_output=True, text=True, timeout=120, check=False)
        self.assertEqual(done.returncode, 143, done.stdout + done.stderr)
        self.assertEqual((self.tree / "build/lock-status").read_text().strip(), "1")
        pid = (self.tree / "build/lane-pid").read_text().strip()
        probe = subprocess.run([self.bash, "-c", 'kill -0 "$1"', "probe", pid],
                               env=self.env, capture_output=True, check=False)
        self.assertNotEqual(probe.returncode, 0)
        self.assertFalse(self.passed.exists())

    def test_named_suites_run_with_no_changed_inputs(self):
        (self.repo / "tools/ci/python_tests.sh").write_text("echo ran\n", encoding="utf-8")
        (self.repo / "tools/ci/kicad_config.py").write_text("pass\n", encoding="utf-8")
        (self.repo / "tools/run_python_tests.py").write_text('print("ran")\n', encoding="utf-8")
        git_run(self.repo, "update-ref", "refs/remotes/origin/master", "HEAD", env=self.env)
        for job in ("job_python_tests", "job_pcb_tests"):
            with self.subTest(job=job):
                done = self.run_job(job, 0)
                done.check_returncode()
                self.assertEqual(done.stdout.strip(), "ran")

    def test_optimized_job_runs_the_fastmath_flavor_only_on_linux(self):
        (self.repo / "tools/ci/optimized.sh").write_text(
            'echo "$HS_CI_BUILD_DIR $*"\n', encoding="utf-8", newline="\n")
        uname = self.root / "bin/uname"
        portable = ["build/optimized-ieee ieee", "build/optimized-ndebug-death ndebug-death"]
        fastmath = ["build/optimized-fastmath fastmath "
                    f"-DCMAKE_CXX_COMPILER=clang++-{INLINE_PINS['clang']}"]
        for host, expected in (("Linux", portable + fastmath), ("Other", portable)):
            with self.subTest(host=host):
                uname.write_text(f"#!/bin/sh\necho {host}\n", encoding="utf-8", newline="\n")
                uname.chmod(0o755)
                done = self.run_job("job_optimized_tests")
                done.check_returncode()
                self.assertEqual(done.stdout.splitlines(), expected)

    def test_python_job_runs_for_external_suite_inputs(self):
        script = self.repo / "tools/ci/python_tests.sh"
        script.write_text('echo ran > build/python-ran\n', encoding="utf-8", newline="\n")
        self.commit("Python fixture", "tools/ci/python_tests.sh")
        (self.repo / "build").mkdir()
        inputs = ("targets/effects.h", "targets/Phantasm/phantasm_target.h",
                  "core/platform/effect_identity.h", "core/mesh/solids.h",
                  "core/render/pullback/contract.h", "core/color/color_space.h",
                  "core/math/fast_math.h", "tests/data/pullback/capture.json",
                  "tests/test_harness.h", "effects/IslamicStars.h",
                  "workbench/shader/chain_host.h", "docs/profiles/README.md",
                  "CMakeLists.txt", "README.md", "CONTRIBUTING.md", "LICENSE",
                  "scripts/check_profiles.mjs", "scripts/shipping_profiles.mjs",
                  "scripts/effect_roster.mjs", "scripts/exit.mjs", "ruff.toml", ".gitignore")
        for relative in inputs:
            with self.subTest(path=relative):
                origin = git_run(self.repo, "rev-parse", "HEAD", env=self.env).stdout.strip()
                git_run(self.repo, "update-ref", "refs/remotes/origin/master", origin, env=self.env)
                path = self.repo / relative
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text("changed\n", encoding="utf-8")
                self.commit("external input", relative)
                marker = self.repo / "build/python-ran"
                marker.unlink(missing_ok=True)
                done = self.run_job("job_python_tests", 1)
                self.assertEqual(done.returncode, 0, done.stdout + done.stderr)
                self.assertTrue(marker.is_file(), done.stdout + done.stderr)

    def test_missing_commits_or_jobs_and_unknown_jobs_fail(self):
        for args in ((), ("--", "lint"), (self.sha, "--"), (self.sha, "--", "unknown")):
            with self.subTest(args=args):
                done = self.run_ci(*args)
                self.assertEqual(done.returncode, 2, done.stdout + done.stderr)


class PrePushHook(unittest.TestCase):
    def setUp(self):
        self.shell = require_tool(self, "sh")
        tmp = tempfile.TemporaryDirectory(ignore_cleanup_errors=True)
        self.addCleanup(tmp.cleanup)
        self.repo = Path(tmp.name)
        self.env = isolated_env()
        git_run(self.repo, "init", "--quiet", env=self.env)
        tools = self.repo / "tools"
        tools.mkdir()
        (tools / "local_ci.sh").write_text('echo "LOCAL_CI $*"\n[ "$1" != "${FAIL_MODE:-}" ]\n',
                                           encoding="utf-8", newline="\n")
        shutil.copyfile(PRE_PUSH, self.repo / "pre-push")

    def push(self, refs: str, **extra: str) -> subprocess.CompletedProcess[str]:
        return subprocess.run([self.shell, "pre-push", "origin", "url"], cwd=self.repo,
                              input=refs, env=dict(self.env, **extra), capture_output=True, text=True,
                              check=False)

    def test_each_distinct_pushed_commit_is_run_and_deletions_are_skipped(self):
        a, b, zero = "a" * 40, "b" * 40, "0" * 40
        done = self.push(f"refs/heads/x {a} refs/heads/x {zero}\n"
                         f"refs/heads/y {a} refs/heads/y {b}\n"
                         f"(delete) {zero} refs/heads/z {b}\n"
                         f"refs/heads/w {b} refs/heads/w {a}\n")
        self.assertEqual(done.returncode, 0, done.stderr)
        self.assertEqual(done.stdout.strip().splitlines(), [
            f"LOCAL_CI --new-guards {a} {zero}",
            f"LOCAL_CI --new-guards {a} {b}",
            f"LOCAL_CI --new-guards {b} {a}",
            f"LOCAL_CI --commit {a} {b}",
        ])

    def test_a_failing_guard_or_commit_check_fails_the_push(self):
        refs = f"refs/heads/x {'a' * 40} refs/heads/x {'0' * 40}\n"
        for mode in ("--new-guards", "--commit"):
            with self.subTest(mode=mode):
                self.assertNotEqual(self.push(refs, FAIL_MODE=mode).returncode, 0)

    def test_linked_worktree_hook_clears_local_git_environment(self):
        git_run(self.repo, "add", "pre-push", "tools/local_ci.sh", env=self.env)
        git_run(self.repo, "commit", "-qm", "hook fixture", env=self.env)
        worktree = self.repo / "linked"
        git_run(self.repo, "worktree", "add", "--detach", str(worktree), env=self.env)
        linked_git_dir = git_run(worktree, "rev-parse", "--absolute-git-dir",
                                 env=self.env).stdout.strip()
        expected_git_dir = git_run(self.repo, "rev-parse", "--absolute-git-dir",
                                   env=self.env).stdout.strip()
        self.assertNotEqual(linked_git_dir, expected_git_dir)
        (worktree / "tools/local_ci.sh").write_text(
            'git -C "$CI_CHECKOUT" rev-parse --absolute-git-dir\n',
            encoding="utf-8", newline="\n")
        refs = f"refs/heads/x {'a' * 40} refs/heads/x {'0' * 40}\n"
        done = subprocess.run(
            [self.shell, "pre-push", "origin", "url"], cwd=worktree, input=refs,
            env=dict(self.env, GIT_DIR=linked_git_dir, CI_CHECKOUT=str(self.repo)),
            capture_output=True, text=True, check=False)
        self.assertEqual(done.returncode, 0, done.stdout + done.stderr)
        self.assertEqual(done.stdout.splitlines(), [expected_git_dir, expected_git_dir])


if __name__ == "__main__":
    unittest.main()
