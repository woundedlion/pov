"""Render comparison distinguishes build failures from pixel differences."""

import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from git_test_env import git_run, isolated_env, require_tool

REPO = Path(__file__).resolve().parents[2]


class RenderDiffTests(unittest.TestCase):
    def setUp(self):
        self.bash = require_tool(self, "bash")
        temp = tempfile.TemporaryDirectory(ignore_cleanup_errors=True)
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.env = isolated_env()
        git_run(self.root, "init", "--quiet", env=self.env)
        (self.root / "tests").mkdir()
        (self.root / "tests" / "test_render_hashes.h").write_text("fixture\n")
        (self.root / ".gitignore").write_text("/build/\n")
        git_run(self.root, "add", "--", ".gitignore", "tests/test_render_hashes.h", env=self.env)
        git_run(self.root, "commit", "--quiet", "-m", "fixture", env=self.env)
        (self.root / "stubs").mkdir()
        stub = self.root / "stubs" / "cmake"
        stub.write_text("""#!/usr/bin/env bash
set -eu
if [ "$1" = --build ]; then
  stage=build
  if [ -f guard.pid ]; then
    kill -KILL "$(cat guard.pid)"
    rm guard.pid
  fi
else
  stage=configure
  fresh=0
  if [ "$1" = --fresh ]; then fresh=1; fi
  while [ "$1" != -B ]; do shift; done
  mkdir -p "$2"
  if [ -f "$2/CMakeCache.txt" ]; then test "$fresh" = 1; fi
  printf '%s\\n' "${@:3}" > "$2/configure-arguments"
  touch "$2/CMakeCache.txt"
fi
if [ "${FAIL_STAGE:-}" = "$stage" ]; then
  echo "fixture $stage diagnostic"
  exit 1
fi
if [ "$stage" = configure ]; then
  cat tests/test_render_hashes.h 2>/dev/null | cksum > "$2/source-id"
else
  test -f "$2/source-id"
  mkdir -p "$2/tests"
  cat > "$2/tests/$4" <<'RUNNER'
#!/usr/bin/env bash
if [ "$1" = --list ]; then
  if [ "${FAIL_LIST:-}" = 1 ]; then exit 1; fi
  printf '  plot_parity\\n  effects\\n  render_hashes\\n'
else
  if [ "$1" = effects ]; then exit 0; fi
  echo "render-hash fixture p0=$(cut -d' ' -f1 "$(dirname "$0")/../source-id")"
  if [ "$1" = render_hashes ] && [ -n "${ROSTER_CHANGE:-}${TIMED:-}" ]; then
    change=
    if [ "${ROSTER_CHANGE:-}" = 1 ] && [[ "$0" != */base/* ]]; then change=1; fi
    echo "render-hash roster p0=1$change"
    if [ "${TIMED:-}" = 1 ] || { [ "${TIMED:-}" = tip ] && [[ "$0" != */base/* ]]; }; then
      echo "render-hash roster/timed p0=2$change"
    fi
  fi
  if [ "${REMOVED_PRESETS:-}" = 1 ] && [[ "$0" == */base/* ]]; then
    printf 'render-hash fixture p1=1\nrender-hash fixture p2=2\n'
  fi
  if [ "${FAIL_RENDER:-}" = 1 ] || { [ "${FAIL_RENDER:-}" = tip ] && [[ "$0" != */base/* ]]; }; then
    exit 7
  fi
fi
RUNNER
  chmod +x "$2/tests/$4"
fi
""", encoding="utf-8", newline="\n")
        stub.chmod(0o755)
        self.env["HS_RENDER_DIFF_DIR"] = str(self.root / "base")

    def compare(self, *args, base="HEAD", configure_args=()):
        base_args = [] if base is None else [base]
        return subprocess.run(
            [self.bash, "-c", 'export PATH="$PWD/stubs:$PATH"; exec bash "$@"',
             "fixture", str(REPO / "tools" / "render_diff.sh"), *args, *base_args,
             *configure_args],
            cwd=self.root, env=self.env, capture_output=True, text=True, timeout=120)

    def test_report_preserves_clone_depth_for_parent_and_missing_bases(self):
        report = self.root / "stubs/ci/render_hash_report.sh"
        report.parent.mkdir()
        report.write_bytes((REPO / "tools/ci/render_hash_report.sh").read_bytes())
        (self.root / "stubs/render_diff.sh").write_text('echo "render_diff: base $2"\n', newline="\n")
        for name in ("parent", "tip"):
            git_run(self.root, "commit", "--allow-empty", "-m", name)
        parent = git_run(self.root, "rev-parse", "HEAD^").stdout.strip()
        for clone, flags in (("full", ()), ("shallow", ("--depth=1",))):
            git_run(self.root, "clone", *flags, self.root.as_uri(), clone)
        git_run(self.root, "commit", "--allow-empty", "-m", "remote only")
        remote = git_run(self.root, "rev-parse", "HEAD").stdout.strip()
        env = dict(self.env, GITHUB_STEP_SUMMARY="")
        for clone, shallow in (("full", "false"), ("shallow", "true")):
            root = self.root / clone
            for base, expected in (("0" * 40, parent), (remote, remote)):
                with self.subTest(clone=clone, base=base):
                    done = subprocess.run([self.bash, report.as_posix(), base], cwd=root,
                                          env=env, capture_output=True, text=True, check=True)
                    self.assertIn(f"render_diff: base {expected}", done.stdout, done.stderr)
                    depth = git_run(root, "rev-parse", "--is-shallow-repository")
                    self.assertEqual(depth.stdout.strip(), shallow)

    def test_missing_and_unknown_bases_are_setup_failures(self):
        for mode in ((), ("--report",)):
            for base, diagnostic in ((None, "usage:"), ("unknown-ref", "unknown base unknown-ref")):
                with self.subTest(mode=mode, base=base):
                    result = self.compare(*mode, base=base)
                    self.assertEqual(result.returncode, 3, result.stdout + result.stderr)
                    self.assertIn(diagnostic, result.stderr)

    def test_matching_renders_succeed(self):
        for args in ((), ("--report",)):
            with self.subTest(args=args):
                result = self.compare(*args)
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                self.assertIn("unchanged" if not args else "no pixel changes", result.stdout)

    def test_changed_configure_arguments_require_a_new_tip_cache(self):
        initial = self.compare()
        self.assertEqual(initial.returncode, 0, initial.stdout + initial.stderr)
        flag = "-DHS_NATIVE_DISPLAY_PROFILE=1"
        tip_args = self.root / "build/tests/configure-arguments"
        base_args = self.root / "base/build/tests/configure-arguments"
        for mode in ((), ("--report",)):
            with self.subTest(mode=mode):
                refused = self.compare(*mode, configure_args=(flag,))
                self.assertEqual(refused.returncode, 3, refused.stdout + refused.stderr)
                self.assertIn("use a separate [build-dir]", refused.stderr)
                self.assertNotIn("unchanged", refused.stdout)
                for path in (tip_args, base_args):
                    self.assertNotIn(flag, path.read_text())

        result = self.compare(configure_args=("build/profile-1", flag))
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn(flag, base_args.read_text())
        self.assertIn(flag, (self.root / "build/profile-1/configure-arguments").read_text())
        self.assertNotIn(flag, tip_args.read_text())

        result = self.compare()
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertNotIn(flag, base_args.read_text())

    def test_base_checkout_recovers_after_lock_holder_termination(self):
        lock = self.env["HS_RENDER_DIFF_DIR"] + ".lock"
        with subprocess.Popen([sys.executable, str(REPO / "tools/device_lock_guard.py"), "hold", lock],
                              stdin=subprocess.PIPE, stdout=subprocess.PIPE) as owner:
            try:
                self.assertEqual(owner.stdout.readline().strip(), b"locked")
                result = self.compare()
                self.assertEqual(result.returncode, 3, result.stdout + result.stderr)
                self.assertIn("could not acquire", result.stderr)
            finally:
                owner.kill()
                owner.wait()
        result = self.compare()
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("unchanged", result.stdout)

    def test_lost_base_lock_during_build_is_a_tooling_failure(self):
        guard = self.root / "stubs" / "fixture-guard"
        guard.write_text("""#!/usr/bin/env bash
if [ "$1" = --version ]; then exit 0; fi
echo $$ > guard.pid
echo locked
read -r -n 1
""", encoding="utf-8", newline="\n")
        guard.chmod(0o755)
        self.env["HS_PYTHON"] = guard.name
        for args in ((), ("--report",)):
            with self.subTest(args=args):
                result = self.compare(*args)
                self.assertEqual(result.returncode, 3, result.stdout + result.stderr)
                self.assertIn("could not release", result.stderr)

    def test_unowned_checkouts_keep_local_work(self):
        sibling = self.root / "other"
        git_run(self.root, "worktree", "add", "--quiet", "--detach", str(sibling),
                env=self.env)
        for checkout in (self.root, sibling):
            tracked = checkout / "tests/test_render_hashes.h"
            untracked = checkout / "untracked"
            tracked.write_text("local edit")
            untracked.write_text("local file")
            self.env["HS_RENDER_DIFF_DIR"] = str(checkout)
            for args in ((), ("--report",)):
                with self.subTest(checkout=checkout, args=args):
                    result = self.compare(*args)
                    self.assertEqual(result.returncode, 0 if args else 3,
                                     result.stdout + result.stderr)
                    self.assertIn("refusing to reuse", result.stderr)
                    self.assertEqual(tracked.read_text(), "local edit")
                    self.assertEqual(untracked.read_text(), "local file")

    def test_diff_error_is_a_tooling_failure(self):
        stub = self.root / "stubs" / "diff"
        stub.write_text("#!/usr/bin/env bash\nexit 2\n", encoding="utf-8", newline="\n")
        stub.chmod(0o755)
        result = self.compare()
        self.assertEqual(result.returncode, 3, result.stdout + result.stderr)
        self.assertIn("diff failed (status 2)", result.stderr)
        self.assertNotIn("rendered pixels changed", result.stderr)

    def test_changed_renders_fail_and_report_the_changed_preset(self):
        (self.root / "tests" / "test_render_hashes.h").write_text("changed fixture\n")
        result = self.compare()
        self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
        self.assertIn("rendered pixels changed", result.stderr)
        report = self.compare("--report")
        self.assertEqual(report.returncode, 0, report.stdout + report.stderr)
        self.assertIn("1 of 1 renders differ", report.stdout)
        self.assertIn("  fixture p0", report.stdout)

    def test_a_change_only_render_hashes_sees_fails_the_default_run(self):
        self.env["ROSTER_CHANGE"] = "1"
        for timed, changed in (("", "roster p0"), ("1", "roster/timed p0")):
            with self.subTest(timed=timed):
                self.env["TIMED"] = timed
                result = self.compare()
                self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
                self.assertIn(f"+render-hash {changed}=", result.stdout)

    def test_report_counts_both_render_routes_as_one_effect(self):
        self.env.update(ROSTER_CHANGE="1", TIMED="1")
        result = self.compare("--report")
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("2 of 3 renders differ in 1 effect(s)", result.stdout)
        self.assertIn("  roster p0", result.stdout)
        self.assertIn("  roster/timed p0", result.stdout)

    def test_column_time_renders_the_base_lacks_are_not_compared(self):
        self.env["TIMED"] = "tip"
        result = self.compare()
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("comparing without them", result.stdout)

    def test_a_base_without_render_hashes_compares_the_run_tests_modules(self):
        git_run(self.root, "rm", "--quiet", "tests/test_render_hashes.h", env=self.env)
        git_run(self.root, "commit", "--quiet", "-m", "no roster", env=self.env)
        self.env["ROSTER_CHANGE"] = "1"
        result = self.compare()
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("unchanged", result.stdout)

    def test_removed_presets_count_toward_the_total(self):
        self.env["REMOVED_PRESETS"] = "1"
        result = self.compare("--report")
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("2 of 3 renders differ", result.stdout)
        self.assertIn("fixture p1-p2 (removed)", result.stdout)

    def test_compare_reports_a_base_module_list_failure(self):
        self.env["FAIL_LIST"] = "1"
        result = self.compare()
        self.assertEqual(result.returncode, 3, result.stdout + result.stderr)
        self.assertIn("listing HEAD modules failed", result.stderr)

    def test_partial_hash_output_from_a_failed_run_is_rejected(self):
        for failed in ("1", "tip"):
            self.env["FAIL_RENDER"] = failed
            for args in ((), ("--report",)):
                with self.subTest(failed=failed, args=args):
                    result = self.compare(*args)
                    self.assertEqual(result.returncode, 0 if args else 3,
                                     result.stdout + result.stderr)
                    self.assertIn("failed", result.stderr)
                    if args:
                        self.assertIn("no report", result.stdout)

    def test_configure_and_build_failures_print_diagnostics(self):
        for stage in ("configure", "build"):
            for args in ((), ("--report",)):
                with self.subTest(stage=stage, args=args):
                    self.env["FAIL_STAGE"] = stage
                    result = self.compare(*args)
                    self.assertEqual(result.returncode, 0 if args else 3,
                                     result.stdout + result.stderr)
                    self.assertIn(f"fixture {stage} diagnostic", result.stderr)

    def test_failed_configure_retries_on_the_next_run(self):
        self.env["FAIL_STAGE"] = "configure"
        failed = self.compare()
        self.assertEqual(failed.returncode, 3, failed.stdout + failed.stderr)
        del self.env["FAIL_STAGE"]
        retry = self.compare()
        self.assertEqual(retry.returncode, 0, retry.stdout + retry.stderr)


if __name__ == "__main__":
    unittest.main()
