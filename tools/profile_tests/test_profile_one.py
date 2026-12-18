#!/usr/bin/env python3
"""Host tests for profile_one.sh verification, sweep rosters, and tree locks."""

import hashlib
import os
import shlex
import shutil
import re
import subprocess
import sys
import tempfile
import unittest
from unittest import mock
from pathlib import Path

from test_device_lock import clean_device_env

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from git_test_env import isolated_env

REPO = Path(__file__).resolve().parents[2]
PROFILE_ONE = REPO / "tools" / "profile_standalone_legacy.sh"
EFFECTS = REPO / "effects"


class ProfileArguments(unittest.TestCase):
    def test_dry_run_rejects_invalid_artifact_retention(self):
        for keep in ("0", "abc", "18446744073709551617"):
            with self.subTest(keep=keep):
                result = subprocess.run(
                    ["bash", PROFILE_ONE.as_posix(), "--dry-run", "HankinSolids",
                     "profile", "30", "16"],
                    cwd=REPO, capture_output=True, text=True,
                    env={**isolated_env(), "HS_PROFILE_ARTIFACTS_KEEP": keep},
                    timeout=20)
                self.assertEqual(result.returncode, 2)
                self.assertIn("HS_PROFILE_ARTIFACTS_KEEP", result.stderr)
                self.assertEqual(result.stdout, "")

    def test_dry_run_rejects_zero_window(self):
        for window in ("0", "000"):
            with self.subTest(window=window):
                result = subprocess.run(
                    ["bash", PROFILE_ONE.as_posix(), "--dry-run", "HankinSolids",
                     "profile", "30", window],
                    cwd=REPO, capture_output=True, text=True, env=isolated_env(),
                    timeout=20)
                self.assertEqual(result.returncode, 1)
                self.assertIn("window must be positive", result.stderr)
                self.assertEqual(result.stdout, "")


class ProfileSweepTests(unittest.TestCase):
    def test_capture_budget_covers_boot_and_a_complete_trailing_window(self):
        sweep = REPO / "tools" / "profile_sweep.sh"
        source = sweep.read_text(encoding="utf-8")
        constants = "\n".join(re.findall(
            r"(?m)^(?:CAPTURE_BOOT_MARGIN_S|SHOW_FRAMES_PER_S)=\d+$", source))
        run = shell_function("run", sweep)
        script = ("set -euo pipefail\n" + constants + "\n" + run
                  + '\nP=profile_one.sh; FAILED=(); bash() { printf "%s\\n" "$@"; }; run "$@"\n')
        for seconds, window, expected in ((121, 32, 125), (300, 16, 303),
                                          (170, 16, 173), (1, 1, 4)):
            with self.subTest(seconds=seconds, window=window):
                result = subprocess.run(
                    ["bash", "-c", script, "sweep-test", "Effect", "profile",
                     str(seconds), str(window), "-D HS_SCAN_METRICS"],
                    capture_output=True, text=True)
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertEqual(result.stdout.splitlines(),
                                 ["profile_one.sh", "Effect", "profile", str(expected),
                                  str(window), "-D HS_SCAN_METRICS"])

    def test_missing_and_invalid_groups_report_usage_on_stderr(self):
        sweep = (REPO / "tools" / "profile_sweep.sh").as_posix()
        for args in ([], ["invalid"]):
            with self.subTest(args=args):
                result = subprocess.run(["bash", sweep, *args],
                                        capture_output=True, text=True)
                self.assertEqual(result.returncode, 1)
                self.assertEqual(result.stdout, "")
                self.assertIn("usage: profile_sweep.sh", result.stderr)
                if args:
                    self.assertIn("unknown group invalid", result.stderr)

    def test_playlist_and_sweep_roster_divergence_fails(self):
        source = (REPO / "targets/Phantasm/phantasm_playlist.def").read_text(encoding="utf-8")
        first = re.search(r"(?m)^[ \t]*show\([ \t]*(\w+)[^\n]*\n", source)
        self.assertIsNotNone(first)
        removed = first.group(1)
        extra = source + "show(UnscheduledFixture, 10)\n"
        missing = source[:first.start()] + source[first.end():]
        commented = source + "/*\nshow(RetiredFixture, 10)\n*/\nexclude(RetiredFixture)\n"
        fixed = re.search(r"(?m)^[ \t]*show\([ \t]*(\w+)\s*,\s*(\d+)\s*\)", source)
        self.assertIsNotNone(fixed)
        shortened = source[:fixed.start(2)] + "1" + source[fixed.end(2):]
        lengthened = source[:fixed.start(2)] + "9999" + source[fixed.end(2):]
        for header, effect in ((source, None), (commented, None), (extra, "UnscheduledFixture"), (missing, removed),
                               (shortened, None), (lengthened, fixed.group(1))):
            with self.subTest(effect=effect), tempfile.TemporaryDirectory() as directory:
                root = Path(directory)
                (root / "tools").mkdir()
                (root / "targets/Phantasm").mkdir(parents=True)
                sweep = root / "tools/profile_sweep.sh"
                shutil.copyfile(REPO / "tools/profile_sweep.sh", sweep)
                shutil.copyfile(REPO / "tools/cpp_roster.py", root / "tools/cpp_roster.py")
                shutil.copyfile(REPO / "tools/find_python.sh", root / "tools/find_python.sh")
                (root / "targets/Phantasm/phantasm_playlist.def").write_text(header, encoding="utf-8")
                result = subprocess.run(["bash", sweep.as_posix(), "check"],
                                        capture_output=True, text=True, env=isolated_env())
                if effect is None:
                    self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                else:
                    self.assertNotEqual(result.returncode, 0)
                    self.assertIn(effect, result.stderr)
                    if header == lengthened:
                        self.assertIn("9999", result.stderr)

    def test_sweep_checks_the_target_checkout(self):
        with tempfile.TemporaryDirectory() as directory:
            playlist = Path("targets/Phantasm/phantasm_playlist.def")
            target = Path(directory) / playlist
            target.parent.mkdir(parents=True)
            target.write_text((REPO / playlist).read_text(encoding="utf-8")
                              + "show(OverrideFixture, 10)\n", encoding="utf-8")
            result = subprocess.run(
                ["bash", (REPO / "tools/profile_sweep.sh").as_posix(), "check"],
                env=dict(isolated_env(), HS_PROFILE_TREE=Path(directory).as_posix()),
                capture_output=True, text=True)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("OverrideFixture", result.stderr)

    def test_roster_tool_failures_cannot_report_success(self):
        sweep = (REPO / "tools" / "profile_sweep.sh").as_posix()
        failing = '{ [ "$1" = --version ] || return 3; }'
        stubs = {
            "cut": "cut() { return 3; }; export -f cut; ",
            "comm": "comm() { return 3; }; export -f comm; ",
            "sort": "sort() { return 3; }; export -f sort; ",
            "python": f"python3() {failing}; python() {failing}; export -f python3 python; ",
        }
        env = {key: value for key, value in os.environ.items() if key != "HS_PYTHON"}
        for tool, stub in stubs.items():
            with self.subTest(tool=tool):
                result = subprocess.run(
                    ["bash", "-c", stub + 'bash "$1" check', "sweep-test", sweep],
                    capture_output=True, text=True, env=env)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("profile_sweep: cannot", result.stderr)
                self.assertNotIn("effect(s) match", result.stdout)


def shell_function(name, path=PROFILE_ONE):
    source = path.read_text(encoding="utf-8")
    match = re.search(rf"(?ms)^{re.escape(name)}\(\) \{{\n.*?^\}}\n", source)
    if not match:
        raise AssertionError(f"missing shell function {name} in {path}")
    return match.group(0)


class ProfileEffectIdentity(unittest.TestCase):
    def resolve(self, effect):
        script = ("set -euo pipefail\n" + shell_function("effect_class")
                  + '\nTREE=$1; effect_class "$2"\n')
        return subprocess.run(
            ["bash", "-c", script, "effect-test", REPO.as_posix(), effect],
            capture_output=True, text=True)

    def test_canonical_ids_and_class_names(self):
        for effect, expected in (("bz-reaction-diffusion", "BZReactionDiffusion"),
                                 ("gs-reaction-diffusion", "GSReactionDiffusion"),
                                 ("alien-brain", "AlienBrain"),
                                 ("comets", "Comets"),
                                 ("BZReactionDiffusion", "BZReactionDiffusion")):
            with self.subTest(effect=effect):
                result = self.resolve(effect)
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertEqual(result.stdout.strip(), expected)

    def test_unknown_id_is_rejected(self):
        result = self.resolve("unknown-effect")
        self.assertNotEqual(result.returncode, 0)
        self.assertEqual(result.stdout, "")


def verify_log(text, expected="o3", provenance=True, marker="", *,
               preset="", expected_shape="", msp_marker="", pc_marker="",
               artifact_present=True, digest_override=None, stale_frame=608):
    with tempfile.TemporaryDirectory() as directory:
        artifact = Path(directory) / "firmware.elf"
        artifact.write_bytes(b"profile firmware")
        digest = (hashlib.sha256(artifact.read_bytes()).hexdigest()
                  if digest_override is None else digest_override)
        if not artifact_present:
            artifact.unlink()
        if provenance:
            text += (
                "profile provenance: version=1\n"
                f"profile provenance: profile_elf_sha256={digest}\n"
                f"profile provenance: artifact_profile_elf={artifact.as_posix()}\n"
            )
        log = Path(directory) / "capture.log"
        log.write_text(text, encoding="utf-8")
        script = (
            "set -euo pipefail\n"
            f"{shell_function('verify')}\n"
            f"{shell_function('file_sha256')}\n"
            'OUT=$1; EFFECT=Fx; TAG=$2; MARKER=$3\n'
            'PROFILE_PRESET=$4; MSP_MARKER=$5; HS_PROFILE_EXPECT_SHAPE=$6\n'
            'PC_MARKER=$7; STALE_FRAME=$8\n'
            "verify\n"
        )
        return subprocess.run(
            ["bash", "-c", script, "profile-test", str(log), expected, marker,
             preset, msp_marker, expected_shape, pc_marker, str(stale_frame)],
            capture_output=True,
            text=True,
            encoding="utf-8",
        )


def capture_log(config):
    return (
        f"profile harness: effect=Fx config={config} segments=4 rpm=480 "
        "f_cpu=600000000\n"
        "f 1 w=100 r=90\n"
        "=== profile Fx [288x144] frames 1-1 window=100 us ===\n"
    )


def attest_toolchains(profile_compiler, phantasm_compiler,
                      profile_abi="Tag_CPU_name: 7E-M", phantasm_abi="Tag_CPU_name: 7E-M",
                      profile_packages="toolchain 15.2.1", phantasm_packages="toolchain 15.2.1"):
    script = (
        f"{shell_function('assert_matching_toolchains')}\n"
        "elf_compiler() {\n"
        '  if [ "$1" = profile.elf ]; then\n'
        f"    echo '{profile_compiler}'\n"
        "  else\n"
        f"    echo '{phantasm_compiler}'\n"
        "  fi\n"
        "}\n"
        f"elf_abi() {{ if [ \"$1\" = profile.elf ]; then printf '%s\\n' {shlex.quote(profile_abi)}; "
        f"else printf '%s\\n' {shlex.quote(phantasm_abi)}; fi; }}\n"
        f"package_fingerprint() {{ if [ \"$1\" = profile.log ]; then printf '%s\\n' {shlex.quote(profile_packages)}; "
        f"else printf '%s\\n' {shlex.quote(phantasm_packages)}; fi; }}\n"
        "PROFILE_ELF=profile.elf\n"
        "PHANTASM_ELF=phantasm.elf\n"
        "PROFILE_BUILD_LOG=profile.log\n"
        "PHANTASM_BUILD_LOG=phantasm.log\n"
        "assert_matching_toolchains\n"
    )
    return subprocess.run(
        ["bash", "-c", script],
        capture_output=True,
        text=True,
        encoding="utf-8",
    )


class ProfileTreeLock(unittest.TestCase):
    def test_abandoned_empty_lock_is_recovered(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            lock = root / '.profile-lock'
            lock.mkdir()
            os.utime(lock, (1, 1))
            script = ('. "$1"\n'
                      + 'TREE=$2; acquire_tree_lock\n'
                      + 'rc=$?; [ "$rc" != 0 ] || _hs_break_lock "$TREE_LOCK" "$TREE_TOKEN"; exit "$rc"\n')
            result = subprocess.run(['bash', '-c', script, 'tree-lock-test',
                                     (REPO / 'tools/device_lock.sh').as_posix(), root.as_posix()],
                                    capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertFalse(lock.exists())

    def test_cleanup_continues_after_a_replaced_tree_claim(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            cache = root / 'cache'
            cache.mkdir()
            (cache / 'large-build').write_text('artifact')
            script = ('. "$2"\nset -e\n' + shell_function('cleanup')
                      + 'hs_device_release() { :; }; hs_fw_stage_cleanup() { :; }; _hs_break_lock() { return 1; }\n'
                      + 'TREE_LOCK=unused; TREE_TOKEN=old; RETRY_CACHE=$1; cleanup\n')
            result = subprocess.run(['bash', '-c', script, 'cleanup-test', cache.as_posix(),
                                     (REPO / 'tools/device_lock.sh').as_posix()],
                                    capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertFalse(cache.exists())

    def test_stale_owner_is_reaped_and_live_owner_is_retained(self):
        for stale in (True, False):
            with self.subTest(stale=stale), tempfile.TemporaryDirectory() as directory:
                root = Path(directory)
                lock = root / '.profile-lock'
                lock.mkdir()
                dead_pid = subprocess.check_output(
                    ['bash', '-c', 'echo $$'], text=True).strip()
                owner = dead_pid if stale else '$$'
                script = ('. "$1"\n'
                          + f"printf 'token=peer\\npid=%s\\nstarted=1\\ndeadline=9999999999\\n' \"{owner}\" > \"$2/.profile-lock/info\"\n"
                          + 'TREE=$2; acquire_tree_lock\n'
                          + 'rc=$?; [ "$rc" != 0 ] || _hs_break_lock "$TREE_LOCK" "$TREE_TOKEN"; exit "$rc"\n')
                result = subprocess.run(['bash', '-c', script, 'tree-lock-test',
                                         (REPO / 'tools/device_lock.sh').as_posix(), root.as_posix()],
                                        capture_output=True, text=True)
                self.assertEqual(result.returncode, 0 if stale else 1, result.stderr)
                self.assertEqual(lock.exists(), not stale)


class ProfileTreeResolution(unittest.TestCase):
    """The build tree follows the checkout containing the invoked script."""

    def _profile_tree_from(self, script_dir):
        script = f"{shell_function('profile_tree')}\nprofile_tree\n"
        result = subprocess.run(
            ["bash", "-c", script, str(Path(script_dir) / "profile_one.sh")],
            capture_output=True, text=True, encoding="utf-8", env=isolated_env())
        self.assertEqual(result.returncode, 0, result.stderr)
        return Path(result.stdout.strip())

    def test_resolves_this_checkout(self):
        self.assertEqual(self._profile_tree_from(REPO / "tools").resolve(),
                         REPO.resolve())

    def test_worktree_resolves_to_itself(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory) / "main"
            tree = Path(directory) / "wt"
            subprocess.run(["git", "init", "-q", "-b", "main", str(root)],
                           check=True, env=isolated_env())
            (root / "seed.txt").write_text("seed\n", encoding="utf-8")
            for args in (["add", "seed.txt"],
                         ["commit", "-qm", "seed"],
                         ["worktree", "add", "-q", str(tree), "-b", "branch"]):
                subprocess.run(["git", "-C", str(root)] + args, check=True, env=isolated_env())
            self.assertEqual(self._profile_tree_from(tree).resolve(),
                             tree.resolve())


ARTIFACT_VARS = ("OUT", "PROVENANCE_OUT", "PROFILE_BUILD_LOG",
                 "PHANTASM_BUILD_LOG", "PROFILE_ENVDUMP", "PHANTASM_ENVDUMP",
                 "ATTEST_DIR", "ARTIFACT_BASE")


# An MSYS cygpath -m: /c/... becomes C:/..., anything else is unchanged.
MSYS_CYGPATH = ('cygpath() { [ "$1" = -m ] && [ "$2" = -- ] || return 9; '
                'case $3 in /c/*) echo "C:${3#/c}";; *) echo "$3";; esac; }\n')


def derived_paths(profile_out=None, prelude=""):
    """Evaluate profile_one.sh's artifact-path block for one HS_PROFILE_OUT."""
    source = PROFILE_ONE.read_text(encoding="utf-8")
    block = re.search(r"(?ms)^OUT=.*?^ATTEST_DIR=.*?$", source)
    if not block:
        raise AssertionError("missing artifact-path block")
    script = (
        f'. "{(REPO / "tools" / "device_lock.sh").as_posix()}"\n'
        + prelude
        + "LOWER=islamicstars; TAG=ship; ENV=profile\n"
        "DEEP_SUFFIX=; MODE_SUFFIX=; MSP_SUFFIX=\n"
        + block.group(0) + "\n"
        + "".join(f'echo "{name}=${name}"\n' for name in ARTIFACT_VARS)
    )
    env = {"PATH": os.environ["PATH"]}
    if profile_out is not None:
        env["HS_PROFILE_OUT"] = profile_out
    result = subprocess.run(["bash", "-c", script], capture_output=True,
                            text=True, encoding="utf-8", env=env)
    if result.returncode != 0:
        raise AssertionError(result.stderr)
    return dict(line.split("=", 1) for line in result.stdout.splitlines())


def pc_flags(seconds, pc=None):
    """Evaluate profile_one.sh's HS_PROFILE_PC block for one capture length."""
    source = PROFILE_ONE.read_text(encoding="utf-8")
    block = re.search(r"(?ms)^PC_DUMP_MARGIN_S=.*?^fi\n", source)
    if not block:
        raise AssertionError("missing HS_PROFILE_PC block")
    env = {"PATH": os.environ["PATH"]}
    if pc is not None:
        env["HS_PROFILE_PC"] = pc
    return subprocess.run(
        ["bash", "-c", "set -euo pipefail\nSECONDS_ARG=$1\n" + block.group(0)
         + 'printf "%s|%s|%s" "$PC_FLAGS" "$PC_SUFFIX" "$PC_MARKER"',
         "pc-test", str(seconds)],
        capture_output=True, text=True, encoding="utf-8", env=env)


class PcSamplerFlags(unittest.TestCase):
    def test_enabled_capture_dumps_before_the_capture_ends(self):
        result = pc_flags(40, "1")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stdout, "-D HS_PROFILE_PC -D HS_PROFILE_PC_MS=32000"
                         "|_pc|pc profile end")

    def test_unset_or_zero_leaves_the_image_alone(self):
        for pc in (None, "0"):
            with self.subTest(pc=pc):
                result = pc_flags(40, pc)
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertEqual(result.stdout, "||")

    def test_a_capture_too_short_for_the_dump_margin_is_rejected(self):
        result = pc_flags(10, "1")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("HS_PROFILE_PC needs more than 10 seconds", result.stderr)


class CaptureMarkers(unittest.TestCase):
    def test_pc_capture_uses_dump_marker_without_a_preset_advance(self):
        source = PROFILE_ONE.read_text(encoding="utf-8")
        block = source[source.index('CYCLERS='):source.index('\n\nbuild_image()')]
        for pc, preset, expected in (
                ("", "", "Preset:"),
                ("pc profile end", "", ""),
                ("pc profile end", "3", "Profile preset:")):
            with self.subTest(pc=pc, preset=preset):
                result = subprocess.run(
                    ["bash", "-c", 'set -eu\nEFFECT=DisplacementField\n'
                     + 'PC_MARKER=$1; PROFILE_PRESET=$2\n'
                     + block + '\nprintf "%s" "$MARKER"',
                     "marker-test", pc, preset],
                    capture_output=True, text=True, encoding="utf-8")
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertEqual(result.stdout, expected)


class ArtifactPaths(unittest.TestCase):
    """HS_PROFILE_OUT selects paths for the complete capture artifact set."""

    def test_default_naming_is_unchanged(self):
        paths = derived_paths()
        self.assertEqual(paths["OUT"], (Path.cwd() / "build/prof/islamicstars_ship.log").as_posix())
        self.assertEqual(paths["ATTEST_DIR"],
                         (Path.cwd() / "build/prof/attest/islamicstars_ship").as_posix())

    def test_override_moves_every_artifact(self):
        override = "build/prof/islamicstars_big_ship.log"
        paths = derived_paths(override)
        default = derived_paths()
        self.assertEqual(paths["OUT"], (Path.cwd() / override).as_posix())
        for name in ARTIFACT_VARS:
            with self.subTest(var=name):
                self.assertIn("islamicstars_big_ship", paths[name])
                self.assertNotEqual(paths[name], default[name])

    def test_an_msys_absolute_override_names_native_windows_paths(self):
        paths = derived_paths("/c/work/prof/fx_pc.log", prelude=MSYS_CYGPATH)
        self.assertEqual(paths["OUT"], "C:/work/prof/fx_pc.log")
        for name in ARTIFACT_VARS:
            with self.subTest(var=name):
                self.assertTrue(paths[name].startswith("C:/work/prof/"), paths[name])

    def test_relative_override_anchors_every_artifact(self):
        override = "build/prof/islamicstars_big_ship.log"
        for name, value in derived_paths(override).items():
            with self.subTest(var=name):
                self.assertTrue(Path(value).is_absolute())
                self.assertTrue(Path(value).is_relative_to(Path.cwd()))


def native_path(path, *, prelude=None):
    """device_lock.sh's hs_native_path; a prelude replaces command search with its own functions."""
    function = shell_function("hs_native_path", REPO / "tools" / "device_lock.sh")
    script = function + 'hs_native_path "$1"'
    if prelude is not None:
        script = "PATH=$PWD\n" + prelude + script
    with tempfile.TemporaryDirectory() as empty:
        return subprocess.run(
            [shutil.which("bash"), "-c", script, "native-test", path],
            capture_output=True, text=True, encoding="utf-8", cwd=empty)


class NativePath(unittest.TestCase):
    """Paths written into files that the Windows Python tools read."""

    @unittest.skipUnless(shutil.which("cygpath"), "needs MSYS cygpath")
    def test_msys_absolute_path_becomes_a_drive_path(self):
        result = native_path("/c/work/prof/fx.log")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stdout.strip(), "C:/work/prof/fx.log")

    def test_with_cygpath_the_path_is_converted(self):
        result = native_path("/c/work/prof/fx.log", prelude=MSYS_CYGPATH)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stdout, "C:/work/prof/fx.log\n")

    def test_without_cygpath_the_path_is_unchanged(self):
        result = native_path("/c/work/prof/fx.log", prelude="")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stdout, "/c/work/prof/fx.log\n")


def capture_connect_budget(**lock_env):
    """Capture's serial connect timeout and first-frame limit."""
    constants = "\n".join(re.findall(
        r"(?m)^(?:CAPTURE_CONNECT_S|STALE_FRAME_MARGIN_S|SHOW_FRAMES_PER_S)=\d+$",
        PROFILE_ONE.read_text(encoding="utf-8")))
    script = (
        "set -euo pipefail\n"
        f'. "{(REPO / "tools" / "device_lock.sh").as_posix()}"\n'
        f"{constants}\n"
        f"{shell_function('capture')}\n"
        "hs_teensy_flash() { :; }\n"
        'capture_py() { shift; printf "%s\\n" "$@" >&2; }\n'
        "_HS_LOCK_PYTHON=capture_py; EFFECT=Fx; ENV=profile; WINDOW=1\n"
        "SECONDS_ARG=20; DEEP=; EXTRA=; OUT=/dev/null; PROVENANCE_OUT=/dev/null\n"
        "PROFILE_DIR=.pio/build/profile\n"
        'capture >/dev/null\nprintf "%s\\n" "$STALE_FRAME"\n'
    )
    env = {**clean_device_env(), **lock_env}
    result = subprocess.run(["bash", "-c", script], capture_output=True,
                            text=True, encoding="utf-8", env=env)
    if result.returncode != 0:
        raise AssertionError(result.stdout + result.stderr)
    args = result.stderr.split("\n")
    return int(args[args.index("--connect-timeout") + 1]), int(result.stdout)


class ArtifactRetention(unittest.TestCase):
    def test_default_override_and_invalid_limits(self):
        for keep, expected in ((None, 100), ("2", 2), ("0", None)):
            with self.subTest(keep=keep), tempfile.TemporaryDirectory() as directory:
                root = Path(directory)
                current = root / "current"
                current.mkdir()
                os.utime(current, (1, 1))
                for index in range(1, 102):
                    capture = root / f"capture {index:03}"
                    capture.mkdir()
                    (capture / ".hs-profile-complete").touch()
                    os.utime(capture, (100 + index, 100 + index))
                unrelated = root / "other build"
                unrelated.mkdir()
                (unrelated / "output").touch()
                note = root / "note.txt"
                note.write_text("retain", encoding="utf-8")
                env = dict(os.environ)
                env.pop("HS_PROFILE_ARTIFACTS_KEEP", None)
                if keep is not None:
                    env["HS_PROFILE_ARTIFACTS_KEEP"] = keep
                result = subprocess.run(
                    ["bash", "-c", "set -euo pipefail\n" + shell_function("artifacts_keep")
                     + "\n" + shell_function("prune_artifacts")
                     + '\nARTIFACTS_KEEP=$(artifacts_keep) || exit 2\nprune_artifacts "$1"\n',
                     "retention-test", current.as_posix()],
                    env=env, capture_output=True, text=True)
                directories = {path.name for path in root.iterdir() if path.is_dir()}
                self.assertTrue((unrelated / "output").is_file())
                directories.remove(unrelated.name)
                self.assertIn("current", directories)
                self.assertEqual(note.read_text(encoding="utf-8"), "retain")
                if expected is None:
                    self.assertNotEqual(result.returncode, 0)
                    self.assertEqual(len(directories), 102)
                else:
                    self.assertEqual(result.returncode, 0, result.stderr)
                    self.assertEqual(directories, {"current"} | {
                        f"capture {index:03}" for index in range(103 - expected, 102)})


class BuildBeforeDeviceClaim(unittest.TestCase):
    def run_flow(self, *, upload=False, fail_build=False):
        if upload:
            source = (REPO / "tools" / "upload_one.sh").read_text(encoding="utf-8")
            flow = source[source.index("acquire_tree_lock ||"):]
        else:
            source = PROFILE_ONE.read_text(encoding="utf-8")
            flow = source[source.index('if [ "$MODE" = build-only ]; then\n'):]
            flow = flow.split("NWIN=", 1)[0]
        script = (
            "set -euo pipefail\n"
            "MODE=capture; EFFECT=Fx; ENV=profile; SECONDS_ARG=20; OUT=/dev/null\n"
            "HS_FW_IMAGE=unused; HS_FW_ENTRY=; PREBUILT=; attempts=0\n"
            "build_and_attest() { echo event:build; "
            + ("return 7;" if fail_build else ":;") + " }\n"
            "hs_fw_cache_build() { build_and_attest; }\n"
            "acquire_tree_lock() { :; }\n"
            "hs_device_acquire() { echo event:claim; }\n"
            "capture() { echo event:capture; }\n"
            "hs_teensy_flash() { capture; }\n"
            "prepare_retry() { echo event:retry; }\n"
            'verify() { attempts=$((attempts + 1)); [ "$attempts" -gt 1 ]; }\n'
            + flow
        )
        return subprocess.run(["bash", "-c", script], capture_output=True,
                              text=True, env=isolated_env())

    def test_upload_survives_eviction_during_claim(self):
        source = (REPO / "tools/upload_one.sh").read_text(encoding="utf-8")
        flow = source[source.index("acquire_tree_lock ||"):]
        with tempfile.TemporaryDirectory() as directory:
            entry = Path(directory) / "cache"
            entry.mkdir()
            meta = "key fixture\n"
            for ext in ("elf", "hex"):
                data = ext.encode()
                (entry / f"firmware.{ext}").write_bytes(data)
                meta += f"{ext}_sha256 {hashlib.sha256(data).hexdigest()}\n"
            (entry / "meta").write_bytes(meta.encode())
            (entry / "build.log").touch()
            (entry / "firmware.map").touch()
            script = (
                'set -euo pipefail\n. "$1"\nENV=profile\n'
                'acquire_tree_lock() { :; }\n'
                'hs_fw_cache_build() { HS_FW_ENTRY=cache; HS_FW_IMAGE=cache; HS_FW_KEY=fixture; }\n'
                'hs_device_acquire() { mv cache evicted; }\n'
                'hs_teensy_flash() { cat "$1/firmware.hex"; }\n'
                + flow
            )
            result = subprocess.run(
                ["bash", "-c", script, "upload-test", (REPO / "tools/fw_cache.sh").as_posix()],
                cwd=directory, capture_output=True, text=True, env=isolated_env())
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(result.stdout, "hex")

    def test_build_precedes_claim_and_retry_rebuilds(self):
        for upload in (False, True):
            with self.subTest(upload=upload):
                result = self.run_flow(upload=upload)
                self.assertEqual(result.returncode, 0, result.stderr)
                events = [line for line in result.stdout.splitlines()
                          if line.startswith("event:")]
                expected = ["event:build", "event:claim", "event:capture"]
                if not upload:
                    expected += ["event:retry", "event:build", "event:capture"]
                self.assertEqual(events, expected)

    def test_failed_build_never_claims_a_board(self):
        for upload in (False, True):
            with self.subTest(upload=upload):
                result = self.run_flow(upload=upload, fail_build=True)
                self.assertEqual(result.returncode, 7, result.stderr)
                self.assertEqual(result.stdout, "event:build\n")


class CaptureConnectWindow(unittest.TestCase):
    def test_no_wait_keeps_the_default_connect_window(self):
        self.assertEqual(capture_connect_budget(), (30, 608))

    def test_a_wait_lets_the_port_reappear_for_the_absent_grace(self):
        self.assertEqual(capture_connect_budget(HS_DEVICE_WAIT="3600"), (120, 2048))
        self.assertEqual(capture_connect_budget(HS_DEVICE_WAIT="3600",
                                                HS_DEVICE_ABSENT_GRACE="90"), (90, 1568))

    def test_a_short_wait_never_shortens_the_connect_window(self):
        self.assertEqual(capture_connect_budget(HS_DEVICE_WAIT="10"), (30, 608))


class ProfileConfigVerification(unittest.TestCase):
    def test_retry_uses_an_isolated_cache(self):
        with tempfile.TemporaryDirectory(prefix="profile retry ") as directory:
            root = Path(directory)
            shared = root / ".pio" / "build_cache"
            env_build = root / ".pio" / "build" / "profile"
            shared.mkdir(parents=True)
            env_build.mkdir(parents=True)
            (shared / "sentinel").write_text("shared\n", encoding="utf-8")
            (env_build / "stale").write_text("stale\n", encoding="utf-8")
            script = (
                "set -e\n"
                f"{shell_function('prepare_retry')}\n"
                "hs_fw_build_dir() { echo .pio/build; }\n"
                "ENV=profile\n"
                f"TMPDIR={shlex.quote(root.as_posix())}\n"
                f"cd {shlex.quote(root.as_posix())}\n"
                "prepare_retry\n"
                'test ! -e .pio/build/profile/stale\n'
                'test -e .pio/build_cache/sentinel\n'
                'test "$PLATFORMIO_BUILD_CACHE_DIR" != .pio/build_cache\n'
                'test -d "$PLATFORMIO_BUILD_CACHE_DIR"\n'
                'test "$CCACHE_DISABLE" = 1\n'
                f"{shlex.quote(sys.executable)} -c "
                "'import os,sys; sys.exit(os.path.samefile(sys.argv[1], sys.argv[2]))' "
                '"$PLATFORMIO_BUILD_CACHE_DIR" .pio/build_cache\n'
                'rm -rf "$PLATFORMIO_BUILD_CACHE_DIR"\n'
            )
            result = subprocess.run(["bash", "-c", script], capture_output=True,
                                    text=True, encoding="utf-8")
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

    def test_matching_config_passes(self):
        self.assertEqual(verify_log(capture_log("o3")).returncode, 0)

    def test_wrong_config_fails(self):
        result = verify_log(capture_log("ship"))
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("CONFIG TAG MISMATCH", result.stdout)

    def test_missing_config_fails(self):
        result = verify_log(
            "f 1 w=100 r=90\n"
            "=== profile Fx [288x144] frames 1-1 window=100 us ===\n"
        )
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("NO CONFIG TAG", result.stdout)

    def test_missing_provenance_fails(self):
        result = verify_log(capture_log("o3"), provenance=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("NO/INVALID PROFILE PROVENANCE", result.stdout)

    def test_artifact_hash_mismatch_fails(self):
        result = verify_log(capture_log("o3"), digest_override="0" * 64)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("PROFILE ARTIFACT HASH MISMATCH", result.stdout)

    def test_fixed_preset_requires_the_matching_capture_marker(self):
        result = verify_log("Profile preset: 3/6\n" + capture_log("o3"), preset="3")
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        for line in ("", "Profile preset: 4/6\n"):
            with self.subTest(line=line):
                result = verify_log(line + capture_log("o3"), preset="3")
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("PROFILE PRESET MISMATCH (expected 3)", result.stdout)

    def test_expected_shape_requires_the_matching_spawn_marker(self):
        result = verify_log("Spawning Shape: Cube (V=8, E=12, F=6, I=24)\n" +
                            capture_log("o3"), expected_shape="Cube")
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        for line in ("", "Spawning Shape: Sphere\n", "Spawning Shape: CubeLonger\n",
                     "prefix Spawning Shape: Cube\n"):
            with self.subTest(line=line):
                result = verify_log(line + capture_log("o3"), expected_shape="Cube")
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("PROFILE SHAPE MISMATCH (expected Cube)", result.stdout)

    def test_mindsplatter_requires_the_selected_instrumentation(self):
        for marker in ("plot render counts particles:", "plot stall: stage=history_vertex"):
            with self.subTest(marker=marker):
                result = verify_log(marker + " 1\n" + capture_log("o3"), msp_marker=marker)
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                result = verify_log(capture_log("o3"), msp_marker=marker)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(f"NO '{marker}' INSTRUMENTATION", result.stdout)

    def test_pc_capture_requires_the_complete_dump(self):
        marker = "pc profile end"
        result = verify_log(capture_log("o3") + marker + "\n", pc_marker=marker)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        for tail in ("", "pc profile en\n", "pc profile end trailing\n"):
            with self.subTest(tail=tail):
                result = verify_log(capture_log("o3") + tail, pc_marker=marker)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(f"NO '{marker}' LINE", result.stdout)

    def test_missing_artifact_is_rejected_with_valid_provenance(self):
        result = verify_log(capture_log("o3"))
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        result = verify_log(capture_log("o3"), artifact_present=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("MISSING PROFILE ARTIFACT", result.stdout)

    def test_a_foreign_window_name_is_reported(self):
        # A peer flashing mid-capture splices its board's serial into ours;
        # the log then carries windows the effect under test never rendered.
        text = capture_log("o3") + (
            "=== profile Other [288x144] frames 2-2 window=100 us ===\n")
        result = verify_log(text)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("WINDOW NAME MISMATCH (1/2)", result.stdout)
        self.assertIn("— contention?", result.stdout)

    def test_a_cut_final_header_is_ignored(self):
        result = verify_log(capture_log("o3") + "=== profile MindSpl\n")
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

    def test_a_missing_cycler_marker_is_reported(self):
        # A stale image runs the previous build; a cycler that emits no
        # advance marker is the tell that the upload did not take.
        result = verify_log(capture_log("o3"), marker="Preset:")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("NO 'Preset:' MARKER", result.stdout)

    def test_a_present_cycler_marker_passes(self):
        result = verify_log("Preset: 0/3\n" + capture_log("o3"),
                            marker="Preset:")
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

    def test_a_first_frame_past_the_connect_window_is_reported(self):
        # A freshly flashed board starts at frame 1 and the capture attaches
        # within the connect window, so a high first frame means no reboot.
        text = capture_log("o3").replace("f 1 w=100 r=90", "f 608 w=100 r=90")
        result = verify_log(text)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("STALE IMAGE: first frame 608", result.stdout)

    def test_delayed_enumeration_accepts_a_frame_within_the_connect_budget(self):
        text = capture_log("o3").replace("f 1 w=100 r=90", "f 900 w=100 r=90")
        result = verify_log(text, stale_frame=2048)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

    def test_platformio_status_propagates_from_build(self):
        for status, expected in ((0, 0), (23, 1)):
            script = (
                f"hs_fw_pio() {{ echo pio-called; return {status}; }}\n"
                f"{shell_function('build_image')}\n"
                "build_image profile $1\n"
            )
            with self.subTest(status=status), tempfile.TemporaryDirectory() as directory:
                log = Path(directory) / "build.log"
                result = subprocess.run(
                    ["bash", "-c", script, "profile-test", str(log)],
                    capture_output=True,
                    text=True,
                    encoding="utf-8",
                )
                self.assertEqual(result.returncode, expected, result.stderr)
                self.assertIn("pio-called", log.read_text(encoding="utf-8"))


def build_and_attest_calls():
    """Run build_and_attest with stubbed tools; returns (env, step) per call."""
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        calls = root / "calls"
        script = (
            "set -e\n"
            f"{shell_function('prune_artifacts')}\n"
            f"{shell_function('build_and_attest')}\n"
            f"{shell_function('obtain_image')}\n"
            f"{shell_function('envdump')}\n"
            "hs_fw_cache_lookup() { return 1; }; hs_fw_cache_store() { return 1; }\n"
            'hs_fw_pio() { local env=$1; shift; pio run -e "$env" "$@"; }\n'
            "hs_fw_build_dir() { echo .pio/build; }\n"
            "FW_REBUILD=; PREBUILT=\n"
            f'pio() {{ echo "pio $*" >> {shlex.quote(calls.as_posix())}; }}\n'
            f'build_image() {{ echo "build $1" >> {shlex.quote(calls.as_posix())}; }}\n'
            "assert_matching_toolchains() { :; }\n"
            f"_HS_TOOLS_DIR={shlex.quote((REPO / 'tools').as_posix())}\n"
            "_hs_resolve_python() { _HS_LOCK_PYTHON=envdump_filter; }\n"
            'envdump_filter() { [ "$1" = "$_HS_TOOLS_DIR/profile_envdump.py" ] && cat >/dev/null; }\n'
            "cp() { :; }\n"
            "git() { echo 0000000000000000000000000000000000000000; }\n"
            "file_sha256() { echo abc; }\n"
            "ENV=profile\nARTIFACTS_KEEP=100\n"
            f"cd {shlex.quote(root.as_posix())}\n"
            "ATTEST_DIR=attest\n"
            "for name in PHANTASM_ENVDUMP PROFILE_ENVDUMP PHANTASM_BUILD_LOG "
            "PROFILE_BUILD_LOG PHANTASM_ELF PHANTASM_MAP PROFILE_ELF PROFILE_MAP "
            "PROVENANCE_OUT; do printf -v \"$name\" 'attest/%s' \"$name\"; done\n"
            "ARTIFACT_BASE=artifacts/run\n"
            "build_and_attest\n"
        )
        result = subprocess.run(["bash", "-c", script], capture_output=True,
                                text=True, encoding="utf-8")
        if result.returncode != 0:
            raise AssertionError(result.stdout + result.stderr)
        lines = calls.read_text(encoding="utf-8").splitlines()
    steps = []
    for line in lines:
        words = line.split()
        if words[0] == "build":
            steps.append((words[1], "build"))
            continue
        target = words[words.index("-t") + 1] if "-t" in words else "build"
        steps.append((words[words.index("-e") + 1], target))
    return steps


class ToolchainAttestation(unittest.TestCase):
    def test_envdump_precedes_each_attested_build(self):
        steps = build_and_attest_calls()
        for env in ("phantasm", "profile"):
            with self.subTest(env=env):
                self.assertIn((env, "envdump"), steps)
                self.assertIn((env, "build"), steps)
                self.assertLess(steps.index((env, "envdump")),
                                steps.index((env, "build")))

    def test_matching_compiler_passes(self):
        result = attest_toolchains("GCC 15.2.1", "GCC 15.2.1")
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

    def test_compiler_mismatch_fails_before_flash(self):
        result = attest_toolchains("GCC 11.3.1", "GCC 15.2.1")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("compiler mismatch", result.stdout)


    def test_abi_and_package_failures_refuse_attestation(self):
        for values, message in [
            ({"phantasm_abi": "Tag_CPU_name: other"}, "ARM ABI mismatch"),
            ({"profile_abi": ""}, "no ARM ABI"),
            ({"phantasm_packages": "different-package"}, "PlatformIO package mismatch"),
            ({"profile_packages": ""}, "no package fingerprint"),
        ]:
            with self.subTest(values=values):
                result = attest_toolchains("GCC 15.2.1", "GCC 15.2.1", **values)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(message, result.stdout)


def multi_preset_effects():
    """Effects with more than one declared preset."""
    found = set()
    for header in EFFECTS.glob("*.h"):
        text = header.read_text(encoding="utf-8")
        matched = False
        for count in re.findall(
                r"std::array<PresetEntry<[^>]*>,\s*(\w+)>\s+PRESETS\b", text):
            matched = True
            if not count.isdecimal():
                value = re.search(r"\b" + re.escape(count) + r"\s*=\s*(\d+)\s*;", text)
                if value is None:
                    raise AssertionError(f"{header.name}: unresolved preset count {count}")
                count = value.group(1)
            if int(count) > 1:
                found.add(header.stem)
        for count in re.findall(
                r"std::array<std::string_view,\s*(\d+)>\s+PRESET_IDS\b", text):
            matched = True
            if int(count) > 1:
                found.add(header.stem)
        for entries in re.findall(
                r"PRESET_IDS\s*=\s*std::to_array<std::string_view>\s*\(\s*\{(.*?)\}\s*\)",
                text, re.DOTALL):
            matched = True
            if len(re.findall(r'"[^"\n]*"', entries)) > 1:
                found.add(header.stem)
        for body in re.findall(
                r"\bPRESETS\s*=\s*\[\]\s*\{(.*?)\}\s*\(\s*\)", text, re.DOTALL):
            matched = True
            registry = re.search(
                r"std::array<PresetEntry<.*?>,\s*std::size\((Solids|IslamicStarsDetail)::(\w+)\)\s*>",
                body, re.DOTALL)
            if registry is None:
                raise AssertionError(f"{header.name}: unresolved lambda preset count")
            declarations = ((REPO / "core/mesh/solids.h").read_text(encoding="utf-8")
                            if registry.group(1) == "Solids" else text)
            entries = re.search(
                r"\b" + re.escape(registry.group(2)) + r"\s*\[\s*\]\s*=\s*\{(.*?)\};",
                declarations, re.DOTALL)
            if entries is None:
                raise AssertionError(f"{header.name}: unresolved preset registry {registry.group(2)}")
            if len(re.findall(r'"[^"\n]*"', entries.group(1))) > 1:
                found.add(header.stem)
        if not matched and re.search(r"\b(?:PRESETS|PRESET_IDS)\b", text):
            raise AssertionError(f"{header.name}: unrecognised preset declaration")
    return found


def cyclers():
    source = PROFILE_ONE.read_text(encoding="utf-8")
    match = re.search(r'(?m)^CYCLERS="([^"]*)"$', source)
    if not match:
        raise AssertionError("missing CYCLERS list")
    return set(match.group(1).split())


class CyclerRoster(unittest.TestCase):
    """The profiling roster matches the effects that emit cycling markers."""

    def test_unrecognised_preset_declarations_fail(self):
        declarations = (
            "std::to_array<PresetEntry<Spec>> PRESETS;",
            "std::array<PresetEntry<Spec<T>>, 2> PRESETS;",
            "std::array<std::string_view, COUNT> PRESET_IDS;",
        )
        with tempfile.TemporaryDirectory() as directory:
            header = Path(directory) / "Fixture.h"
            with mock.patch.dict(multi_preset_effects.__globals__, EFFECTS=Path(directory)):
                header.write_text("std::array<PresetEntry<Spec>, 2> PRESETS;")
                self.assertEqual(multi_preset_effects(), {"Fixture"})
                header.write_text("std::array<PresetEntry<Spec>, 1> PRESETS;")
                self.assertEqual(multi_preset_effects(), set())
                for declaration in declarations:
                    with self.subTest(declaration=declaration):
                        header.write_text(declaration)
                        with self.assertRaisesRegex(
                                AssertionError, "Fixture.h: unrecognised preset declaration"):
                            multi_preset_effects()

    def test_cyclers_match_marker_emitters(self):
        presets = multi_preset_effects()
        self.assertTrue(presets, "no multi-preset effect parsed from effects/")
        self.assertIn("HyperLattice", presets)
        self.assertTrue({"Comets", "DreamBalls", "MeshFeedback", "MindSplatter",
                         "ShapeShifter", "IslamicStars"}.issubset(presets))
        # HankinSolids cycles shapes under its own marker.
        self.assertEqual(cyclers(), presets | {"HankinSolids"})


if __name__ == "__main__":
    unittest.main()
