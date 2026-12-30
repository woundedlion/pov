#!/usr/bin/env python3
"""Host tests for the profiling shell scripts: profile_one.sh, profile_standalone_legacy.sh,
profile_sweep.sh, upload_one.sh, device_lock.sh and fw_cache.sh."""

import hashlib
import os
import shlex
import shutil
import re
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from git_test_env import git_run, isolated_env
from teensy_size_trail import BUILD_OVERRIDES

REPO = Path(__file__).resolve().parents[2]
STANDALONE = REPO / "tools" / "profile_standalone_legacy.sh"


def write_firmware_entry(entry):
    entry.mkdir()
    hashes = {}
    meta = "key fixture\n"
    for ext in ("elf", "hex", "map"):
        data = ext.encode()
        (entry / f"firmware.{ext}").write_bytes(data)
        hashes[ext] = hashlib.sha256(data).hexdigest()
        meta += f"{ext}_sha256 {hashes[ext]}\n"
    (entry / "meta").write_bytes(meta.encode())
    (entry / "build.log").touch()
    return hashes


class ProfileArguments(unittest.TestCase):
    def test_elapsed_time_accepts_both_decimal_separators(self):
        source = (REPO / "tools/profile_one.sh").read_text(encoding="utf-8")
        script = ("set -euo pipefail\nunset EPOCHREALTIME\nstarted=$1; EPOCHREALTIME=$2\n"
                  + source[source.index("if [[ -n $started"):])
        for separator in (".", ","):
            with self.subTest(separator=separator):
                result = subprocess.run(["bash", "-c", script, "profile-test",
                                         f"100{separator}900000", f"101{separator}089123"],
                                        capture_output=True, text=True, env=isolated_env())
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertEqual(result.stdout.strip(), "profile_one: elapsed_us=189123")

    def test_default_log_distinguishes_segments_and_synchronized_capture(self):
        source = (REPO / "tools/profile_one.sh").read_text(encoding="utf-8")
        script = ("set -euo pipefail\n"
                  "effect=Comets; slots=1; through=; segment=$1; HS_PROFILE_LABEL=; HS_PROFILE_OUT=\n"
                  + source[source.index("suffix=full"):source.index("artifact=")]
                  + 'echo "$out"\n')
        for segment, suffix in (("0", ""), ("1", "_seg1"), ("2", "_seg2"), ("3", "_seg3"), ("", "_sync")):
            with self.subTest(segment=segment):
                result = subprocess.run(["bash", "-c", script, "profile-test", segment],
                                        capture_output=True, text=True, env=isolated_env())
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertEqual(result.stdout.strip(), f"build/prof/comets_full{suffix}.log")

    def test_dry_run_rejects_a_segment_outside_the_shipping_image(self):
        result = subprocess.run(
            ["bash", "tools/profile_one.sh", "--dry-run", "--segment", "4", "Comets"],
            cwd=REPO, env=isolated_env(), capture_output=True, text=True, timeout=20)
        self.assertEqual(result.returncode, 2, result.stderr)
        self.assertIn("usage:", result.stderr)

    def test_shipping_build_overrides_rejected_only_for_unpinned_images(self):
        env = dict(isolated_env(), HS_PROFILE_TREE=REPO.as_posix(), HS_PROFILE_PC="0", HS_PROFILE_DEEP="0")
        env.pop("HS_PROFILE_PINNED_IMAGE", None)
        for name in BUILD_OVERRIDES:
            env.pop(name, None)
        command = ["bash", "tools/profile_one.sh", "--dry-run", "Knotwork"]
        for name in BUILD_OVERRIDES:
            with self.subTest(name=name):
                result = subprocess.run(command, cwd=REPO, capture_output=True, text=True,
                                        env={**env, name: "override"}, timeout=20)
                self.assertEqual(result.returncode, 2, result.stderr)
                self.assertIn(name, result.stderr)

        result = subprocess.run(command, cwd=REPO, capture_output=True, text=True,
                                env=dict(env, HS_PROFILE_PINNED_IMAGE="image", PLATFORMIO_BUILD_FLAGS="-Os"),
                                timeout=20)
        self.assertEqual(result.returncode, 0, result.stderr)

    def test_pinned_image_validation_checks_source_and_artifact_hashes(self):
        with tempfile.TemporaryDirectory() as directory:
            entry = Path(directory) / "cache"
            hashes = write_firmware_entry(entry)
            env = dict(isolated_env(), HS_PROFILE_TREE=REPO.as_posix(),
                       HS_PROFILE_PINNED_IMAGE=entry.as_posix(), HS_PROFILE_PINNED_KEY="fixture",
                       HS_PROFILE_PINNED_SOURCE=git_run(REPO, "rev-parse", "HEAD").stdout.strip(),
                       HS_PROFILE_PC="0", HS_PROFILE_DEEP="0", HS_PROFILE_VALIDATE_ONLY="1",
                       HS_TEENSY_PORT="fixture",
                       HS_PROFILE_OUT=(entry.parent / "capture.log").as_posix())
            for ext, digest in hashes.items():
                env[f"HS_PROFILE_EXPECTED_{ext.upper()}"] = digest

            def validate(**overrides):
                return subprocess.run(["bash", "tools/profile_one.sh", "--build-only", "Knotwork"],
                                      cwd=REPO, env={**env, **overrides},
                                      capture_output=True, text=True, timeout=60)

            result = validate()
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertIn("Validated fixture", result.stdout)
            for name in ("source", *hashes):
                with self.subTest(name=name):
                    key = ("HS_PROFILE_PINNED_SOURCE" if name == "source"
                           else f"HS_PROFILE_EXPECTED_{name.upper()}")
                    result = validate(**{key: "0" * len(env[key])})
                    self.assertEqual(result.returncode, 2, result.stderr)
                    self.assertIn(f"Pinned {name} changed", result.stderr)

    def test_dry_run_rejects_invalid_artifact_retention(self):
        for keep in ("", "0", "abc", "1000000000", "18446744073709551617"):
            with self.subTest(keep=keep):
                result = subprocess.run(
                    ["bash", STANDALONE.as_posix(), "--dry-run", "HankinSolids",
                     "profile", "30", "16"],
                    cwd=REPO, capture_output=True, text=True,
                    env=dict(isolated_env(), HS_PROFILE_ARTIFACTS_KEEP=keep, HS_PROFILE_MINDSPLATTER=""),
                    timeout=20)
                self.assertEqual(result.returncode, 2)
                self.assertIn("HS_PROFILE_ARTIFACTS_KEEP", result.stderr)
                self.assertEqual(result.stdout, "")

    def test_dry_run_rejects_zero_window(self):
        for window in ("0", "000"):
            with self.subTest(window=window):
                result = subprocess.run(
                    ["bash", STANDALONE.as_posix(), "--dry-run", "HankinSolids",
                     "profile", "30", window],
                    cwd=REPO, capture_output=True, text=True, env=isolated_env(),
                    timeout=20)
                self.assertEqual(result.returncode, 1)
                self.assertIn("window must be positive", result.stderr)
                self.assertEqual(result.stdout, "")


class BuildProvenance(unittest.TestCase):
    STUBS = {
        "device_lock.sh": """\
HS_TEENSY_PORT=fixture
_hs_resolve_python() { _HS_LOCK_PYTHON=$FIXTURE_PYTHON; }
acquire_tree_lock() { :; }
hs_tree_release() { :; }
hs_device_acquire() { :; }
hs_device_release() { :; }
hs_exit_traps() { trap "$1" EXIT; }
hs_native_path() { printf '%s\\n' "$1"; }
""",
        "teensy_flash.sh": "hs_teensy_flash() { :; }\n",
        "fw_cache.sh": """\
HS_FW_CACHE_VARS=
HS_FW_CACHE_EXTERNAL_DIRS=
hs_fw_stage_cleanup() { :; }
hs_fw_stage_image() { HS_FW_IMAGE=$1; }
hs_fw_cache_build() {
  HS_FW_ENTRY=
  HS_FW_KEY=fixture
  HS_FW_IMAGE=../image
  eval "$FIXTURE_EDIT"
}
""",
        "cpp_roster.py": "print('Comets')\n",
        "profile_capture.py": "import sys\nopen(sys.argv[sys.argv.index('--out') + 1], 'w').close()\n",
    }

    def test_a_checkout_changed_during_a_build_or_cache_lookup_is_dirty(self):
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as directory:
            root = Path(directory)
            (root / "image").mkdir()
            for ext in ("elf", "hex", "map"):
                (root / "image" / f"firmware.{ext}").touch()
            commit = "echo edit >> source.txt; git commit --quiet -am edit"
            for name, edit, dirty in (
                    ("unchanged", ":", False),
                    ("edited", "echo edit >> source.txt", True),
                    ("committed", commit, True),
                    ("cached", "HS_FW_ENTRY=../image", False),
                    ("cached-new-head", f"{commit}; HS_FW_ENTRY=../image", True)):
                with self.subTest(name=name):
                    tree = root / name
                    (tree / "tools").mkdir(parents=True)
                    for stub, text in self.STUBS.items():
                        (tree / "tools" / stub).write_text(text, encoding="utf-8", newline="\n")
                    (tree / "source.txt").write_bytes(b"source\n")
                    git_run(tree, "init", "--quiet")
                    git_run(tree, "add", ".")
                    git_run(tree, "commit", "--quiet", "-m", "base")
                    revision = git_run(tree, "rev-parse", "HEAD").stdout.strip()
                    log = root / f"{name}.log"
                    env = dict(isolated_env(), HS_PROFILE_TREE=tree.as_posix(),
                               HS_PROFILE_OUT=log.as_posix(), HS_PROFILE_PC="0", HS_PROFILE_DEEP="0",
                               FIXTURE_EDIT=edit, FIXTURE_PYTHON=Path(sys.executable).as_posix())
                    for unset in ("HS_PROFILE_PINNED_IMAGE", "HS_PROFILE_VALIDATE_ONLY",
                                  "HS_HOT_LAYOUT_RECIPE"):
                        env.pop(unset, None)
                    result = subprocess.run(
                        ["bash", (REPO / "tools/profile_one.sh").as_posix(), "Comets", "1"],
                        cwd=tree, env=env, capture_output=True, text=True, timeout=60)
                    self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                    provenance = log.read_text(encoding="utf-8").splitlines()
                    self.assertIn(f"profile provenance: source_sha={revision}", provenance)
                    self.assertEqual("profile provenance: source_dirty=1" in provenance, dirty)


class ProfileSweepTests(unittest.TestCase):
    def test_group_rejects_a_shared_output_before_reading_the_roster(self):
        with tempfile.TemporaryDirectory() as directory:
            result = subprocess.run(
                ["bash", "tools/profile_sweep.sh", "g1_ship"], cwd=REPO,
                env=dict(isolated_env(), HS_PROFILE_TREE=Path(directory).as_posix(),
                         HS_PROFILE_OUT="capture.log", HS_PROFILE_ROSTER_DUMP="0"),
                capture_output=True, text=True, timeout=20)
        self.assertEqual(result.returncode, 2, result.stderr)
        self.assertIn("HS_PROFILE_OUT", result.stderr)
        self.assertIn("HS_PROFILE_LABEL", result.stderr)

    def test_group_capture_uses_the_default_slot_timeout(self):
        sweep = REPO / "tools" / "profile_sweep.sh"
        run = shell_function("run", sweep)
        script = ("set -euo pipefail\n" + run
                  + '\nP=profile_one.sh; FAILED=(); bash() { printf "%s\\n" "$@"; }; run "$@"\n')
        result = subprocess.run(["bash", "-c", script, "sweep-test", "Effect"],
                                capture_output=True, text=True, env=isolated_env())
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stdout.splitlines(), ["profile_one.sh", "Effect"])

    def test_group_stops_on_interrupt_but_records_ordinary_failures(self):
        run = shell_function("run", REPO / "tools/profile_sweep.sh")
        script = ("set -uo pipefail\n" + run
                  + 'P=profile_one.sh; FAILED=(); bash() { return "$code"; }\n'
                  'trap \'echo "${FAILED[*]}"\' EXIT\n'
                  'code=$1; run First; code=0; run Second; echo done\n')
        for code, status, output in ((130, 130, ""), (143, 143, ""), (1, 0, "done\nFirst")):
            with self.subTest(code=code):
                result = subprocess.run(
                    ["bash", "-c", script, "sweep-test", str(code)], capture_output=True, text=True,
                    env=dict(isolated_env(), HS_PROFILE_ROSTER_DUMP="0"))
                self.assertEqual(result.returncode, status, result.stderr)
                self.assertEqual(result.stdout.strip(), output)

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

    @staticmethod
    def run_sweep(header, group, **options):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            tools = root / "tools"
            tools.mkdir()
            for name in ("profile_sweep.sh", "cpp_roster.py", "find_python.sh"):
                shutil.copyfile(REPO / "tools" / name, tools / name)
            (tools / "profile_one.sh").write_text('printf "%s\\n" "$@"\n', encoding="utf-8", newline="\n")
            playlist = root / "targets/Phantasm/phantasm_playlist.def"
            playlist.parent.mkdir(parents=True)
            playlist.write_text(header, encoding="utf-8")
            return subprocess.run(["bash", "tools/profile_sweep.sh", group], cwd=root,
                                  env=dict(isolated_env(), HS_PROFILE_TREE=root.as_posix(), **options),
                                  capture_output=True, text=True)

    def test_full_sweeps_cover_one_playlist_cycle(self):
        roster = ["A", "B", "C", "D", "E"]
        header = "".join(f"show({name}, 10)\n" for name in roster)
        for first, split in (("B", "D"), ("D", "B")):
            with self.subTest(first=first, split=split):
                covered = []
                for group, start in (("full-1", first), ("full-2", split)):
                    result = self.run_sweep(header, group, HS_SWEEP_FIRST=first, HS_SWEEP_SPLIT=split)
                    self.assertEqual(result.returncode, 0, result.stderr)
                    flag, slots, effect = result.stdout.splitlines()
                    self.assertEqual((flag, effect), ("--slots", start))
                    offset = roster.index(effect)
                    covered.extend(roster[(offset + i) % len(roster)] for i in range(int(slots)))
                index = roster.index(first)
                self.assertEqual(covered, roster[index:] + roster[:index])

    def test_full_sweep_requires_distinct_starts(self):
        result = self.run_sweep("show(A, 10)\nshow(B, 10)\n", "full-1", HS_SWEEP_FIRST="A", HS_SWEEP_SPLIT="A")
        self.assertEqual(result.returncode, 2, result.stderr)
        self.assertEqual(result.stdout, "")

    def test_playlist_and_sweep_roster_divergence_fails(self):
        source = (REPO / "targets/Phantasm/phantasm_playlist.def").read_text(encoding="utf-8")
        first = re.search(r"(?m)^[ \t]*show\([ \t]*(\w+)[^\n]*\n", source)
        self.assertIsNotNone(first)
        removed = first.group(1)
        extra = source + "show(UnscheduledFixture, 10)\n"
        missing = source[:first.start()] + source[first.end():]
        commented = source + "/*\nshow(RetiredFixture, 10)\n*/\nexclude(RetiredFixture)\n"
        for header, effect in ((source, None), (commented, None), (extra, "UnscheduledFixture"), (missing, removed)):
            with self.subTest(effect=effect):
                result = self.run_sweep(header, "check")
                if effect is None:
                    self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                else:
                    self.assertNotEqual(result.returncode, 0)
                    self.assertIn(effect, result.stderr)
                    self.assertIn("tools/profile_sweep.sh", result.stderr)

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


def shell_function(name, path=STANDALONE):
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
    def test_failed_claim_preserves_the_capture_image(self):
        self.check_capture_preserved("capture", 7)

    def test_build_only_preserves_the_capture_image(self):
        self.check_capture_preserved("build-only", 0)

    def check_capture_preserved(self, mode, status):
        profile = REPO / "tools/profile_one.sh"
        source = profile.read_text(encoding="utf-8")
        script = (
            "set -euo pipefail\n"
            + shell_function("cleanup", profile)
            + "trap cleanup EXIT\n"
            "hs_device_release() { :; }; hs_fw_stage_cleanup() { :; }; hs_tree_release() { :; }\n"
            "hs_device_acquire() { return 7; }\n"
            "mode=$1; through=; source_sha=stub; index=0; slots=1; segment=0\n"
            "effect=Fx; timeout=60; HS_PROFILE_OUT=fx.log; HS_FW_IMAGE=.\n"
            + source[source.index("suffix=full"):]
        )
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / "fx.log").write_bytes(b"prior capture")
            archive = root / "fx_image"
            archive.mkdir()
            for ext in ("elf", "hex", "map"):
                (archive / f"firmware.{ext}").write_bytes(b"old")
                (root / f"firmware.{ext}").write_bytes(b"new")
            result = subprocess.run(["bash", "-c", script, "profile-test", mode], cwd=root, capture_output=True,
                                    text=True, env=isolated_env())
            self.assertEqual(result.returncode, status, result.stderr)
            self.assertEqual((root / "fx.log").read_bytes(), b"prior capture")
            for ext in ("elf", "hex", "map"):
                self.assertEqual((archive / f"firmware.{ext}").read_bytes(), b"old")
            self.assertEqual(list(root.glob("fx_image*")), [archive])
            if mode == "build-only":
                self.assertIn("fx_build_image", result.stdout)
                for ext in ("elf", "hex", "map"):
                    self.assertEqual((root / "fx_build_image" / f"firmware.{ext}").read_bytes(), b"new")

    def test_profile_releases_build_checkout_between_flash_and_capture(self):
        source = (REPO / "tools/profile_one.sh").read_text(encoding="utf-8")
        flow = source[source.index('hs_device_acquire "$effect"'):].split("\n{", 1)[0]
        script = (
            "set -euo pipefail\n"
            "effect=Fx; timeout=60; HS_FW_IMAGE=unused; HS_TEENSY_PORT=stub; out=unused; args=()\n"
            "hs_device_acquire() { echo claim; }\n"
            "hs_teensy_flash() { echo flash; }\n"
            "hs_tree_release() { echo release; }\n"
            "_HS_LOCK_PYTHON=capture; capture() { echo capture; }\n"
            + flow
        )
        result = subprocess.run(["bash", "-c", script], capture_output=True, text=True, env=isolated_env())
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stdout.splitlines(), ["claim", "flash", "release", "capture"])

    def test_profile_releases_build_checkout_before_claim_only_for_a_staged_image(self):
        source = (REPO / "tools/profile_one.sh").read_text(encoding="utf-8")
        build = source[source.index('acquire_tree_lock "$((timeout'):].split("\nsuffix=full", 1)[0]
        flash = source[source.index('hs_device_acquire "$effect"'):].split("\nhs_tree_release", 1)[0]
        for entry, expected in (("cache", ["lock", "stage", "release", "claim", "flash"]),
                                ("", ["lock", "claim", "flash"])):
            with self.subTest(entry=entry):
                script = (
                    "set -euo pipefail\n"
                    "effect=Fx; timeout=60; HS_FW_IMAGE=unused; HS_FW_KEY=unused\n"
                    "git() { :; }\n"
                    "acquire_tree_lock() { echo lock; }\n"
                    f"hs_fw_cache_build() {{ HS_FW_ENTRY={entry}; }}\n"
                    "hs_fw_stage_image() { echo stage; }\n"
                    "hs_tree_release() { echo release; }\n"
                    "hs_device_acquire() { echo claim; }\n"
                    "hs_teensy_flash() { echo flash; }\n"
                    f"if false; then :; else\n{build}\n{flash}\n"
                )
                result = subprocess.run(["bash", "-c", script], capture_output=True, text=True,
                                        env=isolated_env())
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertEqual(result.stdout.splitlines(), expected)

    def test_tree_release_retries_until_the_guard_succeeds(self):
        script = (
            "set -euo pipefail\n"
            '. "$1"\n'
            'TREE_TOKEN=claim\n'
            '_hs_break_lock() { echo "$2"; return "$status"; }\n'
            'status=1; hs_tree_release\n'
            'status=0; hs_tree_release; hs_tree_release\n'
        )
        result = subprocess.run(['bash', '-c', script, 'tree-lock-test',
                                 (REPO / 'tools/device_lock.sh').as_posix()],
                                capture_output=True, text=True, env=isolated_env())
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stdout.splitlines(), ["claim", "claim"])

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
            ["bash", "-c", script, str(Path(script_dir) / STANDALONE.name)],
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
    """Evaluate profile_standalone_legacy.sh's artifact-path block for one HS_PROFILE_OUT."""
    source = STANDALONE.read_text(encoding="utf-8")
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
    """Evaluate profile_standalone_legacy.sh's HS_PROFILE_PC block for one capture length."""
    source = STANDALONE.read_text(encoding="utf-8")
    block = re.search(r"(?ms)^PC_DUMP_MARGIN_S=.*?^fi\n", source)
    if not block:
        raise AssertionError("missing HS_PROFILE_PC block")
    env = {"PATH": os.environ["PATH"]}
    if pc is not None:
        env["HS_PROFILE_PC"] = pc
    return subprocess.run(
        ["bash", "-c", "set -euo pipefail\nSECONDS_ARG=$1\n" + block.group(0)
         + 'printf "%s|%s" "$PC_FLAGS" "$PC_SUFFIX"',
         "pc-test", str(seconds)],
        capture_output=True, text=True, encoding="utf-8", env=env)


class PcSamplerFlags(unittest.TestCase):
    def test_enabled_sampler_build_sets_the_dump_timer(self):
        result = pc_flags(40, "1")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stdout, "-D HS_PROFILE_PC -D HS_PROFILE_PC_MS=32000"
                         "|_pc")

    def test_unset_or_zero_leaves_the_image_alone(self):
        for pc in (None, "0"):
            with self.subTest(pc=pc):
                result = pc_flags(40, pc)
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertEqual(result.stdout, "|")

    def test_sampler_rejects_a_duration_shorter_than_the_dump_margin(self):
        result = pc_flags(10, "1")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("HS_PROFILE_PC needs more than 10 seconds", result.stderr)


class ArtifactPaths(unittest.TestCase):
    """HS_PROFILE_OUT selects paths for the complete capture artifact set."""

    def test_default_paths_use_the_effect_and_configuration(self):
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


class ArtifactRetention(unittest.TestCase):
    def test_default_override_and_invalid_limits(self):
        for keep, expected in ((None, 100), ("002", 2), ("0", None)):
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
                    ["bash", "-c", 'set -euo pipefail\n. "$1"\n' + shell_function("prune_artifacts")
                     + '\nARTIFACTS_KEEP=$(hs_fw_keep HS_PROFILE_ARTIFACTS_KEEP 100) || exit 2\n'
                     + 'prune_artifacts "$2"\n',
                     "retention-test", (REPO / "tools/fw_cache.sh").as_posix(), current.as_posix()],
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
    def run_flow(self, *, fail_build=False):
        source = (REPO / "tools" / "upload_one.sh").read_text(encoding="utf-8")
        flow = source[source.index("acquire_tree_lock ||"):]
        script = (
            "set -euo pipefail\n"
            "ENV=profile; HS_FW_IMAGE=unused; HS_FW_ENTRY=\n"
            "hs_fw_cache_build() { echo event:build; "
            + ("return 7;" if fail_build else ":;") + " }\n"
            "acquire_tree_lock() { :; }\n"
            "hs_device_acquire() { echo event:claim; }\n"
            "hs_teensy_flash() { echo event:upload; }\n"
            + flow
        )
        return subprocess.run(["bash", "-c", script], capture_output=True,
                              text=True, env=isolated_env())

    def test_upload_survives_eviction_during_claim(self):
        source = (REPO / "tools/upload_one.sh").read_text(encoding="utf-8")
        flow = source[source.index("acquire_tree_lock ||"):]
        with tempfile.TemporaryDirectory() as directory:
            entry = Path(directory) / "cache"
            write_firmware_entry(entry)
            script = (
                'set -euo pipefail\n. "$1"\nENV=profile\n'
                'acquire_tree_lock() { :; }\n'
                'hs_fw_cache_build() { HS_FW_ENTRY=cache; HS_FW_IMAGE=cache; HS_FW_KEY=fixture; }\n'
                'hs_tree_release() { echo release; }\n'
                'hs_device_acquire() { echo claim; mv cache evicted; }\n'
                'hs_teensy_flash() { cat "$1/firmware.hex"; }\n'
                + flow
            )
            result = subprocess.run(
                ["bash", "-c", script, "upload-test", (REPO / "tools/fw_cache.sh").as_posix()],
                cwd=directory, capture_output=True, text=True, env=isolated_env())
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(result.stdout.splitlines(), ["release", "claim", "hex"])

    def test_build_precedes_claim_and_upload(self):
        result = self.run_flow()
        self.assertEqual(result.returncode, 0, result.stderr)
        events = [line for line in result.stdout.splitlines() if line.startswith("event:")]
        self.assertEqual(events, ["event:build", "event:claim", "event:upload"])

    def test_failed_build_never_claims_a_board(self):
        result = self.run_flow(fail_build=True)
        self.assertEqual(result.returncode, 7, result.stderr)
        self.assertEqual(result.stdout, "event:build\n")


class ProfileBuild(unittest.TestCase):
    def test_platformio_failure_fails_the_build(self):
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


def build_and_attest_calls(edit=":", untracked=False):
    """Return build steps, initial revision and provenance from a stubbed build."""
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        calls = root / "calls"
        tree = root / "tree"
        tree.mkdir()
        git_run(tree, "init", "--quiet")
        git_run(tree, "config", "status.showUntrackedFiles", "no")
        (tree / "source.txt").write_bytes(b"source\n")
        git_run(tree, "add", "source.txt")
        git_run(tree, "commit", "--quiet", "-m", "base")
        revision = git_run(tree, "rev-parse", "HEAD").stdout.strip()
        if untracked:
            (tree / "input.txt").touch()
        script = (
            "set -e\n"
            f"{shell_function('prune_artifacts')}\n"
            f"{shell_function('build_and_attest')}\n"
            f"{shell_function('obtain_image')}\n"
            f"{shell_function('envdump')}\n"
            "hs_fw_cache_lookup() { return 1; }; hs_fw_cache_store() { return 1; }\n"
            'hs_fw_pio() { local env=$1; shift; pio run -e "$env" "$@"; }\n'
            "hs_fw_build_dir() { echo .pio/build; }\n"
            "PREBUILT=\n"
            f"{shell_function('build_image')}\n"
            f'pio() {{ echo "pio $*" >> {shlex.quote(calls.as_posix())}; '
            f'if [[ $* == "run -e phantasm" ]]; then {edit}; fi; }}\n'
            "resolve_readelf() { ARM_READELF=readelf; }\n"
            "assert_matching_toolchains() { :; }\n"
            f"_HS_TOOLS_DIR={shlex.quote((REPO / 'tools').as_posix())}\n"
            "_hs_resolve_python() { _HS_LOCK_PYTHON=envdump_filter; }\n"
            'envdump_filter() { [ "$1" = "$_HS_TOOLS_DIR/profile_envdump.py" ] && cat >/dev/null; }\n'
            "cp() { :; }\n"
            "file_sha256() { echo abc; }\n"
            "ENV=profile\nARTIFACTS_KEEP=100\n"
            "ATTEST_DIR=../attest\n"
            "for name in PHANTASM_ENVDUMP PROFILE_ENVDUMP PHANTASM_BUILD_LOG "
            "PROFILE_BUILD_LOG PHANTASM_ELF PHANTASM_MAP PROFILE_ELF PROFILE_MAP "
            "PROVENANCE_OUT; do printf -v \"$name\" '../attest/%s' \"$name\"; done\n"
            "ARTIFACT_BASE=../artifacts/run\n"
            "build_and_attest\n"
        )
        result = subprocess.run(["bash", "-c", script], cwd=tree, env=isolated_env(),
                                capture_output=True, text=True, encoding="utf-8", timeout=30)
        if result.returncode != 0:
            raise AssertionError(result.stdout + result.stderr)
        lines = calls.read_text(encoding="utf-8").splitlines()
        provenance = (root / "attest/PROVENANCE_OUT").read_text(encoding="utf-8").splitlines()
    steps = []
    for line in lines:
        words = line.split()
        target = words[words.index("-t") + 1] if "-t" in words else "build"
        steps.append((words[words.index("-e") + 1], target))
    return steps, revision, provenance


class ToolchainAttestation(unittest.TestCase):
    def test_envdump_precedes_each_attested_build(self):
        steps, _, provenance = build_and_attest_calls()
        self.assertNotIn("profile provenance: source_dirty=1", provenance)
        for env in ("phantasm", "profile"):
            with self.subTest(env=env):
                self.assertIn((env, "envdump"), steps)
                self.assertIn((env, "build"), steps)
                self.assertLess(steps.index((env, "envdump")),
                                steps.index((env, "build")))

    def test_standalone_preserves_dirty_build_provenance(self):
        for edit, untracked in (
                ('echo edit >> source.txt && git -C "$PWD" commit --quiet -am edit', False),
                ("touch input.txt", False),
                ("rm input.txt", True)):
            with self.subTest(edit=edit):
                _, revision, provenance = build_and_attest_calls(edit, untracked)
                self.assertIn(f"profile provenance: source_sha={revision}", provenance)
                self.assertIn("profile provenance: source_dirty=1", provenance)

    def test_matching_compiler_passes(self):
        result = attest_toolchains("GCC 15.2.1", "GCC 15.2.1")
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

    def test_compiler_mismatch_refuses_attestation(self):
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


if __name__ == "__main__":
    unittest.main()
