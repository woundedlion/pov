#!/usr/bin/env python3
"""Host tests for the per-commit size trail (tools/teensy_size_trail.py).

Run:  python -m unittest discover -s tools/teensy_gate_tests
"""

import contextlib
import io
import json
import os
import re
import struct
import subprocess
import sys
import tempfile
import types
import unittest
from pathlib import Path
from unittest import mock

TOOLS = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(TOOLS))

from git_test_env import isolated_env  # noqa: E402

import elf32  # noqa: E402
import teensy_size_trail as tst   # noqa: E402


class ImportBoundaryTests(unittest.TestCase):
    def test_environment_discovery_is_deferred_until_requested(self):
        code = (f"import sys;sys.path.insert(0,{str(TOOLS)!r});"
                "import teensy_warnings;calls=[];"
                "teensy_warnings.declared_environments=lambda path:"
                "(calls.append(path) or ('probe',));"
                "import teensy_size_trail as trail;assert calls==[];"
                "assert trail.default_environments()==('probe',);assert len(calls)==1")
        with tempfile.TemporaryDirectory() as directory:
            result = subprocess.run([sys.executable, "-c", code], cwd=directory,
                                    capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)


def fixture_env(env=None):
    """Isolate a fixture git call, keeping the caller's private index."""
    fixed = isolated_env()
    if env and "GIT_INDEX_FILE" in env:
        fixed["GIT_INDEX_FILE"] = env["GIT_INDEX_FILE"]
    return fixed


def git_fixture(root):
    real_git = tst._git

    def in_repo(args, cwd=None, **kwargs):
        return real_git(args, cwd or root,
                        **{**kwargs, "env": fixture_env(kwargs.get("env"))})

    return mock.patch.object(tst, "_git", side_effect=in_repo)


def init_and_commit(root, *paths, message="initial"):
    env = fixture_env()
    tst._git(["init", "--quiet"], root, env=env)
    if paths:
        tst._git(["add", "--", *paths], root, env=env)
    tst._git(["commit", *([] if paths else ["--allow-empty"]), "-m", message],
             root, env=env)


class GitFixtureForwarding(unittest.TestCase):
    def test_context_forwards_keywords_and_preserves_private_index(self):
        root = Path("fixture")
        explicit = root / "other"
        with mock.patch.object(tst, "_git", return_value="result") as original:
            with git_fixture(root):
                self.assertEqual(tst._git(["status"], future_option=17,
                                          env={"GIT_INDEX_FILE": "private",
                                               "GIT_DIR": "foreign"}), "result")
                self.assertEqual(tst._git(["version"], explicit), "result")
        first, second = original.call_args_list
        self.assertEqual(first.args, (["status"], root))
        self.assertEqual(first.kwargs.get("future_option"), 17)
        self.assertEqual(first.kwargs["env"]["GIT_INDEX_FILE"], "private")
        self.assertNotIn("GIT_DIR", first.kwargs["env"])
        self.assertEqual(second.args, (["version"], explicit))


_EHDR_SIZE = 52
_SHDR_SIZE = 40


def make_elf(sections, *, ei_class=elf32._ELFCLASS32, ei_data=elf32._ELFDATA2LSB,
             magic=elf32._ELF_MAGIC, shstrndx=None, shnum=None, shoff=None,
             shentsize=_SHDR_SIZE, strtab_offset=None, name_offset=None,
             terminate_names=True):
    """Assemble a minimal ELF32 image carrying `sections` = {name: sh_size}.

    A sequence of (name, sh_size) pairs also works, for an image that carries a
    section name more than once.
    """
    items = list(sections.items() if isinstance(sections, dict) else sections)
    names = [name for name, _ in items] + [".shstrtab"]
    strtab = bytearray(b"\0")
    offsets = {}
    for name in names:
        offsets[name] = len(strtab)
        strtab += name.encode() + b"\0"
    if not terminate_names:
        strtab.pop()

    str_off = _EHDR_SIZE
    table_offset = str_off + len(strtab)
    table_offset += -table_offset % 4

    headers = [b"\0" * _SHDR_SIZE]                       # SHN_UNDEF
    for name, size in items:
        headers.append(struct.pack(elf32._SHDR32, offsets[name] if name_offset is None else name_offset,
                                   1, 0x3, 0, 0,
                                   size, 0, 0, 4, 0))
    headers.append(struct.pack(elf32._SHDR32, offsets[".shstrtab"], 3, 0, 0,
                               str_off if strtab_offset is None else strtab_offset,
                               len(strtab), 0, 0, 1, 0))

    out = bytearray(magic + bytes([ei_class, ei_data, 1, 0]) + b"\0" * 8)
    out += struct.pack(elf32._EHDR32, 2, 40, 1, 0, 0,
                       table_offset if shoff is None else shoff, 0, _EHDR_SIZE, 0, 0,
                       shentsize,
                       len(headers) if shnum is None else shnum,
                       len(headers) - 1 if shstrndx is None else shstrndx)
    assert len(out) == _EHDR_SIZE
    out += strtab
    out += b"\0" * (-len(out) % 4)
    for header in headers:
        out += header
    return bytes(out)


#: Section sizes shaped like a real phantasm link.
FIRMWARE = {
    ".text.headers": 5120,
    ".text.code": 141404,
    ".text.progmem": 1205872,
    ".text.itcm": 195696,
    ".data": 3776,
    ".bss": 309984,
    ".bss.dma": 520064,
    ".comment": 69,
}


class ElfParser(unittest.TestCase):
    def test_reads_every_section_size(self):
        sizes = tst.parse_elf_section_sizes(make_elf(FIRMWARE))
        for name, expected in FIRMWARE.items():
            self.assertEqual(sizes.get(name), expected, name)

    def test_projects_sections_onto_tracked_regions(self):
        regions = tst.regions_from_sections(
            tst.parse_elf_section_sizes(make_elf(FIRMWARE)))
        self.assertEqual(regions["itcm"], 195696)
        self.assertEqual(regions["code"], 141404)
        self.assertEqual(regions["progmem"], 1205872)
        self.assertEqual(regions["data"], 3776)
        self.assertEqual(regions["bss"], 309984)
        self.assertEqual(regions["dma"], 520064)
        # ram1 is derived: ITCM code + DTCM variables, no FlexRAM padding.
        self.assertEqual(regions["ram1"], 195696 + 3776 + 309984)
        self.assertEqual(set(regions), set(tst.REGIONS))

    def test_missing_itcm_is_not_an_improvement(self):
        with self.assertRaisesRegex(tst.ElfFormatError, "text.itcm"):
            tst.regions_from_sections({".text.renamed": 195696})

    def test_absent_section_reads_zero(self):
        regions = tst.regions_from_sections(
            tst.parse_elf_section_sizes(make_elf({".text.itcm": 8})))
        self.assertEqual(regions["itcm"], 8)
        self.assertEqual(regions["dma"], 0)
        self.assertEqual(regions["ram1"], 8)

    def test_repeated_section_name_sums_its_parts(self):
        regions = tst.regions_from_sections(tst.parse_elf_section_sizes(
            make_elf([(".text.itcm", 8), (".text.itcm", 4)])))
        self.assertEqual(regions["itcm"], 12)

    def test_rejects_non_elf(self):
        self.assertEqual(tst.parse_elf_section_sizes(make_elf({".text.itcm": 8}))[".text.itcm"], 8)
        with self.assertRaisesRegex(tst.ElfFormatError, "bad ELF magic"):
            tst.parse_elf_section_sizes(make_elf(FIRMWARE, magic=b"MZ\x90\x00"))

    def test_rejects_malformed_section_tables_and_names(self):
        self.assertEqual(tst.parse_elf_section_sizes(make_elf({".text.itcm": 8}))[".text.itcm"], 8)
        for options, diagnostic in (
                ({"shoff": 0}, "no section header table"),
                ({"shentsize": _SHDR_SIZE - 1}, "section header entry size 39 too small"),
                ({"strtab_offset": 1_000_000}, "section-name string table runs past end of file"),
                ({"name_offset": 1_000_000}, "section name offset 1000000 outside the string table"),
                ({"terminate_names": False}, "unterminated section name")):
            with self.subTest(options=options), self.assertRaisesRegex(tst.ElfFormatError, diagnostic):
                tst.parse_elf_section_sizes(make_elf(FIRMWARE, **options))

    def test_rejects_elf64(self):
        with self.assertRaises(tst.ElfFormatError):
            tst.parse_elf_section_sizes(make_elf(FIRMWARE, ei_class=2))

    def test_rejects_big_endian(self):
        with self.assertRaises(tst.ElfFormatError):
            tst.parse_elf_section_sizes(make_elf(FIRMWARE, ei_data=2))

    def test_rejects_truncated_image(self):
        blob = make_elf(FIRMWARE)
        with self.assertRaises(tst.ElfFormatError):
            tst.parse_elf_section_sizes(blob[:_EHDR_SIZE + 8])
        with self.assertRaises(tst.ElfFormatError):
            tst.parse_elf_section_sizes(blob[:16])

    def test_rejects_out_of_range_string_table_index(self):
        with self.assertRaises(tst.ElfFormatError):
            tst.parse_elf_section_sizes(make_elf(FIRMWARE, shstrndx=99))

    def test_rejects_missing_section_table(self):
        with self.assertRaises(tst.ElfFormatError):
            tst.parse_elf_section_sizes(make_elf(FIRMWARE, shnum=0))


class Collect(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.addCleanup(self.tmp.cleanup)
        self.warnings = []

    def _env(self, name, blob):
        (self.root / name).mkdir(parents=True)
        (self.root / name / tst.ELF_NAME).write_bytes(blob)

    def test_skips_environments_that_did_not_build(self):
        self._env("phantasm", make_elf(FIRMWARE))
        found = tst.collect(self.root, ("phantasm", "holosphere"),
                            warn=self.warnings.append)
        self.assertEqual(set(found), {"phantasm"})
        self.assertEqual(len(self.warnings), 1)
        self.assertIn("holosphere", self.warnings[0])

    def test_corrupt_elf_is_skipped_not_fatal(self):
        self._env("phantasm", make_elf(FIRMWARE))
        self._env("holosphere", b"not an elf at all")
        found = tst.collect(self.root, ("phantasm", "holosphere"),
                            warn=self.warnings.append)
        self.assertEqual(set(found), {"phantasm"})
        self.assertIn("cannot read", self.warnings[0])

    def test_no_elf_at_all_yields_nothing(self):
        self.assertEqual(tst.collect(self.root, ("phantasm",),
                                     warn=self.warnings.append), {})

    def test_skips_stale_elf_but_keeps_fresh_environment(self):
        self._env("phantasm", make_elf(FIRMWARE))
        self._env("holosphere", make_elf(FIRMWARE))
        old = 1_000_000_000
        fresh = 3_000_000_000
        os.utime(self.root / "holosphere" / tst.ELF_NAME, ns=(old, old))
        os.utime(self.root / "phantasm" / tst.ELF_NAME, ns=(fresh, fresh))
        found = tst.collect(self.root, ("phantasm", "holosphere"),
                            warn=self.warnings.append, newest_input=2_000_000_000)
        self.assertEqual(set(found), {"phantasm"})
        self.assertIn("stale", self.warnings[0])


SHA = "d" * 40


class BackfillSafety(unittest.TestCase):
    def test_default_trail_belongs_to_the_selected_worktree(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            worktree = root / "firmware"
            worktree.mkdir()
            (worktree / "platformio.ini").write_text("[env:holosphere]\n", encoding="utf-8")
            init_and_commit(worktree, "platformio.ini")
            args = types.SimpleNamespace(worktree=worktree, trail=None, env=["holosphere"],
                                         build_dir=root / "build", rev_range="HEAD")
            elf = args.build_dir / "holosphere" / tst.ELF_NAME
            elf.parent.mkdir(parents=True)
            elf.write_bytes(make_elf(FIRMWARE))
            original = subprocess.run

            def fake_pio(cmd, **kwargs):
                if cmd[0] == "pio":
                    return subprocess.CompletedProcess(cmd, 0)
                return original(cmd, **kwargs)

            with (contextlib.chdir(root), mock.patch.dict(os.environ, isolated_env(), clear=True),
                  mock.patch.object(tst.subprocess, "run", side_effect=fake_pio)):
                self.assertEqual(tst.cmd_backfill(args), 0)
                rows = tst.read_trail(worktree / ".git" / tst.TRAIL_NAME)
                self.assertEqual([row.sha for row in rows], [tst.head_stamp(worktree)[0]])

    def test_tracked_changes_are_preserved_and_clean_checkout_is_restored(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)

            with git_fixture(root):
                tracked = root / "platformio.ini"
                tracked.write_text("[env:holosphere]\n", encoding="utf-8")
                init_and_commit(root, "platformio.ini")
                restore = tst.head_position(root)
                args = types.SimpleNamespace(worktree=root, trail=root / "trail.tsv",
                                             env=["holosphere"], build_dir=root / "build",
                                             rev_range="HEAD")
                for staged in (False, True):
                    with self.subTest(staged=staged):
                        tracked.write_text("changed", encoding="utf-8")
                        if staged:
                            tst._git(["add", "--", "platformio.ini"])
                        index = (root / ".git/index").read_bytes()
                        with mock.patch.object(tst.subprocess, "run", wraps=subprocess.run) as run:
                            with contextlib.redirect_stderr(io.StringIO()) as errors:
                                self.assertEqual(tst.cmd_backfill(args), 2)
                        self.assertIn("tracked changes", errors.getvalue())
                        self.assertEqual(tracked.read_text(encoding="utf-8"), "changed")
                        self.assertEqual(tst.head_position(root), restore)
                        self.assertEqual((root / ".git/index").read_bytes(), index)
                        self.assertFalse(any(call.args[0][0] == "pio" for call in run.call_args_list))
                        tst._git(["restore", "--staged", "--worktree", "platformio.ini"])
                (root / "scratch.txt").write_text("scratch", encoding="utf-8")
                original = subprocess.run
                with mock.patch.object(tst.subprocess, "run", wraps=original) as run:

                    def no_pio(cmd, **kwargs):
                        if cmd[0] == "pio":
                            return subprocess.CompletedProcess(cmd, 1)
                        return original(cmd, **kwargs)

                    run.side_effect = no_pio
                    self.assertEqual(tst.cmd_backfill(args), 0)
                self.assertEqual(tst.head_position(root), restore)
                self.assertEqual((root / "scratch.txt").read_text(encoding="utf-8"), "scratch")

    def test_untracked_or_ignored_file_at_a_historically_tracked_path_survives(self):
        for ignored in (False, True):
            with self.subTest(ignored=ignored), tempfile.TemporaryDirectory() as directory:
                root = Path(directory)

                with git_fixture(root):
                    tst._git(["init", "--quiet"])
                    (root / "platformio.ini").write_text("[env:holosphere]\n", encoding="utf-8")
                    (root / "old.txt").write_text("old", encoding="utf-8")
                    tst._git(["add", "--", "platformio.ini", "old.txt"])
                    tst._git(["commit", "-m", "tracks old.txt"])
                    tst._git(["rm", "--quiet", "--", "old.txt"])
                    if ignored:
                        (root / ".gitignore").write_text("old.txt\n", encoding="utf-8")
                        tst._git(["add", "--", ".gitignore"])
                    tst._git(["commit", "-m", "drops old.txt"])
                    user = root / "old.txt"
                    user.write_text("UNTRACKED USER WORK", encoding="utf-8")
                    restore = tst.head_position(root)
                    args = types.SimpleNamespace(worktree=root, trail=root / "trail.tsv",
                                                 env=["holosphere"], build_dir=root / "build",
                                                 rev_range="HEAD")
                    with mock.patch.object(tst.subprocess, "run", wraps=subprocess.run) as run:
                        with contextlib.redirect_stderr(io.StringIO()) as errors:
                            self.assertEqual(tst.cmd_backfill(args), 1)
                    self.assertIn("checkout refused", errors.getvalue())
                    self.assertEqual(user.read_text(encoding="utf-8"), "UNTRACKED USER WORK")
                    self.assertEqual(tst.head_position(root), restore)
                    self.assertFalse(any(call.args[0][0] == "pio" for call in run.call_args_list))

    def test_historical_build_output_survives_branch_restoration(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            with git_fixture(root):
                tst._git(["init", "--quiet"])
                (root / "platformio.ini").write_text("[env:holosphere]\n")
                (root / ".gitignore").write_text("generated.txt\n")
                tst._git(["add", "--", ".gitignore", "platformio.ini"])
                tst._git(["commit", "-m", "ignore generated output"])
                artifact = root / "generated.txt"
                artifact.write_text("tracked")
                tst._git(["add", "-f", "--", "generated.txt"])
                tst._git(["commit", "-m", "track generated output"])
                args = types.SimpleNamespace(worktree=root, trail=root / "trail.tsv",
                                             env=["holosphere"], build_dir=root / "build",
                                             rev_range="HEAD~1")
                run = subprocess.run

                def build(cmd, **kwargs):
                    if cmd[0] == "pio":
                        artifact.write_text("historical output")
                        return subprocess.CompletedProcess(cmd, 1)
                    return run(cmd, **kwargs)

                with mock.patch.object(tst.subprocess, "run", side_effect=build):
                    with contextlib.redirect_stderr(io.StringIO()) as errors:
                        self.assertEqual(tst.cmd_backfill(args), 1)
                self.assertIn("restore failed", errors.getvalue())
                self.assertEqual(artifact.read_text(), "historical output")
                self.assertEqual(tst.head_position(root)[0], "--detach")

    def test_tracked_changes_left_by_a_build_stop_the_backfill(self):
        for rev_range in ("HEAD", "HEAD~1..HEAD"):
            with self.subTest(rev_range=rev_range), tempfile.TemporaryDirectory() as directory:
                root = Path(directory)

                with git_fixture(root):
                    tst._git(["init", "--quiet"])
                    tracked = root / "platformio.ini"
                    for body in ("[env:holosphere]\n", "[env:holosphere]\n;two\n"):
                        tracked.write_text(body, encoding="utf-8")
                        tst._git(["add", "--", "platformio.ini"])
                        tst._git(["commit", "-m", "commit"])
                    first = tst._git(["rev-parse", "HEAD~1"])
                    restore = tst.head_position(root)
                    args = types.SimpleNamespace(worktree=root, trail=root / "trail.tsv",
                                                 env=["holosphere"], build_dir=root / "build",
                                                 rev_range=rev_range)
                    original = subprocess.run
                    builds = []

                    def dirtying_pio(cmd, **kwargs):
                        if cmd[0] == "pio":
                            builds.append(cmd)
                            tracked.write_text("built", encoding="utf-8")
                            elf = args.build_dir / "holosphere" / "firmware.elf"
                            elf.parent.mkdir(parents=True)
                            elf.write_bytes(make_elf({".text.itcm": 123}))
                            return subprocess.CompletedProcess(cmd, 0)
                        return original(cmd, **kwargs)

                    with mock.patch.object(tst.subprocess, "run", side_effect=dirtying_pio):
                        with contextlib.redirect_stderr(io.StringIO()) as errors:
                            self.assertEqual(tst.cmd_backfill(args), 1)
                    self.assertEqual(len(builds), 1)
                    self.assertIn("tracked changes", errors.getvalue())
                    self.assertEqual(tracked.read_text(encoding="utf-8"), "built")
                    self.assertFalse(args.trail.exists())
                    if rev_range == "HEAD":
                        self.assertEqual(tst.head_stamp(root)[0], first)
                        self.assertNotEqual(tst.head_position(root), restore)
                    else:
                        self.assertEqual(tst.head_position(root), restore)


class Backfill(unittest.TestCase):
    """Successful builds may reuse ELFs; failed builds require a fresh ELF."""

    def _backfill(self, *, relink, status=0, rerun=False, use_default_dir=False,
                  check_env=None):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            worktree = root / "wt"
            worktree.mkdir()
            (worktree / "platformio.ini").write_text("[env:holosphere]\n")
            build_dir = worktree / ".pio" / "build" if use_default_dir else root / "build"
            elf = build_dir / "holosphere" / tst.ELF_NAME
            elf.parent.mkdir(parents=True)
            elf.write_bytes(make_elf(FIRMWARE))
            stale = os.stat(elf).st_mtime_ns - 10**9
            os.utime(elf, ns=(stale, stale))
            trail = root / "trail.tsv"

            def fake_pio(cmd, **kwargs):
                if check_env:
                    check_env(kwargs["env"])
                if relink:
                    # A link rewrites the ELF byte-identically when every object
                    # came from the cache; only its mtime moves.
                    output = Path(kwargs["env"]["PLATFORMIO_BUILD_DIR"]) / "holosphere" / tst.ELF_NAME
                    self.assertEqual(output, elf)
                    output.write_bytes(make_elf(FIRMWARE))
                return subprocess.CompletedProcess(cmd, status)

            args = types.SimpleNamespace(
                worktree=str(worktree), trail=str(trail), env=["holosphere"],
                build_dir=None if use_default_dir else str(build_dir), rev_range="a..b")
            with mock.patch.object(tst, "_git",
                                   side_effect=lambda cmd, cwd=None: "" if cmd[0] == "status" else SHA) as git, \
                 mock.patch.object(
                     tst, "head_stamp",
                     return_value=(SHA, "2026-08-03T00:00:00-07:00", "s")), \
                 mock.patch.object(tst.subprocess, "run", side_effect=fake_pio) as pio:
                rc = tst.cmd_backfill(args)
                if rerun:
                    self.assertEqual(rc, 0)
                    previous = trail.read_bytes()
                    pio.reset_mock()
                    git.reset_mock()
                    rc = tst.cmd_backfill(args)
                    pio.assert_not_called()
                    self.assertFalse(any(call.args[0][:2] == ["checkout", "--detach"]
                                         for call in git.call_args_list))
                    self.assertEqual(trail.read_bytes(), previous)
            return rc, tst.read_trail(trail)

    def test_unrelinked_env_is_not_recorded_with_the_previous_elf(self):
        rc, rows = self._backfill(relink=False, status=1)
        self.assertEqual(rc, 0)
        self.assertEqual(rows, [])

    def test_successful_up_to_date_build_is_recorded(self):
        rc, rows = self._backfill(relink=False)
        self.assertEqual(rc, 0)
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0].sha, SHA)

    def test_preseeded_backfill_rerun_skips_the_recorded_environment(self):
        with contextlib.redirect_stdout(io.StringIO()):
            rc, rows = self._backfill(relink=False, rerun=True)
        self.assertEqual(rc, 0)
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0].sha, SHA)

    def test_default_dir_overrides_the_inherited_platformio_build_dir(self):
        with mock.patch.dict(os.environ, PLATFORMIO_BUILD_DIR="foreign-build"):
            rc, rows = self._backfill(relink=True, use_default_dir=True)
        self.assertEqual(rc, 0)
        self.assertEqual([row.sha for row in rows], [SHA])

    def test_backfill_clears_inherited_build_overrides(self):
        overrides = {key: "override" for key in tst.BUILD_OVERRIDES}

        def check_env(env):
            self.assertTrue(overrides.keys().isdisjoint(env))
            self.assertEqual(env["HS_RETAINED_FIXTURE_VAR"], "preserved")

        with mock.patch.dict(os.environ, overrides, HS_RETAINED_FIXTURE_VAR="preserved"):
            rc, rows = self._backfill(relink=True, check_env=check_env)
        self.assertEqual(rc, 0)
        self.assertEqual([row.sha for row in rows], [SHA])

    def test_identical_relink_is_still_recorded(self):
        rc, rows = self._backfill(relink=True, status=1)
        self.assertEqual(rc, 0)
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0].sha, SHA)
        self.assertEqual(rows[0].sizes,
                         tst.regions_from_sections(FIRMWARE))


#: Absolute on both POSIX and Windows: a drive-less path would be resolved
#: against the test runner's cwd drive and stop matching.
_FAKE_COMMON = Path(Path(__file__).resolve().anchor) / "repo" / ".git"
_FAKE_GITDIR = _FAKE_COMMON / "worktrees" / "wt"


class PendingCapture(unittest.TestCase):
    """A pending record is the product of a full firmware build, so `commit`
    discards it only when it is unusable."""

    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.dir = Path(temporary.name)
        self.pending = self.dir / "pending.json"
        self.trail = self.dir / "trail.tsv"
        self.sizes = {**dict.fromkeys(tst.REGIONS, 0), "itcm": 1}

    def commit(self, repo=None):
        return tst.main(["commit", "--pending", str(self.pending),
                         "--trail", str(self.trail), "--repo", str(repo or self.dir)])

    def test_incomplete_or_invalid_sizes_do_not_publish_measurements(self):
        for sizes in ({"itcm": 1}, {**self.sizes, "itcm": -1},
                      {**self.sizes, "itcm": True}, {**self.sizes, "itcm": 1.5},
                      {**self.sizes, "itcm": "1"}):
            with self.subTest(sizes=sizes):
                self.pending.write_text(json.dumps({
                    "tree": "built", "envs": {"phantasm": sizes}}), encoding="utf-8")
                with contextlib.redirect_stderr(io.StringIO()) as errors:
                    self.assertEqual(self.commit(), 1)
                self.assertIn("complete nonnegative integer size map", errors.getvalue())
                self.assertFalse(self.trail.exists())
                self.assertFalse(self.pending.exists())

    def test_a_failed_read_keeps_the_capture_for_a_retry(self):
        self.pending.write_text(json.dumps({"tree": "built", "envs": {"phantasm": self.sizes}}),
                                encoding="utf-8")
        args = types.SimpleNamespace(pending=self.pending, trail=self.trail)
        with mock.patch.object(Path, "read_text", side_effect=OSError("busy")), \
                contextlib.redirect_stderr(io.StringIO()) as errors:
            self.assertEqual(tst.cmd_commit(args), 1)
        self.assertIn("could not read", errors.getvalue())
        self.assertTrue(self.pending.is_file())
        with mock.patch.object(tst, "head_stamp", return_value=(SHA, "2026-08-03", "s")), \
                mock.patch.object(tst, "_git", return_value=""):
            self.assertEqual(self.commit(), 0)
        self.assertFalse(self.pending.exists())
        self.assertEqual(tst.read_trail(self.trail)[0].sizes, self.sizes)

    def test_a_failed_stamp_keeps_the_capture_for_a_retry(self):
        self.pending.write_text(json.dumps({"tree": "built", "envs": {"phantasm": self.sizes}}),
                                encoding="utf-8")
        with mock.patch.object(tst, "head_stamp",
                               side_effect=tst.GitError("no commit")):
            self.assertEqual(self.commit(), 1)
        self.assertTrue(self.pending.is_file())

    def test_a_missing_measured_tree_discards_the_capture(self):
        init_and_commit(self.dir)
        self.pending.write_text(json.dumps({"tree": SHA, "envs": {"phantasm": self.sizes}}),
                                encoding="utf-8")
        with git_fixture(self.dir), contextlib.redirect_stderr(io.StringIO()) as errors:
            self.assertEqual(self.commit(), 1)
            self.assertEqual(self.commit(), 0)
        self.assertIn(f"measured tree {SHA} is missing", errors.getvalue())
        self.assertFalse(self.pending.exists())
        self.assertFalse(self.trail.exists())

    def test_commit_uses_the_explicit_worktree_pending_record(self):
        init_and_commit(self.dir)
        other = self.dir / "linked"
        with git_fixture(self.dir):
            tst._git(["worktree", "add", "--detach", str(other), "HEAD"])
            tree = tst._git(["rev-parse", "HEAD^{tree}"])
            local = tst.default_pending(self.dir)
            linked = tst.default_pending(other)
            for path, value in [(local, 10), (linked, 20)]:
                path.write_text(json.dumps({
                    "tree": tree, "envs": {"phantasm": {**self.sizes, "itcm": value}}}),
                    encoding="utf-8")
            self.assertEqual(tst.main(["commit", "--repo", str(other)]), 0)
            self.assertTrue(local.exists())
            self.assertFalse(linked.exists())
            rows = tst.read_trail(tst.default_trail(other))
            self.assertEqual([r.sizes["itcm"] for r in rows], [20])

    def test_capture_is_consumed_only_by_its_recorded_tree(self):
        for matches in (False, True):
            with self.subTest(matches=matches):
                self.pending.write_text(json.dumps({
                    "tree": "built",
                    "envs": {"phantasm": self.sizes}}), encoding="utf-8")
                with mock.patch.object(tst, "head_stamp",
                                       return_value=(SHA, "2026-08-03", "s")), \
                     mock.patch.object(tst, "_git",
                                       return_value="" if matches else "core/changed.h"):
                    self.assertEqual(self.commit(), 0 if matches else 1)
                self.assertFalse(self.pending.exists())
                self.assertEqual(self.trail.exists(), matches)

    def test_commit_from_subdirectory_discards_mismatched_capture(self):
        self.enterContext(git_fixture(self.dir))
        init_and_commit(self.dir)
        tools = self.dir / "tools"
        tools.mkdir()
        self.pending.write_text(json.dumps({
            "tree": tst._git(["rev-parse", "HEAD^{tree}"]), "envs": {"phantasm": self.sizes}}),
            encoding="utf-8")
        (self.dir / "platformio.ini").write_text("[platformio]\n", encoding="utf-8")
        tst._git(["add", "--", "platformio.ini"])
        tst._git(["commit", "-m", "add build input"])
        with contextlib.redirect_stderr(io.StringIO()) as errors:
            self.assertEqual(self.commit(tools), 1)
        self.assertIn("does not match the committed tree", errors.getvalue())
        self.assertFalse(self.pending.exists())
        self.assertFalse(self.trail.exists())

    def test_capture_survives_a_commit_without_build_inputs(self):
        self.enterContext(git_fixture(self.dir))
        firmware = self.dir / "platformio.ini"
        firmware.write_text("original", encoding="utf-8")
        init_and_commit(self.dir, "platformio.ini")
        firmware.write_text("measured", encoding="utf-8")
        self.pending.write_text(json.dumps({
            "tree": tst.working_tree(self.dir), "envs": {"phantasm": self.sizes}}), encoding="utf-8")
        (self.dir / "README.md").write_text("unrelated", encoding="utf-8")
        for name, kept, rows in (("README.md", True, 0), ("platformio.ini", False, 1)):
            with self.subTest(name=name):
                tst._git(["add", "--", name], self.dir)
                tst._git(["commit", "-m", name], self.dir)
                self.assertEqual(self.commit(), 0)
                self.assertEqual(self.pending.exists(), kept)
                trail = tst.read_trail(self.trail) if self.trail.exists() else []
                self.assertEqual([row.subject for row in trail], ["platformio.ini"] * rows)

    def prepare_scratch_index(self):
        self.enterContext(git_fixture(self.dir))
        (self.dir / "platformio.ini").write_text("[platformio]\n", encoding="utf-8")
        tests = self.dir / "tools" / "example_tests"
        tests.mkdir(parents=True)
        tracked = tests / "test_example.py"
        tracked.write_text("original", encoding="utf-8")
        init_and_commit(self.dir, "platformio.ini", "tools/example_tests/test_example.py")
        tracked.write_text("changed", encoding="utf-8")
        pcb = self.dir / "hardware" / "phantasm"
        pcb.mkdir(parents=True)
        (pcb / "backup.kicad_pcb").write_text("scratch", encoding="utf-8")
        (self.dir / "scratch.txt").write_text("scratch", encoding="utf-8")
        tst._git(["add", "tools/example_tests/test_example.py"], self.dir)

    def test_working_tree_leaves_the_real_index_unchanged(self):
        self.prepare_scratch_index()
        index = self.dir / ".git" / "index"
        staged = index.read_bytes()
        tst.working_tree(self.dir)
        self.assertEqual(index.read_bytes(), staged)
        self.assertEqual(tst._git(["diff", "--cached", "--name-only"], self.dir),
                         "tools/example_tests/test_example.py")

    def test_untracked_scratch_does_not_invalidate_build_inputs(self):
        self.prepare_scratch_index()
        tree = tst.working_tree(self.dir)
        self.assertEqual(tree, tst._git(["rev-parse", "HEAD^{tree}"], self.dir))
        self.pending.write_text(json.dumps({"tree": tree,
            "envs": {"phantasm": self.sizes}}), encoding="utf-8")
        self.assertEqual(self.commit(), 0)
        (self.dir / "platformio.ini").write_text("[env:changed]\n", encoding="utf-8")
        self.assertNotEqual(tst.working_tree(self.dir), tree)

    def test_an_unusable_capture_is_discarded(self):
        for capture in ("{not json", "[]", '{"envs":[],"tree":"tree"}',
                        '{"envs":{"phantasm":5},"tree":"tree"}',
                        '{"envs":{"phantasm":{"itcm":null}},"tree":"tree"}',
                        '{"envs":{},"tree":5}'):
            with self.subTest(capture=capture):
                self.pending.write_text(capture, encoding="utf-8")
                self.assertEqual(self.commit(), 1)
                self.assertFalse(self.pending.exists())


class RecordInputs(unittest.TestCase):
    def test_build_overrides_match_firmware_cache(self):
        script = (TOOLS / "fw_cache.sh").read_text(encoding="utf-8")
        overrides = set()
        for name in ("HS_FW_CACHE_VARS", "HS_FW_CACHE_EXTERNAL_DIRS"):
            match = re.search(rf'^{name}="([^"]*)"$', script, re.MULTILINE)
            self.assertIsNotNone(match, name)
            overrides.update(match.group(1).split())
        self.assertEqual(overrides, set(tst.PLATFORMIO_BUILD_OVERRIDES))
        self.assertEqual(overrides | {"HS_HOT_LAYOUT_RECIPE"}, set(tst.BUILD_OVERRIDES))

    def test_roster_parser_edit_changes_build_input_tree(self):
        with tempfile.TemporaryDirectory() as directory, \
                mock.patch.dict(os.environ, isolated_env(), clear=True):
            root = Path(directory)
            helper = root / "tools/cpp_roster.py"
            helper.parent.mkdir()
            helper.write_text("original", encoding="utf-8")
            init_and_commit(root, "tools/cpp_roster.py")
            baseline = tst.working_tree(root)
            helper.write_text("changed", encoding="utf-8")
            self.assertNotEqual(tst.working_tree(root), baseline)
            helper.write_text("original", encoding="utf-8")
            (root / "notes.txt").write_text("scratch", encoding="utf-8")
            self.assertEqual(tst.working_tree(root), baseline)

    def test_successful_build_accepts_unchanged_cached_elf(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            ini = root / "platformio.ini"
            ini.write_text("original", encoding="utf-8")
            init_and_commit(root, "platformio.ini")
            elf = root / "build" / "phantasm" / tst.ELF_NAME
            elf.parent.mkdir(parents=True)
            elf.write_bytes(make_elf({".text.itcm": 17}))
            os.utime(elf, ns=(1, 1))
            ini.write_text("edited", encoding="utf-8")
            pending = root / "pending.json"

            def record(built):
                args = tst.build_parser().parse_args(
                    ["record", "--env", "phantasm", "--build-dir", str(root / "build"),
                     "--out", str(pending), *(["--built"] if built else [])])
                stderr = io.StringIO()
                with git_fixture(root), \
                        contextlib.redirect_stderr(stderr):
                    return tst.cmd_record(args), stderr.getvalue()

            rc, warnings = record(built=False)
            self.assertEqual(rc, 1)
            self.assertIn("stale", warnings)
            self.assertFalse(pending.exists())
            rc, warnings = record(built=True)
            self.assertEqual(rc, 0, warnings)
            captured = json.loads(pending.read_text(encoding="utf-8"))
            self.assertEqual(captured["envs"]["phantasm"]["itcm"], 17)
            with git_fixture(root):
                self.assertEqual(captured["tree"], tst.working_tree(root))

    def test_record_reads_the_platformio_build_directory(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            init_and_commit(root)
            build_dir = root / "elsewhere"
            elf = build_dir / "phantasm" / tst.ELF_NAME
            elf.parent.mkdir(parents=True)
            elf.write_bytes(make_elf({".text.itcm": 17}))
            pending = root / "pending.json"
            with git_fixture(root), mock.patch.dict(os.environ, PLATFORMIO_BUILD_DIR=str(build_dir)):
                self.assertEqual(tst.main([
                    "record", "--built", "--env", "phantasm", "--out", str(pending),
                ]), 0)
            captured = json.loads(pending.read_text(encoding="utf-8"))
            self.assertEqual(captured["envs"]["phantasm"]["itcm"], 17)

    def test_prebuild_tree_discards_sizes_after_a_midbuild_edit(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            ini = root / "platformio.ini"
            ini.write_text("original", encoding="utf-8")
            init_and_commit(root, "platformio.ini")
            elf = root / "build" / "phantasm" / tst.ELF_NAME
            elf.parent.mkdir(parents=True)
            elf.write_bytes(make_elf({".text.itcm": 17}))
            pending = root / "pending.json"
            trail = root / "trail.tsv"
            with git_fixture(root):
                tree = tst.working_tree()
                ini.write_text("edited during build", encoding="utf-8")
                self.assertEqual(tst.main([
                    "record", "--built", "--tree", tree, "--env", "phantasm",
                    "--build-dir", str(root / "build"), "--out", str(pending)]), 0)
                captured = json.loads(pending.read_text(encoding="utf-8"))
                self.assertEqual(captured["tree"], tree)
                self.assertEqual(captured["envs"]["phantasm"]["itcm"], 17)
                tst._git(["add", "--", "platformio.ini"])
                tst._git(["commit", "-m", "midbuild edit"])
                self.assertEqual(tst.main([
                    "commit", "--pending", str(pending), "--trail", str(trail),
                    "--repo", str(root)]), 1)
            self.assertFalse(pending.exists())
            self.assertFalse(trail.exists())

    def test_non_firmware_edits_preserve_capture(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            for path in ("platformio.ini", "targets/wasm/x.h", "tools/teensy_size_table.py"):
                target = root / path
                target.parent.mkdir(parents=True, exist_ok=True)
                target.write_text("original", encoding="utf-8")
                os.utime(target, ns=(1, 1))
            init_and_commit(root, "platformio.ini", "targets/wasm/x.h",
                            "tools/teensy_size_table.py")
            elf = root / "build" / "phantasm" / tst.ELF_NAME
            elf.parent.mkdir(parents=True)
            elf.write_bytes(make_elf({".text.itcm": 17}))
            os.utime(elf, ns=(2, 2))
            pending = root / "pending.json"
            trail = root / "trail.tsv"
            for path in ("targets/wasm/x.h", "tools/teensy_size_table.py"):
                (root / path).write_text("changed", encoding="utf-8")
            with git_fixture(root):
                args = types.SimpleNamespace(env=["phantasm"], build_dir=root / "build",
                                             out=pending, built=False, tree=None)
                self.assertEqual(tst.cmd_record(args), 0)
                self.assertEqual(json.loads(pending.read_text())["envs"]["phantasm"]["itcm"], 17)
                (root / "targets/wasm/x.h").write_text("later", encoding="utf-8")
                tst._git(["add", "--", "targets/wasm/x.h", "tools/teensy_size_table.py"])
                tst._git(["commit", "-m", "non-firmware"])
                self.assertEqual(tst.cmd_commit(types.SimpleNamespace(
                    pending=pending, trail=trail, repo=root, rev="HEAD")), 0)
            self.assertEqual(tst.read_trail(trail)[0].sizes["itcm"], 17)


class GitText(unittest.TestCase):
    def test_non_ascii_subject_round_trips(self):
        subject = "size — “quoted” output"
        with tempfile.TemporaryDirectory() as directory, \
             mock.patch.dict(os.environ, isolated_env(), clear=True):
            root = Path(directory)
            init_and_commit(root, message=subject)
            self.assertEqual(tst.head_stamp(root)[2], subject)

    def test_git_decodes_utf8_with_replacement(self):
        result = subprocess.CompletedProcess(["git"], 0, "ok\n", "")
        with mock.patch.object(tst.subprocess, "run", return_value=result) as run:
            self.assertEqual(tst._git(["version"]), "ok")
        self.assertEqual(run.call_args.kwargs["encoding"], "utf-8")
        self.assertEqual(run.call_args.kwargs["errors"], "replace")


class DefaultPaths(unittest.TestCase):
    """The trail is shared by every worktree; the pending record is not."""

    @staticmethod
    def _rev_parse(args, cwd=None):
        return {"--git-common-dir": str(_FAKE_COMMON),
                "--absolute-git-dir": str(_FAKE_GITDIR)}[args[1]]

    def test_trail_is_on_the_shared_common_dir(self):
        with mock.patch.object(tst, "_git", self._rev_parse):
            self.assertEqual(tst.default_trail(_FAKE_COMMON.parent),
                             _FAKE_COMMON / tst.TRAIL_NAME)

    def test_pending_is_per_worktree(self):
        with mock.patch.object(tst, "_git", self._rev_parse):
            self.assertEqual(tst.default_pending(_FAKE_COMMON.parent),
                             _FAKE_GITDIR / tst.PENDING_NAME)

    def test_relative_common_dir_resolves_against_explicit_or_current_worktree(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            for cwd in (root, None):
                with self.subTest(cwd=cwd), mock.patch.object(tst, "_git", return_value=".git"), \
                        mock.patch.object(tst.os, "getcwd", return_value=str(root)):
                    self.assertEqual(tst.git_common_dir(cwd), (root / ".git").resolve())


class CommandLine(unittest.TestCase):
    def test_regressions_validate_region_and_minimum_delta(self):
        rows = [_row("a", "phantasm", itcm=100), _row("b", "phantasm", itcm=110)]
        with mock.patch.object(tst, "read_trail", return_value=rows) as read, \
                mock.patch.object(tst, "ancestry_checker", return_value=lambda previous, current: True):
            for minimum in (1, 10):
                with self.subTest(minimum=minimum), contextlib.redirect_stdout(io.StringIO()) as output:
                    self.assertEqual(tst.main(["regressions", "--trail", "fixture",
                                               "--region", "itcm", "--min-delta", str(minimum)]), 0)
                    self.assertIn("+10", output.getvalue())
            read.reset_mock()
            for options, message in ((["--region", "itcmm"], "unknown region 'itcmm'"),
                                     (["--min-delta", "0"], "--min-delta must be >= 1"),
                                     (["--min-delta", "-1"], "--min-delta must be >= 1")):
                with self.subTest(options=options), contextlib.redirect_stderr(io.StringIO()) as errors:
                    self.assertEqual(tst.main(["regressions", "--trail", "fixture", *options]), 2)
                    self.assertIn(message, errors.getvalue())
            read.assert_not_called()

    def test_record_ignores_deleted_build_inputs(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source = root / "present.h"
            source.write_text("source", encoding="utf-8")
            os.utime(source, ns=(1, 1))
            elf = root / "build" / "phantasm" / tst.ELF_NAME
            elf.parent.mkdir(parents=True)
            elf.write_bytes(make_elf({".text.itcm": 17}))
            os.utime(elf, ns=(2, 2))
            pending = root / "pending.json"
            with mock.patch.object(tst, "_git", side_effect=[str(root), "missing.h\0present.h"]), \
                    mock.patch.object(tst, "working_tree", return_value="tree"), \
                    contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(tst.main(["record", "--env", "phantasm", "--build-dir", str(root / "build"),
                                           "--out", str(pending)]), 0)
            self.assertEqual(json.loads(pending.read_text(encoding="utf-8"))["envs"]["phantasm"]["itcm"], 17)

    def test_main_reports_git_errors_with_exit_two(self):
        with mock.patch.object(tst, "default_trail", side_effect=tst.GitError("not a repo")), \
                contextlib.redirect_stderr(io.StringIO()) as errors:
            self.assertEqual(tst.main(["show"]), 2)
        self.assertIn("[size-trail] not a repo", errors.getvalue())


def _row(sha, env, subject="s", date="2026-08-03T00:00:00-07:00", **sizes):
    full = {r: 0 for r in tst.REGIONS}
    full.update(sizes)
    return tst.TrailRow(sha=sha, date=date, env=env, sizes=full,
                        subject=subject)


class TrailStorage(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.path = Path(self.tmp.name) / "trail.tsv"

    def test_round_trips_rows_and_writes_one_header(self):
        expected = [
            _row("a" * 40, "phantasm", subject="first", itcm=100, code=101,
                 progmem=102, data=103, bss=104, dma=105, ram1=107),
            _row("b" * 40, "holosphere", subject="second",
                 date="2026-08-04T00:00:00-07:00", itcm=200, code=201,
                 progmem=202, data=203, bss=204, dma=205, ram1=207),
        ]
        tst.append_rows(self.path, expected[:1])
        tst.append_rows(self.path, expected[1:])
        text = self.path.read_text(encoding="utf-8")
        self.assertEqual(text.count("#sha"), 1)
        self.assertEqual(tst.read_trail(self.path), expected)

    def test_subject_whitespace_cannot_break_a_row(self):
        tst.append_rows(self.path,
                        [_row("c" * 40, "phantasm", subject="one\ttwo\nthree")])
        rows = tst.read_trail(self.path)
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0].subject, "one two three")

    def test_append_restores_the_current_header(self):
        for header in ("#sha\tdate\tenv\titcm\tsubject",
                       "#" + "\t".join(["sha", "date", "env", *reversed(tst.REGIONS),
                                         "subject"])):
            with self.subTest(header=header):
                self.path.write_text(header + "\n", encoding="utf-8")
                expected = _row("a" * 40, "phantasm", itcm=17, bss=23)
                tst.append_rows(self.path, [expected])
                self.assertEqual(tst.read_trail(self.path), [expected])
                self.assertEqual(self.path.read_text(encoding="utf-8").splitlines()[1],
                                 tst._HEADER)

    def test_malformed_rows_are_skipped(self):
        tst.append_rows(self.path, [_row("d" * 40, "phantasm", itcm=1)])
        with self.path.open("a", encoding="utf-8", newline="\n") as fh:
            fh.write("garbage\n")
            fh.write("\t".join(["e" * 40, "date", "phantasm"]
                               + ["nope"] * len(tst.REGIONS) + ["s"]) + "\n")
        self.assertEqual([r.sha[0] for r in tst.read_trail(self.path)], ["d"])

    def test_header_names_resolve_reordered_added_and_removed_regions(self):
        for columns in (("subject", "itcm", "env", "date", "sha"),
                        ("sha", "date", "env", "future", "itcm", "subject")):
            with self.subTest(columns=columns):
                values = {"sha": "a" * 40, "date": "date", "env": "phantasm",
                          "itcm": "17", "future": "29", "subject": "caption"}
                text = "#" + "\t".join(columns) + "\n"
                text += "\t".join(values[name] for name in columns) + "\n"
                rows = tst.parse_trail(text)
                self.assertEqual(len(rows), 1)
                self.assertEqual((rows[0].sha, rows[0].date, rows[0].env, rows[0].subject),
                                 ("a" * 40, "date", "phantasm", "caption"))
                self.assertEqual(rows[0].sizes, {name: int(values[name]) for name in columns
                                                if name in ("itcm", "future")})

    def test_missing_trail_reads_empty(self):
        self.assertEqual(tst.read_trail(self.path / "nope"), [])


class RegressionClassifier(unittest.TestCase):
    def test_interleaved_branches_compare_to_their_own_predecessor(self):
        rows = [_row("a", "phantasm", date="2026-08-01", itcm=180000),
                _row("b", "phantasm", date="2026-08-02", itcm=170000),
                _row("c", "phantasm", date="2026-08-03", itcm=180100)]
        def related(previous, current):
            return (previous, current) == ("a", "c")
        deltas = tst.compute_deltas(rows, related)
        self.assertTrue(deltas[1].first)
        self.assertEqual(deltas[2].changes["itcm"], 100)
        self.assertEqual([(r.sha, r.delta) for r in tst.find_regressions(
            rows, region="itcm", is_ancestor=related)], [("c", 100)])
        for command in ("show", "regressions"):
            with self.subTest(command=command), \
                 mock.patch.object(tst, "read_trail", return_value=rows), \
                 mock.patch.object(tst, "ancestry_checker", return_value=related), \
                 contextlib.redirect_stdout(io.StringIO()) as output:
                args = tst.build_parser().parse_args([command, "--trail", "unused"])
                self.assertEqual(args.func(args), 0)
                self.assertIn("+100", output.getvalue())
                self.assertNotIn("+10,100", output.getvalue())

    def test_ancestry_queries_cache_success_and_missing_objects(self):
        for error, expected in ((None, True), (tst.GitError("unknown object"), False)):
            with self.subTest(expected=expected), \
                 mock.patch.object(tst, "_git", return_value="", side_effect=error) as git:
                related = tst.ancestry_checker()
                self.assertEqual(related("a", "b"), expected)
                self.assertEqual(related("a", "b"), expected)
                git.assert_called_once_with(["merge-base", "--is-ancestor", "a", "b"], None)

    def test_new_regions_have_no_delta_until_they_have_a_predecessor(self):
        rows = [tst.TrailRow("a", "2026-08-01", "phantasm", {"itcm": 100}, "s"),
                tst.TrailRow("b", "2026-08-02", "phantasm", {"itcm": 110, "bss": 50}, "s"),
                tst.TrailRow("c", "2026-08-03", "phantasm", {"dma": 90}, "s")]
        deltas = tst.compute_deltas(rows)
        self.assertEqual(deltas[1].changes, {"itcm": 10})
        self.assertTrue(deltas[2].first)
        self.assertEqual([(r.region, r.delta) for r in tst.find_regressions(rows)],
                         [("itcm", 10)])

    def test_deltas_compare_within_an_environment(self):
        rows = [_row("1" * 40, "phantasm", itcm=100),
                _row("1" * 40, "holosphere", itcm=900),
                _row("2" * 40, "phantasm", itcm=140),
                _row("2" * 40, "holosphere", itcm=900)]
        deltas = tst.compute_deltas(rows)
        self.assertTrue(deltas[0].first and deltas[1].first)
        self.assertEqual(deltas[2].changes["itcm"], 40)
        self.assertEqual(deltas[3].changes["itcm"], 0)

    def test_same_second_backfill_precedes_its_child(self):
        rows = [_row("child", "phantasm", itcm=140),
                _row("other", "holosphere", itcm=80),
                _row("parent", "phantasm", itcm=100),
                _row("unrelated", "phantasm", itcm=10)]

        def related(previous, current):
            return (previous, current) == ("parent", "child")

        deltas = tst.compute_deltas(rows, related)
        self.assertEqual([d.row.sha for d in deltas], ["parent", "other", "child", "unrelated"])
        self.assertIn("+40", tst.render_show(rows, 0, is_ancestor=related))
        self.assertEqual([(r.sha, r.delta) for r in tst.find_regressions(
            rows, is_ancestor=related)], [("child", 40)])

    def test_backfilled_older_rows_are_ordered_by_date_not_append_order(self):
        # `backfill` appends commits older than the hook-written rows; in append
        # order the +40 growth would be reported as a -40 shrink at the parent.
        rows = [_row("2" * 40, "phantasm", date="2026-08-03T00:00:00-07:00",
                     itcm=140),
                _row("1" * 40, "phantasm", date="2026-08-01T00:00:00-07:00",
                     itcm=100)]
        deltas = tst.compute_deltas(rows)
        self.assertEqual([d.row.sha[0] for d in deltas], ["1", "2"])
        self.assertEqual(deltas[1].changes["itcm"], 40)
        self.assertEqual([(r.region, r.delta)
                          for r in tst.find_regressions(rows, region="itcm")],
                         [("itcm", 40)])

    def test_rows_across_a_utc_offset_change_order_by_instant(self):
        # A DST fall-back: 01:30-07:00 (08:30Z) precedes 01:15-08:00 (09:15Z),
        # but the raw strings sort the other way and blame the shrink.
        rows = [_row("1" * 40, "phantasm", date="2026-11-01T01:30:00-07:00",
                     itcm=100),
                _row("2" * 40, "phantasm", date="2026-11-01T01:15:00-08:00",
                     itcm=140, subject="grew")]
        deltas = tst.compute_deltas(rows)
        self.assertEqual([d.row.sha[0] for d in deltas], ["1", "2"])
        self.assertEqual(deltas[1].changes["itcm"], 40)
        self.assertEqual([(r.sha[0], r.delta)
                          for r in tst.find_regressions(rows, region="itcm")],
                         [("2", 40)])

    def test_unparseable_date_sorts_oldest_without_raising(self):
        rows = [_row("1" * 40, "phantasm", date="not-a-date", itcm=100),
                _row("2" * 40, "phantasm", date="2026-08-01T00:00:00-07:00",
                     itcm=140)]
        deltas = tst.compute_deltas(rows)
        self.assertEqual([d.row.sha[0] for d in deltas], ["1", "2"])
        self.assertEqual(deltas[1].changes["itcm"], 40)

    def test_first_row_of_an_environment_is_never_a_regression(self):
        found = tst.find_regressions([_row("1" * 40, "phantasm", itcm=195696)])
        self.assertEqual(found, [])

    def test_shrink_is_not_a_regression(self):
        rows = [_row("1" * 40, "phantasm", itcm=200),
                _row("2" * 40, "phantasm", itcm=100)]
        self.assertEqual(tst.find_regressions(rows), [])

    def test_growth_reported_largest_first_across_regions(self):
        rows = [_row("1" * 40, "phantasm", itcm=100, bss=100, ram1=200),
                _row("2" * 40, "phantasm", itcm=110, bss=400, ram1=510,
                     subject="fat commit")]
        found = tst.find_regressions(rows)
        self.assertEqual([(f.region, f.delta) for f in found],
                         [("ram1", 310), ("bss", 300), ("itcm", 10)])
        self.assertEqual(found[0].sha, "2" * 40)
        self.assertEqual(found[0].subject, "fat commit")
        self.assertEqual(found[0].size, 510)

    def test_min_delta_filters_noise(self):
        rows = [_row("1" * 40, "phantasm", itcm=100),
                _row("2" * 40, "phantasm", itcm=104)]
        self.assertEqual(tst.find_regressions(rows, min_delta=1)[0].delta, 4)
        self.assertEqual(tst.find_regressions(rows, min_delta=8), [])

    def test_region_filter_reports_only_that_region(self):
        rows = [_row("1" * 40, "phantasm", itcm=100, bss=100),
                _row("2" * 40, "phantasm", itcm=110, bss=999)]
        found = tst.find_regressions(rows, region="itcm")
        self.assertEqual([(f.region, f.delta) for f in found], [("itcm", 10)])

    def test_regression_attributes_the_growing_commit(self):
        rows = [_row("1" * 40, "phantasm", itcm=100, subject="innocent"),
                _row("2" * 40, "phantasm", itcm=100, subject="also innocent"),
                _row("3" * 40, "phantasm", itcm=180, subject="guilty")]
        found = tst.find_regressions(rows)
        self.assertEqual(len(found), 1)
        self.assertEqual(found[0].subject, "guilty")


class Rendering(unittest.TestCase):
    def test_show_distinguishes_unmeasured_regions_from_zero(self):
        rows = tst.parse_trail(
            "#sha\tdate\tenv\titcm\tsubject\n"
            "aaaa\t2026-08-01\tphantasm\t12\told\n"
            "#sha\tdate\tenv\titcm\tdma\tsubject\n"
            "bbbb\t2026-08-02\tphantasm\t12\t0\tnew\n")
        _, _, old, new, changes = tst.render_show(rows).splitlines()
        dma = tst.REGIONS.index("dma")
        self.assertEqual(old.split()[2 + dma], "n/a")
        self.assertEqual(new.split()[2 + dma], "0")
        self.assertEqual(changes.split()[dma], "n/a")
        self.assertEqual(changes.split()[tst.REGIONS.index("itcm")], ".")

    def test_show_marks_deltas_and_honours_last(self):
        rows = [_row("1" * 40, "phantasm", itcm=100),
                _row("2" * 40, "phantasm", itcm=140),
                _row("3" * 40, "phantasm", itcm=140)]
        text = tst.render_show(rows, last=2)
        self.assertNotIn("1" * 8, text)
        self.assertIn("+40", text)

    def test_show_aligns_sizes_and_deltas_for_long_environment_names(self):
        env = "bench_standalone"
        rows = [_row("a" * 40, env, itcm=100), _row("b" * 40, env, itcm=140)]
        header, _, old, new, delta = tst.render_show(rows).splitlines()
        column_end = header.index("itcm") + len("itcm")
        for line, token in ((old, "100"), (new, "140"), (delta, "+40")):
            self.assertEqual(line.index(token) + len(token), column_end)

    def test_regressions_align_sha_for_mixed_environment_name_lengths(self):
        rows = [_row("a" * 40, "bench_standalone", itcm=100),
                _row("a" * 40, "phantasm", itcm=200),
                _row("b" * 40, "bench_standalone", itcm=140),
                _row("b" * 40, "phantasm", itcm=220)]
        header, _, *entries = tst.render_regressions(tst.find_regressions(rows)).splitlines()
        self.assertEqual([line.index("b" * 8) for line in entries], [header.index("sha")] * 2)

    def test_show_last_checks_ancestry_only_for_printed_rows(self):
        rows = [_row(str(n) * 40, "phantasm", date=f"2026-08-0{n}", itcm=100 + n)
                for n in range(1, 6)]
        calls = []
        def related(previous, current):
            calls.append((previous, current))
            return True
        text = tst.render_show(rows, last=1, is_ancestor=related)
        self.assertEqual(calls, [("4" * 40, "5" * 40)])
        self.assertIn("+1", text)

    def test_empty_renders_are_not_errors(self):
        self.assertIn("empty", tst.render_show([]))
        self.assertIn("no growth", tst.render_regressions([]))

    def test_negative_last_keeps_every_row_instead_of_dropping_the_oldest(self):
        rows = [_row("1" * 40, "phantasm", itcm=100),
                _row("2" * 40, "phantasm", itcm=140)]
        self.assertIn("1" * 8, tst.render_show(rows, last=-1))

    def test_show_rejects_a_last_below_one(self):
        args = tst.build_parser().parse_args(["show", "--last", "-5"])
        self.assertEqual(tst.cmd_show(args), 2)


if __name__ == "__main__":
    unittest.main()
