# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Tests for the layout pipeline's default build and measurement hooks."""

from __future__ import annotations

from dataclasses import replace
import hashlib
import io
import json
from pathlib import Path
import subprocess
import sys
import unittest
from typing import Any
from unittest import mock

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))

import hot_layout as hl  # noqa: E402
import layout_capture as lcap  # noqa: E402
import layout_pipeline as lp  # noqa: E402
import layout_qualify as lq  # noqa: E402
import qualify_phantasm as qp  # noqa: E402
from fixtures import make_slot  # noqa: E402
from pipeline_fixtures import PipelineCase  # noqa: E402


class LayoutPipelineHookTests(PipelineCase):
    def test_default_relink_finalist_sets_recipe_env_and_preserves_baseline(self) -> None:
        baseline_before = hl.SHIPPING_RECIPE.read_bytes()
        fake_repo = self.tmp / "repo"
        pio_build = fake_repo / ".pio" / "build" / "phantasm"
        (pio_build / "hot_layout").mkdir(parents=True)
        baseline = {"firmware.elf": b"ELF-BASE", "firmware.hex": b"HEX-BASE", "firmware.map": b"MAP-BASE"}
        candidate = {"firmware.elf": b"ELF-CAND", "firmware.hex": b"HEX-CAND", "firmware.map": b"MAP-CAND"}
        for name, data in baseline.items():
            (pio_build / name).write_bytes(data)
        (pio_build / "hot_layout" / "manifest.json").write_text(
            json.dumps(self.manifest), encoding="utf-8"
        )

        ba = lp.BuildAuditResult(
            image_dir=self.tmp / "base_img",
            image_record=self.ref_image,
            manifest=self.manifest,
        )
        state_dir = self.tmp / "state_relink"
        seen_env: dict[str, str] = {}
        spawn = subprocess.run
        quoted = "import sys; sys.stdout.buffer.write('linked \u201cfirmware\u201d'.encode())"

        def fake_run(cmd: list[str], **kwargs: Any) -> subprocess.CompletedProcess[str]:
            self.assertEqual(cmd, ["bash", "tools/device_lock.sh", "tree", "pio", "run", "-e", "phantasm"])
            seen_env.update(kwargs.get("env", {}))
            iso_dir = Path(seen_env["PLATFORMIO_BUILD_DIR"]) / "phantasm"
            for name in (*baseline, "hot_layout/manifest.json"):
                self.assertFalse((iso_dir / name).exists(), name)
            (iso_dir / "hot_layout" / "final").mkdir(parents=True, exist_ok=True)
            (iso_dir / "main.o").write_bytes(b"OBJ")
            for name, data in candidate.items():
                (iso_dir / name).write_bytes(data)
            (iso_dir / "hot_layout" / "manifest.json").write_text(
                json.dumps(self.manifest), encoding="utf-8"
            )
            (iso_dir / "hot_layout" / "final" / "recipe.txt").write_text(
                "applied\n", encoding="utf-8"
            )
            return spawn([sys.executable, "-c", quoted], **{**kwargs, "cwd": None})

        git_state = mock.patch.object(lp, "_default_git_state", return_value=(self.tree_sha, "d" * 40))
        git_state.start()
        self.addCleanup(git_state.stop)
        with mock.patch("layout_pipeline.subprocess.run", side_effect=fake_run):
            art = lp._default_relink_finalist(
                "cand-01",
                {"schema": 1, "blocks": []},
                ba,
                state_dir,
                "arm-none-eabi-gcc",
                fake_repo,
            )

        self.assertIsNone(art.failure_note)
        self.assertEqual(art.finalist_image.source_commit, self.commit_sha)
        self.assertTrue(seen_env["HS_HOT_LAYOUT_RECIPE"].endswith("recipe.json"))
        self.assertIn("pio_build", seen_env["PLATFORMIO_BUILD_DIR"])
        self.assertIsNotNone(art.image_dir)
        assert art.image_dir is not None
        for name, data in candidate.items():
            self.assertEqual((art.image_dir / name).read_bytes(), data)
            self.assertEqual((pio_build / name).read_bytes(), baseline[name])
        self.assertEqual(art.finalist_image.hex_sha256, hashlib.sha256(candidate["firmware.hex"]).hexdigest())
        self.assertTrue((art.image_dir / "meta").is_file())
        for log in (art.image_dir / "build.log", state_dir / "relinks" / "cand-01" / "relink.log"):
            self.assertIn("linked \u201cfirmware\u201d", log.read_text(encoding="utf-8"))
        self.assertEqual(art.finalist_image.recipe_status, "applied")
        self.assertEqual(hl.SHIPPING_RECIPE.read_bytes(), baseline_before)

        for name in ("manifest.json", "final/recipe.txt"):
            def missing_output(cmd, name=name, **kwargs):
                result = fake_run(cmd, **kwargs)
                (Path(seen_env["PLATFORMIO_BUILD_DIR"]) / "phantasm" / "hot_layout" / name).unlink()
                return result

            with (
                self.subTest(name=name),
                mock.patch.object(lp.subprocess, "run", side_effect=missing_output),
                self.assertRaisesRegex(RuntimeError, rf"cand-01.*{Path(name).stem}\."),
            ):
                lp._default_relink_finalist(
                    "cand-01", {"schema": 1, "blocks": []}, ba, state_dir, "arm-none-eabi-gcc", fake_repo
                )

        def fake_fail(cmd: list[str], **kwargs: Any) -> subprocess.CompletedProcess[str]:
            return subprocess.CompletedProcess(cmd, 1, stdout="", stderr="gate failed")

        with mock.patch("layout_pipeline.subprocess.run", side_effect=fake_fail):
            bad = lp._default_relink_finalist(
                "cand-fail",
                {"schema": 1, "blocks": []},
                ba,
                state_dir,
                "arm-none-eabi-gcc",
                fake_repo,
            )
        self.assertIn("exit code 1", bad.failure_note)
        self.assertIn(str(state_dir / "relinks" / "cand-fail" / "relink.log"), bad.failure_note)

        locked = subprocess.CompletedProcess([], lp.trh.TREE_LOCK_UNAVAILABLE)
        with mock.patch.object(lp.subprocess, "run", return_value=locked):
            with self.assertRaisesRegex(RuntimeError, "build lock.*relink.log"):
                lp._default_relink_finalist(
                    "cand-locked", {"schema": 1, "blocks": []}, ba, state_dir, "arm-none-eabi-gcc", fake_repo,
                )
            with self.assertRaisesRegex(RuntimeError, "build lock"):
                lp._ensure_probe(lp.PipelineConfig(fake_repo), "0" * 64)

    def test_cache_key_comes_from_an_undamaged_meta_file(self) -> None:
        meta = self.tmp / "meta"
        self.assertEqual(lp._read_fw_cache_key(self.tmp, "a" * 64), "cand-" + "a" * 12)
        meta.write_text("key phantasm-1\nfw-cache 2\nenv phantasm\n", encoding="utf-8")
        self.assertEqual(lp._read_fw_cache_key(self.tmp, "a" * 64), "phantasm-1")
        meta.write_text("key phantasm-1\nkey phantasm-2\n", encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "duplicate cache field key"):
            lp._read_fw_cache_key(self.tmp, "a" * 64)

    def test_a_build_without_object_files_has_no_identity(self) -> None:
        with self.assertRaisesRegex(RuntimeError, "no object files"):
            lp._collect_object_digests(self.tmp)
        (self.tmp / "src").mkdir()
        (self.tmp / "src" / "main.o").write_bytes(b"OBJ")
        self.assertEqual(lp._collect_object_digests(self.tmp), {"src/main.o": hashlib.sha256(b"OBJ").hexdigest()})

    def test_relink_of_a_moved_checkout_fails_verification_and_runs_again(self) -> None:
        cfg = self._full_config(self.tmp / "opt" / "moved", dry_run=True, shortlist_size=1)
        hooks, _ = self._build_hooks()
        fake_relink = hooks.relink_fn
        hooks.relink_fn = None
        checkout = {"tree": self.tree_sha, "commit": self.commit_sha, "flags": ""}
        links = []

        def link(repo: Path, env: dict[str, str], log: Path) -> subprocess.CompletedProcess[str]:
            out = Path(env["PLATFORMIO_BUILD_DIR"]) / "phantasm"
            (out / "hot_layout" / "final").mkdir(parents=True, exist_ok=True)
            recipe = json.loads(Path(env[hl.RECIPE_ENV]).read_bytes())
            build = hooks.build_and_audit_fn(cfg, cfg.state_dir)
            manifest = fake_relink(f"link{len(links)}", recipe, build, cfg.state_dir).finalist_manifest
            (out / "hot_layout" / "manifest.json").write_text(json.dumps(manifest), encoding="utf-8")
            (out / "hot_layout" / "final" / "recipe.txt").write_text("applied\n", encoding="utf-8")
            for ext in qp.ARTIFACTS:
                (out / f"firmware.{ext}").write_bytes(b"candidate-" + ext.encode())
            log.write_text("linked\n", encoding="utf-8")
            links.append(checkout["commit"])
            return subprocess.CompletedProcess([], 0)

        def run() -> dict[str, Any]:
            with (
                mock.patch.object(lp.trh, "run_phantasm_build", side_effect=link),
                mock.patch.object(lp, "_default_git_state",
                                  side_effect=lambda _root: (checkout["tree"], checkout["commit"])),
                mock.patch.object(lp, "_collect_object_digests", return_value=self.ref_image.object_digests),
                mock.patch.dict("os.environ", PLATFORMIO_BUILD_FLAGS=checkout["flags"]),
                mock.patch.object(lp, "_resolve_arm_compiler", return_value=self.ref_image.toolchain),
            ):
                outcome = lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
            stage = json.loads(outcome.checkpoint_path.read_bytes())["stages"]["relink_finalists"]
            (record,) = stage["relinked_finalists"].values()
            return record

        for changes, note in (
            ({"tree": "e" * 40, "commit": "f" * 40}, "used commit ffffffffffff"),
            ({"flags": "-Wl,--relax"}, r"build flags \['-Wl,--relax'\]"),
        ):
            with self.subTest(changes), mock.patch.dict(checkout, changes):
                record = run()
                self.assertFalse(record["passed"])
                self.assertIn("identical source, objects, flags", record["reasons"][0])
                self.assertRegex(record["reasons"][-1], note)
        relinks = len(links)
        record = run()
        self.assertEqual(len(links), relinks + 1)
        self.assertTrue(record["passed"], record["reasons"])

    def test_recipe_status_comes_from_the_first_directory_that_records_one(self) -> None:
        image, build = self.tmp / "status_image", self.tmp / "status_build"
        (build / "hot_layout" / "final").mkdir(parents=True)
        image.mkdir()
        with self.assertRaisesRegex(RuntimeError, "no recipe status.*status_image.*status_build"):
            lp._read_recipe_status(image, build)
        (build / "hot_layout" / "final" / "recipe.txt").write_text("fallback\n", encoding="utf-8")
        self.assertEqual(lp._read_recipe_status(image, build), "fallback")
        (image / "recipe.txt").write_text("applied\n", encoding="utf-8")
        self.assertEqual(lp._read_recipe_status(image, build), "applied")

    @mock.patch.dict("os.environ", HS_UPLOAD_BACKEND="vendor")
    def test_default_measure_workload_pins_candidate_image_and_port(self) -> None:
        state_dir = self.tmp / "state_measure"
        cand_img = state_dir / "relinks" / "cand-01" / "image"
        cand_img.mkdir(parents=True)
        for name, blob in (
            ("firmware.elf", b"ELF1"),
            ("firmware.hex", b"HEX1"),
            ("firmware.map", b"MAP1"),
        ):
            (cand_img / name).write_bytes(blob)

        ba = lp.BuildAuditResult(
            image_dir=self.tmp / "base_img",
            image_record=self.ref_image,
            manifest=self.manifest,
        )
        finalist = lq.ShortlistFinalist(
            candidate_id="cand-01",
            hex_sha256=hashlib.sha256(b"HEX1").hexdigest(),
            affected_workloads=("ForkFest:s0",),
            predicted_headroom_us={"ForkFest:s0": 5000.0},
        )
        workload = lq.ProtectedWorkload(
            workload_id="ForkFest:s0",
            effect="ForkFest",
            slot_index=0,
            required_predecessor="boot",
        )
        seen_env: dict[str, str] = {}
        seen_commands: list[list[str]] = []
        logs: list[Path] = []
        fake_hw_run = lcap.HardwareRun(
            source_sha=self.ref_image.source_commit,
            hex_sha256=finalist.hex_sha256,
            slots=(make_slot("ForkFest", 0, "boot", end_frame=3, default_us=54_000),),
            port="COM3",
            board_serial="6362410",
        )

        def fake_run(cmd: list[str], **kwargs: Any) -> subprocess.CompletedProcess[str]:
            seen_env.update(kwargs.get("env", {}))
            seen_commands.append(cmd)
            logs.append(Path(seen_env["HS_PROFILE_OUT"]))
            return subprocess.CompletedProcess(cmd, 0)

        with (
            mock.patch("layout_pipeline.subprocess.run", side_effect=fake_run),
            mock.patch("layout_pipeline.lcap.parse_hardware_capture", return_value=fake_hw_run),
        ):
            runs = lp._default_measure_workload(
                finalist,
                workload,
                ba,
                state_dir,
                port="COM3",
                repo_root=TOOLS.parent,
                roster=("ForkFest", "AshCloud"),
            )
            for wid, segment in (("ForkFest/s0", 0), ("ForkFest:s1", 1)):
                lp._default_measure_workload(
                    finalist, replace(workload, workload_id=wid, segment=segment), ba, state_dir,
                    port="COM3", repo_root=TOOLS.parent, roster=("ForkFest", "AshCloud"),
                )
            lp._default_measure_workload(
                finalist,
                replace(workload, workload_id="AshCloud:s1", effect="AshCloud", slot_index=1,
                        required_predecessor="ForkFest"),
                ba,
                state_dir,
                port="COM3",
                repo_root=TOOLS.parent,
                roster=("ForkFest", "AshCloud"),
            )

        self.assertEqual(len(runs), 1)
        self.assertEqual(seen_env["HS_TEENSY_PORT"], "COM3")
        self.assertEqual(seen_env["HS_UPLOAD_BACKEND"], "headless")
        self.assertEqual(seen_env["HS_PROFILE_EXPECTED_HEX"], finalist.hex_sha256)
        self.assertIn("cand-01", seen_env["HS_PROFILE_PINNED_IMAGE"])
        self.assertEqual(len(set(logs)), 4)
        for path in logs:
            self.assertEqual(path.parent, state_dir / "captures")
            self.assertNotIn(":", path.name)
            self.assertTrue(path.with_suffix(".run.log").exists())
        self.assertEqual([cmd[2:] for cmd in seen_commands], [
            ["--slots", "1", "--segment", "0", "ForkFest"],
            ["--slots", "1", "--segment", "0", "ForkFest"],
            ["--slots", "1", "--segment", "1", "ForkFest"],
            ["--slots", "2", "--segment", "0", "ForkFest"],
        ])

        with (
            mock.patch("layout_pipeline.subprocess.run", return_value=subprocess.CompletedProcess([], 7)),
            self.assertRaisesRegex(RuntimeError, "ForkFest:s0.*cand-01.*exit code 7") as error,
        ):
            lp._default_measure_workload(
                finalist, workload, ba, state_dir, port="COM3", repo_root=TOOLS.parent, roster=("ForkFest", "AshCloud"),
            )
        self.assertIn(str(logs[0].with_suffix(".run.log")), str(error.exception))


if __name__ == "__main__":
    unittest.main()
