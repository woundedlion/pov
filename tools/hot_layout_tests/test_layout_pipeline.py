# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Behavioral tests for the checkpointed `just optimize-layout` pipeline."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
import hashlib
import inspect
import io
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys
import unittest
from typing import Any
from unittest import mock

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))

import armv7m_trace as at  # noqa: E402
from fixtures import TempDirCase, make_slot, two_effect_policy, write_capture, write_sweep_dir  # noqa: E402
import hot_layout as hl  # noqa: E402
import layout_calibration  # noqa: E402
import layout_coverage as cov  # noqa: E402
import layout_model as lm  # noqa: E402
import layout_pipeline as lp  # noqa: E402
import layout_qualify as lq  # noqa: E402
import layout_records as lr  # noqa: E402
import layout_reference as lref  # noqa: E402
import layout_search as ls  # noqa: E402
import qualify_phantasm as qp  # noqa: E402


def broken_sweep(directory, *args, **kwargs):
    """Stand in for `run_pair` with a sweep that has one empty log."""
    directory.mkdir()
    (directory / "full-sweep-com3.log").touch()


def _make_conflict_zones_and_workloads() -> tuple[
    lref.ReferenceState,
    dict[str, Any],
    list[ls.SearchWorkload],
    dict[str, Any],
]:
    """Build a small 2-effect conflict fixture where Schema 1 swaps produce >= 2 distinct finalists."""
    # Place 6 equal-size 32B sections in `hot` so multiple swaps resolve set-0 thrashing.
    # Start at 0x60010000; 32B * 512 = 0x4000 stride maps set 0.
    start = 0x60010000
    hot_sels = [f"obj.o:.text.hot.fn_{i}" for i in range(6)]
    filler_sel = "obj.o:.text.warm.pad"
    # The warm pad starts the cold zone at +0x4000, sharing set 0 with hot_sels[0].
    cold_sels = [f"obj.o:.text.cold.fn_{i}" for i in range(4)]

    sizes: dict[str, int] = {s: 32 for s in hot_sels}
    sizes[filler_sel] = 0x4000 - len(hot_sels) * 32
    for s in cold_sels:
        sizes[s] = 32
    alignments = {s: 32 for s in sizes}
    owners: dict[str, list[str]] = {
        hot_sels[0]: ["ForkFest"],
        hot_sels[1]: ["ForkFest"],
        hot_sels[2]: ["AshCloud"],
        hot_sels[3]: ["AshCloud"],
        hot_sels[4]: ["ForkFest"],
        hot_sels[5]: ["AshCloud"],
        filler_sel: [],
        cold_sels[0]: ["ForkFest"],
        cold_sels[1]: ["ForkFest"],
        cold_sels[2]: ["AshCloud"],
        cold_sels[3]: ["AshCloud"],
    }
    zones = {
        "hot": list(hot_sels),
        "warm": [filler_sel],
        "cold": list(cold_sels),
    }
    # Three ForkFest sections share set 0, so moving hot_sels[0] removes the conflict refills.
    extra_sel = "obj.o:.text.extra.set0"
    extra_addr = start + 0x8000  # also set 0
    ref_state = lref.build_reference_zones(
        zones,
        sizes,
        alignments,
        owners=owners,
        gated=[],
        start=start,
        extra_placement={extra_sel: (extra_addr, 32)},
    )

    inputs_manifest: dict[str, dict[str, Any]] = {}
    for sel, size in sizes.items():
        addr, _ = ref_state.reference_placement[sel]
        digest = hashlib.sha256(sel.encode("utf-8")).hexdigest()
        inputs_manifest[sel] = {
            "address": addr,
            "size": size,
            "owners": list(owners.get(sel, ())),
            "sha256": digest,
        }

    manifest: dict[str, Any] = {
        "schema": 1,
        "playlist": ["ForkFest", "AshCloud"],
        "regions": {
            ".text.progmem": [start, 0x8000, hashlib.sha256(b"progmem").hexdigest()],
        },
        "inputs": inputs_manifest,
        "veneers": {},
        "gates": {"ForkFest": [], "AshCloud": []},
    }

    inputs_manifest[extra_sel] = {
        "address": extra_addr,
        "size": 32,
        "owners": ["ForkFest"],
        "sha256": hashlib.sha256(extra_sel.encode("utf-8")).hexdigest(),
    }

    # Round robin incurs 1200 refills on set 0 and three after moving hot_sels[0] to sets 1–5.
    fork_runs = [
        lr.ByteRun(selector=hot_sels[0], offset=0, length=32, repeat=1),
        lr.ByteRun(selector=cold_sels[0], offset=0, length=32, repeat=1),
        lr.ByteRun(selector=extra_sel, offset=0, length=32, repeat=1),
    ] * 400
    fork_trace = lr.TraceRecord(
        diagnostic_image_sha256="e" * 64,
        workload_id="w_fork",
        sampling_method="ordered",
        rate_hz=1,
        lost_events=lr.LostEvents(),
        symbols=(),
        spans=(),
        evidence_level="ordered",
        trace_source="armv7em_emulator",
        device_validated=True,
        has_device_observation=True,
        simulator_self_check_only=False,
        control_flow_matched=True,
        render_output_matched=True,
        windows=(lr.FrameTraceWindow(frame=2, anchor_us=56_000.0, runs=tuple(fork_runs)),),
    )

    ash_runs = [
        lr.ByteRun(selector=hot_sels[2], offset=0, length=32, repeat=1),
        lr.ByteRun(selector=hot_sels[3], offset=0, length=32, repeat=1),
    ] * 20
    ash_trace = replace(
        fork_trace,
        workload_id="w_ash",
        windows=(lr.FrameTraceWindow(frame=2, anchor_us=52_000.0, runs=tuple(ash_runs)),),
    )

    workloads = [
        ls.SearchWorkload(
            workload_id="w_fork",
            effect="ForkFest",
            trace=fork_trace,
            anchor_peak_us=56_000.0,
            allowances_us={"reference": 200, "last_qualified": 200, "fixed_baseline": 200},
            control_peaks_us={"reference": 56_000.0, "last_qualified": 56_000.0, "fixed_baseline": 56_000.0},
            predecessor="boot",
        ),
        ls.SearchWorkload(
            workload_id="w_ash",
            effect="AshCloud",
            trace=ash_trace,
            anchor_peak_us=52_000.0,
            allowances_us={"reference": 200, "last_qualified": 200, "fixed_baseline": 200},
            control_peaks_us={"reference": 52_000.0, "last_qualified": 52_000.0, "fixed_baseline": 52_000.0},
            predecessor="ForkFest",
        ),
    ]

    policy_dict = two_effect_policy("pipeline-test-v1", {"w_fork": {"*": 200}, "w_ash": {"*": 200}}) | {
        "repeat_count": 1,
        "require_placement_reference": True,
    }
    return ref_state, manifest, workloads, policy_dict


def _write_sweep_logs(
    evidence_dir: Path,
    *,
    commit_sha: str,
    draw_fork: int,
    draw_ash: int,
    hex_bytes: bytes,
    tag: str,
) -> tuple[dict[str, Any], list[Path]]:
    build_meta = {"commit": commit_sha, "key": tag}
    artifacts = {"hex": hex_bytes, "elf": b"elf-" + hex_bytes, "map": b"map-" + hex_bytes}
    log_paths = write_sweep_dir(evidence_dir, build_meta, (draw_fork, draw_ash), artifacts, tag=tag)
    return build_meta, log_paths


def _hypothetical_trace(
    base: lr.TraceRecord, workload_id: str, windows: tuple[lr.FrameTraceWindow, ...],
) -> lr.TraceRecord:
    """Return an emulator trace of `base` without device validation."""
    return replace(
        base,
        workload_id=workload_id,
        sampling_method="unicorn_cortex_m7_block",
        rate_hz=600_000_000,
        spans=(),
        device_validated=False,
        has_device_observation=False,
        control_flow_matched=False,
        render_output_matched=False,
        unknowns=("hypothetical_stream",),
        windows=windows,
    )


class PipelineCase(TempDirCase):
    def setUp(self) -> None:
        super().setUp()
        self.tmp = self.root
        self.tree_sha = "a" * 40
        self.commit_sha = "b" * 40
        self.ref_state, self.manifest, self.workloads, self.policy_dict = (
            _make_conflict_zones_and_workloads()
        )
        self.policy_path = self.tmp / "policy.json"
        self.policy_path.write_text(json.dumps(self.policy_dict, indent=2) + "\n", encoding="utf-8")
        self.winner_ids: dict[str, str] = {}
        self.ref_image = lr.ImageRecord(
            source_tree=self.tree_sha,
            source_commit=self.commit_sha,
            toolchain="arm-none-eabi-gcc",
            flags=(),
            object_digests={
                sel: str(ent["sha256"]) for sel, ent in self.manifest["inputs"].items()
            },
            playlist=("ForkFest", "AshCloud"),
            recipe={"schema": 1, "inputs": {}, "intervals": []},
            recipe_status="applied",
            elf_sha256=hashlib.sha256(b"baseline-elf").hexdigest(),
            map_sha256=hashlib.sha256(b"baseline-map").hexdigest(),
            hex_sha256=hashlib.sha256(b"baseline-hex").hexdigest(),
            manifest_sha256=lr.record_digest(self.manifest),
        )

    def _build_hooks(
        self,
        *,
        fail_relink_on_nth: int | None = None,
        fail_measure_on_nth: int | None = None,
        supply_workloads: bool = True,
        control_log_tag: bytes = b"ctrl-log",
    ) -> tuple[lp.PipelineHooks, dict[str, Any]]:
        counts: dict[str, Any] = {
            "build": 0,
            "ref_state": 0,
            "relink": {},
            "relink_total": 0,
            "measure": {},
            "measure_total": 0,
            "qualify": 0,
        }

        def git_state_fn(_root: Path) -> tuple[str, str]:
            return self.tree_sha, self.commit_sha

        def build_and_audit_fn(_cfg: lp.PipelineConfig, _state_dir: Path) -> lp.BuildAuditResult:
            counts["build"] += 1
            image_dir = self.tmp / "image"
            image_dir.mkdir(exist_ok=True)
            (image_dir / "firmware.hex").write_bytes(b"baseline-hex")
            return lp.BuildAuditResult(
                image_dir=image_dir,
                image_record=replace(self.ref_image, source_tree=self.tree_sha, source_commit=self.commit_sha),
                manifest=dict(self.manifest),
                audit_diff={"full_roster": False, "affected": ["ForkFest"]} if _cfg.baseline_manifest else None,
                affected=("ForkFest", "AshCloud"),
            )

        def load_ref_fn(_ba: lp.BuildAuditResult, _cfg: lp.PipelineConfig) -> lref.ReferenceState:
            counts["ref_state"] += 1
            return self.ref_state

        def relink_fn(
            cand_id: str,
            recipe: dict[str, Any],
            ba: lp.BuildAuditResult,
            _state_dir: Path,
        ) -> lp.RelinkArtifact:
            counts["relink"][cand_id] = counts["relink"].get(cand_id, 0) + 1
            counts["relink_total"] += 1
            if fail_relink_on_nth is not None and counts["relink_total"] == fail_relink_on_nth:
                raise RuntimeError(f"simulated crash during relink of {cand_id}")

            resolved = lref.resolve_recipe_against_reference(self.ref_state, recipe)
            fin_manifest = json.loads(json.dumps(ba.manifest))
            for sel, (addr, size) in resolved.placement.items():
                if sel in fin_manifest["inputs"]:
                    entry = fin_manifest["inputs"][sel]
                    if entry["address"] != addr:
                        entry["sha256"] = hashlib.sha256(f"{sel}@{addr:#x}".encode()).hexdigest()
                    entry.update(address=addr, size=size)

            hex_blob = f"winner-{cand_id}".encode("utf-8")
            fin_hex = hashlib.sha256(hex_blob).hexdigest()
            self.winner_ids[fin_hex] = cand_id
            fin_img = replace(
                ba.image_record,
                recipe=dict(recipe),
                recipe_status="applied",
                elf_sha256=hashlib.sha256(b"elf-" + hex_blob).hexdigest(),
                map_sha256=hashlib.sha256(b"map-" + hex_blob).hexdigest(),
                hex_sha256=fin_hex,
                manifest_sha256=lr.record_digest(fin_manifest),
            )
            return lp.RelinkArtifact(finalist_image=fin_img, finalist_manifest=fin_manifest)

        def control_runs_fn(
            ba: lp.BuildAuditResult,
            _policy: lq.EvaluationPolicy,
        ) -> dict[str, list[lq.HardwareRun]]:
            ctrl = lq.HardwareRun(
                source_sha=ba.image_record.source_commit,
                hex_sha256=ba.image_record.hex_sha256,
                slots=(
                    make_slot("ForkFest", 0, "boot", end_frame=3, default_us=56_000),
                    make_slot("AshCloud", 1, "ForkFest", end_frame=3, default_us=52_000),
                ),
                port="COM3",
                board_serial="SER-1",
                log_sha256=hashlib.sha256(control_log_tag).hexdigest(),
                raw_payload_sha256=hashlib.sha256(b"ctrl-payload").hexdigest(),
            )
            return {name: [ctrl] for name in lq.REQUIRED_CONTROLS}

        def measure_workload_fn(
            finalist: lq.ShortlistFinalist,
            workload: lq.ProtectedWorkload,
            ba: lp.BuildAuditResult,
            state_dir: Path,
        ) -> list[lq.HardwareRun]:
            key = f"{finalist.candidate_id}::{workload.workload_id}"
            counts["measure"][key] = counts["measure"].get(key, 0) + 1
            counts["measure_total"] += 1
            if fail_measure_on_nth is not None and counts["measure_total"] == fail_measure_on_nth:
                raise RuntimeError(f"simulated crash measuring {key}")

            sel_dir = state_dir / "selection_logs" / finalist.candidate_id / workload.workload_id
            hex_blob = f"winner-{finalist.candidate_id}".encode("utf-8")
            _, logs = _write_sweep_logs(
                sel_dir,
                commit_sha=ba.image_record.source_commit,
                draw_fork=54_500,
                draw_ash=51_900,
                hex_bytes=hex_blob,
                tag=f"select-{finalist.candidate_id}-{workload.workload_id}",
            )
            run = lq.HardwareRun(
                source_sha=ba.image_record.source_commit,
                hex_sha256=finalist.hex_sha256,
                slots=(
                    make_slot("ForkFest", 0, "boot", end_frame=3, default_us=54_500),
                    make_slot("AshCloud", 1, "ForkFest", end_frame=3, default_us=51_900),
                ),
                port="COM3",
                board_serial="SER-1",
                log_sha256=qp.digest(logs[0]),
                raw_payload_sha256=lq.raw_payload_digest(logs[0].read_text(encoding="utf-8")),
                receipt_sha256=qp.digest(logs[0].with_suffix(".run.log")),
                log_path=logs[0],
            )
            return [run]

        def qualify_fn(
            challenge: lq.FrozenChallenge,
            ba: lp.BuildAuditResult,
            evidence_dir: Path,
            _ports: tuple[str, str],
        ) -> lp.QualificationArtifact:
            counts["qualify"] += 1
            winner_id = self.winner_ids[challenge.winner_hex_sha256]
            hex_blob = f"winner-{winner_id}".encode("utf-8")
            build_meta, _ = _write_sweep_logs(
                evidence_dir,
                commit_sha=ba.image_record.source_commit,
                draw_fork=54_480 - counts["qualify"],
                draw_ash=51_890 - counts["qualify"],
                hex_bytes=hex_blob,
                tag=f"accept-fresh-{counts['qualify']}",
            )

            cand_run = lq.HardwareRun(
                source_sha=ba.image_record.source_commit,
                hex_sha256=challenge.winner_hex_sha256,
                slots=(
                    make_slot("ForkFest", 0, "boot", end_frame=3, default_us=54_500),
                    make_slot("AshCloud", 1, "ForkFest", end_frame=3, default_us=51_900),
                ),
                port="COM3",
                board_serial="SER-1",
            )
            ctrl_runs = control_runs_fn(ba, lq.EvaluationPolicy("p", (), {}, {}))
            return lp.QualificationArtifact(
                evidence_dir=evidence_dir,
                build_meta=build_meta,
                candidate_runs=(cand_run,),
                control_runs=ctrl_runs,
            )

        hooks = lp.PipelineHooks(
            git_state_fn=git_state_fn,
            build_and_audit_fn=build_and_audit_fn,
            load_reference_state_fn=load_ref_fn,
            relink_fn=relink_fn,
            control_runs_fn=control_runs_fn,
            measure_workload_fn=measure_workload_fn,
            qualify_fn=qualify_fn,
            workloads_override=self.workloads if supply_workloads else None,
        )
        return hooks, counts

    def _full_config(self, state_dir: Path | None, **overrides: Any) -> lp.PipelineConfig:
        settings: dict[str, Any] = {
            "repo_root": TOOLS.parent,
            "state_dir": state_dir,
            "policy_path": self.policy_path,
            "solver": "local",
            "seeds": (1, 2),
            "max_candidates": 24,
            "shortlist_size": 2,
        }
        settings.update(overrides)
        return lp.PipelineConfig(**settings)

    def _edited(self, *names: str, digest: str = "f" * 64) -> Any:
        """Patch source digests as if the files called `names` were edited."""
        original = lp.lc.file_digest
        return mock.patch.object(
            lp.lc, "file_digest", side_effect=lambda path: digest if path.name in names else original(path))

    def _stage3(self, outcome: lp.PipelineOutcome) -> dict[str, Any]:
        return json.loads(outcome.checkpoint_path.read_bytes())["stages"]["traces_and_floors"]

    def _adaptive_fixture(self) -> tuple[lp.PipelineConfig, lp.PipelineHooks, list]:
        state_dir = self.tmp / "opt" / "adaptive"
        hooks, _ = self._build_hooks(supply_workloads=False)
        observations = self.tmp / "observations.json"
        observations.write_text(json.dumps({
            wl.workload_id: {
                "frames": {
                    str(f): {"anchor_us": wl.anchor_peak_us - delta}
                    for f, delta in [(2, 0), (3, 100), (4, 100), (5, 2000)]
                },
                "predecessor": wl.predecessor, "complete": True,
            }
            for wl in self.workloads
        }), encoding="utf-8")
        calls = []

        def trace(effect, slot, build, frames):
            calls.append((effect, tuple(frames)))
            base = self.workloads[slot].trace
            return replace(base, windows=tuple(replace(base.windows[0], frame=f) for f in frames))

        hooks.trace_effect_fn = trace
        cfg = self._full_config(
            state_dir, dry_run=True, trace_frames=(2,), adaptive_coverage=True,
            device_observations_path=observations, max_candidates=12, seeds=(1,),
        )
        return cfg, hooks, calls


class AdaptiveCoverageTests(PipelineCase):
    def _coverage(self, cfg: lp.PipelineConfig) -> dict[str, Any]:
        """Read the coverage state that a run of `cfg` saved."""
        return json.loads((cfg.state_dir / "coverage.json").read_text(encoding="utf-8"))

    def test_preset_guard_budget_resume_and_failure_replanning(self):
        cfg, hooks, calls = self._adaptive_fixture()
        path = self.tmp / "phases.csv"
        path.write_text(
            "effect,preset_index,phase,first,last\n"
            "ForkFest,0,dwell,2,4\nForkFest,1,transition,5,5\nAshCloud,0,dwell,2,5\n",
            encoding="utf-8",
        )
        audit = self.tmp / "audit.json"
        report = {"baseline_hex": hashlib.sha256(b"baseline-hex").hexdigest(),
                  "retrace_frames": {"AshCloud": [5]}}
        audit.write_text(json.dumps(dict(report, report_sha256=lr.record_digest(report))))
        cfg = replace(cfg, adaptive_coverage=False, coverage_phases=path, coverage_failures=audit,
                      coverage_bins=0, coverage_frames=1, coverage_rounds=1)
        result = lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
        self.assertEqual(result.status, "blocked")
        state = self._coverage(cfg)
        self.assertEqual(state["status"], "incomplete")
        self.assertEqual({r["trigger"] for r in state["requests"]}, {"transition:1", "measured_regression"})
        self.assertEqual(len(calls), 4)
        cfg = replace(cfg, coverage_rounds=6)
        self.assertEqual(lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO()).status, "dry_run_ready")
        for effect in ("ForkFest", "AshCloud"):
            self.assertEqual(sorted(f for name, (f,) in calls if name == effect), [2, 3, 4, 5])
        report["retrace_frames"]["AshCloud"].append(4)
        audit.write_text(json.dumps(dict(report, report_sha256=lr.record_digest(report))))
        lp.run_pipeline(replace(cfg, coverage_rounds=0), hooks=hooks, stream=io.StringIO())
        updated = self._coverage(cfg)
        self.assertNotEqual(updated["identity"], state["identity"])
        self.assertIn([4, "measured_regression"], updated["contexts"]["w_ash"]["required_frames"])

    def test_allow_gated_change_resets_the_coverage_rounds(self):
        cfg, hooks, _ = self._adaptive_fixture()
        states = []
        for allow_gated in (cfg.allow_gated, not cfg.allow_gated):
            lp.run_pipeline(replace(cfg, allow_gated=allow_gated), hooks=hooks, stream=io.StringIO())
            states.append(self._coverage(cfg))
        self.assertNotEqual(states[0]["identity"], states[1]["identity"])
        self.assertEqual([state["rounds"] for state in states], [states[0]["rounds"]] * 2)

    def test_adaptive_saved_profile_supplies_wraparound_predecessor_for_loaded_traces(self):
        slots = (
            make_slot("AshCloud", 1, "boot", end_frame=3, default_us=52000),
            make_slot("ForkFest", 0, "AshCloud", end_frame=3, default_us=56000),
        )
        run = lq.HardwareRun(self.commit_sha, self.ref_image.hex_sha256, slots)
        build = lp.BuildAuditResult(self.tmp, self.ref_image, self.manifest)
        cfg = self._full_config(self.tmp, policy_path=None, profile_path=self.tmp, adaptive_coverage=True)
        workloads = [replace(wl, predecessor=slots[1 - i].observed_predecessor)
                     for i, wl in enumerate(self.workloads)]
        policy = lp._build_default_policy(cfg, self.ref_image.playlist, workloads)
        model = lr.ModelRecord.from_dict(json.loads(layout_calibration.DEFAULT_MODEL.read_text(encoding="utf-8")))
        with mock.patch.object(lp, "_find_matching_sweep_logs", return_value=[run]) as read:
            state, _ = lp._start_coverage(
                cfg, {"key": "test", "base_floors": {}}, policy, workloads, build, model, self.tmp,
            )
        read.assert_called_once_with(self.tmp, self.ref_image.hex_sha256, self.ref_image.playlist)
        fork = state["contexts"]["w_fork"]
        self.assertTrue(fork["observed"])
        self.assertFalse(fork["incomplete"])
        self.assertEqual(fork["warm_predecessor_id"], "w_ash")
        self.assertEqual(fork["timings"], {"2": 56000, "3": 56000})

    def test_coverage_checks_the_playlist_slot_of_loaded_traces(self) -> None:
        cfg, _, _ = self._adaptive_fixture()
        build = lp.BuildAuditResult(self.tmp, self.ref_image, self.manifest)
        policy = lp._build_default_policy(cfg, self.ref_image.playlist, self.workloads)
        moved = replace(policy, workloads=tuple(replace(w, slot_index=w.slot_index + 1) for w in policy.workloads))
        for spec, incomplete in ((policy, False), (moved, True)):
            state, _ = lp._start_coverage(cfg, {"key": "test", "base_floors": {}}, spec, self.workloads, build,
                                          lr.ModelRecord(), self.tmp)
            self.assertEqual(bool(state["contexts"]["w_fork"].get("incomplete")), incomplete)

    def test_expanded_coverage_preserves_supplied_warmup_lines(self) -> None:
        cfg, hooks, _ = self._adaptive_fixture()
        fork, ash = self.workloads
        placement = lm.incumbent_placement(self.manifest)
        warmup = tuple(lm.resolve_run_lines(fork.trace.windows[0].runs[:1], placement))
        hooks.workloads_override = [replace(fork, warmup_lines=warmup), ash]
        lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())

        ctx = self._coverage(cfg)["contexts"][fork.workload_id]
        merged = at.read_trace_record(Path(ctx["path"]))
        self.assertGreater(len(merged.windows), len(fork.trace.windows))
        model = lr.ModelRecord.from_dict(json.loads(layout_calibration.DEFAULT_MODEL.read_bytes()))
        expected = lm.trace_floor(
            merged, placement, model.active_policy, model.upper_refill_cost_us(), warmup_lines=warmup,
        )
        floors = json.loads((cfg.state_dir / lp.FLOORS_FILE).read_bytes())["floors"]
        self.assertEqual(floors[fork.workload_id], expected)

    def test_adaptive_capture_resumes_without_repeating_completed_windows(self) -> None:
        cfg, hooks, calls = self._adaptive_fixture()
        capture = hooks.trace_effect_fn

        def interrupt(effect, slot, build, frames):
            if len(calls) == 3:
                raise RuntimeError("interrupted")
            return capture(effect, slot, build, frames)

        hooks.trace_effect_fn = interrupt
        with self.assertRaisesRegex(RuntimeError, "interrupted"):
            lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
        hooks.trace_effect_fn = capture
        resumed = lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
        state = self._coverage(cfg)
        self.assertEqual(resumed.status, "dry_run_ready", state)
        self.assertEqual(state["status"], "converged")
        self.assertTrue(all(r["status"] == "certified" for r in state["requests"]))
        self.assertEqual(len(calls), 4)
        for ctx in state["contexts"].values():
            self.assertEqual(ctx["certified"], [2, 3, 4, 5])
        self.assertEqual(state["contexts"]["w_ash"]["warm_predecessor_id"], "w_fork")
        self.assertIn("reference", state["replay_peaks"])
        lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
        self.assertEqual(len(calls), 4)

    def test_rebuilt_traces_discard_the_expanded_coverage(self) -> None:
        cfg, hooks, calls = self._adaptive_fixture()
        for options, traces in (({}, 4), ({}, 4), ({"rebuild": ("search",)}, 4), ({"rebuild": ("traces",)}, 8),
                                ({"no_cache": True}, 12)):
            with self.subTest(options=options):
                outcome = lp.run_pipeline(replace(cfg, **options), hooks=hooks, stream=io.StringIO())
                self.assertEqual(outcome.status, "dry_run_ready")
                self.assertEqual(self._coverage(cfg)["status"], "converged")
                self.assertEqual(len(calls), traces)

    def test_adaptive_passes_share_fresh_baseline(self) -> None:
        cfg, hooks, calls = self._adaptive_fixture()
        cfg = replace(cfg, dry_run=False, no_cache=True)
        build = hooks.build_and_audit_fn(cfg, cfg.state_dir)
        controls = hooks.control_runs_fn(build, None)
        hooks.control_runs_fn = None
        with mock.patch.object(lp, "_default_baseline_runs", return_value=controls["reference"]) as capture:
            lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
        capture.assert_called_once()
        self.assertTrue(capture.call_args.kwargs["force_fresh"])
        self.assertEqual(len(calls), 4)

    def test_coverage_reports_one_live_limit_crossing_per_replay(self) -> None:
        cfg = self._full_config(self.tmp)
        hooks, _ = self._build_hooks()
        build = hooks.build_and_audit_fn(cfg, self.tmp)
        model = lr.ModelRecord.from_dict(json.loads(layout_calibration.DEFAULT_MODEL.read_bytes()))
        workload = self.workloads[0]
        peaks = {workload.workload_id: lm.QUALIFICATION_LIMIT_US}
        entries = [{"candidate_id": "trial", "peaks": peaks, "recipe_path": self.policy_path,
                    "predicted_placement": {}}]
        for reference in (workload.anchor_peak_us, lm.QUALIFICATION_LIMIT_US):
            state = {"contexts": {}, "requests": [], "revision": "r", "status": "new", "rounds": 0}
            trial = replace(workload, control_peaks_us={"reference": reference}, allowances_us=10_000)
            with (
                mock.patch.object(cov, "plan", return_value=({}, [])),
                mock.patch.object(cov, "replay_peaks", return_value={"trial": peaks}),
            ):
                lp._advance_coverage(cfg, hooks, self.tmp, build, [trial], model, state, entries, io.StringIO())
            self.assertEqual(len(state["missing"]), 1)
            self.assertIn("live limit", state["missing"][0])

    def test_adaptive_cap_reports_open_peaks_before_device_selection(self) -> None:
        cfg, hooks, calls = self._adaptive_fixture()
        outcome = lp.run_pipeline(replace(cfg, coverage_rounds=0), hooks=hooks, stream=io.StringIO())
        state = self._coverage(cfg)
        self.assertEqual(outcome.status, "blocked")
        self.assertEqual(state["status"], "incomplete")
        self.assertIn("w_fork", state["unresolved"])
        table = lp.format_status_table(json.loads(outcome.checkpoint_path.read_bytes()), cfg.state_dir)
        self.assertIn("coverage.json", table)
        self.assertIn("--coverage-rounds", table)
        self.assertNotIn("--traces", table)
        self.assertEqual(len(calls), 2)
        resumed = lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
        self.assertEqual(resumed.status, "dry_run_ready")
        self.assertEqual(len(calls), 4)

    def test_adaptive_coverage_converges_on_its_last_allowed_round(self) -> None:
        cfg, hooks, _ = self._adaptive_fixture()
        outcome = lp.run_pipeline(replace(cfg, coverage_rounds=1), hooks=hooks, stream=io.StringIO())
        state = self._coverage(cfg)
        self.assertEqual(outcome.status, "dry_run_ready", state)
        self.assertEqual((state["status"], state["rounds"]), ("converged", 1))

    def test_adaptive_missing_observed_predecessor_cannot_converge(self) -> None:
        cfg, hooks, _ = self._adaptive_fixture()
        path = cfg.device_observations_path
        observations = json.loads(path.read_text(encoding="utf-8"))
        del observations["w_ash"]["predecessor"]
        path.write_text(json.dumps(observations), encoding="utf-8")
        outcome = lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
        state = self._coverage(cfg)
        self.assertEqual(outcome.status, "blocked")
        self.assertIn("w_ash", state["missing"])

    def test_adaptive_one_frame_budget_preserves_ties_and_neighbors(self) -> None:
        cfg, hooks, calls = self._adaptive_fixture()
        cfg = replace(cfg, coverage_frames=1, coverage_rounds=6)
        outcome = lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
        state = self._coverage(cfg)
        self.assertEqual(outcome.status, "dry_run_ready", state)
        self.assertTrue(all(len(frames) == 1 for _, frames in calls))
        for effect in ("ForkFest", "AshCloud"):
            self.assertEqual(sorted(f for name, (f,) in calls if name == effect), [2, 3, 4, 5])

    def test_adaptive_round_schedules_the_whole_frame_budget(self) -> None:
        cfg, hooks, _ = self._adaptive_fixture()
        build = hooks.build_and_audit_fn(cfg, self.tmp)
        wid = self.workloads[0].workload_id
        wanted = {frame: "binding" for frame in range(2, 47)}
        state = {"contexts": {wid: {"predecessor": "boot"}}, "requests": [], "revision": "r",
                 "status": "new", "rounds": 0}
        with (
            mock.patch.object(cov, "plan", return_value=({wid: wanted}, [])),
            mock.patch.object(lp, "_expand_coverage"),
        ):
            lp._advance_coverage(replace(cfg, coverage_frames=40), hooks, self.tmp, build, self.workloads,
                                 lr.ModelRecord(), state, [], io.StringIO())
        self.assertEqual([r["frame"] for r in state["requests"]], list(range(2, 42)))
        self.assertEqual(state["contexts"][wid]["deferred"], list(range(42, 47)))

    def test_adaptive_rejection_preserves_untraced_bound(self) -> None:
        cfg, hooks, _ = self._adaptive_fixture()
        capture = hooks.trace_effect_fn

        def invalid(effect, slot, build, frames):
            result = capture(effect, slot, build, frames)
            return replace(result, diagnostic_image_sha256="a" * 64) if 2 not in frames else result

        hooks.trace_effect_fn = invalid
        for rounds in (1, 4):
            with self.subTest(rounds=rounds):
                run = replace(cfg, coverage_rounds=rounds, state_dir=self.tmp / "opt" / f"rejected{rounds}")
                outcome = lp.run_pipeline(run, hooks=hooks, stream=io.StringIO())
                state = self._coverage(run)
                self.assertEqual(outcome.status, "blocked")
                self.assertTrue(all(r["status"] == "rejected" for r in state["requests"]))
                frames = [(r["workload_id"], r["frame"]) for r in state["requests"]]
                self.assertCountEqual(frames, set(frames))
                self.assertIn("w_fork", state["missing"])
                context = state["contexts"]["w_fork"]
                self.assertEqual(cov.untraced_peak(context["timings"], context["certified"]), 55900)


class LayoutPipelineTests(PipelineCase):
    def test_trace_directory_preserves_indexed_transition_and_warmup(self) -> None:
        traces = self.tmp / "traces"
        traces.mkdir()
        path = traces / "w_ash.json"
        path.write_text(json.dumps(self.workloads[1].trace.to_dict()), encoding="utf-8")
        index = self.tmp / "traces_index.json"
        index.write_text(json.dumps({"workloads": [{
            "workload_id": "w_ash", "effect": "AshCloud", "trace_path": str(path),
            "warmup_frame": 2, "warmup_path": str(path),
            "calibrated": True, "is_transition": True, "allowances_us": {"*": 200},
        }]}), encoding="utf-8")
        self.assertEqual(lp.load_workloads_from_path(traces), lp.load_workloads_from_path(index))
        path.unlink()
        with self.assertRaisesRegex(FileNotFoundError, "missing indexed trace"):
            lp.load_workloads_from_path(traces)

    def test_trace_directory_rejects_the_index_of_a_sibling(self) -> None:
        traces, coverage = self.tmp / "traces", self.tmp / "coverage"
        for folder in (traces, coverage):
            folder.mkdir()
            at.write_trace_json(folder / "w_ash.json", self.workloads[1].trace.to_dict())
        index = self.tmp / "traces_index.json"
        index.write_text(json.dumps({"workloads": [{
            "workload_id": "w_ash", "effect": "AshCloud", "trace_path": str(traces / "w_ash.json"),
        }]}), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "traces_index.json.*coverage"):
            lp.load_workloads_from_path(coverage)
        for path in (traces, index):
            self.assertEqual([w.workload_id for w in lp.load_workloads_from_path(path)], ["w_ash"])

    def test_trace_directory_names_the_files_it_does_not_use(self) -> None:
        traces, index = self.tmp / "traces", self.tmp / "traces_index.json"
        traces.mkdir()
        for name, workload in (("w_ash.json", self.workloads[1]), ("added.json.gz", self.workloads[0])):
            at.write_trace_json(traces / name, workload.trace.to_dict())
        (traces / "notes.json").write_text("{}", encoding="utf-8")
        for indexed, unused, loaded in ((True, {"added.json.gz", "notes.json"}, 1), (False, {"notes.json"}, 2)):
            index.unlink(missing_ok=True)
            if indexed:
                index.write_text(json.dumps({"workloads": [{
                    "workload_id": "w_ash", "effect": "AshCloud", "trace_path": str(traces / "w_ash.json"),
                }]}), encoding="utf-8")
            with self.subTest(indexed=indexed), mock.patch.object(sys, "stderr", io.StringIO()) as errors:
                self.assertEqual(len(lp.load_workloads_from_path(traces)), loaded)
                self.assertEqual({p.name for p in traces.iterdir() if p.name in errors.getvalue()}, unused)

    def test_trace_directory_rejects_a_workload_repeated_across_files(self) -> None:
        traces = self.tmp / "traces"
        traces.mkdir()
        trace = self.workloads[1].trace.to_dict()
        at.write_trace_json(traces / "a.json", trace)
        for name, data in (
            ("b.json.gz", trace),
            ("index.json", {"workloads": [{"workload_id": "w_ash", "trace_path": str(traces / "a.json")}]}),
        ):
            at.write_trace_json(traces / name, data)
            with self.subTest(name), self.assertRaisesRegex(ValueError, f"{name}: a.json already holds workload w_ash"):
                lp.load_workloads_from_path(traces)
            (traces / name).unlink()
        self.assertEqual([w.workload_id for w in lp.load_workloads_from_path(traces)], ["w_ash"])

    def _stamp_traces(self, elf_sha256: str) -> None:
        self.workloads = [
            replace(wl, trace=replace(wl.trace, diagnostic_image_sha256=elf_sha256)) for wl in self.workloads
        ]

    def test_supplied_traces_must_match_the_linked_image(self) -> None:
        elf = self.ref_image.elf_sha256
        hooks, _ = self._build_hooks(supply_workloads=False)
        trace_path, warmup, index = (self.tmp / name for name in ("fork.json", "warmup.json", "index.json"))
        entry = {"effect": "ForkFest", "workload_id": "w_fork", "trace_path": str(trace_path),
                 "warmup_path": str(warmup), "warmup_frame": 2}
        index.write_text(json.dumps({"workloads": [entry]}), encoding="utf-8")
        trace = self.workloads[0].trace
        cases = {"inline": (trace_path, "a" * 64, elf), "indexed": (index, "a" * 64, elf),
                 "warmup": (index, elf, "a" * 64), "matching": (index, elf, elf)}
        for name, (path, image, warmup_image) in cases.items():
            with self.subTest(name):
                at.write_trace_json(trace_path, replace(trace, diagnostic_image_sha256=image).to_dict())
                at.write_trace_json(warmup, replace(trace, diagnostic_image_sha256=warmup_image).to_dict())
                cfg = self._full_config(self.tmp / "opt" / name, dry_run=True, traces_path=path, policy_path=None,
                                        seeds=(1,), max_candidates=12)
                if name == "matching":
                    lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
                    continue
                with self.assertRaisesRegex(ValueError, "w_fork: trace image"):
                    lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())

    def test_supplied_traces_exclude_the_tracing_options(self) -> None:
        hooks, counts = self._build_hooks()
        cfg = self._full_config(self.tmp / "opt" / "conflict", dry_run=True, traces_path=self.tmp)
        for flag, options in (
            ("--effects", {"effects": ("ForkFest",)}),
            ("--trace-frames", {"trace_frames": (2,)}),
            ("--device-observations", {"device_observations_path": self.policy_path}),
            ("a CSV --profile", {"profile_path": self.tmp / "peaks.CSV"}),
            ("--rebuild traces", {"rebuild": ("traces",)}),
            ("--rebuild render_hashes", {"rebuild": ("render_hashes",)}),
        ):
            with self.subTest(flag), self.assertRaisesRegex(ValueError, f"--traces.*{flag}"):
                lp.run_pipeline(replace(cfg, **options), hooks=hooks, stream=io.StringIO())
        self.assertEqual(counts["build"], 0)
        adaptive = replace(cfg, device_observations_path=self.policy_path, adaptive_coverage=True)
        log = replace(cfg, profile_path=self.tmp / "sweep.log")
        retraced = replace(cfg, rebuild=("traces", "render_hashes"), adaptive_coverage=True)
        with mock.patch.object(lp, "_run_pipeline_pass", return_value=mock.Mock(status="done")) as run:
            for accepted in (adaptive, log, retraced):
                lp.run_pipeline(accepted, hooks=hooks, stream=io.StringIO())
        self.assertEqual(run.call_count, 3)

    def test_supplied_observations_exclude_rebuilt_render_hashes(self) -> None:
        cfg = self._full_config(self.tmp / "opt" / "observed", rebuild=("render_hashes",),
                                device_observations_path=self.policy_path)
        with self.assertRaisesRegex(ValueError, "--device-observations.*--rebuild render_hashes"):
            lp.run_pipeline(cfg, stream=io.StringIO())

    def test_missing_traces_path_is_named(self) -> None:
        hooks, _ = self._build_hooks(supply_workloads=False)
        missing = self.tmp / "mistyped"
        cfg = self._full_config(self.tmp / "opt" / "mistyped", dry_run=True, traces_path=missing)
        with self.assertRaisesRegex(FileNotFoundError, "mistyped"):
            lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())

    def test_stage3_recomputes_floors_when_indexed_files_change(self) -> None:
        self._stamp_traces(self.ref_image.elf_sha256)
        index = self.tmp / "traces_index.json"
        warmup = self.tmp / "warmup.json"
        entries = []
        for wl in self.workloads:
            path = self.tmp / f"{wl.effect}.json"
            at.write_trace_json(path, wl.trace.to_dict())
            entries.append({
                "effect": wl.effect, "workload_id": wl.workload_id, "trace_path": str(path),
                "anchor_peak_us": wl.anchor_peak_us, "predecessor": wl.predecessor,
            })
        entries[0].update(warmup_path=str(warmup), warmup_frame=2)
        index.write_text(json.dumps({"workloads": entries}), encoding="utf-8")
        hooks, _ = self._build_hooks(supply_workloads=False)
        cfg = self._full_config(
            self.tmp / "opt" / "indexed", dry_run=True, traces_path=index, seeds=(1,), max_candidates=12,
        )

        def refills():
            outcome = lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
            self.assertEqual(outcome.status, "dry_run_ready")
            floors = json.loads((cfg.state_dir / "floors.json").read_bytes())["floors"]
            return floors["w_fork"]["two_way_refills"]

        trace = self.workloads[0].trace
        window = trace.windows[0]
        at.write_trace_json(warmup, self.workloads[1].trace.to_dict())
        initial = refills()
        expanded = replace(trace, windows=(window, replace(window, frame=3)))
        at.write_trace_json(Path(entries[0]["trace_path"]), expanded.to_dict())
        self.assertEqual(refills(), 2 * initial)
        at.write_trace_json(warmup, replace(trace, windows=(replace(window, runs=window.runs[:1]),)).to_dict())
        self.assertEqual(refills(), 2 * (initial - 1))

    def test_floor_sums_the_refills_of_each_window(self) -> None:
        """Each window has independent compulsory refills."""
        trace = self.workloads[0].trace
        assert trace is not None
        augmented = replace(trace, windows=(trace.windows[0], replace(trace.windows[0], frame=3)))
        placement = self.ref_state.reference_placement
        one = lm.trace_floor(trace, placement, "round_robin", 1.0)
        two = lm.trace_floor(augmented, placement, "round_robin", 1.0)
        self.assertFalse(two["beats_fa_lru"])
        for name in ("accesses", "two_way_refills", "optimal_refills", "fa_lru_refills", "refills_above_floor"):
            self.assertEqual(two[name], 2 * one[name])

    def test_solver_flags_match_between_pipeline_and_offline_search(self) -> None:
        """Both entry points default to Schema 2 and accept the local solver."""
        cfg = lp.PipelineConfig(TOOLS.parent)
        for parser, base in (
            (lp.build_parser(), []),
            (lp.fl.build_parser(), ["search", "--input", "in.json", "--output-dir", "out"]),
        ):
            given = {k: v for k, v in vars(parser.parse_args(base)).items() if v is not None}
            defaults = lp.fl.solver_defaults() | given
            for key in ("solver", "max_added_padding_bytes", "cpsat_time_limit_s", "max_episodes_per_window",
                        "search_variant", "minimum_margin_us", "indexed_replay"):
                self.assertEqual(defaults[key], getattr(cfg, key))
            self.assertEqual(defaults["solver"], "cpsat")
            trial = parser.parse_args(base + [
                "--search-variant", "population", "--indexed-replay", "--minimum-margin-us", "25",
                "--elite-recipe", "pilot.json", "--candidate-log", "events.jsonl",
            ])
            self.assertEqual(trial.search_variant, "population")
            self.assertEqual(trial.minimum_margin_us, 25)
            self.assertTrue(trial.indexed_replay)
            self.assertEqual(trial.elite_recipe, [Path("pilot.json")])
            self.assertEqual(trial.candidate_log, Path("events.jsonl"))
            custom = parser.parse_args(base + [
                "--solver", "local", "--max-added-padding-bytes", "4096",
                "--cpsat-time-limit-s", "1.25", "--max-episodes-per-window", "250",
            ])
            self.assertEqual(custom.solver, "local")
            self.assertEqual(custom.max_added_padding_bytes, 4096)
            self.assertEqual(custom.cpsat_time_limit_s, 1.25)
            self.assertEqual(custom.max_episodes_per_window, 250)

    def test_extra_seeds_need_a_variant_with_local_moves(self) -> None:
        def seeds(*options: str) -> tuple[int, ...]:
            return lp._pipeline_config(lp.build_parser().parse_args(options)).seeds

        self.assertEqual(seeds(), (1, 2, 3))
        self.assertEqual(seeds("--search-variant", "population"), (1,))
        self.assertEqual(seeds("--search-variant", "population", "--seeds", "7"), (7,))
        with self.assertRaisesRegex(ValueError, "single seed"):
            seeds("--search-variant", "population", "--seeds", "1", "2")

    def test_cached_image_of_same_tree_pins_captures_to_head(self) -> None:
        image = self.tmp / "image"
        image.mkdir()
        for ext in ("elf", "map", "hex"):
            (image / f"firmware.{ext}").write_bytes(ext.encode())
        lp._write_candidate_fw_meta(
            image, key="baseline", source_tree=self.tree_sha, source_commit="d" * 40,
            build_log_text="", **qp.image_digests(image),
        )
        (image / lp.lc.MANIFEST_FILE).write_text(json.dumps(self.manifest), encoding="utf-8")
        (image / hl.RECIPE_STATUS_NAME).write_text("applied", encoding="utf-8")
        build = lp._phantasm_build(self.tmp)
        build.mkdir(parents=True)
        (build / "main.o").write_bytes(b"OBJ")
        cfg = lp.PipelineConfig(self.tmp, image_dir=image)
        with (
            mock.patch.object(lp, "_default_git_state", return_value=(self.tree_sha, self.commit_sha)),
            mock.patch.object(lp.layout_audit, "git", side_effect=[self.tree_sha, ""]),
            mock.patch.object(lp, "_ensure_probe"),
        ):
            record = lp._default_build_and_audit(cfg, self.tmp).image_record
        self.assertEqual(record.source_commit, self.commit_sha)
        self.assertEqual(record.source_tree, self.tree_sha)

    def test_missing_and_stale_probes_force_a_fresh_link(self) -> None:
        """Post-link output cannot substitute for a probe linked against the measured image."""
        cfg = lp.PipelineConfig(self.tmp)
        build = self.tmp / ".pio" / "build" / "phantasm"
        probe = build / "hot_layout" / "probe"
        probe.mkdir(parents=True)
        for ext in ("elf", "map", "hex"):
            (build / f"firmware.{ext}").write_bytes(b"incumbent")
        digest = hashlib.sha256(b"incumbent").hexdigest()
        with mock.patch.object(lp.subprocess, "run") as run:
            with self.assertRaisesRegex(lp.hl.LayoutError, "missing hot-layout probe"):
                lp._ensure_probe(cfg, digest)
            self.assertEqual(run.call_args.args[0],
                             ["bash", "tools/device_lock.sh", "tree", "pio", "run", "-e", "phantasm"])
            self.assertEqual(run.call_args.kwargs["env"]["HS_HOT_LAYOUT_FORCE_PROBE"], "1")
            for ext in ("elf", "map"):
                (probe / f"probe.{ext}").touch()
            self.assertEqual(lp._ensure_probe(cfg, digest), (probe / "probe.elf", probe / "probe.map"))
            self.assertEqual(run.call_count, 1)
            with self.assertRaisesRegex(lp.hl.LayoutError, "incumbent HEX"):
                lp._ensure_probe(cfg, "f" * 64)
            self.assertEqual(run.call_count, 2)

    def test_qualification_rejects_a_bad_clean_build_without_using_the_boards(self) -> None:
        cfg = self._full_config(self.tmp / "opt" / "clean_build", seeds=(1,), max_candidates=16, shortlist_size=1)
        hooks, _ = self._build_hooks()
        hooks.qualify_fn = None
        links = []

        def link(cand_id: str, recipe: dict[str, Any], build: lp.BuildAuditResult, state_dir: Path,
                 *_args: Any, clean: bool) -> lp.RelinkArtifact:
            links.append(clean)
            art = hooks.relink_fn(cand_id, recipe, build, state_dir)
            return replace(art, image_dir=self.tmp, failure_note=note,
                           finalist_image=replace(art.finalist_image, **image))

        for name, image, note, message in (
            ("failed link or gate", {}, "exit code 1", "clean qualification build failed: exit code 1"),
            ("another HEX", {"hex_sha256": "9" * 64}, None, "did not reproduce the selected image"),
            ("unapplied recipe", {"recipe_status": "reference layout, requalify"}, None,
             "did not reproduce the selected image"),
        ):
            with (
                self.subTest(name),
                mock.patch.object(lp, "_default_relink_finalist", side_effect=link),
                mock.patch.object(qp, "run_pair") as capture,
                mock.patch.object(lp, "_restore_baseline_boards") as restore,
                self.assertRaisesRegex(RuntimeError, message),
            ):
                lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
            capture.assert_not_called()
            restore.assert_not_called()
            self.assertFalse((cfg.state_dir / lp.WINNER_RECIPE_FILE).exists())
        self.assertEqual(links, [True] * 3)

    def test_qualification_reports_bad_candidate_and_control_sweeps(self) -> None:
        for ext in ("hex", "elf", "map"):
            (self.tmp / f"firmware.{ext}").write_bytes(b"winner")
        winner = hashlib.sha256(b"winner").hexdigest()
        challenge = lq.FrozenChallenge(winner, {}, self.tree_sha, self.commit_sha, self.ref_image.hex_sha256, "c" * 64)
        build = lp.BuildAuditResult(self.tmp, self.ref_image, self.manifest)

        candidate = lq.HardwareRun(self.commit_sha, winner, ())
        with (
            mock.patch.object(qp, "run_pair", side_effect=broken_sweep) as pair,
            mock.patch.object(lq, "parse_hardware_capture", side_effect=[ValueError("bad receipt"), candidate, candidate]),
        ):
            with self.assertRaisesRegex(RuntimeError, "full-sweep-com3.log.*bad receipt"):
                lp._default_qualify(challenge, self.tmp, build, self.tmp / "first", lp.DEFAULT_PORTS, ())
            self.assertEqual(pair.call_count, 1)
            with self.assertRaisesRegex(RuntimeError, "retry_control.*full-sweep-com3.log.*wrong HEX"):
                lp._default_qualify(challenge, self.tmp, build, self.tmp / "retry", lp.DEFAULT_PORTS, ())

    def test_fixed_ledger_survives_promotions_and_floor_removes_only_gain_target(self) -> None:
        """A floor workload keeps its fixed allowance across successive promotions."""
        cfg = lp.PipelineConfig(self.tmp)
        workloads = [
            ls.SearchWorkload("floor", "HyperLattice", anchor_peak_us=59_958),
            ls.SearchWorkload("target", "ForkFest", anchor_peak_us=59_000, predecessor="HyperLattice"),
            ls.SearchWorkload("fast", "AshCloud", anchor_peak_us=54_900, predecessor="ForkFest"),
        ]
        policy = lp._build_default_policy(cfg, tuple(w.effect for w in workloads), workloads)
        path = self.tmp / "baseline_ledger.json"
        for step in range(11):
            control = lq.HardwareRun(
                source_sha=str(step), hex_sha256=str(step), board_serial="A",
                slots=(
                    make_slot("HyperLattice", 0, "boot", end_frame=3, default_us=58_458 + step * 150),
                    make_slot("ForkFest", 1, "HyperLattice", end_frame=3, default_us=59_000),
                    make_slot("AshCloud", 2, "ForkFest", end_frame=3, default_us=48_000 + step * 690),
                ),
            )
            fixed = lp._fixed_ledger(path, policy, [control])
        protected, modeled = lp._protected_search_inputs(cfg, policy, workloads, fixed, ["floor", "fast"])
        self.assertEqual(dict(protected.target_min_gains_us), {"target": 250})
        self.assertEqual(protected.workloads, policy.workloads)
        self.assertEqual(protected.allowance_for("floor", "fixed_baseline"), 150)
        self.assertEqual(protected.allowance_for("fast", "fixed_baseline"), 7_000)
        self.assertEqual(modeled[0].control_peaks_us["fixed_baseline"], 58_458)
        self.assertEqual(modeled[2].control_peaks_us["fixed_baseline"], 48_000)
        self.assertEqual(modeled[2].control_peaks_us["reference"], 54_900)

    def test_default_gain_targets_backfill_workloads_above_the_floor(self) -> None:
        cfg = lp.PipelineConfig(self.tmp)
        workloads = [ls.SearchWorkload(str(i), f"effect{i}", anchor_peak_us=58_000 - 100 * i)
                     for i in range(5)]
        policy = lp._build_default_policy(cfg, tuple(w.effect for w in workloads), workloads)
        self.assertFalse(policy.target_min_gains_us)
        protected, _ = lp._protected_search_inputs(cfg, policy, workloads, None, ["0", "1", "2"])
        self.assertEqual(dict(protected.target_min_gains_us), {"3": 250, "4": 250})
        protected, _ = lp._protected_search_inputs(cfg, policy, workloads, None, ["1"], ["0"])
        self.assertEqual(dict(protected.target_min_gains_us), {"2": 250, "3": 250, "4": 250})
        self.assertEqual(protected.workloads, policy.workloads)
        self.assertIsNotNone(protected.allowance_for("0", "reference"))

        explicit = replace(policy, target_min_gains_us={"0": 100})
        protected, _ = lp._protected_search_inputs(
            replace(cfg, policy_path=self.policy_path), explicit, workloads, None, ["1"], ["0"]
        )
        self.assertEqual(protected.target_min_gains_us, explicit.target_min_gains_us)

    def test_empty_shortlist_omits_relink_warning(self) -> None:
        cfg = self._full_config(self.tmp / "opt" / "empty_shortlist")
        hooks, counts = self._build_hooks()
        stream = io.StringIO()
        with mock.patch.object(lp, "_search_stage", return_value={"candidates": [], "extra_placement": {}}):
            outcome = lp.run_pipeline(cfg, hooks=hooks, stream=stream)
        self.assertFalse(counts["relink"])
        self.assertIn("empty shortlist", json.loads(outcome.recommendation_path.read_bytes())["reason"])
        self.assertNotIn("Relink qualification incomplete", stream.getvalue())

    def test_failed_relinks_report_gate_reasons_and_run_again(self) -> None:
        cfg = self._full_config(self.tmp / "opt" / "failed_relinks")
        hooks, counts = self._build_hooks()
        relink = hooks.relink_fn
        failure = "PlatformIO exited with code 2. See relink.log"
        hooks.relink_fn = lambda *args: replace(relink(*args), failure_note=failure)
        stream = io.StringIO()
        outcome = lp.run_pipeline(cfg, hooks=hooks, stream=stream)
        self.assertIn("Relink qualification incomplete", stream.getvalue())
        self.assertEqual(counts["measure_total"], 0)
        recommendation = json.loads(outcome.recommendation_path.read_bytes())
        self.assertIn("relink verification", recommendation["reason"])
        self.assertEqual(set(recommendation["relink_reasons"]), set(counts["relink"]))
        checkpoint = json.loads(outcome.checkpoint_path.read_bytes())
        total = len(counts["relink"])
        self.assertIn(f"0/{total} verified, 0 relinked", lp.format_status_table(checkpoint, cfg.state_dir))
        for reasons in recommendation["relink_reasons"].values():
            self.assertEqual(reasons, [failure])
        for record in checkpoint["stages"]["relink_finalists"]["relinked_finalists"].values():
            self.assertEqual((record["passed"], record["completed"], record["shortlist_finalist"]),
                             (False, False, None))
        self.assertFalse(list((cfg.state_dir.parent / "cache").glob("relink/*/entry.json")))

        hooks.relink_fn = relink
        outcome = lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
        self.assertEqual(set(counts["relink"].values()), {2})
        self.assertGreater(counts["measure_total"], 0)
        self.assertTrue(json.loads(outcome.recommendation_path.read_bytes())["recommend"])
        lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
        self.assertEqual(set(counts["relink"].values()), {2})

    def test_restore_warns_per_failed_port_and_continues_headless(self) -> None:
        hooks, _ = self._build_hooks()
        build = hooks.build_and_audit_fn(self._full_config(self.tmp), self.tmp)
        build = replace(build, image_dir=self.tmp / "image $probe `baseline`")
        build.image_dir.mkdir()
        (build.image_dir / "firmware.hex").touch()
        errors = io.StringIO()
        results = [subprocess.CompletedProcess([], 1), OSError("spawn failed"), subprocess.CompletedProcess([], 0)]
        with (
            mock.patch.dict(lp.os.environ, HS_UPLOAD_BACKEND="vendor"),
            mock.patch.object(lp.subprocess, "run", side_effect=results) as run,
            mock.patch.object(sys, "stderr", errors),
        ):
            lp._restore_baseline_boards(build, ("COM3", "COM4", "COM5"), self.tmp)
        for call in run.call_args_list:
            command = call.args[0]
            self.assertEqual(command[:2], ["bash", "-c"])
            self.assertEqual(command[3:], ["restore_baseline", build.image_dir.as_posix()])
            self.assertNotIn(build.image_dir.as_posix(), command[2])
            self.assertIn('hs_teensy_flash "$1"', command[2])
        envs = [call.kwargs["env"] for call in run.call_args_list]
        self.assertEqual([env["HS_TEENSY_PORT"] for env in envs], ["COM3", "COM4", "COM5"])
        self.assertTrue(all(env["HS_UPLOAD_BACKEND"] == "headless" for env in envs))
        self.assertIn("COM3", errors.getvalue())
        self.assertIn("COM4", errors.getvalue())
        self.assertNotIn("COM5", errors.getvalue())

        (build.image_dir / "firmware.hex").unlink()
        errors = io.StringIO()
        with mock.patch.object(lp.subprocess, "run") as run, mock.patch.object(sys, "stderr", errors):
            lp._restore_baseline_boards(build, ("COM3", "COM4"), self.tmp)
        run.assert_not_called()
        self.assertIn("COM3 COM4", errors.getvalue())
        self.assertIn("may still hold a candidate image", errors.getvalue())

    def test_selection_reasons_survive_the_device_checkpoint(self) -> None:
        for status, reason in (
            ("budget_exhausted", "budget"),
            ("held_pending_measurement", "pending measurement"),
            ("dropped", "screening"),
            ("qualified", "policy"),
        ):
            with self.subTest(status=status):
                cfg = self._full_config(self.tmp / status / "run", no_cache=True)
                hooks, _ = self._build_hooks()
                if status == "budget_exhausted":
                    cfg = replace(cfg, device_budget_minutes=0)
                elif status == "held_pending_measurement":
                    hooks.measure_workload_fn = lambda *_: []
                gain = 2000 if status == "dropped" else 500
                policy = dict(self.policy_dict, target_min_gains_us={"w_fork": gain})
                self.policy_path.write_text(json.dumps(policy), encoding="utf-8")
                issues = ("invalid",) if status == "qualified" else ()
                with mock.patch.object(lq.EvaluationPolicy, "policy_issues", return_value=issues):
                    outcome = lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
                recommendation = json.loads(outcome.recommendation_path.read_bytes())
                self.assertEqual(recommendation["status"], "retain_incumbent")
                self.assertIn(reason, recommendation["reason"])
                stage = json.loads(outcome.checkpoint_path.read_bytes())["stages"]["device_select"]
                self.assertEqual(set(stage["trial_statuses"]), {status})
                self.assertEqual(stage["budget_exhausted"], status == "budget_exhausted")
                self.assertEqual(stage["policy_issues"], list(issues))

    def test_no_gain_target_skips_finalist_measurement(self) -> None:
        hooks, counts = self._build_hooks()
        cfg = self._full_config(self.tmp / "opt" / "no_gain")
        protect = lp._protected_search_inputs

        def floor_all(*args):
            policy, workloads = protect(*args)
            return replace(policy, target_min_gains_us={}), workloads

        with mock.patch.object(lp, "_protected_search_inputs", side_effect=floor_all):
            dry = lp.run_pipeline(replace(cfg, dry_run=True), hooks=hooks, stream=io.StringIO())
            self.assertEqual(json.loads((dry.state_dir / "schedule.json").read_bytes())["schedule"], [])
            winner = dry.state_dir / "winner_recipe.json"
            winner.write_text("{}", encoding="utf-8")
            outcome = lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
        self.assertEqual(outcome.status, "done")
        self.assertEqual(counts["measure_total"], 0)
        self.assertEqual(counts["qualify"], 0)
        recommendation = json.loads(outcome.recommendation_path.read_bytes())
        self.assertEqual(recommendation["status"], "retain_incumbent")
        self.assertIn("no gain target remains", recommendation["reason"])
        selection = json.loads((outcome.state_dir / "selection_report.json").read_bytes())
        self.assertIn("missing predeclared target_min_gains_us", selection["policy_issues"])
        self.assertFalse(winner.exists())

    def test_default_policy_protects_effects_without_a_trace(self) -> None:
        for ash_us, status in ((51_900, "recommend"), (59_500, "retain_incumbent")):
            with self.subTest(ash_us=ash_us):
                hooks, counts = self._build_hooks()
                hooks.workloads_override = self.workloads[:1]
                qualify = hooks.qualify_fn

                def qualify_with_ash_timing(*args: Any, ash_us: int = ash_us) -> lp.QualificationArtifact:
                    artifact = qualify(*args)
                    run = artifact.candidate_runs[0]
                    ash = make_slot("AshCloud", 1, "ForkFest", end_frame=3, default_us=ash_us)
                    return replace(artifact, candidate_runs=(replace(run, slots=(run.slots[0], ash)),))

                hooks.qualify_fn = qualify_with_ash_timing
                cfg = self._full_config(self.tmp / str(ash_us) / "run", policy_path=None)
                outcome = lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
                self.assertEqual(counts["qualify"], 1)
                self.assertEqual(json.loads(outcome.recommendation_path.read_bytes())["status"], status)
                if status == "retain_incumbent":
                    report = json.loads((cfg.state_dir / "regression_report.json").read_bytes())
                    self.assertFalse(report["passed"])
                    self.assertIn("AshCloud:s0", {v["workload_id"] for v in report["allowance_violations"]})
                ledger = json.loads((cfg.state_dir / "baseline_ledger.json").read_bytes())
                self.assertEqual(set(ledger["fixed_baseline"]), {"w_fork", "AshCloud:s0"})

    def test_default_policy_rejects_a_workload_of_an_unknown_effect(self) -> None:
        cfg = self._full_config(self.tmp / "opt" / "foreign", dry_run=True, policy_path=None)
        self.workloads[1] = replace(self.workloads[1], effect="Dynamo")
        hooks, _ = self._build_hooks()
        with self.assertRaisesRegex(ValueError, "not in the playlist: Dynamo$"):
            lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())

    def test_untraced_effect_allowances_follow_each_control(self) -> None:
        cfg = lp.PipelineConfig(self.tmp)
        traced = [ls.SearchWorkload("target", "ForkFest", anchor_peak_us=59_000)]
        roster = ("ForkFest", "AshCloud")
        path = self.tmp / "baseline_ledger.json"
        for ash_us in (50_000, 40_000):
            control = lq.HardwareRun(source_sha=str(ash_us), hex_sha256=str(ash_us), board_serial="A", slots=(
                make_slot("ForkFest", 0, "boot", end_frame=3, default_us=59_000),
                make_slot("AshCloud", 1, "boot", end_frame=3, default_us=ash_us),
            ))
            policy = lp._protect_untraced_effects(
                lp._build_default_policy(cfg, roster, traced), roster, [control], cfg.objective,
            )
            fixed = lp._fixed_ledger(path, policy, [control])
        self.assertEqual(policy.workloads[1].required_predecessor, "boot")
        protected, modeled = lp._protected_search_inputs(cfg, policy, traced, fixed, ())
        self.assertEqual(protected.allowance_for("AshCloud:s0", "reference"), 15_000)
        self.assertEqual(protected.allowance_for("AshCloud:s0", "fixed_baseline"), 5_000)
        self.assertEqual(set(protected.target_min_gains_us), {"target"})
        self.assertEqual([wl.workload_id for wl in modeled], ["target"])
        with self.assertRaisesRegex(ValueError, "no AshCloud slot"):
            lp._protect_untraced_effects(
                lp._build_default_policy(cfg, roster, traced), roster,
                [replace(control, slots=control.slots[:1])], cfg.objective,
            )

    def test_blocked_reset_discards_previous_recommendation_artifacts(self) -> None:
        state_dir = self.tmp / "opt" / "reset"
        state_dir.mkdir(parents=True)
        artifacts = ("recommendation", "winner_recipe", "selection_report", "schedule", "shortlist", "trial_record")
        for name in artifacts:
            (state_dir / f"{name}.json").write_text("{}", encoding="utf-8")
        hooks, _ = self._build_hooks(supply_workloads=False)
        outcome = lp.run_pipeline(self._full_config(state_dir, reset=True), hooks=hooks, stream=io.StringIO())
        self.assertEqual(outcome.status, "blocked")
        for name in artifacts:
            self.assertFalse((state_dir / f"{name}.json").exists(), name)

    def test_fixed_ledger_extends_a_subset_without_replacing_the_baseline(self) -> None:
        workloads = [
            ls.SearchWorkload("a", "ForkFest", anchor_peak_us=59_000),
            ls.SearchWorkload("b", "AshCloud", anchor_peak_us=54_900, predecessor="ForkFest"),
        ]
        policy = lp._build_default_policy(lp.PipelineConfig(self.tmp), ("ForkFest", "AshCloud"), workloads)
        subset = replace(policy, workloads=policy.workloads[:1])
        path = self.tmp / "baseline_ledger.json"
        initial = lq.HardwareRun(source_sha="initial", hex_sha256="base", board_serial="A", slots=(
            make_slot("ForkFest", 0, "boot", end_frame=3, default_us=58_000),
        ))
        lp._fixed_ledger(path, subset, [initial])
        before = path.read_bytes()
        dry = lp._fixed_ledger(path, policy, ())
        self.assertEqual(set(dry.fixed_baseline), {"a"})
        self.assertEqual(path.read_bytes(), before)

        latest = replace(initial, source_sha="latest", hex_sha256="next", slots=(
            make_slot("ForkFest", 0, "boot", end_frame=3, default_us=57_500),
            make_slot("AshCloud", 1, "ForkFest", end_frame=3, default_us=54_900),
        ))
        extended = lp._fixed_ledger(path, policy, [latest])
        self.assertEqual(extended.fixed_baseline["a"].source_commit, "initial")
        self.assertEqual(extended.fixed_baseline["b"].source_commit, "latest")
        self.assertEqual(lp._fixed_ledger(path, policy, ()).fixed_baseline, extended.fixed_baseline)

    def test_fixed_ledger_reports_all_changed_contexts_and_recovery(self) -> None:
        path = self.tmp / "baseline_ledger.json"
        hooks, _ = self._build_hooks()
        cfg = self._full_config(self.tmp)
        build = hooks.build_and_audit_fn(cfg, self.tmp)
        policy = lp.fl.parse_policy(self.policy_dict)
        runs = hooks.control_runs_fn(build, policy)["reference"]
        initial = lp._fixed_ledger(path, policy, runs)
        shifted = replace(policy, workloads=tuple(replace(w, slot_index=w.slot_index + 1) for w in policy.workloads))
        before = path.read_bytes()
        with self.assertRaisesRegex(ValueError, "w_fork, w_ash.*[Rr]emove.*fixed_baseline.*next live run"):
            lp._fixed_ledger(path, shifted, runs)
        self.assertEqual(path.read_bytes(), before)
        data = json.loads(before)
        for workload in shifted.workloads:
            del data["fixed_baseline"][workload.workload_id]
        path.write_text(json.dumps(data), encoding="utf-8")
        slots = tuple(replace(slot, slot_index=slot.slot_index + 1) for slot in runs[0].slots)
        restored = lp._fixed_ledger(path, shifted, [replace(runs[0], slots=slots)])
        self.assertEqual(set(restored.fixed_baseline), set(initial.fixed_baseline))
        self.assertEqual(lp._fixed_ledger(path, shifted, ()).fixed_baseline, restored.fixed_baseline)

    def test_checked_in_icache_model_record_valid(self) -> None:
        raw = json.loads(layout_calibration.DEFAULT_MODEL.read_text(encoding="utf-8"))
        model = lr.ModelRecord.from_dict(raw)
        self.assertEqual(model.replacement_policy, "round_robin")
        self.assertTrue(model.policy_measured)
        self.assertTrue(model.refill_cost_measured)
        self.assertLess(model.sequential_refill_cost_us[0], model.nonsequential_refill_cost_us[0])
        self.assertIsNotNone(model.calibration_report)
        assert model.calibration_report is not None
        self.assertEqual(model.calibration_report["f_cpu_hz"], 600000000)

    def test_end_to_end_seven_stage_pipeline_recommends_without_touching_baseline(self) -> None:
        baseline_before = hl.SHIPPING_RECIPE.read_bytes()
        state_dir = self.tmp / "opt" / "run1"
        hooks, _ = self._build_hooks()
        cfg = self._full_config(state_dir)
        buf = io.StringIO()
        outcome = lp.run_pipeline(cfg, hooks=hooks, stream=buf)
        self.assertEqual(outcome.exit_code, lp.EXIT_OK)
        self.assertEqual(outcome.status, "done")
        self.assertIsNotNone(outcome.recommendation_path)
        self.assertIsNotNone(outcome.winner_recipe_path)
        rec = json.loads(outcome.recommendation_path.read_text(encoding="utf-8"))
        self.assertEqual(rec["status"], "recommend")
        self.assertTrue(rec["recommend"])
        self.assertEqual(hl.SHIPPING_RECIPE.read_bytes(), baseline_before)

    def test_resume_after_removing_baseline_manifest_keeps_completed_stages(self) -> None:
        hooks, counts = self._build_hooks()
        cfg = self._full_config(self.tmp / "opt" / "audit")
        baseline = self.tmp / "baseline.json"
        baseline.write_text(json.dumps(self.manifest), encoding="utf-8")
        initial = replace(cfg, baseline_manifest=baseline, dry_run=True)
        lp.run_pipeline(initial, hooks=hooks, stream=io.StringIO())
        self.assertTrue((cfg.state_dir / "audit_diff.json").is_file())

        outcome = lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
        self.assertEqual(outcome.status, "done")
        stages = json.loads(outcome.checkpoint_path.read_bytes())["stages"]
        self.assertEqual(counts["build"], 2)
        resumed = lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
        self.assertEqual(json.loads(resumed.checkpoint_path.read_bytes())["stages"], stages)
        self.assertEqual(counts["build"], 2)
        self.assertEqual(counts["qualify"], 1)

    def test_mid_stage5_crash_resumes_without_rerunning_prior_stages_or_first_finalist(self) -> None:
        state_dir = self.tmp / "opt" / "crash5"
        hooks, counts = self._build_hooks(fail_relink_on_nth=2)
        cfg = self._full_config(state_dir, seeds=(1, 2, 3), max_candidates=32)
        with self.assertRaisesRegex(RuntimeError, "simulated crash during relink"):
            lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())

        cp = json.loads((state_dir / "checkpoint.json").read_text(encoding="utf-8"))
        self.assertEqual(cp["stages"]["search"]["status"], "done")
        self.assertEqual(cp["stages"]["relink_finalists"]["status"], "in_progress")
        relinked = cp["stages"]["relink_finalists"]["relinked_finalists"]
        self.assertEqual(len(relinked), 1)
        first_cid = next(iter(relinked))
        self.assertTrue(relinked[first_cid]["completed"])

        # Resume on the same state_dir: Stages 1-4 and finalist 1 must NOT re-execute.
        outcome = lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
        self.assertEqual(outcome.exit_code, lp.EXIT_OK)
        self.assertEqual(counts["build"], 1)
        self.assertEqual(counts["ref_state"], 1)
        self.assertEqual(counts["relink"][first_cid], 1)

    def test_mid_stage6_crash_resumes_without_remeasuring_first_workload_and_keeps_ledger(self) -> None:
        state_dir = self.tmp / "opt" / "crash6"
        hooks, counts = self._build_hooks(fail_measure_on_nth=2)
        cfg = self._full_config(state_dir)
        dry = lp.run_pipeline(replace(cfg, dry_run=True), hooks=hooks, stream=io.StringIO())
        self.assertEqual(dry.status, "dry_run_ready")
        with self.assertRaisesRegex(RuntimeError, "simulated crash measuring"):
            lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())

        cp = json.loads((state_dir / "checkpoint.json").read_text(encoding="utf-8"))
        self.assertEqual(cp["status"], "in_progress")
        self.assertEqual(cp["stages"]["device_select"]["status"], "in_progress")
        saved_caps = cp["stages"]["device_select"]["captures"]
        self.assertEqual(len(saved_caps), 1)
        first_key = next(iter(saved_caps))
        ledger_data = json.loads((state_dir.parent / "capture_ledger.json").read_text(encoding="utf-8"))
        self.assertTrue(len(ledger_data["log_sha256s"]) >= 1)

        # Resume: first workload capture must NOT be re-measured on hardware.
        outcome = lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
        self.assertEqual(outcome.exit_code, lp.EXIT_OK)
        self.assertEqual(counts["measure"][first_key], 1)

    def test_blocked_on_missing_traces_preserves_early_stages_and_resumes_at_stage3(self) -> None:
        state_dir = self.tmp / "opt" / "blocked3"
        hooks_missing, counts = self._build_hooks(supply_workloads=False)
        cfg = self._full_config(state_dir, seeds=(1,), max_candidates=16)
        blocked_out = lp.run_pipeline(cfg, hooks=hooks_missing, stream=io.StringIO())
        self.assertEqual(blocked_out.exit_code, lp.EXIT_BLOCKED)
        self.assertEqual(blocked_out.status, "blocked")
        cp = json.loads((state_dir / "checkpoint.json").read_text(encoding="utf-8"))
        self.assertEqual(cp["stages"]["model_params"]["status"], "done")
        self.assertEqual(cp["stages"]["build_and_audit"]["status"], "done")
        self.assertEqual(cp["stages"]["traces_and_floors"]["status"], "blocked")
        self.assertIn("--traces", lp.format_status_table(cp, state_dir))
        self.assertEqual(cp["stages"]["traces_and_floors"]["missing_workloads"], ["ForkFest", "AshCloud"])

        # Supply traces and resume: Stage 2 build_and_audit must NOT re-run.
        hooks_missing.workloads_override = self.workloads
        resumed_out = lp.run_pipeline(cfg, hooks=hooks_missing, stream=io.StringIO())
        self.assertEqual(resumed_out.exit_code, lp.EXIT_OK)
        self.assertEqual(counts["build"], 1)

    def test_partly_validated_traces_name_the_missing_workloads(self) -> None:
        fork, ash = self.workloads
        assert ash.trace is not None
        hooks, _ = self._build_hooks()
        hooks.workloads_override = [
            fork, replace(ash, trace=_hypothetical_trace(ash.trace, "w_ash", ash.trace.windows)),
        ]
        cfg = self._full_config(self.tmp / "opt" / "partial", seeds=(1,), max_candidates=16, dry_run=True)
        log = io.StringIO()
        outcome = lp.run_pipeline(cfg, hooks=hooks, stream=log)
        checkpoint = json.loads(outcome.checkpoint_path.read_bytes())
        stage = checkpoint["stages"]["traces_and_floors"]
        self.assertEqual(stage["status"], "done")
        self.assertEqual((stage["traced_count"], stage["validated_count"]), (2, 1))
        self.assertEqual(stage["missing_workloads"], ["w_ash"])
        self.assertIn("no validated trace for w_ash", log.getvalue())
        self.assertIn("traced=2 validated=1 missing=1", lp.format_status_table(checkpoint, cfg.state_dir))

    def test_rebuilt_image_invalidates_build_checkpoint(self) -> None:
        image = self.tmp / "image"
        image.mkdir()
        firmware = image / "firmware.hex"
        cfg = self._full_config(self.tmp / "opt" / "rebuilt", image_dir=image, dry_run=True)
        hooks, counts = self._build_hooks()
        for data, builds in [(b"baseline-hex", 1), (b"baseline-hex", 1), (b"new-hex", 2)]:
            firmware.write_bytes(data)
            lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
            self.assertEqual(counts["build"], builds)

    def test_edited_audit_code_invalidates_build_checkpoint(self) -> None:
        cfg = self._full_config(self.tmp / "opt" / "audit_edit", dry_run=True)
        hooks, counts = self._build_hooks()
        for edited, builds in (((), 1), ((), 1), (("layout_audit.py",), 2), (("layout_audit.py",), 2)):
            with self.subTest(edited=edited, builds=builds), self._edited(*edited):
                lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
                self.assertEqual(counts["build"], builds)

    def test_corrected_recipe_status_invalidates_build_checkpoint(self) -> None:
        image = self.tmp / "image"
        image.mkdir()
        (image / "firmware.hex").write_bytes(b"baseline-hex")
        cfg = self._full_config(self.tmp / "opt" / "status", image_dir=image, dry_run=True)
        hooks, counts = self._build_hooks()
        for builds, name in enumerate((None, *lp.RECIPE_STATUS_FILES), start=1):
            if name is not None:
                (image / name).parent.mkdir(parents=True, exist_ok=True)
                (image / name).write_text("applied\n", encoding="utf-8")
            lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
            self.assertEqual(counts["build"], builds)

    def test_live_run_rejects_an_image_without_cache_metadata(self) -> None:
        image = self.tmp / "image"
        image.mkdir()
        (image / "firmware.hex").write_bytes(b"baseline-hex")
        cfg = self._full_config(self.tmp / "opt" / "uncached", image_dir=image, dry_run=True)
        hooks, _ = self._build_hooks()
        self.assertEqual(lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO()).status, "dry_run_ready")
        live = replace(cfg, dry_run=False)
        for name in ("meta", "build.log"):
            with self.subTest(missing=name), self.assertRaisesRegex(ValueError, "meta and build.log"):
                lp.run_pipeline(live, hooks=hooks, stream=io.StringIO())
            (image / name).touch()
        self.assertEqual(lp.run_pipeline(live, hooks=hooks, stream=io.StringIO()).status, "done")

    def test_resume_rebuilds_a_pruned_image(self) -> None:
        cfg = self._full_config(self.tmp / "opt" / "pruned", dry_run=True)
        hooks, counts = self._build_hooks()
        for expected in (1, 1, 2):
            if expected == 2:
                shutil.rmtree(self.tmp / "image")
            lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
            self.assertEqual(counts["build"], expected)
        self.assertTrue((self.tmp / "image" / "firmware.hex").is_file())

    def test_new_tree_archives_checkpoint_and_reuses_cached_stage_results(self) -> None:
        state_dir = self.tmp / "opt" / "superseded"
        hooks, counts = self._build_hooks()
        first = lp.run_pipeline(self._full_config(state_dir), hooks=hooks, stream=io.StringIO())
        self.assertEqual(first.status, "done")
        relinks_before = counts["relink_total"]
        measures_before = counts["measure_total"]
        self.assertGreater(measures_before, 0)

        self.tree_sha = "c" * 40
        self.commit_sha = "d" * 40
        buf = io.StringIO()
        second = lp.run_pipeline(self._full_config(state_dir), hooks=hooks, stream=buf)
        self.assertEqual(second.exit_code, lp.EXIT_OK)
        self.assertEqual(second.status, "done")
        archived = json.loads(
            (state_dir / f"checkpoint.superseded-{'a' * 12}.json").read_text(encoding="utf-8")
        )
        self.assertEqual(archived["status"], "superseded")
        cp = json.loads((state_dir / "checkpoint.json").read_text(encoding="utf-8"))
        self.assertEqual(cp["source_tree"], self.tree_sha)
        self.assertEqual(counts["relink_total"], relinks_before)
        self.assertEqual(counts["measure_total"], measures_before)
        self.assertEqual(counts["qualify"], 2)
        self.assertIn("search=1hit/0miss", buf.getvalue())
        rec = json.loads(second.recommendation_path.read_text(encoding="utf-8"))
        self.assertEqual(rec["qualification_source"], self.commit_sha)

    def test_new_default_state_dir_restores_the_search_journal(self) -> None:
        hooks, _ = self._build_hooks()
        cfg = self._full_config(None, repo_root=self.tmp, dry_run=True)
        first = lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
        journal = first.state_dir / "candidates.jsonl"
        expected = journal.read_bytes()
        self.assertTrue(expected)
        journal.unlink()

        self.tree_sha = "c" * 40
        self.commit_sha = "d" * 40
        buf = io.StringIO()
        second = lp.run_pipeline(cfg, hooks=hooks, stream=buf)
        self.assertIn("search=1hit/0miss", buf.getvalue())
        self.assertNotEqual(first.state_dir, second.state_dir)
        restored = second.state_dir / "candidates.jsonl"
        self.assertEqual(restored.read_bytes(), expected)
        trial = json.loads((second.state_dir / "trial_record.json").read_bytes())
        self.assertEqual(Path(trial["candidate_log"]), restored)

        custom = self.tmp / "custom.jsonl"
        prior = b'{"schema":1,"event":"start","search_key":"other"}\n'
        custom.write_bytes(prior + b'{"schema":')
        lp.run_pipeline(replace(cfg, candidate_log_path=custom), hooks=hooks, stream=io.StringIO())
        self.assertEqual(custom.read_bytes(), prior + expected)
        trial = json.loads((second.state_dir / "trial_record.json").read_bytes())
        self.assertEqual(Path(trial["candidate_log"]), custom)

    def test_superseded_qualification_retries_on_return_to_the_original_commit(self) -> None:
        state_dir = self.tmp / "opt" / "changed_during_qualification"
        cfg = self._full_config(state_dir)
        original = self.tree_sha, self.commit_sha
        hooks, counts = self._build_hooks()
        qualify = hooks.qualify_fn
        assert qualify is not None

        def qualify_then_change_source(*args):
            evidence = qualify(*args)
            self.tree_sha = "c" * 40
            self.commit_sha = "d" * 40
            return evidence

        outcome = lp.run_pipeline(cfg, hooks=replace(hooks, qualify_fn=qualify_then_change_source),
                                  stream=io.StringIO())
        self.assertEqual(counts["qualify"], 1)
        recommendation = json.loads(outcome.recommendation_path.read_bytes())
        self.assertEqual(recommendation["status"], "superseded")
        self.assertFalse(recommendation["recommend"])

        self.tree_sha, self.commit_sha = original
        resumed = lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
        self.assertEqual(counts["qualify"], 2)
        self.assertEqual(resumed.status, "done")
        self.assertEqual(json.loads(resumed.recommendation_path.read_bytes())["status"], "recommend")

    def _baseline_fixture(self, cfg: lp.PipelineConfig) -> tuple[lp.PipelineHooks, lq.HardwareRun]:
        hooks, _ = self._build_hooks(supply_workloads=False)
        build = hooks.build_and_audit_fn(cfg, cfg.state_dir)
        (build.image_dir / "firmware.elf").touch()
        return hooks, hooks.control_runs_fn(build, None)["reference"][0]

    def test_unknown_effect_is_rejected_before_the_baseline_sweep(self) -> None:
        cfg = self._full_config(self.tmp / "opt" / "misspelled", effects=("AshCloud", "ForkFset"))
        hooks, _ = self._baseline_fixture(cfg)
        with (
            mock.patch.object(at, "unicorn_available", return_value=True),
            mock.patch.object(lp, "_default_baseline_runs") as capture,
            self.assertRaisesRegex(ValueError, "not in the playlist: ForkFset$"),
        ):
            lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
        capture.assert_not_called()

    def test_real_run_restores_peaks_deferred_by_dry_run(self) -> None:
        cfg = self._full_config(self.tmp / "opt" / "dry_then_live", workers=1, trace_frames=(2,))
        hooks, control = self._baseline_fixture(cfg)
        with (
            mock.patch.object(at, "unicorn_available", return_value=True),
            mock.patch.object(at, "UnicornPhantasmTracer") as tracer,
            mock.patch.object(lp, "_default_baseline_runs", return_value=[control]) as capture,
        ):
            tracer.return_value.trace_effect.side_effect = [wl.trace for wl in self.workloads]
            lp.run_pipeline(replace(cfg, dry_run=True), hooks=hooks, stream=io.StringIO())
            capture.assert_not_called()
            lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
            capture.assert_called_once()
        index = json.loads((cfg.state_dir / "traces_index.json").read_bytes())
        for workload in index["workloads"]:
            self.assertGreater(workload["untraced_anchor_peak_us"], 0)
            self.assertEqual(workload["control_peaks_us"]["reference"], workload["anchor_peak_us"])

    def test_live_run_with_supplied_hashes_reads_predecessors_from_the_sweep(self) -> None:
        path = self.tmp / "observations.json"
        cfg = self._full_config(
            self.tmp / "opt" / "supplied", workers=1, trace_frames=(2,), policy_path=None,
            device_observations_path=path, seeds=(1,), max_candidates=4,
        )
        hooks, control = self._baseline_fixture(cfg)
        hooks.control_runs_fn = None
        trace, probe = self._unvalidated_trace_hooks({})
        path.write_text(json.dumps(probe(
            cfg.repo_root, "COM3", self.tmp, self.tmp,
            [(i, wl.effect, (2,)) for i, wl in enumerate(self.workloads)],
        )), encoding="utf-8")
        ash = make_slot("AshCloud", 1, "boot", end_frame=3, overrides={2: 51_900, 3: 53_000})
        sweep = replace(control, slots=(control.slots[0], ash))
        slots = {wl.effect: i for i, wl in enumerate(self.workloads)}
        for name, runs in (("live", (cfg,)), ("dry_then_live", (replace(cfg, dry_run=True), cfg))):
            with (
                self.subTest(name),
                mock.patch.object(at, "unicorn_available", return_value=True),
                mock.patch.object(at, "UnicornPhantasmTracer") as tracer,
                mock.patch.object(lp, "_default_baseline_runs", return_value=[sweep]) as capture,
            ):
                tracer.return_value.trace_effect.side_effect = lambda eff, frames: trace(eff, slots[eff], None, frames)
                state_dir = self.tmp / "opt" / name / "run"
                for run in runs:
                    outcome = lp.run_pipeline(replace(run, state_dir=state_dir), hooks=hooks, stream=io.StringIO())
                    self.assertEqual(outcome.status, "dry_run_ready" if run.dry_run else "done")
                capture.assert_called_once()
                index = json.loads((state_dir / "traces_index.json").read_bytes())["workloads"]
                row = next(row for row in index if row["effect"] == "AshCloud")
                self.assertEqual(row["predecessor"], "boot")
                self.assertEqual(row["certified_frames"], [2])
                self.assertEqual(row["untraced_anchor_peak_us"], 53_000)
                self.assertEqual(at.read_trace_json(Path(row["trace_path"]))["windows"][0]["anchor_us"], 51_900)

    def test_nonadaptive_observations_include_untraced_peak(self) -> None:
        cfg, hooks, _ = self._adaptive_fixture()
        cfg = replace(cfg, adaptive_coverage=False)
        path = cfg.device_observations_path
        observations = json.loads(path.read_bytes())
        observations["w_fork"]["frames"]["90"] = {"anchor_us": 58_000}
        path.write_text(json.dumps(observations), encoding="utf-8")
        outcome = lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
        self.assertEqual(outcome.status, "dry_run_ready")
        workloads = lp.load_workloads_from_path(cfg.state_dir / "traces_index.json")
        fork = next(wl for wl in workloads if wl.workload_id == "w_fork")
        self.assertEqual(fork.anchor_peak_us, 58_000)
        self.assertEqual(fork.untraced_anchor_peak_us, 58_000)

    def test_observations_of_an_unknown_effect_are_rejected(self) -> None:
        cfg, hooks, _ = self._adaptive_fixture()
        path = cfg.device_observations_path
        observations = json.loads(path.read_bytes())
        path.write_text(json.dumps({**observations, "ForkFest:s0": {}}), encoding="utf-8")
        self.assertEqual(lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO()).status, "dry_run_ready")
        path.write_text(json.dumps({**observations, "ForkFset": {}}), encoding="utf-8")
        supplied, _ = self._build_hooks()
        for name, source in (("traced", hooks), ("supplied", supplied)):
            run = replace(cfg, state_dir=self.tmp / "opt" / name)
            with self.subTest(name), self.assertRaisesRegex(ValueError, "--device-observations.*: ForkFset$"):
                lp.run_pipeline(run, hooks=source, stream=io.StringIO())

    def _two_frame_fixture(
        self, name: str, calls: dict[str, int]
    ) -> tuple[lp.PipelineConfig, lp.PipelineHooks, dict[str, Any]]:
        """Return a dry run that traces frames 2 and 3, its hooks and observations matching both frames."""
        cfg = self._full_config(
            self.tmp / "opt" / name, dry_run=True, trace_frames=(2, 3),
            device_observations_path=self.tmp / "observations.json", seeds=(1,), max_candidates=12,
        )
        trace = self.workloads[0].trace
        windows = (trace.windows[0], replace(trace.windows[0], frame=3))
        self.workloads[0] = replace(self.workloads[0], trace=replace(trace, windows=windows))
        hooks, _ = self._build_hooks(supply_workloads=False)
        hooks.trace_effect_fn, observe = self._unvalidated_trace_hooks(calls)
        requests = [(i, wl.effect, cfg.trace_frames) for i, wl in enumerate(self.workloads)]
        return cfg, hooks, observe(cfg.repo_root, "COM3", self.tmp, self.tmp, requests)

    def test_floor_excludes_windows_that_device_validation_discarded(self) -> None:
        cfg, hooks, observations = self._two_frame_fixture("discarded", {})
        observations["w_fork"]["frames"]["3"]["render_hash"] = "0" * 64
        cfg.device_observations_path.write_text(json.dumps(observations), encoding="utf-8")
        # The second run restores the floor from the trace cache.
        for run in (cfg, replace(cfg, reset=True)):
            with self.subTest(reset=run.reset):
                outcome = lp.run_pipeline(run, hooks=hooks, stream=io.StringIO())
                self.assertEqual(outcome.status, "dry_run_ready")
                stage = self._stage3(outcome)
                self.assertEqual(stage["traced_effects"]["ForkFest"]["traced_frames"], [2])
                floor = json.loads((cfg.state_dir / "floors.json").read_bytes())["floors"]["w_fork"]
                self.assertEqual(floor["accesses"], len(self.workloads[0].trace.windows[0].runs))

    def test_partly_certified_trace_leaves_the_cached_frames_complete(self) -> None:
        path = self.tmp / "observations.json"
        cfg = self._full_config(self.tmp / "opt" / "partly", trace_frames=(2, 3), seeds=(1,), max_candidates=12)
        hooks, _ = self._build_hooks(supply_workloads=False)
        calls: dict[str, int] = {}
        hooks.trace_effect_fn, hooks.render_hash_fn = self._unvalidated_trace_hooks(calls)
        requests = [(i, wl.effect, (2,)) for i, wl in enumerate(self.workloads)]
        path.write_text(json.dumps(hooks.render_hash_fn(cfg.repo_root, "COM3", self.tmp, self.tmp, requests)),
                        encoding="utf-8")
        partial = replace(cfg, dry_run=True, device_observations_path=path)
        for run, frames in ((partial, [2]), (replace(cfg, reset=True), [2, 3])):
            outcome = lp.run_pipeline(run, hooks=hooks, stream=io.StringIO())
            stage = self._stage3(outcome)
            for effect, meta in stage["traced_effects"].items():
                with self.subTest(effect=effect, frames=frames):
                    self.assertTrue(meta["validated"])
                    self.assertEqual(meta["traced_frames"], frames)
        self.assertEqual(calls, {"trace": 2, "rhash": 2})

    def test_cached_trace_with_other_frames_is_retraced(self) -> None:
        cfg = self._full_config(self.tmp / "opt" / "narrow", trace_frames=(2, 3), seeds=(1,), max_candidates=12)
        hooks, _ = self._build_hooks(supply_workloads=False)
        calls: dict[str, int] = {}
        hooks.trace_effect_fn, hooks.render_hash_fn = self._unvalidated_trace_hooks(calls)
        lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
        entries = list((cfg.state_dir.parent / "cache" / "traces").glob("*/entry.json"))
        self.assertEqual(len(entries), 2)
        for entry in entries:
            data = json.loads(entry.read_bytes())
            data["payload"]["traced_frames"] = [2]
            entry.write_text(json.dumps(data), encoding="utf-8")
        for _ in range(2):
            lp.run_pipeline(replace(cfg, reset=True), hooks=hooks, stream=io.StringIO())
            self.assertEqual(calls["trace"], 4)

    def test_cached_traces_refresh_only_observed_window_timings(self) -> None:
        calls: dict[str, int] = {}
        cfg, hooks, observations = self._two_frame_fixture("observed", calls)
        observations["w_fork"]["frames"]["2"]["anchor_us"] = 56_000
        cfg.device_observations_path.write_text(json.dumps(observations), encoding="utf-8")
        first = lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
        self.assertEqual(first.status, "dry_run_ready")

        update = {"w_fork": {"frames": {"2": {"anchor_us": 57_000}}}}
        cfg.device_observations_path.write_text(json.dumps(update), encoding="utf-8")
        resumed = lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
        self.assertEqual(resumed.status, "dry_run_ready")
        self.assertEqual(calls["trace"], 2)
        stage = self._stage3(resumed)
        meta = stage["traced_effects"]["ForkFest"]
        trace = at.read_trace_json(Path(meta["trace_path"]))
        self.assertTrue(trace["device_validated"])
        self.assertEqual([w["anchor_us"] for w in trace["windows"]], [57_000, 56_000])
        self.assertEqual(meta["frame_anchors_us"], {"2": 57_000, "3": 56_000})
        self.assertEqual(meta["anchor_peak_us"], 57_000)

    def test_supplied_checks_that_contradict_a_cached_trace_withdraw_its_validation(self) -> None:
        wrong_hash = {"frames": {str(f): {"render_hash": "0" * 64} for f in (2, 3)}}
        for name, contradiction, reason in (
            ("render_hash", wrong_hash, "frame 2: render_hash diverged"),
            ("block_counts", {"block_counts": {"ForkFest+0": 21}}, "workload block_counts diverged"),
            ("step_counts", {"frame_step_counts": {"2": 1, "3": 1}}, "frame 2: step count diverged"),
        ):
            calls: dict[str, int] = {}
            cfg, hooks, observations = self._two_frame_fixture(f"contradicted_{name}", calls)
            cfg = replace(cfg, cache_dir=self.tmp / "cache" / name)

            def run(observed: dict[str, Any] | None) -> tuple[dict[str, Any], str]:
                cfg.device_observations_path.write_text(json.dumps(observed), encoding="utf-8")
                given = cfg if observed is not None else replace(cfg, device_observations_path=None)
                log = io.StringIO()
                return self._stage3(lp.run_pipeline(given, hooks=hooks, stream=log)), log.getvalue()

            with self.subTest(name):
                stage, _ = run(observations)
                self.assertEqual(stage["missing_workloads"], [])
                stage, log = run({**observations, "w_fork": contradiction, "ForkFest": contradiction})
                self.assertEqual(stage["missing_workloads"], ["w_fork"])
                self.assertFalse(stage["traced_effects"]["ForkFest"]["validated"])
                self.assertRegex(log, rf"no validated trace for w_fork \({reason}")
                # The cache keeps the frames for a later comparison, but not their validation.
                stage, _ = run(None)
                self.assertEqual(stage["missing_workloads"], ["w_fork"])
                stage, _ = run(observations)
                self.assertEqual(stage["missing_workloads"], [])
                self.assertEqual(stage["traced_effects"]["ForkFest"]["traced_frames"], [2, 3])
                self.assertEqual(calls["trace"], 2)

    def test_simulator_observations_leave_a_validated_trace_unchanged(self) -> None:
        cfg, hooks, observations = self._two_frame_fixture("simulated", {})
        for source in ({}, {"source": "simulator"}):
            observed = {key: {**entry, **source} for key, entry in observations.items()}
            cfg.device_observations_path.write_text(json.dumps(observed), encoding="utf-8")
            with self.subTest(source=source):
                stage = self._stage3(lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO()))
                self.assertEqual(stage["missing_workloads"], [])

    def test_live_run_probes_a_trace_that_only_a_supplied_file_validated(self) -> None:
        calls: dict[str, int] = {}
        cfg, hooks, observations = self._two_frame_fixture("supplied_then_live", calls)
        _, hooks.render_hash_fn = self._unvalidated_trace_hooks(calls)
        cfg.device_observations_path.write_text(json.dumps(observations), encoding="utf-8")
        lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
        supplied_only = calls["rhash"]
        timings = {wl.workload_id: {"frames": {"2": {"anchor_us": 56_000}}} for wl in self.workloads}
        cfg.device_observations_path.write_text(json.dumps(timings), encoding="utf-8")
        live = replace(cfg, dry_run=False)
        for run, probes in ((live, 0), (replace(live, device_observations_path=None), 1),
                            (replace(live, device_observations_path=None, reset=True), 1)):
            with self.subTest(supplied=run.device_observations_path is not None, reset=run.reset):
                stage = self._stage3(lp.run_pipeline(run, hooks=hooks, stream=io.StringIO()))
                self.assertEqual(stage["validated_count"], 2)
                self.assertEqual(calls["rhash"] - supplied_only, probes)
        self.assertEqual(calls["trace"], 2)

    def test_failed_device_validation_is_the_reason_of_a_blocked_run(self) -> None:
        cfg = self._full_config(self.tmp / "opt" / "mismatch", seeds=(1,), max_candidates=12, trace_frames=(2,))
        hooks, _ = self._build_hooks(supply_workloads=False)
        hooks.trace_effect_fn, probe = self._unvalidated_trace_hooks({})
        hooks.render_hash_fn = lambda *args: {
            key: {"frames": {"2": {"render_hash": "0" * 64}}} for key in probe(*args)
        }
        failure = "w_ash (frame 2: render_hash diverged from device); w_fork (frame 2: render_hash diverged"
        # The second run resumes the blocked stage.
        for attempt in range(2):
            with self.subTest(attempt=attempt):
                log = io.StringIO()
                outcome = lp.run_pipeline(cfg, hooks=hooks, stream=log)
                self.assertEqual(outcome.status, "blocked")
                self.assertIn(failure, log.getvalue())
                self.assertIn(failure, self._stage3(outcome)["reason"])
                checkpoint = json.loads(outcome.checkpoint_path.read_bytes())
                action = lp.format_status_table(checkpoint, cfg.state_dir).splitlines()[-1]
                self.assertIn(failure, action)
                self.assertNotIn("--dry-run", action)

    def test_untraceable_image_names_the_cause_and_checks_reused_traces(self) -> None:
        cfg = self._full_config(self.tmp / "opt" / "untraceable", dry_run=True, seeds=(1,), max_candidates=12)
        hooks, _ = self._build_hooks(supply_workloads=False)
        image = hooks.build_and_audit_fn(cfg, cfg.state_dir).image_dir
        for available, reason in ((False, "unicorn is not installed; install unicorn>=2.1"),
                                  (True, "missing .*firmware.elf")):
            with self.subTest(available=available), mock.patch.object(at, "unicorn_available", return_value=available):
                outcome = lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
                self.assertEqual(outcome.status, "blocked")
                self.assertRegex(self._stage3(outcome)["reason"], f"available for current image: {reason}")
            (image / "firmware.elf").unlink(missing_ok=True)

        traces = cfg.state_dir / "traces"
        traces.mkdir()
        with mock.patch.object(at, "unicorn_available", return_value=False):
            for elf, matches in (("a" * 64, False), (self.ref_image.elf_sha256, True)):
                self._stamp_traces(elf)
                for wl in self.workloads:
                    at.write_trace_json(traces / f"{wl.effect}.json.gz", wl.trace.to_dict())
                log = io.StringIO()
                with self.subTest(matches=matches):
                    if matches:
                        self.assertEqual(lp.run_pipeline(cfg, hooks=hooks, stream=log).status, "dry_run_ready")
                    else:
                        with self.assertRaisesRegex(ValueError, "trace image a+ does not match"):
                            lp.run_pipeline(cfg, hooks=hooks, stream=log)
                    self.assertIn("because unicorn is not installed", log.getvalue())

    def test_cached_traces_use_window_timings_from_the_current_sweep(self) -> None:
        cfg = self._full_config(self.tmp / "opt" / "refresh", workers=1, trace_frames=(2,))
        hooks, control = self._baseline_fixture(cfg)
        calls = {}
        trace, hooks.render_hash_fn = self._unvalidated_trace_hooks(calls)
        refreshed = replace(control, slots=(make_slot(end_frame=3, default_us=55_000), control.slots[1]))
        with (
            mock.patch.object(at, "unicorn_available", return_value=True),
            mock.patch.object(at, "UnicornPhantasmTracer") as tracer,
            mock.patch.object(lp, "_default_baseline_runs", side_effect=[[control], [refreshed]]),
        ):
            tracer.return_value.trace_effect.side_effect = [
                trace(wl.effect, i, None, (2,)) for i, wl in enumerate(self.workloads)
            ]
            lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
            outcome = lp.run_pipeline(replace(cfg, reset=True), hooks=hooks, stream=io.StringIO())
            self.assertEqual(tracer.return_value.trace_effect.call_count, 2)
            self.assertEqual(calls["rhash"], 1)
        stage = self._stage3(outcome)
        meta = stage["traced_effects"]["ForkFest"]
        window = at.read_trace_json(Path(meta["trace_path"]))["windows"][0]
        self.assertEqual(window["anchor_us"], 55_000)
        self.assertEqual(meta["frame_anchors_us"], {"2": 55_000})

    def test_resume_with_another_baseline_sweep_reads_its_peaks_once(self) -> None:
        cfg = self._full_config(self.tmp / "opt" / "resweep", workers=1, trace_frames=(2,), seeds=(1,), max_candidates=12)
        hooks, control = self._baseline_fixture(cfg)
        hooks.control_runs_fn = None
        calls: dict[str, int] = {}
        trace, hooks.render_hash_fn = self._unvalidated_trace_hooks(calls)
        slot = make_slot("ForkFest", 0, "boot", end_frame=3, default_us=55_000)
        later = replace(slot, frames_by_number={2: 54_000, 3: 55_000})
        resweep = replace(control, slots=(later, control.slots[1]), log_sha256="9" * 64)
        slots = {wl.effect: i for i, wl in enumerate(self.workloads)}
        with (
            mock.patch.object(at, "unicorn_available", return_value=True),
            mock.patch.object(at, "UnicornPhantasmTracer") as tracer,
            mock.patch.object(lp, "_default_baseline_runs", return_value=[control]) as sweep,
            mock.patch.object(lp, "_auto_trace_workloads", wraps=lp._auto_trace_workloads) as stage3,
        ):
            tracer.return_value.trace_effect.side_effect = lambda eff, frames: trace(eff, slots[eff], None, frames)
            for runs, stage3_runs, traced in (([control], 1, [2]), ([control], 1, [2]),
                                              ([resweep], 2, [2, 3]), ([resweep], 2, [2, 3])):
                sweep.return_value = runs
                outcome = lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
                self.assertEqual(outcome.status, "done")
                self.assertEqual(stage3.call_count, stage3_runs)
                index = json.loads((cfg.state_dir / "traces_index.json").read_bytes())["workloads"]
                fork = next(row for row in index if row["effect"] == "ForkFest")
                self.assertEqual(fork["certified_frames"], traced)
                self.assertEqual(fork["control_peaks_us"]["reference"], max(runs[0].slots[0].frames_by_number.values()))

    def test_cached_traces_are_recaptured_by_another_unicorn_version(self) -> None:
        cfg = self._full_config(self.tmp / "opt" / "engine", workers=1, trace_frames=(2,))
        hooks, control = self._baseline_fixture(cfg)
        missing = lp.metadata.PackageNotFoundError("unicorn")
        with (
            mock.patch.object(at, "unicorn_available", return_value=True),
            mock.patch.object(at, "UnicornPhantasmTracer") as tracer,
            mock.patch.object(lp, "_default_baseline_runs", return_value=[control]),
            mock.patch.object(lp.metadata, "version") as version,
        ):
            capture = tracer.return_value.trace_effect
            capture.side_effect = [wl.trace for wl in self.workloads] * 3
            for installed, captures in (("2.1.1", 1), ("2.1.1", 1), ("2.1.2", 2), (missing, 3), ("2.1.2", 3)):
                with self.subTest(installed=installed):
                    version.side_effect = missing if installed is missing else None
                    version.return_value = installed
                    lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
                    self.assertEqual(capture.call_count, captures * len(self.workloads))

    def test_reset_dry_run_defers_the_observed_baseline_context(self) -> None:
        cfg = self._full_config(self.tmp / "opt" / "live_then_dry", workers=1, trace_frames=(2,), policy_path=None)
        hooks, control = self._baseline_fixture(cfg)
        observed = replace(control, slots=(control.slots[0], replace(control.slots[1], observed_predecessor="boot")))
        hooks.control_runs_fn = None
        with (
            mock.patch.object(at, "unicorn_available", return_value=True),
            mock.patch.object(at, "UnicornPhantasmTracer") as tracer,
            mock.patch.object(lp, "_default_baseline_runs", return_value=[observed]) as capture,
        ):
            tracer.return_value.trace_effect.side_effect = [wl.trace for wl in self.workloads]
            lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
            ledger = cfg.state_dir / "baseline_ledger.json"
            before = ledger.read_bytes()
            dry = lp.run_pipeline(replace(cfg, dry_run=True, reset=True), hooks=hooks, stream=io.StringIO())
            self.assertEqual(dry.status, "dry_run_ready")
            capture.assert_called_once()
            self.assertEqual(ledger.read_bytes(), before)

    def test_dry_run_preserves_completed_hardware_stages_and_recommendation(self) -> None:
        state_dir = self.tmp / "opt" / "dry_after_done"
        hooks, counts = self._build_hooks()
        cfg = self._full_config(state_dir)
        completed = lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
        self.assertEqual(completed.status, "done")
        recommendation = completed.recommendation_path.read_bytes()
        checkpoint = json.loads(completed.checkpoint_path.read_bytes())
        completed_counts = dict(counts)

        dry = lp.run_pipeline(replace(cfg, dry_run=True), hooks=hooks, stream=io.StringIO())
        self.assertEqual(dry.status, "dry_run_ready")
        self.assertTrue((state_dir / "schedule.json").is_file())
        self.assertEqual(dry.recommendation_path.read_bytes(), recommendation)
        after = json.loads(dry.checkpoint_path.read_bytes())
        self.assertEqual(after["status"], "done")
        for stage in ("device_select", "qualify_and_recommend"):
            self.assertEqual(after["stages"][stage], checkpoint["stages"][stage])
        self.assertEqual(lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO()).status, "done")
        self.assertEqual(counts, completed_counts)

    def test_changed_search_parameters_rerun_search_and_later_stages_on_resume(self) -> None:
        state_dir = self.tmp / "opt" / "params"
        hooks, _ = self._build_hooks()
        lp.run_pipeline(self._full_config(state_dir, dry_run=True), hooks=hooks, stream=io.StringIO())
        cp1 = json.loads((state_dir / "checkpoint.json").read_text(encoding="utf-8"))

        buf = io.StringIO()
        out = lp.run_pipeline(
            self._full_config(state_dir, dry_run=True, seeds=(3,)), hooks=hooks, stream=buf
        )
        self.assertEqual(out.status, "dry_run_ready")
        cp2 = json.loads((state_dir / "checkpoint.json").read_text(encoding="utf-8"))
        self.assertNotEqual(cp1["stages"]["search"]["key"], cp2["stages"]["search"]["key"])
        self.assertIn("search=0hit/1miss", buf.getvalue())
        self.assertEqual(cp1["stages"]["traces_and_floors"]["key"], cp2["stages"]["traces_and_floors"]["key"])

    def test_cache_keys_cover_the_payload_builders(self) -> None:
        for builder, code in (
            (lp.payloads.write_trace_payload, lp.TRACE_CODE),
            (lp.payloads.validated_trace_payload, lp.TRACE_CODE),
            (lp.payloads.search_payload, ls.SEARCH_CODE),
        ):
            with self.subTest(builder.__name__):
                self.assertIn(Path(inspect.getfile(builder)).name, code)

    def test_stage_reset_discards_the_published_decision(self) -> None:
        cfg = self._full_config(self.tmp / "opt" / "decided")
        hooks, _ = self._build_hooks()
        reports = ("recommendation.json", "winner_recipe.json", "regression_report.json")
        decision = [cfg.state_dir / name for name in reports]
        blocked = replace(hooks, workloads_override=[
            replace(wl, trace=_hypothetical_trace(wl.trace, wl.workload_id, wl.trace.windows)) for wl in self.workloads
        ])
        for name, changed, expected in (
            ("inputs", {"dry_run": True, "seeds": (3,)}, [True, False, False]),
            ("from_stage", {"dry_run": True, "from_stage": "device_select"}, [True, False, False]),
            ("blocked", {}, [False, False, False]),
        ):
            with self.subTest(name):
                lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
                self.assertTrue(all(path.is_file() for path in decision))
                rerun = blocked if name == "blocked" else hooks
                lp.run_pipeline(replace(cfg, **changed), hooks=rerun, stream=io.StringIO())
                self.assertEqual([path.is_file() for path in decision], expected)

    def test_verification_inputs_invalidate_only_the_affected_stages(self):
        cfg = self._full_config(self.tmp / "opt" / "verify", dry_run=True)
        hooks, counts = self._build_hooks()
        lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
        relinks = dict(counts["relink"])
        edited = set()
        builds = 1
        for module, relinked in (("layout_relink.py", False), ("layout_qualify.py", False),
                                 ("layout_audit.py", True), ("teensy_gate.py", True),
                                 ("stub_order.py", True)):
            edited.add(module)
            builds += relinked
            with (
                self.subTest(module=module),
                self._edited(*edited),
                mock.patch.object(lp.layout_relink, "verify_relinked_finalist",
                                  wraps=lp.layout_relink.verify_relinked_finalist) as verify,
            ):
                lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
                self.assertTrue(verify.called)
                self.assertEqual(counts["ref_state"], 1)
                self.assertEqual(counts["relink"], {cid: builds * n for cid, n in relinks.items()})

    def test_fresh_baseline_reports_invalid_or_incomplete_attempt(self) -> None:
        cfg = self._full_config(self.tmp / "opt" / "baseline")
        hooks, _ = self._build_hooks()
        build = hooks.build_and_audit_fn(cfg, cfg.state_dir)
        roster = build.image_record.playlist

        with (
            mock.patch.object(qp, "run_pair", side_effect=broken_sweep) as sweep,
            mock.patch.object(lq, "parse_hardware_capture", side_effect=ValueError("bad receipt")),
        ):
            with self.assertRaisesRegex(RuntimeError, "attempt_01.*bad receipt"):
                lp._default_baseline_runs(build, cfg.state_dir, cfg.ports, roster)
            sweep.side_effect = None
            with self.assertRaisesRegex(RuntimeError, "incomplete.*attempt_02"):
                lp._default_baseline_runs(build, cfg.state_dir, cfg.ports, roster)

    def _baseline_sweep(self, directory: Path) -> None:
        """Write a paired COM3/COM4 sweep of the baseline image."""
        artifacts = {ext: f"baseline-{ext}".encode() for ext in ("elf", "map", "hex")}
        write_sweep_dir(directory, {"commit": self.commit_sha}, (56_000, 52_000), artifacts)

    def _baseline_log(self, path: Path) -> Path:
        """Write one COM3 capture covering the whole roster on the baseline image."""
        builds = [f"build idx={idx} build=50 window=50 budget=100 margin=50 us\n" for idx in (0, 1, 0)]
        return write_capture(
            path, "profile selected index=0 segment=0 role=standalone rows=2 rpm=480\n" + "ft 56000 2\n".join(builds),
            source_sha=self.commit_sha, hex_sha256=self.ref_image.hex_sha256,
        )

    def test_paired_sweep_assigns_playlist_halves_in_numeric_port_order(self) -> None:
        cfg = self._full_config(self.tmp / "opt" / "port_order", workers=1, trace_frames=(2,))
        hooks, _ = self._baseline_fixture(cfg)
        for ports in (("COM3", "COM10"), ("COM10", "COM3")):
            with (
                self.subTest(ports=ports),
                mock.patch.object(at, "unicorn_available", return_value=True),
                mock.patch.object(qp, "run_pair", side_effect=RuntimeError("fresh sweep")) as pair,
                self.assertRaisesRegex(RuntimeError, "fresh sweep"),
            ):
                lp.run_pipeline(replace(cfg, ports=ports), hooks=hooks, stream=io.StringIO())
            self.assertEqual(pair.call_args.args[1], ["COM3", "COM10"])

    def test_baseline_sweep_reuse_requires_its_boards_on_the_configured_ports(self) -> None:
        cfg = self._full_config(self.tmp / "opt" / "ports")
        build = self._build_hooks()[0].build_and_audit_fn(cfg, cfg.state_dir)
        roster = build.image_record.playlist
        profile = self.tmp / "sweep"
        self._baseline_sweep(profile)
        log = self._baseline_log(self.tmp / "profile.log")
        cached = cfg.state_dir / "cached"
        self._baseline_sweep(cached / "attempt_01")
        for root, source in ((cached, None), (cfg.state_dir / "directory", profile), (cfg.state_dir / "log", log)):
            with (self.subTest(root=root.name),
                  mock.patch.object(qp, "run_pair", side_effect=RuntimeError("fresh sweep"))):
                runs = lp._default_baseline_runs(build, root, ("com4", "COM3"), roster, profile_path=source)
                self.assertLessEqual({run.port for run in runs}, {"COM3", "COM4"})
                with self.assertRaisesRegex(RuntimeError, "fresh sweep"):
                    lp._default_baseline_runs(build, root, ("COM5", "COM6"), roster, profile_path=source)

    def test_profile_sweep_supplies_the_baseline_before_the_cache_unless_rebuilt(self) -> None:
        cfg = self._full_config(self.tmp / "opt" / "profile_first")
        build = self._build_hooks()[0].build_and_audit_fn(cfg, cfg.state_dir)
        root, profile = self.tmp / "cached", self.tmp / "sweep"
        self._baseline_sweep(root / "attempt_01")
        self._baseline_sweep(profile)

        def sources(**options: Any) -> set[Path]:
            runs = lp._default_baseline_runs(
                build, root, cfg.ports, self.ref_image.playlist, profile_path=profile, **options)
            return {run.log_path.parent for run in runs}

        self.assertEqual(sources(), {profile})
        errors = io.StringIO()
        with (mock.patch.object(sys, "stderr", errors),
              mock.patch.object(qp, "run_pair", side_effect=RuntimeError("fresh sweep")),
              self.assertRaisesRegex(RuntimeError, "fresh sweep")):
            sources(force_fresh=True)
        self.assertRegex(errors.getvalue(), "--profile .*sweep does not supply the baseline.*--rebuild baseline")
        shutil.rmtree(profile)
        profile.mkdir()
        with mock.patch.object(sys, "stderr", errors):
            self.assertEqual(sources(), {root / "attempt_01"})

    def test_unusable_profile_is_explained_before_a_fresh_baseline_sweep(self) -> None:
        cfg = self._full_config(self.tmp / "opt" / "profile")
        build = self._build_hooks()[0].build_and_audit_fn(cfg, cfg.state_dir)
        sweep = self.tmp / "sweep"
        self._baseline_sweep(sweep)
        partial = self.tmp / "partial"
        partial.mkdir()
        shutil.copy(sweep / "full-sweep-COM3.log", partial)
        log = self._baseline_log(self.tmp / "profile.log")
        corrupt = self.tmp / "corrupt.log"
        corrupt.write_bytes(b"\xff")
        table = self.tmp / "peaks.csv"
        table.write_text("Effect,Peak frame\nForkFest,2\n", encoding="utf-8")
        other = replace(build, image_record=replace(self.ref_image, hex_sha256="f" * 64))
        for audit, ports, profile, reason in (
            (build, cfg.ports, corrupt, "can't decode"),
            (build, cfg.ports, partial, "incomplete roster"),
            (other, cfg.ports, log, "wrong HEX digest"),
            (other, cfg.ports, sweep, "full-sweep-COM4.log: wrong HEX digest"),
            (build, ("COM5", "COM6"), sweep, "other ports than COM5 COM6"),
            (build, cfg.ports, table, None),
        ):
            errors = io.StringIO()
            with (self.subTest(profile=profile.name, reason=reason), mock.patch.object(sys, "stderr", errors),
                  mock.patch.object(qp, "run_pair", side_effect=RuntimeError("fresh sweep"))):
                with self.assertRaisesRegex(RuntimeError, "fresh sweep"):
                    lp._default_baseline_runs(audit, cfg.state_dir / "cache", ports,
                                              self.ref_image.playlist, profile_path=profile)
                if reason is None:
                    self.assertEqual(errors.getvalue(), "")
                else:
                    self.assertIn(reason, errors.getvalue())
                    self.assertIn(str(profile), errors.getvalue())

    def test_capture_reuse_requires_matching_controls_and_age(self) -> None:
        state_dir = self.tmp / "opt" / "capture_reuse"
        hooks, counts = self._build_hooks()
        lp.run_pipeline(self._full_config(state_dir), hooks=hooks, stream=io.StringIO())
        measured = counts["measure_total"]

        self.tree_sha = "e" * 40
        recaptured_hooks, recaptured_counts = self._build_hooks(control_log_tag=b"ctrl-log-recaptured")
        lp.run_pipeline(self._full_config(state_dir), hooks=recaptured_hooks, stream=io.StringIO())
        self.assertEqual(recaptured_counts["measure_total"], measured)

        self.tree_sha = "f" * 40
        aged_hooks, aged_counts = self._build_hooks(control_log_tag=b"ctrl-log-recaptured")
        lp.run_pipeline(
            self._full_config(state_dir, max_capture_age_days=0.0), hooks=aged_hooks, stream=io.StringIO()
        )
        self.assertEqual(aged_counts["measure_total"], measured)

    def test_edited_capture_code_measures_completed_finalists_again(self) -> None:
        cfg = self._full_config(self.tmp / "opt" / "capture_code")
        hooks, counts = self._build_hooks()
        lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
        measured = counts["measure_total"]
        self.assertGreater(measured, 0)
        with self._edited("profile_one.sh"):
            lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
        self.assertEqual(counts["measure_total"], 2 * measured)

    def test_rebuild_bypasses_cached_relinks(self) -> None:
        state_dir = self.tmp / "opt" / "rebuild"
        hooks, counts = self._build_hooks()
        lp.run_pipeline(self._full_config(state_dir, dry_run=True), hooks=hooks, stream=io.StringIO())
        relinks = counts["relink_total"]
        self.assertGreater(relinks, 0)

        self.tree_sha = "c" * 40
        lp.run_pipeline(self._full_config(state_dir, dry_run=True), hooks=hooks, stream=io.StringIO())
        self.assertEqual(counts["relink_total"], relinks)

        lp.run_pipeline(
            self._full_config(state_dir, dry_run=True, rebuild=("relink",)), hooks=hooks, stream=io.StringIO()
        )
        self.assertEqual(counts["relink_total"], 2 * relinks)

    def test_rebuild_refreshes_completed_traces_hashes_and_captures(self) -> None:
        cfg = self._full_config(self.tmp / "opt" / "refresh", seeds=(1,), max_candidates=16, shortlist_size=1)
        hooks, counts = self._build_hooks(supply_workloads=False)
        calls = {}
        hooks.trace_effect_fn, hooks.render_hash_fn = self._unvalidated_trace_hooks(calls)
        lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
        measured = counts["measure_total"]
        self.assertGreater(measured, 0)
        lp.run_pipeline(replace(cfg, rebuild=("render_hashes",)), hooks=hooks, stream=io.StringIO())
        self.assertEqual(calls, {"trace": 2, "rhash": 2})
        lp.run_pipeline(replace(cfg, rebuild=("captures",)), hooks=hooks, stream=io.StringIO())
        self.assertEqual(counts["measure_total"], 2 * measured)
        lp.run_pipeline(replace(cfg, no_cache=True), hooks=hooks, stream=io.StringIO())
        self.assertEqual(calls, {"trace": 4, "rhash": 3})
        self.assertEqual(counts["measure_total"], 3 * measured)

    def test_capture_ledger_merges_all_identities_on_save(self) -> None:
        path = self.tmp / "capture_ledger.json"
        keys = ("capture_names", "log_sha256s", "raw_payload_sha256s", "receipt_sha256s")
        path.write_text(json.dumps({"schema": 1, **{key: [f"z-{key}"] for key in keys}}), encoding="utf-8")
        ledger = lq.CaptureLedger()
        ledger.update_from_dict({"schema": 1, **{key: [f"a-{key}"] for key in keys}})
        ledger.save(path)
        expected = {key: [f"a-{key}", f"z-{key}"] for key in keys}
        self.assertEqual(lq.CaptureLedger.load(path).to_dict(), {"schema": 1, **expected})

    def test_capture_ledger_anti_reuse_survives_reset_and_from_stage(self) -> None:
        state_dir = self.tmp / "opt" / "antireuse"
        hooks, counts = self._build_hooks()
        cfg = self._full_config(state_dir, seeds=(1,), max_candidates=16, shortlist_size=1)
        first = lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
        self.assertEqual(first.exit_code, lp.EXIT_OK)

        # Distinct timings isolate reuse of this capture from every selection run.
        pre_reset_dir = self.tmp / "pre_reset_capture"
        winner_cid = next(iter(counts["relink"]))
        hex_blob = f"winner-{winner_cid}".encode("utf-8")
        pre_meta, pre_logs = _write_sweep_logs(
            pre_reset_dir,
            commit_sha=self.commit_sha,
            draw_fork=54_517,
            draw_ash=51_917,
            hex_bytes=hex_blob,
            tag="pre-reset-selection",
        )
        ledger = lq.CaptureLedger.load(first.ledger_path)
        for p in pre_logs:
            ledger.register_capture(p)
        ledger.save(first.ledger_path)

        # Now run with --reset and offer the pre-reset capture as acceptance evidence.
        hooks_reuse, _ = self._build_hooks()
        orig_qualify = hooks_reuse.qualify_fn
        assert orig_qualify is not None

        def qualify_offering_pre_reset(
            challenge: lq.FrozenChallenge,
            ba: lp.BuildAuditResult,
            evidence_dir: Path,
            ports: tuple[str, str],
        ) -> lp.QualificationArtifact:
            art = orig_qualify(challenge, ba, evidence_dir, ports)
            return lp.QualificationArtifact(
                evidence_dir=pre_reset_dir,
                build_meta=pre_meta,
                candidate_runs=art.candidate_runs,
                control_runs=art.control_runs,
            )

        hooks_reuse.qualify_fn = qualify_offering_pre_reset
        cfg_reset = replace(cfg, reset=True)
        second = lp.run_pipeline(cfg_reset, hooks=hooks_reuse, stream=io.StringIO())
        self.assertEqual(second.exit_code, lp.EXIT_OK)
        rec = json.loads((state_dir / "recommendation.json").read_text(encoding="utf-8"))
        self.assertEqual(rec["status"], "retain_incumbent")
        self.assertFalse(rec["recommend"])
        self.assertTrue(rec["rejected_reuse"])

        # Re-entering via --from-stage must also preserve capture_ledger.json and reject reuse.
        cfg_from = replace(cfg, from_stage="qualify_and_recommend")
        third = lp.run_pipeline(cfg_from, hooks=hooks_reuse, stream=io.StringIO())
        self.assertEqual(third.exit_code, lp.EXIT_OK)
        rec3 = json.loads((state_dir / "recommendation.json").read_text(encoding="utf-8"))
        self.assertEqual(rec3["status"], "retain_incumbent")
        self.assertTrue(rec3["rejected_reuse"])

    def test_cli_normalizes_com_ports_only(self) -> None:
        args = lp.build_parser().parse_args(["--ports", "com3", "/dev/ttyACM0"])
        self.assertEqual(lp._pipeline_config(args).ports, ("COM3", "/dev/ttyACM0"))

    def test_cli_optimizes_only_the_checkout_that_holds_the_tool(self) -> None:
        parser = lp.build_parser()
        self.assertEqual(lp._pipeline_config(parser.parse_args([])).repo_root, TOOLS.parent)
        with mock.patch.object(sys, "stderr", new_callable=io.StringIO), self.assertRaises(SystemExit):
            parser.parse_args(["--repo-root", str(self.tmp)])

    def test_cli_coverage_budgets_require_adaptive_coverage(self) -> None:
        budgets = (("coverage_rounds", 8), ("coverage_frames", 3), ("coverage_error_us", 1.5))
        enablers = (["--adaptive-coverage"], ["--coverage-bins", "0"], ["--coverage-phases", "p.csv"],
                    ["--coverage-failures", "f.json"])
        for name, value in budgets:
            flags = [f"--{name.replace('_', '-')}", str(value)]
            with (
                self.subTest(name),
                mock.patch.object(lp, "run_pipeline", return_value=mock.Mock(exit_code=0)) as run,
                mock.patch.object(sys, "stderr", new_callable=io.StringIO) as stderr,
            ):
                with self.assertRaises(SystemExit):
                    lp.main(flags)
                self.assertIn(f"{flags[0]} requires --adaptive-coverage", stderr.getvalue())
                run.assert_not_called()
                for enabler in enablers:
                    self.assertEqual(lp.main([*flags, *enabler]), 0)
                    self.assertEqual(getattr(run.call_args.args[0], name), value)

    def test_cli_rejects_a_worker_count_below_one(self) -> None:
        for count in ("0", "-2"):
            errors = io.StringIO()
            with (self.subTest(count), mock.patch.object(sys, "stderr", errors),
                  mock.patch.object(lp, "_run_pipeline_pass") as run):
                self.assertEqual(lp.main(["--dry-run", "--workers", count]), lp.EXIT_USAGE)
                self.assertIn("workers must be positive", errors.getvalue())
                run.assert_not_called()

    def test_cli_rejects_invalid_budgets_before_starting_a_pass(self) -> None:
        for flag, *values in (
            ("--ports", "COM3", "com3"),
            ("--min-gain-us", "-1"), ("--shortlist-size", "0"), ("--minimum-margin-us", "-1"),
            ("--max-added-padding-bytes", "-1"), ("--max-episodes-per-window", "0"),
            ("--cpsat-time-limit-s", "nan"), ("--max-candidates", "-1"), ("--time-limit", "-1"),
            ("--coverage-rounds", "-1"), ("--coverage-frames", "0"), ("--coverage-error-us", "-1"),
            ("--device-budget-minutes", "-1"), ("--trace-frames", "2", "1"), ("--effects", "ForkFest", "ForkFest"),
        ):
            with (
                self.subTest(flag), mock.patch.object(sys, "stderr", new_callable=io.StringIO) as errors,
                mock.patch.object(lp, "_run_pipeline_pass", return_value=mock.Mock(status="done", exit_code=0)) as run,
            ):
                self.assertEqual(lp.main(["--adaptive-coverage", flag, *values]), lp.EXIT_USAGE)
                run.assert_not_called()
                self.assertIn(flag, errors.getvalue())

    def test_cli_accepts_minimum_budgets(self) -> None:
        with mock.patch.object(lp, "_run_pipeline_pass", return_value=mock.Mock(status="done", exit_code=0)) as run:
            self.assertEqual(lp.main([
                "--min-gain-us", "0", "--shortlist-size", "1", "--minimum-margin-us", "0",
                "--max-added-padding-bytes", "0", "--max-episodes-per-window", "1",
                "--cpsat-time-limit-s", "0", "--max-candidates", "0", "--time-limit", "0",
                "--adaptive-coverage", "--coverage-rounds", "0", "--coverage-frames", "1",
                "--coverage-error-us", "0", "--device-budget-minutes", "0",
            ]), 0)
            run.assert_called_once()

    def test_cli_rejects_a_negative_or_nan_capture_age(self) -> None:
        for value in ("-1", "nan"):
            errors = io.StringIO()
            with (self.subTest(value=value), mock.patch.object(sys, "stderr", errors),
                  mock.patch.object(lp, "_run_pipeline_pass") as run):
                self.assertEqual(lp.main([f"--capture-max-age-days={value}"]), lp.EXIT_USAGE)
                run.assert_not_called()
                self.assertIn("--capture-max-age-days must be finite and non-negative", errors.getvalue())

    def test_cli_reports_missing_or_malformed_elite_recipe(self) -> None:
        recipe = self.tmp / "elite.json"
        for expected in (lp.EXIT_FAILED, lp.EXIT_USAGE):
            with mock.patch.object(sys, "stderr", new_callable=io.StringIO) as stderr:
                self.assertEqual(lp.main(["--elite-recipe", str(recipe)]), expected)
            self.assertEqual(len(stderr.getvalue().splitlines()), 1)
            recipe.write_text("{", encoding="utf-8")

    def test_default_live_capture_refuses_repeats_before_the_baseline(self) -> None:
        self.policy_path.write_text(json.dumps(dict(self.policy_dict, repeat_count=2)), encoding="utf-8")
        cfg = self._full_config(self.tmp / "opt" / "repeats")
        hooks, _ = self._build_hooks()
        hooks.measure_workload_fn = None
        hooks.control_runs_fn = None
        with mock.patch.object(lp, "_default_baseline_runs", side_effect=AssertionError("unexpected capture")):
            with self.assertRaisesRegex(ValueError, "repeat_count.*schedule.*select"):
                lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
            dry = lp.run_pipeline(replace(cfg, dry_run=True), hooks=hooks, stream=io.StringIO())
        rows = json.loads((dry.state_dir / "schedule.json").read_bytes())["schedule"]
        self.assertEqual({(row["repeat_index"], *row["image_order"]) for row in rows},
                         {(0, "candidate", "reference"), (1, "reference", "candidate")})

    def test_cli_status_and_dry_run_modes(self) -> None:
        state_dir = self.tmp / "opt" / "dryrun"
        hooks, counts = self._build_hooks()
        dry_cfg = self._full_config(state_dir, seeds=(1,), max_candidates=16, dry_run=True)
        dry_out = lp.run_pipeline(dry_cfg, hooks=hooks, stream=io.StringIO())
        self.assertEqual(dry_out.exit_code, lp.EXIT_OK)
        self.assertEqual(dry_out.status, "dry_run_ready")
        schedule = json.loads((state_dir / "schedule.json").read_bytes())
        rows = schedule["schedule"]
        self.assertEqual(schedule["count"], len(rows))
        predecessors = {wl["workload_id"]: wl["required_predecessor"] for wl in self.policy_dict["workloads"]}
        for row in rows:
            self.assertNotIn("port", row)
            self.assertNotIn("board_serial", row)
            self.assertNotIn("image_order", row)
            self.assertEqual((row["required_predecessor"], row["segment"], row["frame_range"]),
                             (predecessors[row["workload_id"]], 0, [2, None]))
        stages = json.loads(dry_out.checkpoint_path.read_bytes())["stages"]
        relinks = stages["relink_finalists"]["relinked_finalists"]
        verified = [lq.ShortlistFinalist.from_dict(rec["shortlist_finalist"]) for rec in relinks.values() if rec["passed"]]
        self.assertEqual(len(verified), 2)
        self.assertEqual(
            sorted((row["candidate_id"], row["workload_id"]) for row in rows),
            sorted((f.candidate_id, wid) for f in verified for wid in f.ordered_workloads(("w_fork",))),
        )
        self.assertEqual(counts["measure_total"], 0)
        self.assertEqual(counts["qualify"], 0)

        status_buf = io.StringIO()
        status_cfg = lp.PipelineConfig(
            repo_root=TOOLS.parent,
            state_dir=state_dir,
            status_only=True,
        )
        st_out = lp.run_pipeline(status_cfg, hooks=hooks, stream=status_buf)
        self.assertEqual(st_out.exit_code, lp.EXIT_OK)
        table = status_buf.getvalue()
        for stage in lp.PIPELINE_STAGES:
            self.assertIn(stage, table)
        self.assertIn("dry_run_ready", table)

    def test_stage3_per_effect_checkpoint_resume_mid_roster(self) -> None:
        state_dir = self.tmp / "opt" / "crash3"
        hooks, _ = self._build_hooks(supply_workloads=False)
        trace_calls: list[str] = []
        fail_once = {"done": False}
        by_effect = {wl.effect: wl.trace for wl in self.workloads}

        def fake_trace(effect: str, slot_idx: int, ba: lp.BuildAuditResult, frames: tuple[int, ...]) -> lr.TraceRecord:
            trace_calls.append(effect)
            if effect == "AshCloud" and not fail_once["done"]:
                fail_once["done"] = True
                raise RuntimeError("simulated interruption during effect 2/2")
            assert by_effect[effect] is not None
            return by_effect[effect]

        hooks.trace_effect_fn = fake_trace
        cfg = self._full_config(state_dir, seeds=(1,), max_candidates=16, shortlist_size=1, dry_run=True)
        with self.assertRaisesRegex(RuntimeError, "simulated interruption"):
            lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())

        cp = json.loads((state_dir / "checkpoint.json").read_text(encoding="utf-8"))
        traced_map = cp["stages"]["traces_and_floors"]["traced_effects"]
        self.assertIn("ForkFest", traced_map)
        self.assertNotIn("AshCloud", traced_map)
        self.assertTrue((state_dir / "traces" / "ForkFest.json.gz").is_file())

        # Resume: ForkFest must NOT be re-traced.
        out = lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
        self.assertEqual(out.exit_code, lp.EXIT_OK)
        self.assertEqual(trace_calls, ["ForkFest", "AshCloud", "AshCloud"])
        self.assertTrue((state_dir / "floors.json").is_file())
        self.assertTrue((state_dir / "traces_index.json").is_file())

    def test_changed_floor_inputs_recompute_cached_floors_without_retracing(self) -> None:
        hooks, _ = self._build_hooks(supply_workloads=False)
        by_effect = {wl.effect: wl.trace for wl in self.workloads}
        hooks.trace_effect_fn = mock.Mock(side_effect=lambda effect, *_: by_effect[effect])
        cfg = self._full_config(self.tmp / "opt" / "backend", seeds=(1,), max_candidates=16, dry_run=True)
        changed_code = (*lp.FLOOR_CODE, "layout_cache.py")
        for digest, floor_code, recomputed in (
            ("old", lp.FLOOR_CODE, 2), ("old", lp.FLOOR_CODE, 0),
            ("new", lp.FLOOR_CODE, 2), ("new", changed_code, 2),
        ):
            with (
                self.subTest(digest=digest, floor_code=floor_code),
                mock.patch.object(lp.layout_native, "build_digest", return_value=digest),
                mock.patch.object(lp, "FLOOR_CODE", floor_code),
                mock.patch.object(lm, "trace_floor", wraps=lm.trace_floor) as floor,
            ):
                outcome = lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
                self.assertEqual(outcome.status, "dry_run_ready")
                self.assertEqual(floor.call_count, recomputed)
                self.assertEqual(hooks.trace_effect_fn.call_count, 2)

    def test_stage3_resume_restores_missing_indexed_trace_from_cache(self) -> None:
        state_dir = self.tmp / "opt" / "restore_trace"
        hooks, _ = self._build_hooks(supply_workloads=False)
        trace = mock.Mock(side_effect=lambda effect, slot, build, frames: self.workloads[slot].trace)
        hooks.trace_effect_fn = trace
        cfg = self._full_config(state_dir, policy_path=None, dry_run=True, seeds=(1,), max_candidates=16)
        first = lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
        self.assertEqual(first.exit_code, lp.EXIT_OK)
        missing = state_dir / "traces" / "ForkFest.json.gz"
        missing.unlink()
        with self.assertRaisesRegex(FileNotFoundError, "ForkFest"):
            lp.load_workloads_from_path(missing.parent)

        trace.reset_mock()
        resumed = lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
        self.assertEqual(resumed.exit_code, lp.EXIT_OK)
        trace.assert_not_called()
        self.assertTrue(missing.is_file())
        restored = lp.load_workloads_from_path(missing.parent)
        self.assertCountEqual([wl.workload_id for wl in restored], [wl.workload_id for wl in self.workloads])

    def test_stage3_profile_csv_guides_peak_frames(self) -> None:
        state_dir = self.tmp / "opt" / "profile_guided"
        profile_csv = self.tmp / "profile.csv"
        profile_csv.write_text(
            "Effect,Board,Peak ms,Peak frame\n"
            "ForkFest,COM4,54.596,498\n",
            encoding="utf-8",
        )
        hooks, _ = self._build_hooks(supply_workloads=False)
        seen_frames: dict[str, tuple[int, ...]] = {}
        by_effect = {wl.effect: wl.trace for wl in self.workloads}

        def fake_trace(effect: str, slot_idx: int, ba: lp.BuildAuditResult, frames: tuple[int, ...]) -> lr.TraceRecord:
            seen_frames[effect] = tuple(frames)
            assert by_effect[effect] is not None
            return by_effect[effect]

        hooks.trace_effect_fn = fake_trace
        cfg = self._full_config(
            state_dir, profile_path=profile_csv, trace_frames=(2, 16),
            seeds=(1,), max_candidates=16, shortlist_size=1, dry_run=True,
        )
        out = lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
        self.assertEqual(out.exit_code, lp.EXIT_OK)
        self.assertEqual(seen_frames["ForkFest"], (497, 498))
        self.assertEqual(seen_frames["AshCloud"], (2, 16))

    def test_stage3_rejects_a_profile_without_peak_frames(self) -> None:
        empty = self.tmp / "empty_sweep"
        empty.mkdir()
        truncated = self.tmp / "truncated.log"
        truncated.write_text(
            "build idx=0 build=7500 window=7500 budget=62500 margin=55000 us\n", encoding="utf-8")
        hooks, _ = self._build_hooks(supply_workloads=False)
        hooks.trace_effect_fn = mock.Mock()
        for profile in (empty, truncated):
            cfg = self._full_config(self.tmp / "opt" / profile.stem, profile_path=profile, dry_run=True)
            with self.subTest(profile=profile.name), self.assertRaisesRegex(ValueError, "no peak frames"):
                lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
        hooks.trace_effect_fn.assert_not_called()

    def test_stage3_unvalidated_unicorn_traces_persist_floors_and_block(self) -> None:
        state_dir = self.tmp / "opt" / "unvalidated3"
        hooks, _ = self._build_hooks(supply_workloads=False)
        calls: dict[str, int] = {}
        hooks.trace_effect_fn, _ = self._unvalidated_trace_hooks(calls)
        cfg = self._full_config(state_dir, dry_run=True, seeds=(1,), max_candidates=16, shortlist_size=1)
        out = lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
        self.assertEqual(out.exit_code, lp.EXIT_BLOCKED)
        self.assertEqual(out.status, "blocked")
        self.assertTrue((state_dir / "floors.json").is_file())
        self.assertTrue((state_dir / "traces" / "ForkFest.json.gz").is_file())
        self.assertTrue((state_dir / "traces" / "AshCloud.json.gz").is_file())
        checkpoint = json.loads(out.checkpoint_path.read_bytes())
        action = lp.format_status_table(checkpoint, state_dir).splitlines()[-1]
        self.assertIn("without --dry-run", action)
        self.assertIn("--device-observations", action)
        self.assertNotIn("--traces", action)

        self.assertEqual(calls["trace"], 2)
        obs_path = self.tmp / "dev_obs.json"
        resumed_cfg = replace(cfg, device_observations_path=obs_path)
        empty = {"branch_counts": {}, "block_counts": {}}
        observations = {
            wl.workload_id: {
                "source": "teensy40_hardware",
                **empty,
                "frames": {str(w.frame): empty for w in wl.trace.windows},
            }
            for wl in self.workloads
        }
        obs_path.write_text(json.dumps(observations), encoding="utf-8")
        blocked = lp.run_pipeline(resumed_cfg, hooks=hooks, stream=io.StringIO())
        self.assertEqual(blocked.exit_code, lp.EXIT_BLOCKED)

        for wl in self.workloads:
            observations[wl.workload_id] = {"frames": {
                str(w.frame): {"render_hash": hashlib.sha256(f"{wl.effect}:{w.frame}".encode()).hexdigest()}
                for w in wl.trace.windows
            }}
        obs_path.write_text(json.dumps(observations), encoding="utf-8")
        resumed_out = lp.run_pipeline(resumed_cfg, hooks=hooks, stream=io.StringIO())
        self.assertEqual(resumed_out.exit_code, lp.EXIT_OK)
        self.assertEqual(resumed_out.status, "dry_run_ready")
        self.assertEqual(calls["trace"], 2)

    def test_block_count_observations_validate_a_stored_trace(self) -> None:
        path = self.tmp / "observations.json"
        hooks, _ = self._build_hooks(supply_workloads=False)
        calls: dict[str, int] = {}
        hooks.trace_effect_fn, _ = self._unvalidated_trace_hooks(calls)
        for count, status in ((21, "blocked"), (20, "dry_run_ready")):
            path.write_text(json.dumps({
                wl.workload_id: {"block_counts": {f"{wl.effect}+0": count}} for wl in self.workloads
            }), encoding="utf-8")
            cfg = self._full_config(
                self.tmp / "opt" / str(count), dry_run=True, trace_frames=(2, 3),
                device_observations_path=path, seeds=(1,), max_candidates=12,
            )
            with self.subTest(count=count):
                self.assertEqual(lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO()).status, status)
        self.assertEqual(calls["trace"], 2)

    def test_observations_and_peaks_from_hardware_runs_validates_unicorn_trace(self) -> None:
        slot = lq.SlotCapture(
            effect="ForkFest",
            slot_index=0,
            observed_predecessor="boot",
            segment=0,
            rpm=480,
            mode="standalone",
            setup_us=7_500,
            margin_us=55_000,
            frames_by_number={2: 41_000, 497: 53_100, 498: 54_596},
            spills=0,
        )
        run = lq.HardwareRun(
            source_sha="abc123",
            hex_sha256="f" * 64,
            slots=(slot,),
            port="COM3",
            board_serial="6362410",
        )
        obs_map, peak_map = lp._observations_and_peaks_from_runs([run])
        self.assertEqual(peak_map["ForkFest"], (497, 498))
        self.assertEqual(obs_map["ForkFest:s0"]["source"], "teensy40_hardware")
        self.assertEqual(obs_map["ForkFest:s0"]["frames"]["498"]["anchor_us"], 54596.0)

        base = self.workloads[0].trace
        assert base is not None
        window = lr.FrameTraceWindow(frame=498, runs=base.windows[0].runs)
        hypo = _hypothetical_trace(base, "ForkFest:s0", (window,))
        # Timing-only anchor_us cannot establish device validation.
        timing_only = at.validate_ordered_trace_against_device(hypo, obs_map["ForkFest:s0"])
        self.assertEqual(timing_only.status, "hypothetical")
        self.assertFalse(timing_only.trace.device_validated)
        self.assertFalse(timing_only.trace.control_flow_matched)
        self.assertFalse(timing_only.trace.render_output_matched)
        self.assertIn("missing_control_flow_or_render_check", timing_only.trace.unknowns)
        self.assertEqual(timing_only.trace.windows[0].anchor_us, 54596.0)

        # Adding a concrete control-flow or render check validates the trace.
        obs_with_render = {
            **obs_map["ForkFest:s0"],
            "render_hash": "a" * 64,
        }
        validated = at.validate_ordered_trace_against_device(
            hypo,
            obs_with_render,
            recorded_render_hashes={498: "a" * 64},
        )
        self.assertEqual(validated.status, "validated")
        self.assertTrue(validated.trace.device_validated)
        self.assertEqual(validated.trace.windows[0].anchor_us, 54596.0)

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
        fake_hw_run = lq.HardwareRun(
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
            mock.patch("layout_pipeline.lq.parse_hardware_capture", return_value=fake_hw_run),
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

    def _unvalidated_trace_hooks(self, calls: dict[str, int]) -> tuple[Any, Any]:
        """Return a Unicorn-like trace hook and a render-hash probe hook that count their calls."""
        by_effect = {wl.effect: wl.trace for wl in self.workloads}

        def fake_unvalidated(
            effect: str, slot_idx: int, ba: lp.BuildAuditResult, frames: tuple[int, ...]
        ) -> at.UnicornTraceCapture:
            calls["trace"] = calls.get("trace", 0) + 1
            base = by_effect[effect]
            assert base is not None
            windows = tuple(replace(base.windows[0], frame=f) for f in frames)
            hypo = _hypothetical_trace(base, base.workload_id, windows)
            f_recs = tuple(
                at.FrameExecutionResult(
                    frame=w.frame,
                    window=w,
                    branch_counts={},
                    block_counts={f"{effect}+0": 10},
                    render_hash=hashlib.sha256(f"{effect}:{w.frame}".encode()).hexdigest(),
                )
                for w in windows
            )
            return at.UnicornTraceCapture(
                trace=hypo,
                frame_records=f_recs,
                traced_frames=tuple(frames),
                wall_seconds=0.1,
            )

        def fake_rhash(
            repo_root: Path,
            port: str,
            restore_image_dir: Path,
            probe_build_dir: Path,
            requests: list[tuple[int, str, tuple[int, ...]]],
        ) -> dict[str, dict[str, Any]]:
            calls["rhash"] = calls.get("rhash", 0) + 1
            obs: dict[str, dict[str, Any]] = {}
            for _slot, eff, frames in requests:
                base = by_effect[eff]
                assert base is not None
                entry = {
                    "source": "teensy40_hardware",
                    "frames": {
                        str(f): {"render_hash": hashlib.sha256(f"{eff}:{f}".encode()).hexdigest()}
                        for f in frames
                    },
                }
                obs[base.workload_id] = entry
                obs[eff] = entry
            return obs

        return fake_unvalidated, fake_rhash

    def test_parallel_trace_checkpoints_successes_after_a_failure(self) -> None:
        cfg = self._full_config(self.tmp / "opt" / "parallel", workers=2, trace_frames=(2,), dry_run=True)
        hooks, _ = self._baseline_fixture(cfg)

        def trace(_elf, _manifest, effect, slot, frames, path, policy, cost):
            if effect == "ForkFest":
                raise at.TraceCaptureError("ForkFest failed")
            return lp.payloads.write_trace_payload(
                self.workloads[slot].trace, (), 0.0, slot, frames, Path(path),
                self.ref_state.reference_placement, policy, cost,
            )

        with (
            mock.patch.object(at, "unicorn_available", return_value=True),
            mock.patch.object(lp, "ProcessPoolExecutor", ThreadPoolExecutor),
            mock.patch.object(lp, "as_completed", iter),
            mock.patch.object(lp, "_trace_effect_worker", trace),
            self.assertRaisesRegex(at.TraceCaptureError, "ForkFest failed"),
        ):
            lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
        checkpoint = json.loads((cfg.state_dir / lp.CHECKPOINT_FILE).read_bytes())
        traced = checkpoint["stages"]["traces_and_floors"]["traced_effects"]
        self.assertEqual(set(traced), {"AshCloud"})
        self.assertTrue(traced["AshCloud"]["completed"])
        self.assertEqual(len(list((cfg.state_dir.parent / "cache" / "traces").glob("*/entry.json"))), 1)

    def test_trace_worker_preserves_validation_anchors_and_hashes(self) -> None:
        manifest = self.tmp / "manifest.json"
        manifest.write_text(json.dumps(self.manifest), encoding="utf-8")
        path = self.tmp / "effect.json.gz"
        capture, _ = self._unvalidated_trace_hooks({})
        cap = replace(capture("ForkFest", 0, None, (2,)), trace=self.workloads[0].trace)
        with (
            mock.patch.object(lp, "_WORKER_TRACER_KEY", ("elf", str(manifest))),
            mock.patch.object(lp, "_WORKER_TRACER") as tracer,
        ):
            tracer.trace_effect.return_value = cap
            meta = lp._trace_effect_worker("elf", str(manifest), "ForkFest", 0, (2,), str(path), "lru", 1.0)
        self.assertTrue(meta["validated"])
        self.assertEqual(meta["frame_anchors_us"], {"2": 56_000})
        self.assertEqual(meta["render_hashes"], {"2": cap.frame_records[0].render_hash})

    def test_stage3_auto_render_hash_hook_validates_unvalidated_traces(self) -> None:
        state_dir = self.tmp / "opt" / "auto_rhash"
        hooks, _ = self._build_hooks(supply_workloads=False)
        hooks.trace_effect_fn, hooks.render_hash_fn = self._unvalidated_trace_hooks({})
        cfg = self._full_config(state_dir, seeds=(1,), max_candidates=16, shortlist_size=1)
        out = lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO())
        self.assertEqual(out.exit_code, lp.EXIT_OK)
        self.assertEqual(out.status, "done")
        self.assertTrue((state_dir / "device_observations.json").is_file())

    def test_render_hash_key_covers_the_probe_firmware(self) -> None:
        repo = TOOLS.parent
        keyed = {(TOOLS / name).resolve() for name in lp.RENDER_HASH_CODE}
        self.assertEqual([path for path in keyed if not path.is_file()], [])
        probe = {
            path.resolve() for folder in ("core", "hardware", "targets") for path in (repo / folder).rglob("*")
            if path.suffix in (".h", ".cpp", ".ino")
            # A parallel PlatformIO build creates a temporary copy beside the sketch.
            and not path.name.endswith(".ino.cpp")
            and re.search(r"HS_RENDER_HASH_PROBE|pov_render_hash_probe\.h",
                          path.read_text(encoding="utf-8", errors="replace"))
        }
        self.assertTrue(probe)
        self.assertLessEqual(probe, keyed)

    def test_new_tree_with_same_image_reuses_traces_and_render_hashes(self) -> None:
        state_dir = self.tmp / "opt" / "trace_reuse"
        hooks, _ = self._build_hooks(supply_workloads=False)
        calls: dict[str, int] = {}
        hooks.trace_effect_fn, hooks.render_hash_fn = self._unvalidated_trace_hooks(calls)
        cfg = self._full_config(state_dir, seeds=(1,), max_candidates=16, shortlist_size=1)
        self.assertEqual(lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO()).status, "done")
        self.assertEqual(calls, {"trace": 2, "rhash": 1})

        self.tree_sha = "c" * 40
        self.commit_sha = "d" * 40
        buf = io.StringIO()
        out = lp.run_pipeline(cfg, hooks=hooks, stream=buf)
        self.assertEqual(out.status, "done")
        self.assertEqual(calls, {"trace": 2, "rhash": 1})
        self.assertIn("traces=2hit/0miss", buf.getvalue())
        index = json.loads((state_dir / "traces_index.json").read_text(encoding="utf-8"))
        self.assertEqual(len(index["workloads"]), 2)

    def test_another_elf_of_the_same_hex_is_traced_again(self) -> None:
        cfg = self._full_config(self.tmp / "opt" / "elf", dry_run=True, seeds=(1,), max_candidates=12)
        hooks, _ = self._build_hooks(supply_workloads=False)
        calls: dict[str, int] = {}
        hooks.trace_effect_fn, _ = self._unvalidated_trace_hooks(calls)
        for elf, traced in ((b"baseline-elf", 2), (b"debug-paths-elf", 4), (b"debug-paths-elf", 4)):
            self.ref_image = replace(self.ref_image, elf_sha256=hashlib.sha256(elf).hexdigest())
            lp.run_pipeline(replace(cfg, reset=True), hooks=hooks, stream=io.StringIO())
            self.assertEqual(calls["trace"], traced)

    def test_edited_probe_code_compares_validated_traces_again(self) -> None:
        cfg = self._full_config(self.tmp / "opt" / "probe_edit", seeds=(1,), max_candidates=12, shortlist_size=1)
        hooks, _ = self._build_hooks(supply_workloads=False)
        calls: dict[str, int] = {}
        hooks.trace_effect_fn, probe = self._unvalidated_trace_hooks(calls)
        hooks.render_hash_fn = probe

        def mismatched(*args: Any) -> dict[str, dict[str, Any]]:
            observed = probe(*args)
            return {key: {**entry, "frames": {f: {"render_hash": "0" * 64} for f in entry["frames"]}}
                    for key, entry in observed.items()}

        # Each entry resumes the last run, then restores its traces from the cache.
        for revision, probe_fn, status, probes in (
            ("a", probe, "done", 1), ("a", probe, "done", 1),
            ("b", probe, "done", 2), ("b", probe, "done", 2),
            ("c", mismatched, "blocked", 3),
        ):
            hooks.render_hash_fn = probe_fn
            with self._edited("teensy_render_hash.py", digest=revision * 64):
                for run in (cfg, replace(cfg, reset=True)) if status == "done" else (cfg,):
                    with self.subTest(revision=revision, reset=run.reset):
                        self.assertEqual(lp.run_pipeline(run, hooks=hooks, stream=io.StringIO()).status, status)
                        self.assertEqual(calls, {"trace": 2, "rhash": probes})

    def test_supplied_observations_keep_their_context_over_cached_hashes(self) -> None:
        path = self.tmp / "observations.json"
        hooks, _ = self._build_hooks(supply_workloads=False)
        hooks.trace_effect_fn, hooks.render_hash_fn = self._unvalidated_trace_hooks({})
        cfg = self._full_config(self.tmp / "opt" / "seed", seeds=(1,), max_candidates=12, shortlist_size=1)
        self.assertEqual(lp.run_pipeline(cfg, hooks=hooks, stream=io.StringIO()).status, "done")
        for key in ("workload_id", "effect"):
            with self.subTest(key=key):
                path.write_text(json.dumps({
                    getattr(wl, key): {
                        "frames": {"2": {"anchor_us": wl.anchor_peak_us}},
                        "predecessor": f"before-{wl.effect}", "setup_us": 1234, "complete": True,
                    }
                    for wl in self.workloads
                }), encoding="utf-8")
                observed = replace(
                    cfg, state_dir=self.tmp / "opt" / key, dry_run=True, device_observations_path=path,
                )
                outcome = lp.run_pipeline(observed, hooks=hooks, stream=io.StringIO())
                slots = self._stage3(outcome)["slots"]
                for slot, wl in enumerate(self.workloads):
                    self.assertEqual(slots[wl.workload_id], {
                        "slot": slot, "predecessor": f"before-{wl.effect}",
                        "timings": {"2": wl.anchor_peak_us},
                        "observed": True, "setup_us": 1234, "incomplete": False,
                    })

    def test_objective_option_defaults_to_headroom_value(self) -> None:
        args_default = lp.build_parser().parse_args([])
        self.assertEqual(args_default.objective, "headroom_value")
        args_max_min = lp.build_parser().parse_args(["--objective", "max_min"])
        self.assertEqual(args_max_min.objective, "max_min")


if __name__ == "__main__":
    unittest.main()
