# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Adaptive coverage planning for the layout pipeline."""

from __future__ import annotations

from dataclasses import replace
import hashlib
import io
import json
from pathlib import Path
import sys
import unittest
from typing import Any
from unittest import mock

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))

import armv7m_trace as at  # noqa: E402
import layout_cache as lc  # noqa: E402
import layout_capture as lcap  # noqa: E402
import layout_coverage as cov  # noqa: E402
import layout_coverage_stage as coverage_stage  # noqa: E402
import layout_model as lm  # noqa: E402
import layout_pipeline as lp  # noqa: E402
import layout_pipeline_shared as shared  # noqa: E402
import layout_records as lr  # noqa: E402
from fixtures import make_slot, shipping_model  # noqa: E402
from pipeline_fixtures import PipelineCase  # noqa: E402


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

    def test_coverage_identity_tracks_stage_code_independently_of_the_driver(self) -> None:
        cfg, _, _ = self._adaptive_fixture()
        build = lp.BuildAuditResult(self.tmp, self.ref_image, self.manifest)
        policy = lp._build_default_policy(cfg, self.ref_image.playlist, self.workloads)

        def identity():
            state, _ = coverage_stage.start(
                cfg, {"key": "test", "base_floors": {}}, policy, self.workloads, build, lr.ModelRecord(), self.tmp,
            )
            return state["identity"]

        with mock.patch.object(lc, "TOOLS_DIR", self.tmp):
            initial = identity()
            (self.tmp / "layout_pipeline.py").write_text("changed CLI")
            self.assertEqual(identity(), initial)
            for module in ("layout_coverage.py", "layout_coverage_stage.py", "layout_pipeline_shared.py"):
                with self.subTest(module=module):
                    path = self.tmp / module
                    path.write_text("changed stage")
                    self.assertNotEqual(identity(), initial)
                    path.unlink()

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
        run = lcap.HardwareRun(self.commit_sha, self.ref_image.hex_sha256, slots)
        build = lp.BuildAuditResult(self.tmp, self.ref_image, self.manifest)
        cfg = self._full_config(self.tmp, policy_path=None, profile_path=self.tmp, adaptive_coverage=True)
        workloads = [replace(wl, predecessor=slots[1 - i].observed_predecessor)
                     for i, wl in enumerate(self.workloads)]
        policy = lp._build_default_policy(cfg, self.ref_image.playlist, workloads)
        model = shipping_model()
        with mock.patch.object(shared, "find_matching_sweep_logs", return_value=[run]) as read:
            state, _ = coverage_stage.start(
                cfg, {"key": "test", "base_floors": {}}, policy, workloads, build, model, self.tmp,
            )
        read.assert_called_once_with(self.tmp, self.ref_image.hex_sha256, self.ref_image.playlist, rejected=[])
        fork = state["contexts"]["w_fork"]
        self.assertTrue(fork["observed"])
        self.assertFalse(fork["incomplete"])
        self.assertEqual(fork["warm_predecessor_id"], "w_ash")
        self.assertEqual(fork["timings"], {"2": 56000, "3": 56000})

    def test_adaptive_coverage_reads_serial_profile_and_warns_on_wrong_image(self) -> None:
        log = self._baseline_log(self.tmp / "profile.log")
        sweep = self.tmp / "sweep"
        self._baseline_sweep(sweep)
        cfg = self._full_config(self.tmp, policy_path=None, profile_path=log, adaptive_coverage=True, dry_run=True)
        build = lp.BuildAuditResult(self.tmp, self.ref_image, self.manifest)
        workloads = [replace(wl, anchor_peak_us=56_000) for wl in self.workloads]
        policy = lp._build_default_policy(cfg, self.ref_image.playlist, workloads)
        model = shipping_model()
        state, _ = coverage_stage.start(
            cfg, {"key": "serial", "base_floors": {}}, policy, workloads, build, model, self.tmp,
        )
        ash = state["contexts"]["w_ash"]
        self.assertFalse(ash["incomplete"])
        self.assertEqual(ash["warm_predecessor_id"], "w_fork")
        self.assertEqual(ash["timings"], {"2": 56000})

        other = replace(build, image_record=replace(self.ref_image, hex_sha256="f" * 64))
        with mock.patch.object(sys, "stderr", io.StringIO()) as errors:
            state, _ = coverage_stage.start(
                replace(cfg, profile_path=sweep), {"key": "other", "base_floors": {}}, policy,
                workloads, other, model, self.tmp,
            )
        self.assertIn(str(sweep), errors.getvalue())
        self.assertIn("wrong HEX digest", errors.getvalue())
        self.assertTrue(state["contexts"]["w_ash"]["incomplete"])

    def test_coverage_checks_the_playlist_slot_of_loaded_traces(self) -> None:
        cfg, _, _ = self._adaptive_fixture()
        build = lp.BuildAuditResult(self.tmp, self.ref_image, self.manifest)
        policy = lp._build_default_policy(cfg, self.ref_image.playlist, self.workloads)
        moved = replace(policy, workloads=tuple(replace(w, slot_index=w.slot_index + 1) for w in policy.workloads))
        for spec, incomplete in ((policy, False), (moved, True)):
            state, _ = coverage_stage.start(
                cfg, {"key": "test", "base_floors": {}}, spec, self.workloads, build, lr.ModelRecord(), self.tmp,
            )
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
        model = shipping_model()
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
        model = shipping_model()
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
                coverage_stage.advance(cfg, hooks, self.tmp, build, [trial], model, state, entries, io.StringIO())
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
            mock.patch.object(coverage_stage, "expand"),
        ):
            coverage_stage.advance(
                replace(cfg, coverage_frames=40), hooks, self.tmp, build, self.workloads,
                lr.ModelRecord(), state, [], io.StringIO(),
            )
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


if __name__ == "__main__":
    unittest.main()
