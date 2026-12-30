# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Fixtures for the checkpointed layout pipeline."""

from __future__ import annotations

from dataclasses import replace
import hashlib
import json
from pathlib import Path
import sys
from typing import Any
from unittest import mock

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))

import armv7m_trace as at  # noqa: E402
from fixtures import (  # noqa: E402
    TempDirCase, make_slot, two_effect_policy, write_capture, write_sweep_dir,
)
import layout_capture as lcap  # noqa: E402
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
                affected=("ForkFest",) if _cfg.baseline_manifest else ("ForkFest", "AshCloud"),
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
        ) -> dict[str, list[lcap.HardwareRun]]:
            ctrl = lcap.HardwareRun(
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
        ) -> list[lcap.HardwareRun]:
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
            run = lcap.HardwareRun(
                source_sha=ba.image_record.source_commit,
                hex_sha256=finalist.hex_sha256,
                slots=(
                    make_slot("ForkFest", 0, "boot", end_frame=3, default_us=54_500),
                    make_slot("AshCloud", 1, "ForkFest", end_frame=3, default_us=51_900),
                ),
                port="COM3",
                board_serial="SER-1",
                log_sha256=qp.digest(logs[0]),
                raw_payload_sha256=lcap.raw_payload_digest(logs[0].read_text(encoding="utf-8")),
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

            cand_run = lcap.HardwareRun(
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

    def _baseline_fixture(self, cfg: lp.PipelineConfig) -> tuple[lp.PipelineHooks, lcap.HardwareRun]:
        hooks, _ = self._build_hooks(supply_workloads=False)
        build = hooks.build_and_audit_fn(cfg, cfg.state_dir)
        (build.image_dir / "firmware.elf").touch()
        return hooks, hooks.control_runs_fn(build, None)["reference"][0]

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
