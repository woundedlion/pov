#!/usr/bin/env python3
# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Checkpointed, restartable orchestrator for Phantasm flash layout optimization."""

from __future__ import annotations

import argparse
from collections.abc import Callable, Mapping, Sequence
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import asdict, dataclass, field, fields, replace
from importlib import metadata
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import time
from typing import Any

import armv7m_trace as at
from device_lock_guard import guard
import flash_layout as fl
from flash_layout import SHIPPING_BASELINE_RECIPE, guard_output_path, load_json
import hot_layout as hl
import layout_audit
import layout_cache as lc
import layout_compact as compact
import layout_coverage as cov
import layout_calibration
import layout_model as lm
import layout_native
import layout_qualify as lq
import layout_records as lr
import layout_relink
import layout_search as ls
import layout_telemetry as telemetry
import qualify_phantasm as qp
from teensy_gate import arm_tool
import teensy_render_hash as trh

TOOLS_DIR = Path(__file__).resolve().parent

PIPELINE_STAGES: tuple[str, ...] = (
    "model_params",
    "build_and_audit",
    "traces_and_floors",
    "search",
    "relink_finalists",
    "device_select",
    "qualify_and_recommend",
)

DEFAULT_MODEL_PATH = TOOLS_DIR / "phantasm_icache_model.json"
DEFAULT_PORTS: tuple[str, str] = ("COM3", "COM4")

TRACE_CODE: tuple[str, ...] = ("armv7m_trace.py", "elf32.py", "layout_records.py", "teensy_memory.py")
FLOOR_CODE: tuple[str, ...] = ("layout_model.py",)
RELINK_CODE: tuple[str, ...] = (
    "teensy_hot_layout.py", "hot_layout.py", "stub_order.py", "cpp_roster.py", "elf32.py",
    "layout_audit.py", "layout_records.py", "phantasm.ld",
    "teensy_gate.py", "teensy_gate_extra.py", "teensy_budget_schema.py", "teensy_budgets.json", "teensy_memory.py",
)
CAPTURE_CODE: tuple[str, ...] = (
    "profile_one.sh",
    "profile_capture.py",
    "profile_sweep.sh",
    "parse_phantasm_profile.py",
    "parse_profile.py",
    "teensy_flash.sh",
    "qualify_phantasm.py",
    "layout_qualify.py",
)
RENDER_HASH_CODE: tuple[str, ...] = (
    "teensy_render_hash.py", "teensy_flash.sh",
    "../hardware/pov_render_hash_probe.h", "../hardware/pov_segmented.h", "../hardware/pov_handoff.h",
    "../targets/Phantasm/Phantasm.ino",
)

EXIT_OK = 0
EXIT_FAILED = 1
EXIT_USAGE = 2
EXIT_BLOCKED = 3
TREE_LOCK_UNAVAILABLE = 75  # `device_lock.sh tree` could not claim the checkout build lock.


def _default_git_state(repo_root: Path) -> tuple[str, str]:
    tree = subprocess.check_output(
        ["git", "-C", str(repo_root), "rev-parse", "HEAD^{tree}"],
        text=True,
    ).strip()
    commit = subprocess.check_output(
        ["git", "-C", str(repo_root), "rev-parse", "HEAD"],
        text=True,
    ).strip()
    return tree, commit


def _load_capture_ledger(ledger_path: Path) -> lq.CaptureLedger:
    ledger = lq.CaptureLedger()
    if ledger_path.is_file():
        ledger.update_from_dict(load_json(ledger_path))
    return ledger


def _save_capture_ledger(ledger_path: Path, ledger: lq.CaptureLedger) -> None:
    existing = _load_capture_ledger(ledger_path)
    existing.update_from_dict(ledger.to_dict())
    fl.write_json(ledger_path, existing.to_dict())


def _serialize_hardware_run(run: lq.HardwareRun) -> dict[str, Any]:
    return {
        "source_sha": run.source_sha,
        "hex_sha256": run.hex_sha256,
        "port": run.port,
        "board_serial": run.board_serial,
        "dma_overruns": run.dma_overruns,
        "log_sha256": run.log_sha256,
        "raw_payload_sha256": run.raw_payload_sha256,
        "receipt_sha256": run.receipt_sha256,
        "seed": run.seed,
        "run_order": run.run_order,
        "log_path": str(run.log_path) if run.log_path is not None else None,
        "complete": run.complete,
        "scoped_workload_ids": (
            sorted(run.scoped_workload_ids) if run.scoped_workload_ids is not None else None
        ),
        "slots": [
            {
                "effect": s.effect,
                "slot_index": s.slot_index,
                "observed_predecessor": s.observed_predecessor,
                "segment": s.segment,
                "rpm": s.rpm,
                "mode": s.mode,
                "setup_us": s.setup_us,
                "margin_us": s.margin_us,
                "frames_by_number": {str(k): int(v) for k, v in s.frames_by_number.items()},
                "spills": s.spills,
                "dma_overruns": s.dma_overruns,
                "window_us": s.window_us,
                "budget_us": s.budget_us,
                "complete": s.complete,
            }
            for s in run.slots
        ],
    }


def _deserialize_hardware_run(data: Mapping[str, Any]) -> lq.HardwareRun:
    slots = tuple(
        lq.SlotCapture(
            effect=str(s["effect"]),
            slot_index=int(s["slot_index"]),
            observed_predecessor=str(s["observed_predecessor"]),
            segment=int(s["segment"]),
            rpm=int(s["rpm"]),
            mode=str(s["mode"]),
            setup_us=int(s["setup_us"]),
            margin_us=int(s["margin_us"]),
            frames_by_number={int(k): int(v) for k, v in dict(s["frames_by_number"]).items()},
            spills=int(s["spills"]),
            dma_overruns=int(s.get("dma_overruns", 0)),
            window_us=int(s.get("window_us", 0)),
            budget_us=int(s.get("budget_us", 0)),
            complete=bool(s.get("complete", True)),
        )
        for s in data.get("slots", ())
    )
    scoped_raw = data.get("scoped_workload_ids")
    return lq.HardwareRun(
        source_sha=str(data["source_sha"]),
        hex_sha256=str(data["hex_sha256"]),
        slots=slots,
        port=str(data["port"]) if data.get("port") is not None else None,
        board_serial=str(data["board_serial"]) if data.get("board_serial") is not None else None,
        dma_overruns=int(data.get("dma_overruns", 0)),
        log_sha256=str(data.get("log_sha256", "")),
        raw_payload_sha256=str(data.get("raw_payload_sha256", "")),
        receipt_sha256=str(data["receipt_sha256"]) if data.get("receipt_sha256") is not None else None,
        seed=int(data["seed"]) if data.get("seed") is not None else None,
        run_order=int(data.get("run_order", 0)),
        log_path=Path(data["log_path"]) if data.get("log_path") else None,
        complete=bool(data.get("complete", True)),
        scoped_workload_ids=frozenset(str(x) for x in scoped_raw) if scoped_raw is not None else None,
    )


def _deserialize_capture(
    record: Mapping[str, Any],
) -> tuple[list[lq.HardwareRun], dict[str, list[lq.HardwareRun]]]:
    candidates = [_deserialize_hardware_run(run) for run in record.get("candidate_runs", ())]
    controls = {
        str(name): [_deserialize_hardware_run(run) for run in runs]
        for name, runs in dict(record.get("extra_controls", {})).items()
    }
    return candidates, controls


def _serialize_finalist(finalist: lq.ShortlistFinalist) -> dict[str, Any]:
    return {
        "candidate_id": finalist.candidate_id,
        "hex_sha256": finalist.hex_sha256,
        "affected_workloads": list(finalist.affected_workloads),
        "predicted_headroom_us": {
            str(k): (None if v is None else float(v))
            for k, v in finalist.predicted_headroom_us.items()
        },
        "required_unknown_workloads": list(finalist.required_unknown_workloads),
        "recipe": lq.thaw_json_value(finalist.recipe) if finalist.recipe is not None else None,
    }


def _deserialize_finalist(data: Mapping[str, Any]) -> lq.ShortlistFinalist:
    return lq.ShortlistFinalist(
        candidate_id=str(data["candidate_id"]),
        hex_sha256=str(data["hex_sha256"]),
        affected_workloads=tuple(str(x) for x in data.get("affected_workloads", ())),
        predicted_headroom_us=dict(data.get("predicted_headroom_us", {})),
        required_unknown_workloads=tuple(str(x) for x in data.get("required_unknown_workloads", ())),
        recipe=dict(data["recipe"]) if data.get("recipe") is not None else None,
    )


@dataclass(frozen=True)
class BuildAuditResult:
    """Outputs of Stage 2 (build and layout manifest audit)."""

    image_dir: Path
    image_record: lr.ImageRecord
    manifest: dict[str, Any]
    affected: tuple[str, ...] = ()
    audit_diff: dict[str, Any] | None = None


@dataclass(frozen=True)
class RelinkArtifact:
    """Outputs of relinking one shortlisted candidate in Stage 5."""

    finalist_image: lr.ImageRecord
    finalist_manifest: dict[str, Any]
    image_dir: Path | None = None
    hot_layout_passed: bool = True
    memory_gates_passed: bool = True
    failure_note: str | None = None


@dataclass(frozen=True)
class QualificationArtifact:
    """Outputs of fresh two-board acceptance capture in Stage 7."""

    evidence_dir: Path
    build_meta: dict[str, Any]
    candidate_runs: tuple[lq.HardwareRun, ...]
    control_runs: Mapping[str, Sequence[lq.HardwareRun]]
    segment_captures: Mapping[int, Sequence[lq.HardwareRun]] | None = None


@dataclass(frozen=True)
class PipelineConfig:
    """Resolved CLI and runtime options for `layout_pipeline.py`."""

    repo_root: Path
    state_dir: Path | None = None
    model_path: Path = DEFAULT_MODEL_PATH
    image_dir: Path | None = None
    baseline_manifest: Path | None = None
    traces_path: Path | None = None
    profile_path: Path | None = None
    device_observations_path: Path | None = None
    effects: tuple[str, ...] = ()
    trace_frames: tuple[int, ...] = at.DEFAULT_TRACE_FRAMES
    policy_path: Path | None = None
    ports: tuple[str, str] = DEFAULT_PORTS
    from_stage: str | None = None
    reset: bool = False
    dry_run: bool = False
    status_only: bool = False
    seeds: tuple[int, ...] = (1, 2, 3)
    max_candidates: int = 192
    time_limit_s: float | None = None
    min_gain_us: float = 250.0
    shortlist_size: int = 4
    objective: str = "headroom_value"
    solver: str = "cpsat"
    search_variant: str = "legacy"
    candidate_log_path: Path | None = None
    elite_recipes: tuple[Mapping[str, Any], ...] = ()
    indexed_replay: bool = False
    minimum_margin_us: float | None = None
    max_added_padding_bytes: int = 65_536
    cpsat_time_limit_s: float = 120.0
    max_episodes_per_window: int = 50_000
    allow_gated: bool = True
    device_budget_minutes: float | None = None
    workers: int = 1
    compiler: str = "arm-none-eabi-gcc"
    cache_dir: Path | None = None
    no_cache: bool = False
    rebuild: tuple[str, ...] = ()
    max_capture_age_days: float = 7.0
    adaptive_coverage: bool = False
    coverage_rounds: int = 4
    coverage_frames: int = 8
    coverage_error_us: float = 0.0
    coverage_phases: Path | None = None
    coverage_failures: Path | None = None
    coverage_bins: int = 8


@dataclass
class PipelineHooks:
    """Injectable callbacks for build, relink, workload screening, and acceptance."""

    git_state_fn: Callable[[Path], tuple[str, str]] | None = None
    build_and_audit_fn: Callable[[PipelineConfig, Path], BuildAuditResult] | None = None
    load_reference_state_fn: Callable[[BuildAuditResult, PipelineConfig], ls.ReferenceState] | None = None
    relink_fn: Callable[[str, Mapping[str, Any], BuildAuditResult, Path], RelinkArtifact] | None = None
    control_runs_fn: (
        Callable[[BuildAuditResult, lq.EvaluationPolicy], Mapping[str, Sequence[lq.HardwareRun]]] | None
    ) = None
    measure_workload_fn: (
        Callable[
            [lq.ShortlistFinalist, lq.ProtectedWorkload, BuildAuditResult, Path],
            Sequence[lq.HardwareRun]
            | tuple[Sequence[lq.HardwareRun], Mapping[str, Sequence[lq.HardwareRun]]],
        ]
        | None
    ) = None
    qualify_fn: (
        Callable[
            [lq.FrozenChallenge, BuildAuditResult, Path, tuple[str, str], bool],
            QualificationArtifact,
        ]
        | None
    ) = None
    workloads_override: Sequence[ls.SearchWorkload] | None = field(default=None)
    trace_effect_fn: (
        Callable[[str, int, BuildAuditResult, Sequence[int]], at.UnicornTraceCapture | lr.TraceRecord]
        | None
    ) = None
    render_hash_fn: (
        Callable[
            [Path, str, Path, Path, Sequence[tuple[int, str, Sequence[int]]]],
            dict[str, dict[str, Any]],
        ]
        | None
    ) = None


@dataclass(frozen=True)
class PipelineOutcome:
    """Structured return value of `run_pipeline`."""

    exit_code: int
    status: str
    state_dir: Path
    checkpoint_path: Path
    ledger_path: Path
    recommendation_path: Path | None = None
    winner_recipe_path: Path | None = None
    message: str = ""


def _empty_checkpoint(source_tree: str, source_commit: str) -> dict[str, Any]:
    return {
        "schema": 1,
        "source_tree": source_tree,
        "source_commit": source_commit,
        "status": "in_progress",
        "stages": {stage: {"status": "pending"} for stage in PIPELINE_STAGES},
    }


def _resolve_state_dir(config: PipelineConfig, source_tree: str) -> Path:
    if config.state_dir is not None:
        return config.state_dir.resolve()
    return (config.repo_root / "build" / "layout_opt" / source_tree[:12]).resolve()


def _resolve_cache(config: PipelineConfig, state_dir: Path) -> lc.StageCache:
    root = config.cache_dir.resolve() if config.cache_dir is not None else state_dir.parent / "cache"
    return lc.StageCache(
        root,
        bypass=lc.CACHED_STAGES if config.no_cache else config.rebuild,
        max_capture_age_s=max(0.0, config.max_capture_age_days) * 86400.0,
    )


def _image_digest(build_audit: BuildAuditResult) -> str:
    """Digest of the built image and its audit, excluding the source tree and commit."""
    rec = build_audit.image_record
    return lc.digest(
        {
            "elf": rec.elf_sha256,
            "hex": rec.hex_sha256,
            "map": rec.map_sha256,
            "manifest": rec.manifest_sha256,
            "recipe": rec.recipe,
            "recipe_status": rec.recipe_status,
            "affected": list(build_audit.affected),
            "audit_diff": build_audit.audit_diff,
        }
    )


def _reference_state_material(ref_state: ls.ReferenceState) -> dict[str, Any]:
    """Checkout-independent identity of `ref_state`, naming sections by selector."""

    def sel(key: Any) -> Any:
        if isinstance(key, tuple) and len(key) == 2:
            return ref_state.selector_by_key.get(key) or hl.input_name(key)
        return key

    return {
        "zones": {zone: [sel(e) for e in entries] for zone, entries in ref_state.zones.items()},
        "alignments": {sel(k): v for k, v in ref_state.alignments.items()},
        "owners": {sel(k): sorted(v) for k, v in ref_state.owners.items()},
        "gated": sorted(str(sel(k)) for k in ref_state.gated),
        "probe_inter": [sel(k) for k in ref_state.probe_inter],
        "gated_by_effect": {
            effect: sorted(sel(k) for k in keys)
            for effect, keys in ref_state.gated_by_effect.items()
        },
        "start": ref_state.start,
        "cold_offset": ref_state.cold_offset,
        "labels": {sel(k): v for k, v in ref_state.label_by_key.items()},
        "digests": {sel(k): v for k, v in ref_state.digest_by_key.items()},
        "extra_placement": ref_state.extra_placement,
        "reference_placement": ref_state.reference_placement,
        "parent_layout_sha256": ref_state.parent_layout_sha256,
    }


def _workloads_material(workloads: Sequence[ls.SearchWorkload]) -> list[dict[str, Any]]:
    out: list[dict[str, Any]] = []
    for wl in sorted(workloads, key=lambda w: w.workload_id):
        entry: dict[str, Any] = {
            f.name: getattr(wl, f.name)
            for f in fields(wl)
            if f.name not in ("trace", "trace_path")
        }
        if wl.trace is not None:
            entry["trace"] = lr.record_digest(wl.trace)
        elif wl.trace_path is not None and wl.trace_path.is_file():
            entry["trace"] = _path_digest(wl.trace_path)
        else:
            entry["trace"] = None
        if entry.get("warmup_path") is not None:
            entry["warmup_path"] = _path_digest(entry["warmup_path"])
        out.append(entry)
    return out


def _control_identity(control_runs: Mapping[str, Sequence[lq.HardwareRun]]) -> list[str]:
    return sorted(
        {run.log_sha256 or run.raw_payload_sha256 for runs in control_runs.values() for run in runs}
    )


def _control_serial(effect: str, control_runs: Mapping[str, Sequence[lq.HardwareRun]]) -> str | None:
    for run in control_runs.get("reference", ()):
        if run.board_serial and any(slot.effect == effect for slot in run.slots):
            return run.board_serial
    return None


def _cacheable_runs(
    runs: Sequence[lq.HardwareRun],
    entry_dir: Path,
    files: dict[str, Path],
) -> list[dict[str, Any]]:
    """Serialize `runs` with logs (and `.run.log` receipts) relocated into `entry_dir`."""
    out: list[dict[str, Any]] = []
    for run in runs:
        data = _serialize_hardware_run(run)
        if run.log_path is not None and run.log_path.is_file():
            rel = f"logs/{len(files)}-{run.log_path.name}"
            files[rel] = run.log_path
            receipt = run.log_path.with_suffix(".run.log")
            if receipt.is_file():
                files[Path(rel).with_suffix(".run.log").as_posix()] = receipt
            data["log_path"] = str(entry_dir / rel)
        out.append(data)
    return out


def _resolve_arm_compiler(compiler: str) -> str:
    """Resolve `arm-none-eabi-gcc` from PATH or PlatformIO's Teensy toolchain dir."""
    if compiler != "arm-none-eabi-gcc":
        return compiler
    tool = arm_tool("gcc")
    return tool if Path(tool).is_file() else compiler


def _read_recipe_status(build_or_image_dir: Path, fallback: str = "applied") -> str:
    """Read actual recipe status from `hot_layout/final/recipe.txt` or `recipe.txt`."""
    for rel in (
        Path("hot_layout") / "final" / "recipe.txt",
        Path("recipe.txt"),
    ):
        cand = build_or_image_dir / rel
        if cand.is_file():
            first_line = cand.read_text(encoding="utf-8", errors="replace").splitlines()
            if first_line and first_line[0].strip():
                return first_line[0].strip()
    return fallback


def _read_fw_cache_key(image_dir: Path, fallback_hex: str) -> str:
    meta = image_dir / "meta"
    if meta.is_file():
        for line in meta.read_text(encoding="utf-8", errors="replace").splitlines():
            if line.startswith("key "):
                return line.partition(" ")[2].strip()
    return f"cand-{fallback_hex[:12]}"


def _write_candidate_fw_meta(
    image_out: Path,
    *,
    key: str,
    source_tree: str,
    source_commit: str,
    hex_sha256: str,
    elf_sha256: str,
    map_sha256: str,
    build_log_text: str,
) -> None:
    """Write `meta` and `build.log` matching `fw_cache.sh`'s `hs_fw_stage_image` contract."""
    meta_text = "\n".join(
        [
            f"key {key}",
            "fw-cache 2",
            f"tree {source_tree}",
            "env phantasm",
            f"commit {source_commit}",
            f"hex_sha256 {hex_sha256}",
            f"elf_sha256 {elf_sha256}",
            f"map_sha256 {map_sha256}",
            "",
        ]
    )
    (image_out / "meta").write_text(meta_text, encoding="utf-8", newline="\n")
    (image_out / "build.log").write_text(build_log_text or "relinked candidate\n", encoding="utf-8", newline="\n")


def _restore_baseline_boards(
    build_audit: BuildAuditResult,
    ports: Sequence[str],
    repo_root: Path,
) -> None:
    """Best-effort restore of the approved baseline image onto boards after trials."""
    hex_path = build_audit.image_dir / "firmware.hex"
    if not hex_path.is_file():
        print(
            f"warning: baseline restore failed on {' '.join(ports)} (missing {hex_path}); "
            "boards may still hold a candidate image",
            file=sys.stderr,
        )
        return
    script = """
set -euo pipefail
source tools/device_lock.sh
source tools/teensy_flash.sh
hs_exit_traps hs_device_release
hs_device_acquire restore_baseline phantasm 300
hs_teensy_flash "$1"
"""
    command = ["bash", "-c", script, "restore_baseline", build_audit.image_dir.as_posix()]
    for port in ports:
        env = dict(os.environ, HS_TEENSY_PORT=str(port), HS_UPLOAD_BACKEND="headless")
        try:
            result = subprocess.run(command, cwd=str(repo_root), env=env, check=False)
            result.check_returncode()
        except (OSError, subprocess.CalledProcessError) as exc:
            print(
                f"warning: baseline restore failed on {port} ({exc}); board may still hold a candidate image",
                file=sys.stderr,
            )


def _collect_object_digests(
    pio_build: Path,
    manifest: Mapping[str, Any],
) -> dict[str, str]:
    """Hash pre-link `.o` object files so relinking does not churn on ELF relocations or `.a` timestamps."""
    if pio_build.is_dir():
        digests: dict[str, str] = {}
        for obj in sorted(pio_build.rglob("*.o")):
            if obj.is_file():
                rel = obj.relative_to(pio_build).as_posix()
                digests[rel] = lc.file_digest(obj)
        if digests:
            return digests
    return {
        sel: str(ent.get("size", 0))
        for sel, ent in manifest.get("inputs", {}).items()
    }


def _ensure_probe(config: PipelineConfig, hex_sha256: str) -> tuple[Path, Path]:
    """Materialize the two-pass linker inputs on a firmware cache hit."""
    build_dir = config.repo_root / ".pio" / "build" / "phantasm"
    probe_dir = build_dir / "hot_layout" / "probe"
    elf, link_map = probe_dir / "probe.elf", probe_dir / "probe.map"
    firmware = build_dir / "firmware.hex"
    if not (
        elf.is_file() and link_map.is_file() and firmware.is_file()
        and lc.file_digest(firmware) == hex_sha256
    ):
        env = {**os.environ, "HS_HOT_LAYOUT_FORCE_PROBE": "1"}
        env.pop("HS_HOT_LAYOUT_RECIPE", None)
        env.pop("PLATFORMIO_BUILD_DIR", None)
        subprocess.run(
            ["bash", "tools/device_lock.sh", "tree", "pio", "run", "-e", "phantasm"],
            cwd=config.repo_root, env=env, check=True,
        )
        if not (elf.is_file() and link_map.is_file()):
            raise hl.LayoutError(f"missing hot-layout probe ELF or map in {probe_dir}")
        if not firmware.is_file() or lc.file_digest(firmware) != hex_sha256:
            raise hl.LayoutError("probe build does not reproduce the incumbent HEX")
    return elf, link_map


def _default_build_and_audit(config: PipelineConfig, state_dir: Path) -> BuildAuditResult:
    compiler = _resolve_arm_compiler(config.compiler)
    if config.image_dir is not None:
        image_dir = config.image_dir.resolve()
    else:
        subprocess.run(
            ["bash", "tools/fw_cache.sh", "build", "phantasm"],
            cwd=str(config.repo_root),
            check=True,
        )
        out = subprocess.check_output(
            ["bash", "tools/fw_cache.sh", "get", "phantasm"],
            cwd=str(config.repo_root),
            text=True,
        ).strip()
        image_dir = Path(out).resolve()

    if (image_dir / "meta").is_file():
        fields = layout_audit.cached_image(image_dir, config.repo_root)
    else:
        tree, commit = _default_git_state(config.repo_root)
        fields = {
            "tree": tree,
            "commit": commit,
            "elf_sha256": lc.file_digest(image_dir / "firmware.elf"),
            "map_sha256": lc.file_digest(image_dir / "firmware.map"),
            "hex_sha256": lc.file_digest(image_dir / "firmware.hex"),
        }

    manifest_src = image_dir / "manifest.json"
    manifest_dst = state_dir / "manifest.json"
    if manifest_src.is_file():
        manifest = load_json(manifest_src)
    else:
        subprocess.run(
            [
                sys.executable,
                str(TOOLS_DIR / "layout_audit.py"),
                "capture",
                str(image_dir),
                "--compiler",
                compiler,
                "--output",
                str(manifest_dst),
            ],
            cwd=str(config.repo_root),
            check=True,
        )
        manifest = load_json(manifest_dst)

    audit_diff: dict[str, Any] | None = None
    affected: tuple[str, ...] = ()
    if config.baseline_manifest is not None:
        before_manifest = load_json(config.baseline_manifest)
        audit_diff = layout_audit.compare(before_manifest, manifest)
        affected = tuple(str(e) for e in audit_diff.get("affected", ()))
    else:
        affected = tuple(str(e) for e in manifest.get("playlist", ()))

    recipe_data: dict[str, Any] = {}
    if SHIPPING_BASELINE_RECIPE.is_file():
        recipe_data = load_json(SHIPPING_BASELINE_RECIPE)

    pio_build = config.repo_root / ".pio" / "build" / "phantasm"
    _ensure_probe(config, fields["hex_sha256"])
    recipe_status = _read_recipe_status(image_dir, fallback=_read_recipe_status(pio_build))

    image_record = lr.ImageRecord(
        source_tree=fields["tree"],
        source_commit=fields["commit"],
        toolchain=_resolve_arm_compiler(config.compiler),
        flags=(),
        object_digests=_collect_object_digests(pio_build, manifest),
        playlist=tuple(str(e) for e in manifest["playlist"]),
        recipe=recipe_data,
        recipe_status=recipe_status,
        elf_sha256=fields["elf_sha256"],
        map_sha256=fields["map_sha256"],
        hex_sha256=fields["hex_sha256"],
        manifest_sha256=lr.record_digest(manifest),
    )
    return BuildAuditResult(
        image_dir=image_dir,
        image_record=image_record,
        manifest=manifest,
        affected=affected,
        audit_diff=audit_diff,
    )


def _default_load_reference_state(
    build_audit: BuildAuditResult,
    config: PipelineConfig,
) -> ls.ReferenceState:
    compiler = _resolve_arm_compiler(config.compiler)
    probe_elf, probe_map = _ensure_probe(config, build_audit.image_record.hex_sha256)
    tools = hl.Toolchain.beside(compiler)
    program, symbols = hl.load_program(tools, str(probe_elf), str(probe_map))
    flash_keys = hl.flash_keys(program)
    sizes = {hl.input_name(key): program.by_key[key].size for key in flash_keys}
    if sizes != {k: v["size"] for k, v in build_audit.manifest["inputs"].items()}:
        raise hl.LayoutError("probe inputs differ from the incumbent manifest")
    alignments = hl.load_alignments(tools, flash_keys, str(config.repo_root))
    return ls.build_reference_state(
        program,
        symbols,
        hl.roster(str(config.repo_root)),
        alignments,
        incumbent_placement=fl.incumbent_placement(build_audit.manifest),
    )


def _build_meta_from_image(
    image_dir: Path,
    image_record: lr.ImageRecord,
    *,
    key: str,
) -> dict[str, str]:
    return {
        "key": key,
        "commit": image_record.source_commit,
        "tree": image_record.source_tree,
        "hex_sha256": image_record.hex_sha256,
        "elf_sha256": image_record.elf_sha256,
        "map_sha256": image_record.map_sha256,
        "image_dir": str(image_dir),
    }


def _find_matching_sweep_logs(
    directory: Path,
    expected_hex_sha256: str,
    roster: Sequence[str],
    *,
    max_age_s: float | None = None,
    strict: bool = False,
    rejected: list[str] | None = None,
) -> list[lq.HardwareRun]:
    """Parse the sweep logs of one image, appending the reason for each skipped log to `rejected`."""
    if not directory.is_dir():
        return []
    runs: list[lq.HardwareRun] = []
    now = time.time()
    for log_path in sorted(directory.glob("full-sweep-*.log")):
        if log_path.name.endswith(".run.log"):
            continue
        if max_age_s is not None and now - log_path.stat().st_mtime > max_age_s:
            continue
        try:
            run = lq.parse_hardware_capture(log_path, roster, run_order=len(runs) + 1)
        except (OSError, ValueError) as exc:
            if strict:
                raise RuntimeError(f"invalid sweep {log_path}: {exc}") from exc
            if rejected is not None:
                rejected.append(f"{log_path.name}: {exc}")
            continue
        if run.hex_sha256 == expected_hex_sha256:
            runs.append(run)
        elif strict:
            raise RuntimeError(f"sweep {log_path} has the wrong HEX digest")
        elif rejected is not None:
            rejected.append(f"{log_path.name}: wrong HEX digest")
    return runs


def _observations_and_peaks_from_runs(
    runs: Sequence[lq.HardwareRun],
) -> tuple[dict[str, dict[str, Any]], dict[str, tuple[int, ...]]]:
    """Derive per-effect hardware DeviceWorkloadObservations and peak frames."""
    obs_map: dict[str, dict[str, Any]] = {}
    peak_map: dict[str, tuple[int, ...]] = {}
    for run in runs:
        for slot in run.slots:
            if not slot.frames_by_number:
                continue
            frames_obs = {
                str(f_num): {"anchor_us": float(draw_us)}
                for f_num, draw_us in slot.frames_by_number.items()
            }
            wl_id = f"{slot.effect}:s{slot.segment}"
            entry = {
                "source": "teensy40_hardware",
                "frames": frames_obs,
            }
            obs_map[wl_id] = entry
            obs_map[slot.effect] = entry
            peak_frame = max(slot.frames_by_number.items(), key=lambda kv: kv[1])[0]
            peak_map[slot.effect] = cov.peak_trace_frames(peak_frame)
    return obs_map, peak_map


def _covers_full_roster(runs: Sequence[lq.HardwareRun], roster: Sequence[str]) -> bool:
    if not runs or not roster:
        return False
    seen = {slot.effect for run in runs for slot in run.slots}
    return set(roster).issubset(seen)


def _on_ports(runs: Sequence[lq.HardwareRun], ports: Sequence[str]) -> bool:
    """Whether every recorded capture port is one of `ports`."""
    attached = {qp.normalize_port(port) for port in ports}
    return all(run.port is None or qp.normalize_port(run.port) in attached for run in runs)


def _profile_baseline_runs(
    profile_path: Path,
    expected_hex: str,
    roster: Sequence[str],
    ports: Sequence[str],
) -> list[lq.HardwareRun]:
    """Return the baseline sweep held by `profile_path`, or report why it cannot be used."""
    rejected: list[str] = []
    runs: list[lq.HardwareRun] = []
    if profile_path.is_dir():
        runs = _find_matching_sweep_logs(profile_path, expected_hex, roster, rejected=rejected)
    else:
        try:
            run = lq.parse_hardware_capture(profile_path, roster, run_order=1)
            if run.hex_sha256 == expected_hex:
                runs = [run]
            else:
                rejected.append("wrong HEX digest")
        except (OSError, ValueError) as exc:
            rejected.append(str(exc))
    if not _covers_full_roster(runs, roster):
        rejected = rejected or ["incomplete roster"]
    elif not _on_ports(runs, ports):
        rejected.append(f"captured on other ports than {' '.join(ports)}")
    else:
        return runs
    print(
        f"warning: --profile {profile_path} cannot supply the baseline ({'; '.join(rejected)}); "
        "capturing a fresh sweep",
        file=sys.stderr,
    )
    return []


def _default_baseline_runs(
    build_audit: BuildAuditResult,
    baseline_root: Path,
    ports: tuple[str, str],
    roster: Sequence[str],
    *,
    profile_path: Path | None = None,
    force_fresh: bool = False,
    max_age_s: float | None = None,
) -> list[lq.HardwareRun]:
    """Reuse a complete paired baseline sweep of this HEX on `ports`, or capture one."""
    expected_hex = build_audit.image_record.hex_sha256

    if not force_fresh:
        # 1. Reuse a complete baseline capture of this exact HEX younger than `max_age_s`.
        if baseline_root.is_dir():
            for cand_dir in [baseline_root, *sorted(baseline_root.glob("attempt_*"), reverse=True)]:
                cached = _find_matching_sweep_logs(cand_dir, expected_hex, roster, max_age_s=max_age_s)
                if _covers_full_roster(cached, roster) and _on_ports(cached, ports):
                    return cached

        # 2. Reuse --profile if it is a complete matching-HEX sweep directory or serial log.
        if profile_path is not None and (profile_path.is_dir() or profile_path.suffix.lower() != ".csv"):
            if matched := _profile_baseline_runs(profile_path, expected_hex, roster, ports):
                return matched

    # 3. Capture a fresh paired baseline sweep in a new attempt directory using the real fw_cache key.
    baseline_root.mkdir(parents=True, exist_ok=True)
    attempt = 1
    while (baseline_root / f"attempt_{attempt:02d}").exists():
        attempt += 1
    attempt_dir = baseline_root / f"attempt_{attempt:02d}"

    real_key = _read_fw_cache_key(build_audit.image_dir, expected_hex)
    build_meta = _build_meta_from_image(
        build_audit.image_dir,
        build_audit.image_record,
        key=real_key,
    )
    qp.run_pair(
        attempt_dir,
        list(ports),
        build_audit.image_dir,
        build_meta,
        build_audit.image_record.source_commit,
        dry_run=False,
    )
    runs = _find_matching_sweep_logs(attempt_dir, expected_hex, roster, strict=True)
    if not _covers_full_roster(runs, roster):
        raise RuntimeError(f"incomplete baseline sweep in {attempt_dir}")
    return runs


def _default_relink_finalist(
    candidate_id: str,
    recipe: Mapping[str, Any],
    build_audit: BuildAuditResult,
    state_dir: Path,
    compiler: str,
    repo_root: Path,
    *,
    clean: bool = False,
) -> RelinkArtifact:
    resolved_compiler = _resolve_arm_compiler(compiler)
    relink_dir = state_dir / "relinks" / candidate_id
    image_out = relink_dir / "image"
    iso_build = relink_dir / "pio_build"
    relink_dir.mkdir(parents=True, exist_ok=True)
    image_out.mkdir(parents=True, exist_ok=True)
    recipe_path = relink_dir / "recipe.json"
    fl.write_json(recipe_path, recipe)

    # Isolate PlatformIO build outputs in `relink_dir/pio_build` so `.pio/build/phantasm`
    # is never polluted with an unqualified candidate image.
    src_pio_build = repo_root / ".pio" / "build" / "phantasm"
    iso_env_dir = iso_build / "phantasm"
    if clean and iso_build.exists():
        raise RuntimeError(f"acceptance build directory already exists: {iso_build}")
    if not clean and not iso_env_dir.exists() and src_pio_build.is_dir():
        shutil.copytree(src_pio_build, iso_env_dir)
    manifest_src = iso_env_dir / "hot_layout" / "manifest.json"
    recipe_txt_src = iso_env_dir / "hot_layout" / "final" / "recipe.txt"
    outputs = (
        iso_env_dir / "firmware.elf",
        iso_env_dir / "firmware.hex",
        iso_env_dir / "firmware.map",
        manifest_src,
    )
    for stale in (*outputs, recipe_txt_src):
        stale.unlink(missing_ok=True)

    env = os.environ.copy()
    env["HS_HOT_LAYOUT_RECIPE"] = str(recipe_path.resolve())
    env["PLATFORMIO_BUILD_DIR"] = str(iso_build.resolve())
    proc = subprocess.run(
        ["bash", "tools/device_lock.sh", "tree", "pio", "run", "-e", "phantasm"],
        cwd=str(repo_root),
        env=env,
        capture_output=True,
        text=True,
    )
    build_log_text = (proc.stdout or "") + "\n" + (proc.stderr or "")
    relink_log = relink_dir / "relink.log"
    relink_log.write_text(build_log_text, encoding="utf-8")
    if proc.returncode == TREE_LOCK_UNAVAILABLE:
        raise RuntimeError(f"could not claim the checkout build lock to relink {candidate_id}. See {relink_log}")
    if proc.returncode != 0:
        return RelinkArtifact(
            finalist_image=build_audit.image_record,
            finalist_manifest=build_audit.manifest,
            image_dir=image_out,
            hot_layout_passed=False,
            memory_gates_passed=False,
            failure_note=f"PlatformIO relink failed with exit code {proc.returncode}. See {relink_log}",
        )

    for src in outputs:
        if not src.is_file():
            raise RuntimeError(f"PlatformIO relink for {candidate_id} did not produce {src}")
    for src in outputs:
        shutil.copy2(src, image_out / src.name)
    finalist_manifest = load_json(image_out / "manifest.json")
    if recipe_txt_src.is_file():
        shutil.copy2(recipe_txt_src, image_out / "recipe.txt")
    recipe_status = _read_recipe_status(iso_env_dir, fallback="applied")

    elf_sha = lc.file_digest(image_out / "firmware.elf")
    map_sha = lc.file_digest(image_out / "firmware.map")
    hex_sha = lc.file_digest(image_out / "firmware.hex")
    _write_candidate_fw_meta(
        image_out,
        key=f"cand-{candidate_id}-{hex_sha[:12]}",
        source_tree=build_audit.image_record.source_tree,
        source_commit=build_audit.image_record.source_commit,
        hex_sha256=hex_sha,
        elf_sha256=elf_sha,
        map_sha256=map_sha,
        build_log_text=build_log_text,
    )

    finalist_image = lr.ImageRecord(
        source_tree=build_audit.image_record.source_tree,
        source_commit=build_audit.image_record.source_commit,
        toolchain=resolved_compiler,
        flags=build_audit.image_record.flags,
        object_digests=_collect_object_digests(iso_env_dir, finalist_manifest),
        playlist=tuple(str(e) for e in finalist_manifest["playlist"]),
        recipe=dict(recipe),
        recipe_status=recipe_status,
        elf_sha256=elf_sha,
        map_sha256=map_sha,
        hex_sha256=hex_sha,
        manifest_sha256=lr.record_digest(finalist_manifest),
    )
    return RelinkArtifact(
        finalist_image=finalist_image,
        finalist_manifest=finalist_manifest,
        image_dir=image_out,
        hot_layout_passed=True,
        memory_gates_passed=True,
    )


def _write_search_outputs(state_dir: Path, payload: Mapping[str, Any]) -> dict[str, Any]:
    """Write `trial_record.json`, candidate recipes and `shortlist.json`; return the shortlist."""
    fl.write_json(state_dir / "trial_record.json", payload["trial_record"])
    cand_dir = state_dir / "candidates"
    cand_dir.mkdir(parents=True, exist_ok=True)
    entries: list[dict[str, Any]] = []
    for cand in payload["candidates"]:
        recipe_file = cand_dir / f"{cand['candidate_id']}.json"
        fl.write_json(recipe_file, cand["recipe"])
        entries.append(
            {
                "candidate_id": cand["candidate_id"],
                "recipe_path": str(recipe_file),
                "predicted_placement": cand["predicted_placement"],
                "peaks": cand.get("peaks", {}),
            }
        )
    sl_meta = {
        "decision": payload["decision"],
        "extra_placement": payload["extra_placement"],
        "cold_selectors": list(payload["cold_selectors"]),
        "candidates": entries,
    }
    fl.write_json(state_dir / "shortlist.json", sl_meta)
    return sl_meta


def _restore_relink(
    entry_dir: Path,
    payload: Mapping[str, Any],
    candidate_id: str,
    build_audit: BuildAuditResult,
    state_dir: Path,
) -> RelinkArtifact:
    """Rebuild a passing `RelinkArtifact` from a cache entry, restamped with the current source."""
    base = build_audit.image_record
    finalist_image = replace(
        lr.ImageRecord.from_dict(payload["finalist_image"]),
        source_tree=base.source_tree,
        source_commit=base.source_commit,
    )
    image_dir: Path | None = None
    if payload.get("has_image"):
        image_dir = state_dir / "relinks" / candidate_id / "image"
        if image_dir.exists():
            shutil.rmtree(image_dir)
        shutil.copytree(entry_dir / "image", image_dir)
        build_log = image_dir / "build.log"
        _write_candidate_fw_meta(
            image_dir,
            key=f"cand-{candidate_id}-{finalist_image.hex_sha256[:12]}",
            source_tree=base.source_tree,
            source_commit=base.source_commit,
            hex_sha256=finalist_image.hex_sha256,
            elf_sha256=finalist_image.elf_sha256,
            map_sha256=finalist_image.map_sha256,
            build_log_text=build_log.read_text(encoding="utf-8") if build_log.is_file() else "",
        )
    return RelinkArtifact(
        finalist_image=finalist_image,
        finalist_manifest=dict(payload["finalist_manifest"]),
        image_dir=image_dir,
    )


def _path_digest(path: Path | None) -> str | None:
    """Digest of a file, or of every file under a directory by relative path; None passes through."""
    if path is None:
        return None
    if path.is_file():
        return lc.file_digest(path)
    if path.is_dir():
        return lc.digest(
            {
                p.relative_to(path).as_posix(): lc.file_digest(p)
                for p in sorted(path.rglob("*"))
                if p.is_file()
            }
        )
    return lc.digest({"missing": path.as_posix()})


def _default_measure_workload(
    finalist: lq.ShortlistFinalist,
    workload: lq.ProtectedWorkload,
    build_audit: BuildAuditResult,
    state_dir: Path,
    *,
    port: str,
    repo_root: Path,
    roster: Sequence[str],
    run_order: int = 2,
) -> tuple[lq.HardwareRun, ...]:
    """Capture a pinned-image workload and its required entry slot via `profile_one.sh`."""
    image_dir = state_dir / "relinks" / finalist.candidate_id / "image"
    if not (image_dir / "firmware.hex").is_file():
        raise RuntimeError(f"missing relinked image for {finalist.candidate_id} at {image_dir}")

    captures_dir = state_dir / "captures"
    captures_dir.mkdir(parents=True, exist_ok=True)
    label = re.sub(r"[^A-Za-z0-9_-]", "_", workload.workload_id)[:48]
    log_path = captures_dir / (
        f"{finalist.candidate_id}_{workload.effect}_s{workload.slot_index}"
        f"_seg{workload.segment}_{label}_{lc.digest(workload.workload_id)[:12]}.log"
    )
    run_log = log_path.with_suffix(".run.log")

    hex_sha = lc.file_digest(image_dir / "firmware.hex")
    env = os.environ.copy()
    env.update(
        HS_UPLOAD_BACKEND="headless",
        HS_TEENSY_PORT=port,
        HS_PROFILE_TREE=repo_root.as_posix(),
        HS_PROFILE_OUT=log_path.as_posix(),
        HS_PROFILE_PINNED_IMAGE=image_dir.as_posix(),
        HS_PROFILE_PINNED_KEY=_read_fw_cache_key(image_dir, hex_sha),
        HS_PROFILE_PINNED_SOURCE=build_audit.image_record.source_commit,
        HS_PROFILE_EXPECTED_HEX=hex_sha,
        HS_PROFILE_EXPECTED_ELF=lc.file_digest(image_dir / "firmware.elf"),
        HS_PROFILE_EXPECTED_MAP=lc.file_digest(image_dir / "firmware.map"),
    )
    entry_slot = lq.entry_slot_for_workload(workload, roster)
    cmd = [
        "bash",
        "tools/profile_one.sh",
        "--slots",
        "1" if entry_slot == workload.slot_index else "2",
        "--segment",
        str(workload.segment),
        roster[entry_slot],
    ]
    with run_log.open("wb") as receipt:
        subprocess.run(cmd, cwd=str(repo_root), env=env, stdout=receipt, stderr=subprocess.STDOUT, check=True)
    run = lq.parse_hardware_capture(log_path, roster, run_order=run_order)
    return (run,)


def _default_qualify(
    challenge: lq.FrozenChallenge,
    winner_image_dir: Path,
    build_audit: BuildAuditResult,
    evidence_dir: Path,
    ports: tuple[str, str],
    roster: Sequence[str],
) -> QualificationArtifact:
    """Run fresh two-board acceptance for the winning finalist + fresh paired controls."""
    if not (winner_image_dir / "firmware.hex").is_file():
        raise RuntimeError(f"missing winning finalist image at {winner_image_dir}")
    winner_hex = lc.file_digest(winner_image_dir / "firmware.hex")
    if winner_hex != challenge.winner_hex_sha256:
        raise RuntimeError("clean qualification build changed the selected HEX")
    winner_meta = {
        "key": _read_fw_cache_key(winner_image_dir, winner_hex),
        "commit": challenge.source_commit,
        "tree": challenge.source_tree,
        "hex_sha256": winner_hex,
        "elf_sha256": lc.file_digest(winner_image_dir / "firmware.elf"),
        "map_sha256": lc.file_digest(winner_image_dir / "firmware.map"),
    }
    qp.run_pair(
        evidence_dir,
        list(ports),
        winner_image_dir,
        winner_meta,
        challenge.source_commit,
        dry_run=False,
    )
    cand_runs = tuple(_find_matching_sweep_logs(evidence_dir, winner_hex, roster, strict=True))

    # Capture a fresh paired baseline sweep for acceptance (distinct run_order from candidate).
    ctrl_dir = evidence_dir.parent / f"{evidence_dir.name}_control"
    base_key = _read_fw_cache_key(build_audit.image_dir, build_audit.image_record.hex_sha256)
    base_meta = _build_meta_from_image(
        build_audit.image_dir,
        build_audit.image_record,
        key=base_key,
    )
    qp.run_pair(
        ctrl_dir,
        list(ports),
        build_audit.image_dir,
        base_meta,
        challenge.source_commit,
        dry_run=False,
    )
    ctrl_runs_raw = _find_matching_sweep_logs(ctrl_dir, build_audit.image_record.hex_sha256, roster, strict=True)
    ctrl_runs = [replace(run, run_order=idx + 10) for idx, run in enumerate(ctrl_runs_raw)]
    return QualificationArtifact(
        evidence_dir=evidence_dir,
        build_meta=winner_meta,
        candidate_runs=cand_runs,
        control_runs={
            "reference": ctrl_runs,
            "last_qualified": ctrl_runs,
        },
    )


_WORKER_TRACER: at.UnicornPhantasmTracer | None = None
_WORKER_TRACER_KEY: tuple[str, str] | None = None


def _trace_effect_worker(
    elf_path_str: str,
    manifest_path_str: str,
    effect: str,
    slot_idx: int,
    frames: tuple[int, ...],
    trace_file_str: str,
    active_policy: str,
    upper_cost: float,
) -> dict[str, Any]:
    """ProcessPool worker: trace one effect in Unicorn, write `.json.gz`, compute floor."""
    global _WORKER_TRACER, _WORKER_TRACER_KEY
    key = (elf_path_str, manifest_path_str)
    manifest = load_json(Path(manifest_path_str))
    if _WORKER_TRACER is None or _WORKER_TRACER_KEY != key:
        _WORKER_TRACER = at.UnicornPhantasmTracer(Path(elf_path_str), manifest)
        _WORKER_TRACER_KEY = key
    cap = _WORKER_TRACER.trace_effect(effect, frames=frames)
    return _write_trace_result(
        cap.trace, cap.frame_records, cap.wall_seconds, slot_idx, frames, Path(trace_file_str),
        fl.incumbent_placement(manifest), active_policy, upper_cost,
    )


def _write_trace_result(
    trace: lr.TraceRecord,
    frame_records: Sequence[at.FrameExecutionResult],
    wall_seconds: float,
    slot_idx: int,
    frames: tuple[int, ...],
    trace_file: Path,
    placement: lm.Placement,
    active_policy: str,
    upper_cost: float,
) -> dict[str, Any]:
    """Persist one trace and return its checkpoint metadata."""
    at.write_trace_json(trace_file, trace.to_dict())
    return {
        "completed": True,
        "slot_index": slot_idx,
        "workload_id": trace.workload_id,
        "trace_path": str(trace_file),
        "traced_frames": list(frames),
        "wall_seconds": round(float(wall_seconds), 3),
        "render_hashes": {
            str(rec.frame): rec.render_hash for rec in frame_records if rec.render_hash is not None
        },
        "validated": _is_valid_ordered_trace(trace),
        "frame_anchors_us": {str(w.frame): w.anchor_us for w in trace.windows},
        "floor": lm.trace_floor(trace, placement, active_policy, upper_cost),
    }


def _merge_device_observations(
    base_obs: Mapping[str, Any],
    extra_obs: Mapping[str, Any],
) -> dict[str, Any]:
    """Merge observations per effect/workload and frame; values set in `extra_obs` win."""
    merged: dict[str, Any] = {str(k): dict(v) for k, v in base_obs.items()}
    for key, val in extra_obs.items():
        if key not in merged:
            merged[str(key)] = dict(val)
            continue
        cur = dict(merged[key])
        cur.update((k, v) for k, v in val.items() if k != "frames" and v is not None)
        cur.setdefault("source", "teensy40_hardware")
        frames_merged = {str(fk): dict(fv) for fk, fv in dict(cur.get("frames", {})).items()}
        for fk, fv in dict(val.get("frames", {})).items():
            frames_merged.setdefault(str(fk), {}).update(dict(fv))
        cur["frames"] = frames_merged
        merged[str(key)] = cur
    return merged


def _load_workloads_from_path(traces_path: Path) -> list[ls.SearchWorkload]:
    if traces_path.is_file():
        data = at.read_trace_json(traces_path)
        if "workloads" in data:
            return fl.parse_search_workloads(data["workloads"])
        trace = lr.TraceRecord.from_dict(data)
        effect = trace.workload_id.split(":")[0]
        return [ls.SearchWorkload(workload_id=trace.workload_id, effect=effect, trace=trace)]

    if traces_path.is_dir():
        index_path = traces_path.parent / "traces_index.json"
        if index_path.is_file():
            idx_data = load_json(index_path)
            if "workloads" in idx_data:
                indexed = fl.parse_search_workloads(idx_data["workloads"])
                for workload in indexed:
                    if workload.trace_path is not None and not workload.trace_path.is_file():
                        raise FileNotFoundError(f"missing indexed trace: {workload.trace_path}")
                return indexed

        workloads: list[ls.SearchWorkload] = []
        seen_paths = sorted(
            list(traces_path.glob("*.json")) + list(traces_path.glob("*.json.gz"))
        )
        for path in seen_paths:
            data = at.read_trace_json(path)
            if "workloads" in data:
                workloads.extend(fl.parse_search_workloads(data["workloads"]))
            elif "windows" in data and "workload_id" in data:
                trace = lr.TraceRecord.from_dict(data)
                effect = trace.workload_id.split(":")[0]
                workloads.append(
                    ls.SearchWorkload(workload_id=trace.workload_id, effect=effect, trace=trace)
                )
        return workloads

    return []


def _require_trace_image(workloads: Sequence[ls.SearchWorkload], elf_sha256: str) -> None:
    """Reject supplied traces that were not recorded from the ELF being optimized."""
    for wl in workloads:
        images = [] if wl.trace is None else [wl.trace.diagnostic_image_sha256]
        images.extend(at.trace_image(path) for path in (wl.trace_path, wl.warmup_path) if path is not None)
        for image in images:
            if image != elf_sha256:
                raise ValueError(
                    f"{wl.workload_id}: trace image {image[:12]} does not match firmware.elf {elf_sha256[:12]}"
                )


def _is_valid_ordered_workload(
    wl: ls.SearchWorkload,
    compact_cache_dir: Path,
) -> bool:
    if wl.trace is not None:
        return _is_valid_ordered_trace(wl.trace)
    if wl.trace_path is None or not wl.trace_path.is_file():
        return False
    cmeta = compact.ensure_compact_trace(wl.trace_path, compact_cache_dir)
    return _is_valid_ordered_trace(cmeta)


def _is_valid_ordered_trace(trace: lr.TraceRecord | compact.CompactTraceMeta | None) -> bool:
    if trace is None or not trace.windows:
        return False
    is_valid = lm.trace_device_validated(trace)
    eff = lm.classify_trace_evidence(
        trace.evidence_level,
        trace_source=trace.trace_source,
        validated=is_valid,
        prediction_falsified=False,
    )
    return eff == "ordered"


def _fixed_ledger(
    path: Path,
    policy: lq.EvaluationPolicy,
    approved: Sequence[lq.HardwareRun],
) -> lq.BaselineLedger | None:
    """Restore initial approved measurements and record baselines for new workloads."""
    if not approved and not path.is_file():
        return None
    path.parent.mkdir(parents=True, exist_ok=True)
    with guard(path):
        data = load_json(path) if path.is_file() else {"schema": 1, "fixed_baseline": {}}
        if data["schema"] != 1:
            raise ValueError(f"{path}: unknown baseline ledger schema")
        ledger = lq.BaselineLedger()
        entries = data["fixed_baseline"]
        contexts = {w.workload_id: lc.digest(w) for w in policy.workloads}
        mismatches = [
            wid for wid, context in contexts.items()
            if wid in entries and entries[wid]["context"] != context
        ]
        if mismatches:
            raise ValueError(
                f"{path}: changed fixed baseline context for {', '.join(mismatches)}. "
                "Remove those entries from fixed_baseline to record new baselines on the next live run."
            )
        changed = False
        for workload in policy.workloads:
            wid = workload.workload_id
            if wid in entries:
                runs = [_deserialize_hardware_run(raw) for raw in entries[wid]["runs"]]
                baseline = lq.BaselineEntry.from_runs(workload, runs)
            elif approved:
                baseline = lq.BaselineEntry.from_runs(workload, approved)
                runs = baseline.scoped_runs()
                for run in runs:
                    if not run.complete or not all(slot.complete for slot in run.slots):
                        raise ValueError(f"{path}: {wid}: incomplete initial baseline")
                    for slot in run.slots:
                        lq.slice_interval(slot, workload.frame_range)
                entries[wid] = {
                    "context": contexts[wid],
                    "runs": [_serialize_hardware_run(run) for run in runs],
                }
                changed = True
            else:
                continue
            ledger.record_initial_acceptance(baseline)
        if changed:
            fl.write_json(path, data)
    return ledger


def _protected_search_inputs(
    config: PipelineConfig,
    policy: lq.EvaluationPolicy,
    workloads: Sequence[ls.SearchWorkload],
    ledger: lq.BaselineLedger | None,
    skipped: Sequence[str],
) -> tuple[lq.EvaluationPolicy, list[ls.SearchWorkload]]:
    """Apply per-control allowances and remove infeasible gains without dropping protection."""
    by_id = {w.workload_id: w for w in policy.workloads}
    allowances = dict(policy.allowances_us)
    updated = []
    for wl in workloads:
        wid = wl.workload_id
        peaks = dict(wl.control_peaks_us)
        if wl.anchor_peak_us is not None:
            peaks.setdefault("reference", wl.anchor_peak_us)
            peaks.setdefault("last_qualified", wl.anchor_peak_us)
        if ledger is not None and wid in ledger.fixed_baseline:
            peaks["fixed_baseline"] = max(
                lq.slice_interval(slot, by_id[wid].frame_range).peak_us
                for run in ledger.fixed_baseline[wid].runs
                for slot in run.slots
            )
        limits = {}
        for name, peak in peaks.items():
            if config.policy_path is None:
                limit = int(lm.control_allowance_us(name, peak, wl.allowances_us, config.objective))
                allowances[wid, name] = limit
            else:
                limit = policy.allowance_for(wid, name)
            if limit is not None:
                limits[name] = limit
        updated.append(replace(wl, control_peaks_us=peaks, allowances_us=limits or wl.allowances_us))
    if config.policy_path is None:
        ranked = sorted((wl for wl in workloads if wl.workload_id not in skipped),
                        key=lambda wl: float(wl.anchor_peak_us or 0.0), reverse=True)
        targets = {wl.workload_id: max(1, int(round(config.min_gain_us))) for wl in ranked[:3]}
    else:
        targets = {wid: gain for wid, gain in policy.target_min_gains_us.items() if wid not in skipped}
    return replace(policy, allowances_us=allowances, target_min_gains_us=targets), updated


def _build_default_policy(
    config: PipelineConfig,
    roster: Sequence[str],
    workloads: Sequence[ls.SearchWorkload],
) -> lq.EvaluationPolicy:
    protected: list[lq.ProtectedWorkload] = []
    allowances: dict[tuple[str, str], int] = {}
    roster_index = {eff: idx for idx, eff in enumerate(roster)}

    for wl in workloads:
        slot_idx = roster_index.get(wl.effect, 0)
        protected.append(
            lq.ProtectedWorkload(
                workload_id=wl.workload_id,
                effect=wl.effect,
                slot_index=slot_idx,
                required_predecessor=wl.predecessor,
            )
        )
        allowances[(wl.workload_id, "*")] = lm.default_allowance_us(
            wl.anchor_peak_us, objective=config.objective
        )

    return lq.EvaluationPolicy(
        policy_id="phantasm-default-policy",
        workloads=tuple(protected),
        allowances_us=allowances,
        target_min_gains_us={},
        repeat_count=1,
        require_placement_reference=True,
    )


def format_status_table(checkpoint: Mapping[str, Any], state_dir: Path) -> str:
    """Format a concise status table of all pipeline stages and the next action."""
    lines = [
        f"State dir : {state_dir}",
        f"Tree      : {checkpoint.get('source_tree', '?')}",
        f"Commit    : {checkpoint.get('source_commit', '?')}",
        f"Overall   : {checkpoint.get('status', 'unknown')}",
        "",
        f"{'Stage':<24} {'Status':<15} Details",
        f"{'-' * 24} {'-' * 15} {'-' * 36}",
    ]
    stages = checkpoint.get("stages", {})
    next_stage: str | None = None
    for stage in PIPELINE_STAGES:
        info = stages.get(stage, {"status": "pending"})
        st = str(info.get("status", "pending"))
        if next_stage is None and st not in ("done",):
            next_stage = stage
        detail = ""
        if stage == "model_params" and st == "done":
            detail = f"policy={info.get('replacement_policy')} seq={info.get('seq_us')}us nonseq={info.get('nonseq_us')}us"
        elif stage == "build_and_audit" and st == "done":
            detail = f"hex={str(info.get('hex_sha256', ''))[:12]} affected={len(info.get('affected', ()))}"
        elif stage == "traces_and_floors":
            traced_map = info.get("traced_effects", {})
            total_eff = info.get("total_effects", len(traced_map))
            if st == "blocked":
                if traced_map:
                    detail = (
                        f"traced={len(traced_map)}/{total_eff} "
                        f"validated={info.get('validated_count', 0)} (needs device validation)"
                    )
                else:
                    detail = f"missing={len(info.get('missing_workloads', ()))}"
            elif st == "in_progress" and total_eff:
                detail = f"traced={len(traced_map)}/{total_eff}"
            elif st == "done":
                detail = f"traced={info.get('traced_count', 0)} skipped_below_floor={len(info.get('skipped_below_floor_workloads', ()))}"
        elif stage == "search" and st == "done":
            detail = f"decision={info.get('decision')} shortlist={len(info.get('shortlist_ids', ()))}"
        elif stage == "relink_finalists":
            relinked = info.get("relinked_finalists", {})
            completed = [v for v in relinked.values() if isinstance(v, Mapping) and v.get("completed")]
            passed = sum(1 for record in completed if record.get("passed"))
            total_n = info.get("total_finalists", len(relinked))
            if total_n:
                detail = f"{passed}/{total_n} verified, {len(completed)} relinked"
        elif stage == "device_select":
            caps = info.get("captures", {})
            if st == "dry_run_ready":
                detail = f"schedule=up to {info.get('scheduled_count', 0)} runs"
            elif caps or st == "done":
                detail = f"captures={len(caps)} winner={info.get('winner_id') or 'none'}"
        elif stage == "qualify_and_recommend" and st != "pending":
            detail = f"decision={info.get('decision_status', st)}"
        lines.append(f"{stage:<24} {st:<15} {detail}")

    lines.append("")
    overall = checkpoint.get("status")
    if overall == "superseded":
        lines.append("Next action: run `just optimize-layout` to start this tree from cached stage results.")
    elif overall == "blocked":
        traces = stages.get("traces_and_floors", {})
        if traces.get("status") == "done" and traces.get("coverage_status") == "incomplete":
            lines.append("Next action: review coverage.json and measure directly or increase --coverage-rounds.")
        elif traces.get("status") == "blocked" and traces.get("traced_effects"):
            lines.append(
                "Next action: re-run without --dry-run on connected boards, or supply --device-observations, "
                "to validate the captured traces."
            )
        else:
            lines.append("Next action: supply validated shipping ordered traces via --traces and re-run.")
    elif overall == "dry_run_ready":
        lines.append("Next action: review schedule.json and re-run without --dry-run on connected boards.")
    elif next_stage is not None:
        lines.append(f"Next action: run `just optimize-layout` to resume at `{next_stage}`.")
    else:
        lines.append("Next action: pipeline complete; review recommendation.json before updating tools/phantasm_layout.json.")
    return "\n".join(lines)


def _coverage_slot(slot: lq.SlotCapture) -> dict[str, Any]:
    return {
        "slot": slot.slot_index, "predecessor": slot.observed_predecessor,
        "timings": {str(f): t for f, t in slot.frames_by_number.items() if f >= 2},
        "observed": True, "setup_us": slot.setup_us, "incomplete": not slot.has_contiguous_live_frames(),
    }


def _start_coverage(
    config: PipelineConfig,
    st3: dict[str, Any],
    policy: lq.EvaluationPolicy,
    workloads: Sequence[ls.SearchWorkload],
    build: BuildAuditResult,
    model: lr.ModelRecord,
    state_dir: Path,
    *,
    trace_cache_dir: Path | None = None,
) -> tuple[dict[str, Any], list[ls.SearchWorkload]]:
    """Freeze live timing context and reopen the last committed expansion."""
    if config.coverage_rounds < 0 or config.coverage_frames < 1:
        raise ValueError("coverage requires nonnegative rounds and a positive frame budget")
    key = lc.digest({
        "stage": st3["key"], "policy": policy.policy_digest(), "image": _image_digest(build),
        "dry_run": config.dry_run,
        "workloads": _workloads_material(workloads), "roster": st3.get("slots", {}),
        "error": config.coverage_error_us, "frames": config.coverage_frames,
        "phases": _path_digest(config.coverage_phases), "bins": config.coverage_bins,
        "failures": _path_digest(config.coverage_failures),
        "code": lc.code_digest(("layout_coverage.py", "layout_pipeline.py")),
        "search": [ls.solver_identity(config.solver), config.search_variant, config.elite_recipes,
                   config.indexed_replay, config.minimum_margin_us, config.workers,
                   config.objective, config.allow_gated, config.seeds, config.shortlist_size,
                   config.max_candidates, config.time_limit_s, config.max_episodes_per_window,
                   config.max_added_padding_bytes, config.cpsat_time_limit_s],
    })
    path = state_dir / "coverage.json"
    state = load_json(path) if path.is_file() else {}
    if state.get("identity") != key:
        state = {"schema": 1, "identity": key, "rounds": 0, "status": "new",
                 "contexts": {}, "requests": [], "revision": key}
        protected = {w.workload_id: w for w in policy.workloads}
        obs = load_json(config.device_observations_path) if config.device_observations_path else {}
        baseline_hex = build.image_record.hex_sha256
        phases = cov.read_phases(config.coverage_phases, baseline_hex) if config.coverage_phases else {}
        failures = cov.read_failures(config.coverage_failures, baseline_hex) if config.coverage_failures else {}
        roster = build.image_record.playlist
        if set(failures) - set(roster):
            raise ValueError("coverage failures reference unknown effects")
        saved_slots = {}
        if not st3.get("slots") and config.profile_path and config.profile_path.is_dir():
            runs = _find_matching_sweep_logs(config.profile_path, baseline_hex, roster)
            for run in runs:
                for slot in run.slots:
                    if slot.effect in saved_slots:
                        raise ValueError(f"{slot.effect}: ambiguous coverage sweep")
                    saved_slots[slot.effect] = slot
        if set(protected) != {w.workload_id for w in workloads}:
            raise ValueError("adaptive coverage requires all protected workloads")
        for wl in workloads:
            wid = wl.workload_id
            spec = protected[wid]
            context = dict(st3.get("slots", {}).get(wid, {}))
            saved = saved_slots.get(wl.effect)
            if saved and not spec.is_subgroup and (saved.segment, saved.mode, saved.rpm) == (
                spec.segment, spec.mode, spec.rpm,
            ):
                context = _coverage_slot(saved)
            external = obs.get(wid) or obs.get(wl.effect)
            if not context and external:
                context = {
                    "timings": {k: v["anchor_us"] for k, v in external.get("frames", {}).items()
                                if int(k) >= 2 and v.get("anchor_us") is not None},
                    "observed": bool(external.get("predecessor")),
                    "predecessor": external.get("predecessor", wl.predecessor),
                    "setup_us": external.get("setup_us"),
                    "incomplete": not external.get("complete", False),
                }
            trace = cov.read_trace(wl)
            timings = context.get("timings", {})
            if not timings:
                timings = {str(w.frame): w.anchor_us for w in trace.windows if w.anchor_us is not None}
                context["incomplete"] = True
            active = sorted(w.frame for w in trace.windows)
            if (
                not _is_valid_ordered_trace(trace)
                or trace.lost_events.lost_ticks or trace.lost_events.truncated
                or len(set(active)) != len(active)
                or any(not w.runs for w in trace.windows)
                or trace.workload_id != wid
                or any(str(f) not in timings for f in active)
                or not spec.matches_predecessor(wl.predecessor)
                or context.get("slot", spec.slot_index) != spec.slot_index
                or context.get("predecessor", wl.predecessor) != wl.predecessor
                or (wl.anchor_peak_us is not None and max(timings.values(), default=None) != wl.anchor_peak_us)
            ):
                context["incomplete"] = True
            if wl.is_transition or spec.required_predecessor not in ("boot", "any"):
                pred = next((item for item in policy.workloads
                             if item.slot_index == (spec.slot_index - 1) % len(roster)
                             and item.effect == wl.predecessor), None)
                if pred is None or not context.get("observed"):
                    context["incomplete"] = True
                else:
                    context["warm_predecessor_id"] = pred.workload_id
            if not context.get("incomplete"):
                if phases and wl.effect not in phases:
                    raise ValueError(f"{wl.effect}: missing coverage phase schedule")
                context["required_frames"] = cov.required_frames(
                    timings, phases.get(wl.effect, ()), config.coverage_bins, failures.get(wl.effect, ()),
                )
            context.update({"timings": timings, "certified": active,
                            "slot": spec.slot_index, "predecessor": wl.predecessor})
            if not context.get("incomplete") and any(
                w.anchor_us != timings[str(w.frame)] for w in trace.windows
            ):
                folder = state_dir / "coverage"
                folder.mkdir(exist_ok=True)
                target = folder / f"{lc.digest([key, wid, 0])}.json.gz"
                aligned = replace(trace, windows=tuple(
                    replace(w, anchor_us=timings[str(w.frame)]) for w in trace.windows
                ))
                at.write_trace_json(target, aligned.to_dict())
                context.update(path=str(target), digest=lc.file_digest(target))
                del aligned
            state["contexts"][wid] = context
            del trace
        fl.write_json(path, state)

    updated = []
    if "base_floors" not in st3:
        st3["base_floors"] = load_json(state_dir / "floors.json")["floors"]
    floors = dict(st3["base_floors"])
    for wl in workloads:
        ctx = state["contexts"][wl.workload_id]
        if "path" in ctx:
            trace_path = Path(ctx["path"])
            if lc.file_digest(trace_path) != ctx["digest"]:
                raise ValueError("expanded trace digest mismatch")
            wl = replace(wl, trace=None, trace_path=trace_path)
            if "floor" in ctx:
                floors[wl.workload_id] = ctx["floor"]
        if not ctx.get("incomplete"):
            wl = replace(wl, untraced_anchor_peak_us=cov.untraced_peak(ctx))
        updated.append(wl)
    if any(ctx.get("warm_predecessor_id") for ctx in state["contexts"].values()):
        by_id = {wl.workload_id: wl for wl in updated}
        for index, wl in enumerate(updated):
            prior = state["contexts"][wl.workload_id].get("warm_predecessor_id")
            if not prior:
                continue
            source = by_id[prior]
            terminal = max(map(int, state["contexts"][prior]["timings"]))
            if terminal not in state["contexts"][prior]["certified"]:
                continue
            if source.trace_path:
                updated[index] = replace(
                    wl, is_transition=True, warmup_path=source.trace_path, warmup_frame=terminal,
                )
            else:
                runs = next(win.runs for win in cov.read_trace(source).windows if win.frame == terminal)
                updated[index] = replace(wl, is_transition=True, warmup_runs=runs, warmup_frame=terminal)
            context = state["contexts"][wl.workload_id]
            if context.get("warm_revision") != state["revision"]:
                placement = fl.incumbent_placement(build.manifest)
                context["warm_floor"] = lm.trace_floor(
                    cov.read_trace(wl), placement,
                    model.active_policy, model.upper_refill_cost_us(),
                    warmup_lines=ls._physical_warmup(updated[index], placement, trace_cache_dir),
                )
                context["warm_revision"] = state["revision"]
            floors[wl.workload_id] = context["warm_floor"]
        fl.write_json(path, state)
    st3["coverage_revision"] = state["revision"]
    st3["coverage_elites"] = state.get("elites", [])
    st3["skipped_below_floor_workloads"] = sorted(
        wid for wid, floor in floors.items() if floor["recoverable_us"] < config.min_gain_us
    )
    fl.write_json(state_dir / "floors.json", {
        "floors": floors, "skipped_below_floor_workloads": st3["skipped_below_floor_workloads"],
        "coverage_revision": state["revision"],
    })
    return state, updated


def _probe_render_hashes(
    config: PipelineConfig, hooks: PipelineHooks, build: BuildAuditResult, state_dir: Path,
    requests: Sequence[tuple[int, str, Sequence[int]]], out: Any,
) -> dict[str, dict[str, Any]]:
    """Capture device render hashes for the requested slot frames."""
    probe_dir = state_dir / "render_hash_probe_build"
    if hooks.render_hash_fn is not None:
        return hooks.render_hash_fn(config.repo_root, config.ports[0], build.image_dir, probe_dir, requests)
    return trh.capture_device_render_hashes(
        config.repo_root, port=config.ports[0], restore_image_dir=build.image_dir,
        probe_build_dir=probe_dir, requests=requests, stream=out,
    )


def _expand_coverage(
    config: PipelineConfig, hooks: PipelineHooks, state_dir: Path, build: BuildAuditResult,
    workloads: Sequence[ls.SearchWorkload], model: lr.ModelRecord, state: dict[str, Any], out: Any,
) -> None:
    """Certify and commit pending requests per workload before the next search."""
    path = state_dir / "coverage.json"
    by_id = {w.workload_id: w for w in workloads}
    pending: dict[str, list[dict[str, Any]]] = {}
    for request in state["requests"]:
        if request["status"] == "pending":
            pending.setdefault(request["workload_id"], []).append(request)
    observations = load_json(config.device_observations_path) if config.device_observations_path else {}
    probe = []
    for wid, batch in pending.items():
        ctx = state["contexts"][wid]
        if not config.dry_run and config.device_observations_path is None and (
            hooks.render_hash_fn is not None or hooks.trace_effect_fn is None
        ):
            probe.append((ctx["slot"], by_id[wid].effect, tuple(r["frame"] for r in batch)))
    if probe:
        observations = _probe_render_hashes(config, hooks, build, state_dir, probe, out)
    tracer = None
    for wid, batch in pending.items():
        wl = by_id[wid]
        frames = tuple(sorted(r["frame"] for r in batch))
        ctx = state["contexts"][wid]
        if hooks.trace_effect_fn:
            capture = hooks.trace_effect_fn(wl.effect, ctx["slot"], build, frames)
        else:
            if tracer is None:
                tracer = at.UnicornPhantasmTracer(build.image_dir / "firmware.elf", build.manifest)
            capture = tracer.trace_effect(wl.effect, frames=frames, workload_id=wid)
        trace = capture.trace if isinstance(capture, at.UnicornTraceCapture) else capture
        if not _is_valid_ordered_trace(trace):
            observed = observations.get(wid) or observations.get(wl.effect)
            if observed:
                raw = {wid: {"frames": {str(f): {"anchor_us": ctx["timings"][str(f)]} for f in frames}}}
                observed = _merge_device_observations(raw, {wid: observed})[wid]
                trace = at.validate_ordered_trace_against_device(capture, observed).trace
        try:
            merged = cov.merge_certified(cov.read_trace(wl), trace, frames, ctx["timings"])
        except ValueError as exc:
            for row in batch:
                row.update(status="rejected", reason=str(exc))
            fl.write_json(path, state)
            continue
        folder = state_dir / "coverage"
        folder.mkdir(exist_ok=True)
        target = folder / f"{lc.digest([state['identity'], wid, state['rounds']])}.json.gz"
        at.write_trace_json(target, merged.to_dict())
        floor = lm.trace_floor(
            merged, fl.incumbent_placement(build.manifest),
            model.active_policy, model.upper_refill_cost_us(),
        )
        ctx.update(path=str(target), digest=lc.file_digest(target), floor=floor,
                   certified=sorted(w.frame for w in merged.windows))
        state["revision"] = lc.digest([state["revision"], wid, lr.record_digest(merged)])
        for row in batch:
            row["status"] = "certified"
        fl.write_json(path, state)
        del merged
    state["status"] = "new"
    fl.write_json(path, state)


def _advance_coverage(
    config: PipelineConfig, hooks: PipelineHooks, state_dir: Path, build: BuildAuditResult,
    workloads: Sequence[ls.SearchWorkload], model: lr.ModelRecord, state: dict[str, Any],
    entries: Sequence[Mapping[str, Any]], out: Any,
) -> str:
    """Check all finalists, scheduling only previously uncaptured live windows."""
    path = state_dir / "coverage.json"
    contexts = state["contexts"]
    evidence = lc.digest([state["revision"], entries, [
        (wl.workload_id, wl.control_peaks_us, wl.allowances_us) for wl in workloads
    ]])
    if state["status"] in ("converged", "incomplete") and state.get("evidence") == evidence:
        return state["status"]
    state["evidence"] = evidence

    peaks = {e["candidate_id"]: e["peaks"] for e in entries}
    recipes = [load_json(Path(e["recipe_path"])) for e in entries]
    winner = lc.digest(recipes[0]) if entries else "reference"
    base = {wl.workload_id: float(wl.anchor_peak_us or 0) for wl in workloads}
    top = peaks[entries[0]["candidate_id"]] if entries else base
    rejected = {(r["workload_id"], r["frame"]) for r in state["requests"] if r["status"] == "rejected"}

    def plan(trial_peaks: Mapping[str, Mapping[str, float]]) -> tuple[dict[str, dict[int, str]], list[str]]:
        """Plan the frames that have not failed certification."""
        planned, missing = cov.plan(
            contexts, workloads, trial_peaks, config.coverage_error_us, config.objective,
        )
        requests = {}
        for wid, wanted in planned.items():
            kept = {frame: reason for frame, reason in wanted.items() if (wid, frame) not in rejected}
            if kept:
                requests[wid] = kept
        # Tracing is deterministic, so a rejected frame would fail again.
        if planned and not requests:
            missing = sorted({*missing, *planned})
        return requests, missing

    requests, missing = plan(peaks)
    if not requests and not missing:
        placements = {"reference": fl.incumbent_placement(build.manifest)}
        for entry in entries:
            placements[entry["candidate_id"]] = {
                sel: tuple(span) for sel, span in entry["predicted_placement"].items()
            }
        verified = cov.replay_peaks(workloads, contexts, placements, model)
        requests, missing = plan({**peaks, **{f"replay:{k}": v for k, v in verified.items()}})
        violations = []
        for key, measured in verified.items():
            if key == "reference":
                continue
            for wl in workloads:
                wid = wl.workload_id
                ev = lm.WorkloadEvaluation(
                    "ordered", predicted_peak_u_us=measured[wid], anchor_peak_us=base[wid],
                    allowances_us=wl.allowances_us, control_peaks_us=wl.control_peaks_us,
                )
                violations.extend(lm._check_control_allowances(wid, ev, base[wid], config.objective))
                reference = wl.control_peaks_us.get("reference", base[wid])
                if base[wid] < lm.QUALIFICATION_LIMIT_US <= min(reference, measured[wid]):
                    violations.append(f"{wid}: live limit")
        if not requests and violations:
            missing.extend(violations)
        state["replay_peaks"] = verified
        top = {**top, **{f"replay:{k}": v for k, v in verified[next(iter(peaks), "reference")].items()}}
    state["status"] = cov.compare_round(state, winner, top, requests, missing, config.coverage_rounds)
    state["round_limit"] = config.coverage_rounds
    if state["status"] == "expand":
        state["elites"] = recipes
        for wid, wanted in requests.items():
            contexts[wid]["deferred"] = list(wanted)[config.coverage_frames:]
            for frame, reason in list(wanted.items())[:config.coverage_frames]:
                state["requests"].append({
                    "image": build.image_record.hex_sha256, "workload_id": wid,
                    "predecessor": contexts[wid]["predecessor"], "frame": frame,
                    "trigger": reason, "round": state["rounds"], "status": "pending",
                })
        fl.write_json(path, state)
        _expand_coverage(config, hooks, state_dir, build, workloads, model, state, out)
        return "expanding"
    if state["status"] == "verify":
        state["status"] = "converged"
    fl.write_json(path, state)
    return "expanding" if state["status"] == "replay" else state["status"]


def run_pipeline(
    config: PipelineConfig, *, hooks: PipelineHooks | None = None, stream: Any | None = None,
) -> PipelineOutcome:
    """Continue through committed coverage revisions until terminal or blocked."""
    if config.coverage_bins < 0:
        raise ValueError("coverage bins must be nonnegative")
    if config.coverage_phases or config.coverage_failures:
        config = replace(config, adaptive_coverage=True)
    bypass = set(lc.CACHED_STAGES if config.no_cache else config.rebuild)
    for stage, kinds in (
        ("traces_and_floors", {"traces", "render_hashes", "baseline"}),
        ("search", {"search", "trg"}),
        ("relink_finalists", {"relink"}),
        ("device_select", {"captures"}),
    ):
        if bypass.intersection(kinds):
            if config.from_stage is None or PIPELINE_STAGES.index(stage) < PIPELINE_STAGES.index(config.from_stage):
                config = replace(config, from_stage=stage)
            break
    baseline_memo: dict[Path, list[lq.HardwareRun]] = {}
    while True:
        result = _run_pipeline_pass(config, baseline_memo=baseline_memo, hooks=hooks, stream=stream)
        if result.status != "expanding" or config.status_only:
            return result
        config = replace(config, from_stage=None, reset=False)


def _refresh_trace_anchors(meta: dict[str, Any], timings: Mapping[str, float | None]) -> None:
    """Update local certified windows without changing the shared cache."""
    previous = meta.get("frame_anchors_us", {})
    updates = {str(f): timings[str(f)] for f in meta["traced_frames"] if str(f) in timings}
    if updates.items() <= previous.items():
        return
    path = Path(meta["trace_path"])
    trace = at.read_trace_json(path)
    anchors = {}
    for window in trace["windows"]:
        frame = str(window["frame"])
        if frame in updates:
            window["anchor_us"] = updates[frame]
        anchors[frame] = window.get("anchor_us")
    at.write_trace_json(path, trace)
    meta["frame_anchors_us"] = anchors
    meta["anchor_peak_us"] = max((t for t in anchors.values() if t is not None), default=None)


def _unicorn_identity() -> str:
    """Name the installed Unicorn engine, whose version decides which blocks a trace records."""
    try:
        return f"unicorn {metadata.version('unicorn')}"
    except metadata.PackageNotFoundError:
        return "unicorn"


def _auto_trace_workloads(
    config: PipelineConfig,
    build_audit: BuildAuditResult,
    model: lr.ModelRecord,
    state_dir: Path,
    *,
    hooks: PipelineHooks,
    cache: lc.StageCache,
    ledger_path: Path,
    stage: dict[str, Any],
    save_cp: Callable[[], None],
    shipping_baseline_runs: Callable[[], list[lq.HardwareRun]],
    out: Any,
) -> tuple[list[ls.SearchWorkload], list[str]]:
    """Capture or restore Stage 3 traces, validate them and record their floors."""
    base_rec = build_audit.image_record
    roster = tuple(base_rec.playlist)
    target_effects = tuple(config.effects) if config.effects else roster
    roster_idx = {eff: idx for idx, eff in enumerate(roster)}
    peak_frames_by_effect: dict[str, tuple[int, ...]] = {}
    if config.profile_path is not None:
        peak_frames_by_effect = cov.load_peak_frames_from_profile(
            config.profile_path,
            roster=roster,
        )
        if not peak_frames_by_effect:
            raise ValueError(f"{config.profile_path}: no peak frames found")
    cached_obs_path = state_dir / "device_observations.json"
    rhash_key = cache.key(
        "render_hashes",
        {"hex": base_rec.hex_sha256, "code": lc.code_digest(RENDER_HASH_CODE)},
    )
    cached_rhash_obs: dict[str, Any] = dict(
        (cache.get("render_hashes", rhash_key) or {}).get("observations", {})
    )
    device_obs_map = _merge_device_observations({}, cached_rhash_obs)
    supplied_obs: dict[str, Any] = {}
    baseline_runs_s3: list[lq.HardwareRun] = []
    if config.device_observations_path is not None:
        supplied_obs = load_json(config.device_observations_path)
    elif hooks.trace_effect_fn is None and (build_audit.image_dir / "firmware.hex").is_file():
        if config.dry_run:
            stage["baseline_deferred"] = True
        else:
            baseline_runs_s3 = shipping_baseline_runs()
        if baseline_runs_s3:
            s3_ledger = _load_capture_ledger(ledger_path)
            for run in baseline_runs_s3:
                s3_ledger.register_run(run)
            _save_capture_ledger(ledger_path, s3_ledger)
        hw_obs, hw_peaks = _observations_and_peaks_from_runs(baseline_runs_s3)
        device_obs_map = _merge_device_observations(device_obs_map, hw_obs)
        for eff_name, pframes in hw_peaks.items():
            peak_frames_by_effect.setdefault(eff_name, pframes)

    slot_by_effect: dict[str, lq.SlotCapture] = {}
    for run in baseline_runs_s3:
        for sl in run.slots:
            slot_by_effect[sl.effect] = sl

    traced_effects: dict[str, dict[str, Any]] = dict(stage.get("traced_effects", {}))
    stage["traced_effects"] = traced_effects
    stage["total_effects"] = len(target_effects)
    save_cp()

    ref_placement = fl.incumbent_placement(build_audit.manifest)
    active_policy = model.active_policy
    upper_cost = model.upper_refill_cost_us()
    traces_dir = state_dir / "traces"
    traces_dir.mkdir(parents=True, exist_ok=True)
    manifest_for_workers = state_dir / "manifest.json"
    if not manifest_for_workers.is_file():
        fl.write_json(manifest_for_workers, build_audit.manifest)

    trace_code = lc.code_digest(TRACE_CODE)
    tracer_id = "hook" if hooks.trace_effect_fn is not None else _unicorn_identity()
    floor_key = lc.digest(
        {
            "schema": 3,
            "policy": active_policy,
            "upper_cost": upper_cost,
            "manifest": base_rec.manifest_sha256,
            "code": lc.code_digest(FLOOR_CODE),
            "native_backend": layout_native.build_digest(),
        }
    )

    def store_trace(eff: str, tkey: str, *, replace: bool = False) -> None:
        meta = traced_effects[eff]
        meta.update({"trace_key": tkey, "floor_key": floor_key})
        save_cp()
        cache.put(
            "traces",
            tkey,
            {k: v for k, v in meta.items() if k != "trace_path"},
            files={"trace.json.gz": Path(meta["trace_path"])},
            replace=replace,
        )

    # Restore cached traces; collect effects that still need Unicorn tracing.
    pending_traces: list[tuple[int, int, str, tuple[int, ...], str]] = []
    for pos, eff in enumerate(target_effects, start=1):
        slot_idx = roster_idx.get(eff, pos - 1)
        frames = tuple(peak_frames_by_effect.get(eff, config.trace_frames))
        tkey = cache.key(
            "traces",
            {
                "hex": base_rec.hex_sha256,
                "manifest": base_rec.manifest_sha256,
                "effect": eff,
                "slot": slot_idx,
                "frames": list(frames),
                "tracer": tracer_id,
                "code": trace_code,
            },
        )
        existing = traced_effects.get(eff)
        existing_path = (
            Path(existing["trace_path"])
            if isinstance(existing, Mapping) and existing.get("trace_path")
            else None
        )
        if (
            isinstance(existing, Mapping)
            and existing.get("completed")
            and existing.get("trace_key") == tkey
            and existing_path is not None
            and existing_path.is_file()
        ):
            continue
        cached_meta = cache.get("traces", tkey)
        if cached_meta is None:
            pending_traces.append((pos, slot_idx, eff, frames, tkey))
            continue
        trace_file = traces_dir / f"{eff}.json.gz"
        shutil.copyfile(cache.entry_dir("traces", tkey) / "trace.json.gz", trace_file)
        if cached_meta.get("floor_key") != floor_key:
            cached_meta["floor"] = lm.trace_floor(
                lr.TraceRecord.from_dict(at.read_trace_json(trace_file)),
                ref_placement,
                active_policy,
                upper_cost,
            )
            cached_meta["floor_key"] = floor_key
        traced_effects[eff] = {**cached_meta, "trace_path": str(trace_file)}
        save_cp()
        print(f"[{pos}/{len(target_effects)}] {eff} frames={list(frames)} cached", file=out)

    def finish_trace(pos: int, eff: str, tkey: str, meta: dict[str, Any]) -> None:
        traced_effects[eff] = meta
        store_trace(eff, tkey)
        floor = meta["floor"]
        print(
            f"[{pos}/{len(target_effects)}] {eff} frames={meta['traced_frames']} "
            f"wall={meta['wall_seconds']:.2f}s 2way={floor['two_way_refills']} "
            f"opt={floor['optimal_refills']} recov={floor['recoverable_us']:.1f}us",
            file=out,
        )

    # Run Unicorn tracing (parallel across CPU cores when workers > 1 and no custom hook).
    if (
        pending_traces
        and hooks.trace_effect_fn is None
        and config.workers > 1
        and len(pending_traces) > 1
    ):
        elf_str = str(build_audit.image_dir / "firmware.elf")
        man_str = str(manifest_for_workers)
        with ProcessPoolExecutor(max_workers=config.workers) as pool:
            fut_map = {
                pool.submit(
                    _trace_effect_worker,
                    elf_str,
                    man_str,
                    eff,
                    slot_idx,
                    frames,
                    str(traces_dir / f"{eff}.json.gz"),
                    active_policy,
                    upper_cost,
                ): (pos, eff, tkey)
                for pos, slot_idx, eff, frames, tkey in pending_traces
            }
            for fut in as_completed(fut_map):
                pos, eff, tkey = fut_map[fut]
                finish_trace(pos, eff, tkey, fut.result())
    else:
        unicorn_tracer: at.UnicornPhantasmTracer | None = None
        for pos, slot_idx, eff, frames, tkey in pending_traces:
            if hooks.trace_effect_fn is not None:
                raw_cap = hooks.trace_effect_fn(eff, slot_idx, build_audit, frames)
            else:
                if unicorn_tracer is None:
                    unicorn_tracer = at.UnicornPhantasmTracer(
                        build_audit.image_dir / "firmware.elf",
                        build_audit.manifest,
                    )
                raw_cap = unicorn_tracer.trace_effect(eff, frames=frames)

            if isinstance(raw_cap, at.UnicornTraceCapture):
                trace, records, wall_seconds = raw_cap.trace, raw_cap.frame_records, raw_cap.wall_seconds
            else:
                trace, records, wall_seconds = raw_cap, (), 0.0
            meta = _write_trace_result(
                trace, records, wall_seconds, slot_idx, frames, traces_dir / f"{eff}.json.gz",
                ref_placement, active_policy, upper_cost,
            )
            finish_trace(pos, eff, tkey, meta)

    for eff in target_effects:
        wl_id = str(traced_effects[eff].get("workload_id") or f"{eff}:s0")
        supplied = supplied_obs.get(wl_id) or supplied_obs.get(eff)
        if supplied:
            device_obs_map = _merge_device_observations(device_obs_map, {wl_id: supplied, eff: supplied})

    # Validate framebuffer hashes against the Teensy 4.0.
    probe_hashes = not config.dry_run and config.device_observations_path is None
    refresh_hashes = probe_hashes and "render_hashes" in cache.bypass
    if probe_hashes:
        need_rhash: list[tuple[int, str, tuple[int, ...]]] = []
        for pos, eff in enumerate(target_effects, start=1):
            meta = traced_effects.get(eff, {})
            if meta.get("validated") and not refresh_hashes:
                continue
            wl_id = str(meta.get("workload_id") or f"{eff}:s0")
            existing_obs = device_obs_map.get(wl_id) or device_obs_map.get(eff)
            has_rhash = bool(
                isinstance(existing_obs, Mapping)
                and all(
                    existing_obs.get("frames", {}).get(str(f), {}).get("render_hash")
                    for f in meta["traced_frames"]
                )
            )
            if not has_rhash:
                slot_idx = int(meta.get("slot_index", roster_idx.get(eff, pos - 1)))
                frames = tuple(int(f) for f in meta.get("traced_frames", config.trace_frames))
                need_rhash.append((slot_idx, eff, frames))

        if need_rhash and (
            hooks.render_hash_fn is not None
            or (
                hooks.trace_effect_fn is None
                and (build_audit.image_dir / "firmware.hex").is_file()
            )
        ):
            rhash_obs = _probe_render_hashes(config, hooks, build_audit, state_dir, need_rhash, out)
            device_obs_map = _merge_device_observations(device_obs_map, rhash_obs)
            fl.write_json(cached_obs_path, device_obs_map)
            cache.put(
                "render_hashes",
                rhash_key,
                {"observations": _merge_device_observations(cached_rhash_obs, rhash_obs)},
                replace=True,
            )

    # Finalize validation, floors.json, traces_index.json, and SearchWorkload list.
    collected_workloads: list[ls.SearchWorkload] = []
    index_entries: list[dict[str, Any]] = []
    floors_out: dict[str, dict[str, Any]] = {}
    skipped_below_floor: list[str] = []

    for pos, eff in enumerate(target_effects, start=1):
        meta = traced_effects[eff]
        slot_idx = int(meta["slot_index"])
        trace_file = Path(meta["trace_path"])
        fl_dict = dict(meta.get("floor", {}))
        sl_cap = slot_by_effect.get(eff)

        # Fast path: trace was already certified against hardware render_hashes and cached.
        if (
            meta.get("validated")
            and not refresh_hashes
            and meta.get("workload_id")
            and meta.get("traced_frames")
            and (sl_cap is not None or meta.get("anchor_peak_us") is not None)
        ):
            wl_id = str(meta["workload_id"])
            traced_set = {int(f) for f in meta["traced_frames"]}
            trace_obj: lr.TraceRecord | None = None
        else:
            trace_obj = lr.TraceRecord.from_dict(at.read_trace_json(trace_file))
            wl_id = trace_obj.workload_id
            traced_set = {w.frame for w in trace_obj.windows}
            if refresh_hashes or not _is_valid_ordered_trace(trace_obj):
                obs = device_obs_map.get(wl_id) or device_obs_map.get(eff)
                if refresh_hashes and obs is None:
                    raise RuntimeError(f"missing fresh render hashes for {wl_id}")
                if obs is not None:
                    rec_rhashes_int = {
                        int(k): str(v)
                        for k, v in dict(meta.get("render_hashes", {})).items()
                    }
                    validated_res = at.validate_ordered_trace_against_device(
                        trace_obj,
                        obs,
                        recorded_render_hashes=rec_rhashes_int or None,
                    )
                    if 0 < len(validated_res.trace.windows) < len(trace_obj.windows):
                        fl_dict = lm.trace_floor(
                            validated_res.trace, ref_placement, active_policy, upper_cost,
                        )
                    trace_obj = validated_res.trace
                    traced_set = {w.frame for w in trace_obj.windows}
                    at.write_trace_json(trace_file, trace_obj.to_dict())
                    now_valid = _is_valid_ordered_trace(trace_obj)
                    win_anchors_tmp = [
                        w.anchor_us for w in trace_obj.windows if w.anchor_us is not None
                    ]
                    traced_effects[eff] = {
                        **dict(meta),
                        "validated": now_valid,
                        "frame_anchors_us": {str(w.frame): w.anchor_us for w in trace_obj.windows},
                        "traced_frames": sorted(traced_set),
                        "floor": fl_dict,
                        "anchor_peak_us": (
                            float(max(win_anchors_tmp))
                            if win_anchors_tmp
                            else meta.get("anchor_peak_us")
                        ),
                    }
                    tkey_eff = str(meta.get("trace_key") or "")
                    if now_valid and tkey_eff:
                        store_trace(eff, tkey_eff, replace=True)
                    else:
                        save_cp()

        obs = device_obs_map.get(wl_id) or device_obs_map.get(eff, {})
        timings = (
            {str(f): t for f, t in sl_cap.frames_by_number.items() if f >= 2}
            if sl_cap else {
                str(f): float(data["anchor_us"]) for f, data in obs.get("frames", {}).items()
                if int(f) >= 2 and data.get("anchor_us") is not None
            }
        )
        if meta.get("validated") and not refresh_hashes:
            if sl_cap is not None:
                _refresh_trace_anchors(meta, {str(f): sl_cap.frames_by_number.get(f) for f in traced_set})
            elif timings:
                _refresh_trace_anchors(meta, timings)

        floors_out[wl_id] = fl_dict
        if float(fl_dict.get("recoverable_us", 0.0)) < config.min_gain_us:
            skipped_below_floor.append(wl_id)

        anchor_peak_us: float | None = None
        untraced_peak_us: float | None = None
        ctrl_peaks: dict[str, float] = {}
        pred_name = "boot" if slot_idx == 0 else roster[slot_idx - 1]
        if sl_cap is not None and sl_cap.frames_by_number:
            pred_name = sl_cap.observed_predecessor
            anchor_peak_us = float(max(sl_cap.frames_by_number.values()))
            untraced_vals = [
                v for fn, v in sl_cap.frames_by_number.items() if fn not in traced_set
            ]
            if untraced_vals:
                untraced_peak_us = float(max(untraced_vals))
            ctrl_peaks = {
                "reference": anchor_peak_us,
                "last_qualified": anchor_peak_us,
            }
        elif traced_effects[eff].get("anchor_peak_us") is not None:
            anchor_peak_us = float(traced_effects[eff]["anchor_peak_us"])
        elif trace_obj is not None and trace_obj.windows:
            win_anchors = [w.anchor_us for w in trace_obj.windows if w.anchor_us is not None]
            if win_anchors:
                anchor_peak_us = float(max(win_anchors))

        if not sl_cap and timings:
            pred_name = obs.get("predecessor", pred_name)
            anchor_peak_us = max(timings.values())
            untraced_peak_us = max((v for k, v in timings.items() if int(k) not in traced_set), default=None)
        stage.setdefault("slots", {})[wl_id] = _coverage_slot(sl_cap) if sl_cap else {
            "slot": slot_idx, "predecessor": pred_name, "timings": timings,
            "observed": bool(obs.get("predecessor")), "setup_us": obs.get("setup_us"),
            "incomplete": not obs.get("complete", False),
        }
        collected_workloads.append(
            ls.SearchWorkload(
                workload_id=wl_id,
                effect=eff,
                trace=None,
                trace_path=trace_file,
                anchor_peak_us=anchor_peak_us,
                untraced_anchor_peak_us=untraced_peak_us,
                control_peaks_us=ctrl_peaks,
                predecessor=pred_name,
            )
        )
        if trace_obj is not None:
            del trace_obj
        index_entries.append(
            {
                "workload_id": wl_id,
                "effect": eff,
                "trace_path": str(trace_file),
                "predecessor": pred_name,
                "live_frames": timings,
                "certified_frames": sorted(traced_set) if traced_effects[eff].get("validated") else [],
                "anchor_peak_us": anchor_peak_us,
                "untraced_anchor_peak_us": untraced_peak_us,
                "control_peaks_us": ctrl_peaks,
            }
        )

    fl.write_json(state_dir / "traces_index.json", {"workloads": index_entries})
    fl.write_json(
        state_dir / "floors.json",
        {
            "floors": floors_out,
            "skipped_below_floor_workloads": skipped_below_floor,
        },
    )
    return collected_workloads, skipped_below_floor


def _search_stage(
    config: PipelineConfig,
    build_audit: BuildAuditResult,
    model: lr.ModelRecord,
    state_dir: Path,
    *,
    hooks: PipelineHooks,
    cache: lc.StageCache,
    checkpoint: dict[str, Any],
    stage_inputs_unchanged: Callable[[str, str], bool],
    save_cp: Callable[[], None],
    workloads: Sequence[ls.SearchWorkload],
    image_digest: str,
    model_digest: str,
    margin: float | None,
    out: Any,
) -> dict[str, Any]:
    """Restore or run the search and checkpoint its shortlist."""
    st3 = checkpoint["stages"]["traces_and_floors"]
    base_rec = build_audit.image_record
    incumbent = dict(base_rec.recipe) if base_rec.recipe else None
    candidate_log = guard_output_path(config.candidate_log_path or state_dir / "candidates.jsonl")
    search_material: dict[str, Any] = {
        "coverage_revision": st3.get("coverage_revision", ""),
        "coverage_elites": st3.get("coverage_elites", []),
        "image": image_digest,
        "workloads": _workloads_material(workloads),
        "model": model_digest,
        "seeds": list(config.seeds),
        "max_candidates": config.max_candidates,
        "time_limit_s": config.time_limit_s,
        "min_gain_us": config.min_gain_us,
        "shortlist_size": config.shortlist_size,
        "objective": config.objective,
        "allow_gated": config.allow_gated,
        "solver": config.solver,
        "search_variant": config.search_variant,
        "elite_recipes": config.elite_recipes,
        "indexed_replay": config.indexed_replay,
        "minimum_margin_us": margin,
        **ls.solver_identity(config.solver),
        "max_added_padding_bytes": config.max_added_padding_bytes,
        "cpsat_time_limit_s": config.cpsat_time_limit_s,
        "max_episodes_per_window": config.max_episodes_per_window,
        "workers": config.workers,
        "incumbent": incumbent,
    }
    stage_inputs_unchanged("search", lc.digest({**search_material, "candidate_log": str(candidate_log.resolve())}))
    st4 = checkpoint["stages"]["search"]
    shortlist_meta_path = state_dir / "shortlist.json"
    if st4.get("status") == "done" and shortlist_meta_path.is_file() and candidate_log.is_file():
        sl_meta = load_json(shortlist_meta_path)
    else:
        st4["status"] = "in_progress"
        save_cp()
        ref_loader = hooks.load_reference_state_fn or _default_load_reference_state
        ref_state = ref_loader(build_audit, config)
        search_key = cache.key(
            "search", {**search_material, "reference_state": _reference_state_material(ref_state)}
        )
        search_payload = cache.get("search", search_key) if "trg" not in cache.bypass else None
        cached_log = cache.entry_dir("search", search_key) / "candidates.jsonl"
        if search_payload is not None and cached_log.is_file():
            telemetry.restore_journal(cached_log, candidate_log)
            search_payload["trial_record"]["candidate_log"] = str(candidate_log)
        else:
            replace_entry = "trg" in cache.bypass or search_payload is not None
            floors_path = state_dir / "floors.json"
            pre_floors = (
                load_json(floors_path).get("floors")
                if floors_path.is_file()
                else None
            )
            search_res = ls.run_seeded_local_search(
                ref_state,
                workloads,
                model=model,
                min_gain_us=config.min_gain_us,
                seeds=config.seeds,
                budgets=ls.SearchBudgets(
                    max_candidates=config.max_candidates,
                    time_limit_s=config.time_limit_s,
                ),
                shortlist_size=config.shortlist_size,
                objective=config.objective,
                manifest=build_audit.manifest,
                incumbent_recipe=incumbent,
                checkpoint_path=state_dir / "search_checkpoint.json",
                trace_cache_dir=cache.root / "compact_traces",
                progress_stream=out,
                precomputed_floors=pre_floors,
                workers=config.workers,
                allow_gated=config.allow_gated,
                solver=config.solver,
                search_variant=config.search_variant,
                candidate_log_path=candidate_log,
                coverage_revision=st3.get("coverage_revision", ""),
                elite_recipes=(*config.elite_recipes, *st3.get("coverage_elites", ()))
                if config.search_variant.startswith("population") else config.elite_recipes,
                indexed_replay=config.indexed_replay,
                minimum_margin_us=margin,
                max_added_padding_bytes=config.max_added_padding_bytes,
                cpsat_time_limit_s=config.cpsat_time_limit_s,
                max_episodes_per_window=config.max_episodes_per_window,
                cache=cache,
                incumbent_placement=fl.incumbent_placement(build_audit.manifest),
                hex_sha256=base_rec.hex_sha256,
                manifest_sha256=base_rec.manifest_sha256,
                flash_bytes=fl.flash_bytes(build_audit.manifest),
            )
            search_payload = {
                "decision": search_res.decision,
                "extra_placement": ref_state.extra_placement,
                "cold_selectors": sorted(
                    {
                        *(
                            ref_state.selector_by_key[k]
                            if k in ref_state.selector_by_key
                            else str(k)
                            for k in ref_state.zones.get("cold", ())
                        ),
                        *(str(sel) for sel in ref_state.extra_placement),
                    }
                ),
                "trial_record": search_res.trial_record.to_dict(),
                "candidates": [
                    {
                        "candidate_id": cand.candidate_id,
                        "recipe": cand.resolved.recipe,
                        "peaks": {
                            wid: max(ev.frame_predictions_us)
                            for wid, ev in cand.layout.workload_evaluations.items()
                            if ev.frame_predictions_us
                        },
                        "predicted_placement": {
                            sel: [int(span[0]), int(span[1])]
                            for sel, span in cand.resolved.placement.items()
                        },
                    }
                    for cand in search_res.shortlist
                ],
            }
            cache.put(
                "search", search_key, search_payload, files={"candidates.jsonl": candidate_log},
                replace=replace_entry,
            )
        sl_meta = _write_search_outputs(state_dir, search_payload)
        st4.update(
            {
                "status": "done",
                "decision": sl_meta["decision"],
                "shortlist_ids": [e["candidate_id"] for e in sl_meta["candidates"]],
                "trial_record_path": str(state_dir / "trial_record.json"),
                "search_key": search_key,
            }
        )
        save_cp()
    return sl_meta


def _relink_finalists(
    config: PipelineConfig,
    build_audit: BuildAuditResult,
    model: lr.ModelRecord,
    state_dir: Path,
    *,
    hooks: PipelineHooks,
    cache: lc.StageCache,
    stage: dict[str, Any],
    save_cp: Callable[[], None],
    sl_meta: Mapping[str, Any],
    workloads: Sequence[ls.SearchWorkload],
    margin: float | None,
    out: Any,
) -> list[lq.ShortlistFinalist]:
    """Checkpoint each relink and return the finalists eligible for device selection."""
    base_rec = build_audit.image_record
    shortlist_entries = sl_meta.get("candidates", ())
    extra_placement = {
        sel: (int(addr), int(size))
        for sel, (addr, size) in sl_meta["extra_placement"].items()
    }
    cold_selectors_for_verify = tuple(str(s) for s in sl_meta.get("cold_selectors", ()))

    if stage.get("status") != "done":
        stage["status"] = "in_progress"
        stage["total_finalists"] = len(shortlist_entries)
        relinked_map: dict[str, dict[str, Any]] = dict(stage.get("relinked_finalists", {}))
        stage["relinked_finalists"] = relinked_map
        save_cp()
        relink_code = lc.code_digest(RELINK_CODE)
        relinker_id = "hook" if hooks.relink_fn is not None else "pio"

        for entry in shortlist_entries:
            cand_id = str(entry["candidate_id"])
            recipe = load_json(Path(entry["recipe_path"]))
            rkey = cache.key(
                "relink",
                {
                    "elf": base_rec.elf_sha256,
                    "map": base_rec.map_sha256,
                    "manifest": base_rec.manifest_sha256,
                    "recipe": recipe,
                    "compiler": config.compiler,
                    "relinker": relinker_id,
                    "code": relink_code,
                },
            )
            existing_rec = relinked_map.get(cand_id)
            if (
                isinstance(existing_rec, Mapping)
                and existing_rec.get("completed")
                and existing_rec.get("relink_key") == rkey
            ):
                continue

            predicted_placement = {
                str(sel): (int(span[0]), int(span[1]))
                for sel, span in dict(entry.get("predicted_placement", {})).items()
            }
            cached_relink = cache.get("relink", rkey)
            if cached_relink is not None:
                art = _restore_relink(
                    cache.entry_dir("relink", rkey), cached_relink, cand_id, build_audit, state_dir
                )
            else:
                if hooks.relink_fn is not None:
                    art = hooks.relink_fn(cand_id, recipe, build_audit, state_dir)
                else:
                    art = _default_relink_finalist(
                        cand_id, recipe, build_audit, state_dir, config.compiler, config.repo_root
                    )
                if art.hot_layout_passed and art.memory_gates_passed:
                    image_files = (
                        {"image": art.image_dir}
                        if art.image_dir is not None and (art.image_dir / "firmware.hex").is_file()
                        else {}
                    )
                    cache.put(
                        "relink",
                        rkey,
                        {
                            "finalist_image": art.finalist_image.to_dict(),
                            "finalist_manifest": art.finalist_manifest,
                            "has_image": bool(image_files),
                        },
                        files=image_files,
                    )

            ver = layout_relink.verify_relinked_finalist(
                candidate_id=cand_id,
                reference_image=build_audit.image_record,
                reference_manifest=build_audit.manifest,
                finalist_image=art.finalist_image,
                finalist_manifest=art.finalist_manifest,
                proposed_recipe=recipe,
                predicted_placement=predicted_placement,
                workloads=workloads,
                model=model,
                cold_selectors=() if recipe["schema"] == 2 else cold_selectors_for_verify,
                schema2_extra_placement=extra_placement if recipe["schema"] == 2 else None,
                hot_layout_passed=art.hot_layout_passed,
                memory_gates_passed=art.memory_gates_passed,
                minimum_margin_us=margin,
                trace_cache_dir=cache.root / "compact_traces",
                objective=config.objective,
            )
            reasons = list(ver.reasons)
            if art.failure_note:
                reasons.append(art.failure_note)
            relinked_map[cand_id] = {
                "completed": True,
                "relink_key": rkey,
                "passed": ver.passed,
                "recomputed_floors": {wid: asdict(floor) for wid, floor in ver.recomputed_floors.items()},
                "reasons": reasons,
                "finalist_hex_sha256": art.finalist_image.hex_sha256,
                "shortlist_finalist": (
                    _serialize_finalist(ver.shortlist_finalist)
                    if ver.shortlist_finalist is not None
                    else None
                ),
            }
            stage["relinked_finalists"] = relinked_map
            save_cp()

        stage["status"] = "done"
        save_cp()

    verified_finalists: list[lq.ShortlistFinalist] = []
    for entry in shortlist_entries:
        rec = stage.get("relinked_finalists", {}).get(entry["candidate_id"], {})
        if rec.get("passed") and rec.get("shortlist_finalist") is not None:
            verified_finalists.append(_deserialize_finalist(rec["shortlist_finalist"]))

    qualification = layout_relink.relink_qualification(
        {entry["candidate_id"]: stage.get("relinked_finalists", {}).get(entry["candidate_id"], {})
         for entry in shortlist_entries},
        build_audit.manifest,
        workloads,
        expected_finalists=len(shortlist_entries),
    )
    stage["qualification"] = qualification
    save_cp()
    if set(base_rec.playlist) <= {wl.effect for wl in workloads} and qualification["status"] != "pass":
        print(f"Relink qualification incomplete: {qualification['reasons']}", file=out)
        qualified_ids = set(qualification["verified_finalist_ids"]) if not qualification["roster_reasons"] else set()
        verified_finalists = [f for f in verified_finalists if f.candidate_id in qualified_ids]
    return verified_finalists


def _planned_captures(
    policy: lq.EvaluationPolicy,
    finalists: Sequence[lq.ShortlistFinalist],
    *,
    roster: Sequence[str],
    ports: Sequence[str],
) -> list[dict[str, Any]]:
    """List the captures device selection requests when every finalist passes each workload."""
    targets = tuple(policy.target_min_gains_us)
    rows: list[dict[str, Any]] = []
    for finalist in finalists:
        ordered = finalist.ordered_workloads(targets)
        for item in lq.plan_measurements(
            policy, roster=roster, boards=ports, high_risk_workloads=ordered,
        ):
            if item.workload_id not in ordered:
                continue
            row = {
                "candidate_id": finalist.candidate_id,
                "workload_id": item.workload_id,
                "effect": item.effect,
                "slot_index": item.slot_index,
                "entry_slot_index": item.entry_slot_index,
                "reason": item.reason,
                "repeat_index": item.repeat_index,
                "control_name": item.control_name,
            }
            if policy.repeat_count > 1:
                row["image_order"] = list(item.image_order)
            rows.append(row)
    return rows


def _select_on_device(
    config: PipelineConfig,
    build_audit: BuildAuditResult,
    model: lr.ModelRecord,
    state_dir: Path,
    *,
    hooks: PipelineHooks,
    cache: lc.StageCache,
    stage: dict[str, Any],
    save_cp: Callable[[], None],
    policy: lq.EvaluationPolicy,
    finalists_to_measure: Sequence[lq.ShortlistFinalist],
    control_runs: Mapping[str, Sequence[lq.HardwareRun]],
    ledger_path: Path,
    capture_code: str,
    measurer_id: str,
    calibration_digests: frozenset[str],
    eligible_boards: frozenset[str],
    margin: float | None,
    out: Any,
) -> None:
    """Checkpoint device captures and select a finalist against the controls."""
    roster = tuple(build_audit.image_record.playlist)
    report = model.calibration_report or {}
    stage["status"] = "in_progress"
    saved_captures: dict[str, dict[str, Any]] = dict(stage.get("captures", {}))
    stage["captures"] = saved_captures
    save_cp()

    ledger = _load_capture_ledger(ledger_path)
    port_by_effect: dict[str, str] = {}
    used_real_boards = False
    for runs in control_runs.values():
        for run in runs:
            ledger.register_run(run)
    _save_capture_ledger(ledger_path, ledger)
    for run in control_runs.get("reference", ()):
        if run.port:
            for slot in run.slots:
                port_by_effect[slot.effect] = run.port

    measure_seq = 0
    control_ids = _control_identity(control_runs)

    def checkpointed_provider(
        finalist: lq.ShortlistFinalist,
        workload: lq.ProtectedWorkload,
    ) -> tuple[list[lq.HardwareRun], dict[str, list[lq.HardwareRun]]]:
        nonlocal measure_seq, used_real_boards
        cap_key = f"{finalist.candidate_id}::{workload.workload_id}"
        if cap_key in saved_captures:
            return _deserialize_capture(saved_captures[cap_key])

        capture_key = cache.key(
            "captures",
            {
                "hex": finalist.hex_sha256,
                "workload": workload,
                "measurer": measurer_id,
                "code": capture_code,
            },
        )
        reused = cache.get("captures", capture_key, max_age_s=cache.max_capture_age_s)
        expected_serial = _control_serial(workload.effect, control_runs)
        if (
            reused is not None
            and reused.get("controls") == control_ids
            and (
                expected_serial is None
                or all(
                    r.get("board_serial") in (None, expected_serial)
                    for r in reused.get("candidate_runs", ())
                )
            )
        ):
            saved_captures[cap_key] = {
                "candidate_runs": list(reused["candidate_runs"]),
                "extra_controls": dict(reused.get("extra_controls", {})),
                "reused_capture": capture_key,
            }
            stage["captures"] = saved_captures
            save_cp()
            reused_cand, reused_ctrl = _deserialize_capture(reused)
            for run in [*reused_cand, *(r for v in reused_ctrl.values() for r in v)]:
                ledger.register_run(run)
            _save_capture_ledger(ledger_path, ledger)
            print(f"device_select: reused cached capture for {cap_key}", file=out)
            return reused_cand, reused_ctrl

        if hooks.measure_workload_fn is not None:
            provided = hooks.measure_workload_fn(finalist, workload, build_audit, state_dir)
        else:
            used_real_boards = True
            port = port_by_effect.get(
                workload.effect,
                config.ports[measure_seq % len(config.ports)],
            )
            measure_seq += 1
            provided = _default_measure_workload(
                finalist,
                workload,
                build_audit,
                state_dir,
                port=port,
                repo_root=config.repo_root,
                roster=roster,
                run_order=measure_seq + 10,
            )
        if isinstance(provided, tuple) and len(provided) == 2 and isinstance(provided[1], Mapping):
            cand_runs = list(provided[0])
            extra_ctrl = {str(k): list(v) for k, v in provided[1].items()}
        else:
            cand_runs = list(provided)
            extra_ctrl = {}

        for run in cand_runs:
            ledger.register_run(run)
        for runs in extra_ctrl.values():
            for run in runs:
                ledger.register_run(run)
        _save_capture_ledger(ledger_path, ledger)

        saved_captures[cap_key] = {
            "candidate_runs": [_serialize_hardware_run(r) for r in cand_runs],
            "extra_controls": {
                k: [_serialize_hardware_run(r) for r in v]
                for k, v in extra_ctrl.items()
            },
        }
        stage["captures"] = saved_captures
        save_cp()
        entry_dir = cache.entry_dir("captures", capture_key)
        entry_files: dict[str, Path] = {}
        cache.put(
            "captures",
            capture_key,
            {
                "candidate_runs": _cacheable_runs(cand_runs, entry_dir, entry_files),
                "extra_controls": {
                    k: _cacheable_runs(v, entry_dir, entry_files) for k, v in extra_ctrl.items()
                },
                "controls": control_ids,
            },
            files=entry_files,
            replace=True,
        )
        return cand_runs, extra_ctrl

    try:
        selection = lq.evaluate_device_shortlist(
            policy,
            finalists_to_measure,
            control_runs=control_runs,
            capture_ledger=ledger,
            measurement_provider=checkpointed_provider,
            calibration_digests=calibration_digests,
            eligible_boards=eligible_boards,
            minimum_margin_us=margin,
            repeatability_us=float(report.get("repeatability_p95_us", 0.0)) if model.calibrated else 0.0,
            device_budget_minutes=config.device_budget_minutes,
            objective=config.objective,
        )
    finally:
        if used_real_boards:
            _restore_baseline_boards(build_audit, config.ports, config.repo_root)
    _save_capture_ledger(ledger_path, ledger)

    selection_payload = {
        "policy_id": selection.policy_id,
        "policy_sha256": selection.policy_sha256,
        "winner_id": selection.winner_id,
        "policy_issues": list(selection.policy_issues),
        "quarantined_workloads": list(selection.quarantined_workloads),
        "winner_hex_sha256": selection.winner_hex_sha256,
        "winner_min_headroom_us": selection.winner_min_headroom_us,
        "retain_incumbent": selection.retain_incumbent,
        "board_minutes_spent": selection.board_minutes_spent,
        "budget_exhausted": selection.budget_exhausted,
        "trials": [
            {
                "candidate_id": t.candidate_id,
                "hex_sha256": t.hex_sha256,
                "status": t.status,
                "measured_workloads": list(t.measured_workloads),
                "skipped_workloads": list(t.skipped_workloads),
                "dropped_at_workload": t.dropped_at_workload,
                "drop_reason": t.drop_reason,
                "min_headroom_us": t.min_headroom_us,
            }
            for t in selection.trials
        ],
    }
    if not policy.target_min_gains_us:
        selection_payload["reason"] = "no gain target remains after applying workload floors"
    fl.write_json(state_dir / "selection_report.json", selection_payload)
    stage.update(
        {
            "status": "done",
            "winner_id": selection.winner_id,
            "winner_hex_sha256": selection.winner_hex_sha256,
            "retain_incumbent": selection.retain_incumbent,
            "budget_exhausted": selection.budget_exhausted,
            "policy_issues": list(selection.policy_issues),
            "trial_statuses": [trial.status for trial in selection.trials],
            "selection_report_path": str(state_dir / "selection_report.json"),
        }
    )
    save_cp()


def _supplied_trace_floors(
    config: PipelineConfig,
    build_audit: BuildAuditResult,
    model: lr.ModelRecord,
    state_dir: Path,
    workloads: Sequence[ls.SearchWorkload],
    compact_dir: Path,
) -> list[str]:
    """Write `floors.json` for supplied or reloaded traces; return the workloads below the minimum gain."""
    ref_placement = fl.incumbent_placement(build_audit.manifest)
    active_policy = model.active_policy
    upper_cost = model.upper_refill_cost_us()
    floors_out = {}
    skipped_below_floor = []

    for wl in workloads:
        trace_for_floor = (
            wl.trace
            if wl.trace is not None
            else lr.TraceRecord.from_dict(at.read_trace_json(wl.trace_path))  # type: ignore[arg-type]
        )
        lr.transfer_trace(
            trace_for_floor,
            build_audit.manifest,
            build_audit.manifest,
            recipe_status=build_audit.image_record.recipe_status,
            target_image_sha256=build_audit.image_record.elf_sha256,
        )
        floors_out[wl.workload_id] = lm.trace_floor(
            trace_for_floor,
            ref_placement,
            active_policy,
            upper_cost,
            warmup_lines=ls._physical_warmup(wl, ref_placement, compact_dir),
        )
        del trace_for_floor
        if floors_out[wl.workload_id]["recoverable_us"] < config.min_gain_us:
            skipped_below_floor.append(wl.workload_id)

    fl.write_json(
        state_dir / "floors.json",
        {
            "floors": floors_out,
            "skipped_below_floor_workloads": skipped_below_floor,
        },
    )
    return skipped_below_floor


def _run_pipeline_pass(
    config: PipelineConfig,
    *,
    baseline_memo: dict[Path, list[lq.HardwareRun]],
    hooks: PipelineHooks | None = None,
    stream: Any | None = None,
) -> PipelineOutcome:
    """Execute or resume the 7-stage checkpointed Phantasm layout optimization workflow."""
    out = stream if stream is not None else sys.stdout
    active_hooks = hooks or PipelineHooks()
    git_fn = active_hooks.git_state_fn or _default_git_state
    current_tree, current_commit = git_fn(config.repo_root)
    state_dir = _resolve_state_dir(config, current_tree)
    checkpoint_path = state_dir / "checkpoint.json"
    ledger_path = state_dir.parent / "capture_ledger.json"

    if config.status_only:
        if checkpoint_path.is_file():
            cp = load_json(checkpoint_path)
        else:
            cp = _empty_checkpoint(current_tree, current_commit)
        print(format_status_table(cp, state_dir), file=out)
        return PipelineOutcome(
            exit_code=EXIT_OK,
            status=str(cp.get("status", "pending")),
            state_dir=state_dir,
            checkpoint_path=checkpoint_path,
            ledger_path=ledger_path,
        )

    policy = None
    if config.policy_path is not None:
        policy = fl.parse_policy(load_json(config.policy_path))
        if policy.repeat_count > 1 and not config.dry_run and active_hooks.measure_workload_fn is None:
            raise ValueError(
                "live capture requires repeat_count=1. "
                "Use flash_layout.py schedule and select for repeated AB/BA measurements."
            )

    state_dir.mkdir(parents=True, exist_ok=True)
    cache = _resolve_cache(config, state_dir)
    checkpoint: dict[str, Any] | None = None
    fresh_run = config.reset
    if checkpoint_path.is_file() and not config.reset:
        checkpoint = load_json(checkpoint_path)
        if (
            checkpoint.get("source_tree") != current_tree
            or checkpoint.get("source_commit") != current_commit
        ):
            old_tree = str(checkpoint.get("source_tree", "unknown"))
            checkpoint["status"] = "superseded"
            checkpoint["superseded_by"] = {
                "source_tree": current_tree,
                "source_commit": current_commit,
            }
            archived = state_dir / f"checkpoint.superseded-{old_tree[:12]}.json"
            fl.write_json(archived, checkpoint)
            print(
                f"checkpoint for tree {old_tree[:12]} archived to {archived.name}; "
                f"starting tree {current_tree[:12]} from cached stage results",
                file=out,
            )
            checkpoint = None
            fresh_run = True
    if checkpoint is None:
        # Remove stage reports and traces from the previous checkpoint.
        if fresh_run:
            for stale_file in (
                state_dir / "traces_index.json",
                state_dir / "coverage.json",
                state_dir / "floors.json",
                state_dir / "device_observations.json",
                state_dir / "recommendation.json",
                state_dir / "winner_recipe.json",
                state_dir / "selection_report.json",
                state_dir / "schedule.json",
                state_dir / "shortlist.json",
                state_dir / "trial_record.json",
            ):
                if stale_file.is_file():
                    stale_file.unlink()
            traces_old = state_dir / "traces"
            if traces_old.is_dir():
                shutil.rmtree(traces_old, ignore_errors=True)
        checkpoint = _empty_checkpoint(current_tree, current_commit)
        fl.write_json(checkpoint_path, checkpoint)

    if config.from_stage is not None:
        if config.from_stage not in PIPELINE_STAGES:
            raise ValueError(f"unknown stage: {config.from_stage!r}")
        start_idx = PIPELINE_STAGES.index(config.from_stage)
        for st_name in PIPELINE_STAGES[start_idx:]:
            checkpoint["stages"][st_name] = {"status": "pending"}
        checkpoint["status"] = "in_progress"
        fl.write_json(checkpoint_path, checkpoint)

    def save_cp() -> None:
        fl.write_json(checkpoint_path, checkpoint)

    def stage_inputs_unchanged(name: str, key: str) -> bool:
        """Record `key` for stage `name`; a changed key resets it and every later stage."""
        if checkpoint["stages"][name].get("key") == key:
            return True
        for later in PIPELINE_STAGES[PIPELINE_STAGES.index(name) :]:
            checkpoint["stages"][later] = {"status": "pending"}
        checkpoint["stages"][name]["key"] = key
        checkpoint["status"] = "in_progress"
        save_cp()
        return False

    # Stage 1: model_params
    st1 = checkpoint["stages"]["model_params"]
    model_sha256 = lc.file_digest(config.model_path)
    if (
        st1.get("status") == "done"
        and st1.get("model_sha256") == model_sha256
        and (state_dir / "model.json").is_file()
    ):
        model = lr.ModelRecord.from_dict(load_json(state_dir / "model.json"))
    else:
        st1["status"] = "in_progress"
        save_cp()
        model = lr.ModelRecord.from_dict(load_json(config.model_path))
        fl.write_json(state_dir / "model.json", model.to_dict())
        st1.update(
            {
                "status": "done",
                "model_path": str(config.model_path.resolve()),
                "model_sha256": model_sha256,
                "replacement_policy": model.replacement_policy,
                "policy_measured": model.policy_measured,
                "refill_cost_measured": model.refill_cost_measured,
                "seq_us": model.sequential_refill_cost_us[0],
                "nonseq_us": model.nonsequential_refill_cost_us[0],
            }
        )
        save_cp()
    model_digest = lr.record_digest(model)
    margin = ls.effective_margin(model, config.minimum_margin_us)
    if model.calibrated:
        if model.calibration_report["f_cpu_hz"] != 600_000_000:
            raise ValueError("calibration clock does not match the 600 MHz Phantasm build")
        if model.calibration_report["objective"] != config.objective:
            raise ValueError("calibration objective does not match the pipeline objective")
        config = replace(config, coverage_error_us=max(
            config.coverage_error_us, model.calibration_report["positive_error_p95_us"]
        ))
    calibration_digests = layout_calibration.evidence_digests(model)
    report = model.calibration_report or {}
    eligible_boards = frozenset(report.get("boards", ())) if model.calibrated else frozenset()

    # Stage 2: build_and_audit (fw_cache reuses the image; only its inputs are compared here)
    if config.image_dir is not None and not config.dry_run and not all(
        (config.image_dir / name).is_file() for name in ("meta", "build.log")
    ):
        raise ValueError(f"{config.image_dir}: live runs need a firmware cache entry with meta and build.log")
    st2 = checkpoint["stages"]["build_and_audit"]
    audit_diff_path = state_dir / "audit_diff.json"
    build_inputs = lc.digest(
        {
            "image_dir": config.image_dir.resolve() if config.image_dir is not None else None,
            "image_files": {
                name: lc.file_digest(path) if (path := config.image_dir / name).is_file() else None
                for name in ("firmware.elf", "firmware.hex", "firmware.map", "manifest.json", "meta")
            } if config.image_dir is not None else None,
            "baseline_manifest": (
                lc.file_digest(config.baseline_manifest) if config.baseline_manifest is not None else None
            ),
            "shipping_recipe": (
                lc.file_digest(SHIPPING_BASELINE_RECIPE) if SHIPPING_BASELINE_RECIPE.is_file() else None
            ),
            "compiler": config.compiler,
        }
    )
    if (
        st2.get("status") == "done"
        and st2.get("inputs") == build_inputs
        and (state_dir / "manifest.json").is_file()
        and (state_dir / "image_record.json").is_file()
        and (Path(st2["image_dir"]) / "firmware.hex").is_file()
    ):
        manifest = load_json(state_dir / "manifest.json")
        image_record = lr.ImageRecord.from_dict(load_json(state_dir / "image_record.json"))
        audit_diff = load_json(audit_diff_path) if audit_diff_path.is_file() else None
        build_audit = BuildAuditResult(
            image_dir=Path(str(st2["image_dir"])),
            image_record=image_record,
            manifest=manifest,
            affected=tuple(str(x) for x in st2.get("affected", ())),
            audit_diff=audit_diff,
        )
    else:
        st2["status"] = "in_progress"
        save_cp()
        build_fn = active_hooks.build_and_audit_fn or _default_build_and_audit
        build_audit = build_fn(config, state_dir)
        fl.write_json(state_dir / "manifest.json", build_audit.manifest)
        fl.write_json(state_dir / "image_record.json", build_audit.image_record.to_dict())
        if build_audit.audit_diff is not None:
            fl.write_json(audit_diff_path, build_audit.audit_diff)
        else:
            audit_diff_path.unlink(missing_ok=True)
        st2.update(
            {
                "status": "done",
                "inputs": build_inputs,
                "image_dir": str(build_audit.image_dir),
                "source_commit": build_audit.image_record.source_commit,
                "source_tree": build_audit.image_record.source_tree,
                "hex_sha256": build_audit.image_record.hex_sha256,
                "elf_sha256": build_audit.image_record.elf_sha256,
                "map_sha256": build_audit.image_record.map_sha256,
                "recipe_status": build_audit.image_record.recipe_status,
                "affected": list(build_audit.affected),
                "roster": list(build_audit.image_record.playlist),
            }
        )
        save_cp()

    roster = tuple(build_audit.image_record.playlist)
    image_digest = _image_digest(build_audit)
    base_rec = build_audit.image_record
    capture_code = lc.code_digest(CAPTURE_CODE)
    baseline_root = cache.entry_dir(
        "baseline", cache.key("baseline", {"hex": base_rec.hex_sha256, "code": capture_code})
    )

    def shipping_baseline_runs() -> list[lq.HardwareRun]:
        if baseline_root not in baseline_memo:
            baseline_memo[baseline_root] = _default_baseline_runs(
                build_audit,
                baseline_root,
                config.ports,
                roster,
                profile_path=config.profile_path,
                force_fresh="baseline" in cache.bypass,
                max_age_s=cache.max_capture_age_s,
            )
        return baseline_memo[baseline_root]

    # Stage 3: traces_and_floors (checkpointed per effect, traces cached by image and frames)
    if not config.dry_run and checkpoint["stages"]["traces_and_floors"].get("baseline_deferred"):
        checkpoint["stages"]["traces_and_floors"] = {"status": "pending"}
    supplied_workloads = active_hooks.workloads_override
    if supplied_workloads is None and config.traces_path is not None:
        if not config.traces_path.exists():
            raise FileNotFoundError(f"--traces path not found: {config.traces_path}")
        supplied_workloads = _load_workloads_from_path(config.traces_path)
        _require_trace_image(supplied_workloads, build_audit.image_record.elf_sha256)
    stage_inputs_unchanged(
        "traces_and_floors",
        lc.digest(
            {
                "image": image_digest,
                "model": model_digest,
                "effects": list(config.effects),
                "trace_frames": list(config.trace_frames),
                "adaptive_coverage": config.adaptive_coverage,
                "profile": _path_digest(config.profile_path),
                "device_observations": _path_digest(config.device_observations_path),
                "traces": _path_digest(config.traces_path),
                "workloads_override": (
                    _workloads_material(supplied_workloads) if supplied_workloads is not None else None
                ),
                "min_gain_us": config.min_gain_us,
                "native_backend": layout_native.build_digest(),
            }
        ),
    )
    st3 = checkpoint["stages"]["traces_and_floors"]
    traced_effects = st3.get("traced_effects", {})
    if traced_effects and (
        not (state_dir / "traces_index.json").is_file()
        or any(not Path(meta["trace_path"]).is_file() for meta in traced_effects.values())
    ):
        st3["status"] = "pending"
    run_stage3 = st3.get("status") != "done"
    if run_stage3:
        st3["status"] = "in_progress"
        save_cp()

    use_auto_trace = (
        run_stage3
        and supplied_workloads is None
        and (
            active_hooks.trace_effect_fn is not None
            or (at.unicorn_available() and (build_audit.image_dir / "firmware.elf").is_file())
        )
    )
    if use_auto_trace:
        workloads, skipped_below_floor = _auto_trace_workloads(
            config,
            build_audit,
            model,
            state_dir,
            hooks=active_hooks,
            cache=cache,
            ledger_path=ledger_path,
            stage=st3,
            save_cp=save_cp,
            shipping_baseline_runs=shipping_baseline_runs,
            out=out,
        )
    elif supplied_workloads is not None:
        workloads = list(supplied_workloads)
    else:
        workloads = _load_workloads_from_path(state_dir / "traces")

    if run_stage3:
        compact_traces_dir = cache.root / "compact_traces"
        valid_workloads = [
            wl for wl in workloads if _is_valid_ordered_workload(wl, compact_traces_dir)
        ]
        if not valid_workloads:
            target_missing = list(build_audit.affected) if build_audit.affected else list(roster)
            traced_n = len(st3.get("traced_effects", {}))
            if traced_n > 0:
                reason = (
                    f"captured shipping Unicorn traces and Belady floors for {traced_n} effects; "
                    f"supply --device-observations with control-flow/render checks to validate before search"
                )
            else:
                reason = "no validated shipping ordered traces available for current image"
            st3.update(
                {
                    "status": "blocked",
                    "reason": reason,
                    "traced_count": traced_n,
                    "validated_count": 0,
                    "missing_workloads": target_missing,
                }
            )
            checkpoint["status"] = "blocked"
            save_cp()
            msg = f"traces_and_floors blocked: {reason}"
            print(msg, file=out)
            print(cache.summary(), file=out)
            return PipelineOutcome(
                exit_code=EXIT_BLOCKED,
                status="blocked",
                state_dir=state_dir,
                checkpoint_path=checkpoint_path,
                ledger_path=ledger_path,
                message=msg,
            )

        if not use_auto_trace:
            skipped_below_floor = _supplied_trace_floors(
                config, build_audit, model, state_dir, valid_workloads, compact_traces_dir
            )
        st3.update(
            {
                "status": "done",
                "traced_count": len(valid_workloads),
                "validated_count": len(valid_workloads),
                "missing_workloads": [],
                "skipped_below_floor_workloads": skipped_below_floor,
            }
        )
        checkpoint["status"] = "in_progress"
        save_cp()

    if policy is None:
        policy = _build_default_policy(config, roster, workloads)
    if config.adaptive_coverage:
        coverage, workloads = _start_coverage(
            config, st3, policy, workloads, build_audit, model, state_dir,
            trace_cache_dir=cache.root / "compact_traces",
        )
        if coverage["status"] == "incomplete" and config.coverage_rounds > coverage["round_limit"]:
            coverage["status"] = "new"
        if coverage["status"] == "expand":
            _expand_coverage(config, active_hooks, state_dir, build_audit, workloads, model, coverage, out)
            return PipelineOutcome(EXIT_OK, "expanding", state_dir, checkpoint_path, ledger_path)
    baseline_path = (state_dir if config.state_dir else state_dir.parent) / "baseline_ledger.json"
    control_runs: dict[str, list[lq.HardwareRun]] = {}
    if not config.dry_run:
        if active_hooks.control_runs_fn is not None:
            raw_controls = active_hooks.control_runs_fn(build_audit, policy)
            control_runs = {name: list(runs) for name, runs in raw_controls.items()}
        else:
            baseline_runs = shipping_baseline_runs()
            control_runs = {"reference": baseline_runs, "last_qualified": baseline_runs}
    fixed = None if st3.get("baseline_deferred") else _fixed_ledger(
        baseline_path, policy, control_runs.get("fixed_baseline", control_runs.get("reference", ()))
    )
    if fixed is not None:
        control_runs["fixed_baseline"] = list(fixed.fixed_baseline_runs())
    policy, workloads = _protected_search_inputs(
        config, policy, workloads, fixed, st3["skipped_below_floor_workloads"]
    )

    # Stage 4: search
    sl_meta = _search_stage(
        config,
        build_audit,
        model,
        state_dir,
        hooks=active_hooks,
        cache=cache,
        checkpoint=checkpoint,
        stage_inputs_unchanged=stage_inputs_unchanged,
        save_cp=save_cp,
        workloads=workloads,
        image_digest=image_digest,
        model_digest=model_digest,
        margin=margin,
        out=out,
    )
    shortlist_entries = list(sl_meta.get("candidates", ()))
    if config.adaptive_coverage:
        status = _advance_coverage(
            config, active_hooks, state_dir, build_audit, workloads, model, coverage, shortlist_entries, out,
        )
        st3["coverage_status"] = status
        if status != "converged":
            blocked = status == "incomplete"
            checkpoint["status"] = "blocked" if blocked else "expanding"
            msg = f"Adaptive trace coverage {status}, round {coverage['rounds']}"
            if blocked:
                msg += ". Direct measurement required. See coverage.json"
            print(msg, file=out)
            save_cp()
            return PipelineOutcome(
                EXIT_BLOCKED if blocked else EXIT_OK, checkpoint["status"], state_dir,
                checkpoint_path, ledger_path, message=msg,
            )
        save_cp()

    # Stage 5: relink_finalists (checkpointed per finalist, relinks cached by base image and recipe)
    stage_inputs_unchanged(
        "relink_finalists",
        lc.digest({
            "search": checkpoint["stages"]["search"].get("key"),
            "compiler": config.compiler,
            "verification": lc.code_digest(("layout_relink.py", "layout_qualify.py", *RELINK_CODE)),
        }),
    )
    st5 = checkpoint["stages"]["relink_finalists"]
    verified_finalists = _relink_finalists(
        config,
        build_audit,
        model,
        state_dir,
        hooks=active_hooks,
        cache=cache,
        stage=st5,
        save_cp=save_cp,
        sl_meta=sl_meta,
        workloads=workloads,
        margin=margin,
        out=out,
    )

    # Stage 6: device_select (checkpointed per finalist/workload capture + persistent ledger)
    measurer_id = "hook" if active_hooks.measure_workload_fn is not None else "profile_one_with_predecessor"
    no_gain_target = not policy.target_min_gains_us
    finalists_to_measure = () if no_gain_target else verified_finalists
    if not config.dry_run:
        stage_inputs_unchanged(
            "device_select",
            lc.digest(
                {
                    "finalists": [_serialize_finalist(f) for f in verified_finalists],
                    "model": model_digest,
                    "minimum_margin_us": margin,
                    "policy": policy.policy_digest(),
                    "controls": _control_identity(control_runs),
                    "image": image_digest,
                    "ports": list(config.ports),
                    "budget_minutes": config.device_budget_minutes,
                    "measurer": measurer_id,
                }
            ),
        )
    st6 = checkpoint["stages"]["device_select"]
    if config.dry_run:
        schedule = _planned_captures(policy, finalists_to_measure, roster=roster, ports=config.ports)
        schedule_path = state_dir / "schedule.json"
        fl.write_json(
            schedule_path,
            {"policy_id": policy.policy_id, "count": len(schedule), "schedule": schedule},
        )
        if st6.get("status") not in ("in_progress", "done"):
            st6.update(
                {
                    "status": "dry_run_ready",
                    "schedule_path": str(schedule_path),
                    "scheduled_count": len(schedule),
                }
            )
            save_cp()
    elif st6.get("status") != "done":
        _select_on_device(
            config,
            build_audit,
            model,
            state_dir,
            hooks=active_hooks,
            cache=cache,
            stage=st6,
            save_cp=save_cp,
            policy=policy,
            finalists_to_measure=finalists_to_measure,
            control_runs=control_runs,
            ledger_path=ledger_path,
            capture_code=capture_code,
            measurer_id=measurer_id,
            calibration_digests=calibration_digests,
            eligible_boards=eligible_boards,
            margin=margin,
            out=out,
        )

    # Stage 7: qualify_and_recommend
    st7 = checkpoint["stages"]["qualify_and_recommend"]
    recommendation_path = state_dir / "recommendation.json"

    if config.dry_run:
        if st7.get("status") not in ("in_progress", "done"):
            fl.write_json(
                recommendation_path,
                {
                    "status": "dry_run_ready",
                    "recommend": False,
                    "preserve_baseline": True,
                    "reason": "dry-run staging complete; no boards touched",
                    "verified_finalists": [f.candidate_id for f in verified_finalists],
                    "ports": list(config.ports),
                },
            )
            st7.update({"status": "dry_run_ready", "decision_status": "dry_run_ready"})
            checkpoint["status"] = "dry_run_ready"
            save_cp()
        print(cache.summary(), file=out)
        return PipelineOutcome(
            exit_code=EXIT_OK,
            status="dry_run_ready",
            state_dir=state_dir,
            checkpoint_path=checkpoint_path,
            ledger_path=ledger_path,
            recommendation_path=recommendation_path,
        )

    return _qualify_and_recommend(
        config,
        build_audit,
        state_dir,
        hooks=active_hooks,
        cache=cache,
        checkpoint=checkpoint,
        checkpoint_path=checkpoint_path,
        save_cp=save_cp,
        policy=policy,
        shortlist_entries=shortlist_entries,
        verified_finalists=verified_finalists,
        control_runs=control_runs,
        ledger_path=ledger_path,
        recommendation_path=recommendation_path,
        git_fn=git_fn,
        calibration_digests=calibration_digests,
        eligible_boards=eligible_boards,
        margin=margin,
        out=out,
    )


def _qualify_and_recommend(
    config: PipelineConfig,
    build_audit: BuildAuditResult,
    state_dir: Path,
    *,
    hooks: PipelineHooks,
    cache: lc.StageCache,
    checkpoint: dict[str, Any],
    checkpoint_path: Path,
    save_cp: Callable[[], None],
    policy: lq.EvaluationPolicy,
    shortlist_entries: Sequence[Mapping[str, Any]],
    verified_finalists: Sequence[lq.ShortlistFinalist],
    control_runs: Mapping[str, Sequence[lq.HardwareRun]],
    ledger_path: Path,
    recommendation_path: Path,
    git_fn: Callable[[Path], tuple[str, str]],
    calibration_digests: frozenset[str],
    eligible_boards: frozenset[str],
    margin: float | None,
    out: Any,
) -> PipelineOutcome:
    """Qualify the selected image on fresh captures and publish the decision."""
    st5 = checkpoint["stages"]["relink_finalists"]
    st6 = checkpoint["stages"]["device_select"]
    st7 = checkpoint["stages"]["qualify_and_recommend"]
    roster = tuple(build_audit.image_record.playlist)
    winner_recipe_path: Path | None = None

    if st7.get("status") != "done":
        (state_dir / "winner_recipe.json").unlink(missing_ok=True)
        st7["status"] = "in_progress"
        save_cp()
        winner_id = st6.get("winner_id")
        winner_finalist = next((f for f in verified_finalists if f.candidate_id == winner_id), None)

        if winner_finalist is None or st6.get("retain_incumbent", True):
            recommendation: dict[str, Any] = {
                "status": "retain_incumbent",
                "recommend": False,
                "preserve_baseline": True,
            }
            if not policy.target_min_gains_us:
                recommendation["reason"] = "no gain target remains after applying workload floors"
            elif not shortlist_entries:
                recommendation["reason"] = "search produced an empty shortlist"
            elif not verified_finalists:
                recommendation["reason"] = "no shortlist finalist passed relink verification"
                recommendation["relink_reasons"] = {
                    cid: record["reasons"] for cid, record in st5["relinked_finalists"].items()
                }
                recommendation["qualification_reasons"] = st5["qualification"]["reasons"]
            elif st6.get("budget_exhausted"):
                recommendation["reason"] = "device measurement budget exhausted"
            elif "held_pending_measurement" in st6.get("trial_statuses", ()):
                recommendation["reason"] = "shortlist finalists held pending measurement"
            elif set(st6.get("trial_statuses", ())) == {"dropped"}:
                recommendation["reason"] = "no shortlist finalist survived affected-workload screening"
            elif st6.get("policy_issues"):
                recommendation["reason"] = "selection blocked by evaluation policy"
                recommendation["policy_issues"] = st6["policy_issues"]
            else:
                recommendation["reason"] = "device selection recorded no winner"
            fl.write_json(recommendation_path, recommendation)
            st7.update({"status": "done", "decision_status": "retain_incumbent"})
            checkpoint["status"] = "done"
            save_cp()
            print(cache.summary(), file=out)
            return PipelineOutcome(
                exit_code=EXIT_OK,
                status="done",
                state_dir=state_dir,
                checkpoint_path=checkpoint_path,
                ledger_path=ledger_path,
                recommendation_path=recommendation_path,
            )

        challenge = lq.FrozenChallenge(
            winner_hex_sha256=winner_finalist.hex_sha256,
            winner_recipe=(
                lq.thaw_json_value(winner_finalist.recipe)
                if winner_finalist.recipe is not None
                else {}
            ),
            source_tree=build_audit.image_record.source_tree,
            source_commit=build_audit.image_record.source_commit,
            baseline_hex_sha256=build_audit.image_record.hex_sha256,
            policy_sha256=policy.policy_digest(),
            required_segments=(0,),
        )
        attempt_num = int(st7.get("attempt_count", 0)) + 1
        while True:
            evidence_dir = state_dir / "acceptance" / f"attempt_{attempt_num:02d}"
            build_dir = evidence_dir.with_name(f"{evidence_dir.name}_build")
            if not evidence_dir.exists() and not build_dir.exists():
                break
            attempt_num += 1
        st7["attempt_count"] = attempt_num
        evidence_dir.parent.mkdir(parents=True, exist_ok=True)
        save_cp()

        used_real_boards = False
        try:
            if hooks.qualify_fn is not None:
                evidence_dir.mkdir(parents=True, exist_ok=True)
                qual_art = hooks.qualify_fn(
                    challenge, build_audit, evidence_dir, config.ports, config.dry_run
                )
            else:
                clean = _default_relink_finalist(
                    winner_finalist.candidate_id,
                    lq.thaw_json_value(challenge.winner_recipe),
                    build_audit,
                    build_dir,
                    config.compiler,
                    config.repo_root,
                    clean=True,
                )
                if not (
                    clean.image_dir
                    and clean.hot_layout_passed
                    and clean.memory_gates_passed
                    and lr.is_applied_recipe_status(clean.finalist_image.recipe_status)
                    and clean.finalist_image.hex_sha256 == challenge.winner_hex_sha256
                ):
                    raise RuntimeError("clean qualification build did not reproduce the selected image")
                used_real_boards = True
                qual_art = _default_qualify(
                    challenge,
                    clean.image_dir,
                    build_audit,
                    evidence_dir,
                    config.ports,
                    roster,
                )
        finally:
            if used_real_boards:
                _restore_baseline_boards(build_audit, config.ports, config.repo_root)

        reg_report = lq.evaluate_candidate_against_controls(
            policy,
            qual_art.candidate_runs,
            {**qual_art.control_runs, "fixed_baseline": control_runs.get("fixed_baseline", ())},
            roster=roster,
        )
        ledger = _load_capture_ledger(ledger_path)
        qualification_tree, qualification_commit = git_fn(config.repo_root)
        decision = lq.verify_acceptance_challenge(
            challenge,
            build_meta=qual_art.build_meta,
            evidence_dir=qual_art.evidence_dir,
            roster=roster,
            capture_ledger=ledger,
            regression_report=reg_report,
            current_source_tree=qualification_tree,
            current_source_commit=qualification_commit,
            current_baseline_hex_sha256=build_audit.image_record.hex_sha256,
            segment_captures=qual_art.segment_captures,
            calibration_digests=calibration_digests,
            eligible_boards=eligible_boards,
            minimum_margin_us=margin,
            candidate_runs=qual_art.candidate_runs if used_real_boards else None,
            fresh_controls=qual_art.control_runs if used_real_boards else None,
        )
        # Record acceptance captures as consumed.
        for run in qual_art.candidate_runs:
            ledger.register_run(run)
        for runs in qual_art.control_runs.values():
            for run in runs:
                ledger.register_run(run)
        _save_capture_ledger(ledger_path, ledger)

        rec_payload = {
            "status": decision.status,
            "recommend": decision.recommend,
            "preserve_baseline": decision.preserve_baseline,
            "reason": decision.reason,
            "winner_id": winner_finalist.candidate_id,
            "winner_hex_sha256": decision.winner_hex_sha256,
            "qualification_source": decision.qualification_source,
            "build_source": decision.build_source,
            "capture_source": decision.capture_source,
            "policy_sha256": decision.policy_sha256,
            "rejected_reuse": decision.rejected_reuse,
            "verified_segments": list(decision.verified_segments),
        }
        fl.write_json(recommendation_path, rec_payload)

        if decision.recommend and decision.winner_recipe is not None:
            winner_recipe_path = state_dir / "winner_recipe.json"
            fl.write_json(winner_recipe_path, lq.thaw_json_value(decision.winner_recipe))
            print(
                f"RECOMMENDED winner `{winner_finalist.candidate_id}` "
                f"(hex={decision.winner_hex_sha256}).\n"
                f"Review {recommendation_path} and copy explicitly when ready:\n"
                f"  cp {winner_recipe_path} tools/phantasm_layout.json",
                file=out,
            )

        st7.update(
            {
                "status": "done",
                "decision_status": decision.status,
                "recommend": decision.recommend,
                "rejected_reuse": decision.rejected_reuse,
                "recommendation_path": str(recommendation_path),
                "winner_recipe_path": str(winner_recipe_path) if winner_recipe_path else None,
            }
        )
        checkpoint["status"] = "superseded" if decision.status == "superseded" else "done"
        save_cp()
    else:
        raw_winner = st7.get("winner_recipe_path")
        winner_recipe_path = Path(raw_winner) if raw_winner else None

    print(cache.summary(), file=out)
    return PipelineOutcome(
        exit_code=EXIT_OK,
        status=str(checkpoint["status"]),
        state_dir=state_dir,
        checkpoint_path=checkpoint_path,
        ledger_path=ledger_path,
        recommendation_path=recommendation_path if recommendation_path.is_file() else None,
        winner_recipe_path=winner_recipe_path,
    )


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--status", action="store_true", help="Print checkpoint status table and exit")
    parser.add_argument("--dry-run", action="store_true", help="Run offline stages and dry-run hardware staging")
    parser.add_argument("--ports", type=qp.normalize_port, nargs=2, metavar=("P1", "P2"), default=list(DEFAULT_PORTS))
    parser.add_argument("--from-stage", choices=PIPELINE_STAGES, default=None)
    parser.add_argument("--reset", action="store_true", help="Reset per-run checkpoint (preserves capture_ledger.json)")
    parser.add_argument("--state-dir", type=Path, default=None)
    parser.add_argument("--image", type=Path, default=None)
    parser.add_argument("--baseline-manifest", type=Path, default=None)
    parser.add_argument("--traces", type=Path, default=None)
    parser.add_argument(
        "--profile",
        type=Path,
        default=None,
        help=("CSV, serial log or paired-sweep directory. Selects peak frames. "
              "A complete sweep of the same HEX and roster also supplies the baseline controls."),
    )
    parser.add_argument(
        "--device-observations",
        type=Path,
        default=None,
        help="JSON mapping workload/effect IDs to device control-flow/render observations",
    )
    parser.add_argument(
        "--effects",
        nargs="+",
        default=(),
        help="Optional subset of playlist effects to trace (defaults to all effects)",
    )
    parser.add_argument(
        "--trace-frames",
        type=int,
        nargs="+",
        default=list(at.DEFAULT_TRACE_FRAMES),
        help="Fallback 1-based frames to trace per effect when not overridden by --profile",
    )
    parser.add_argument("--model", type=Path, default=DEFAULT_MODEL_PATH)
    parser.add_argument("--adaptive-coverage", action="store_true", help="Expand certified live peak traces")
    parser.add_argument(
        "--coverage-phases", type=Path,
        help="Enable adaptive guards for each preset and transition in the CSV from layout_coverage.py",
    )
    parser.add_argument(
        "--coverage-failures", type=Path,
        help="Enable adaptive retracing of measured counterexamples from a matching hardware audit JSON",
    )
    parser.add_argument(
        "--coverage-bins", type=int,
        help="Enable adaptive coverage and sample each interval's peak (default 8, 0 disables interval sampling)",
    )
    parser.add_argument("--coverage-rounds", type=int, default=4)
    parser.add_argument("--coverage-frames", type=int, default=8)
    parser.add_argument("--coverage-error-us", type=float, default=0.0)
    parser.add_argument("--policy", type=Path, default=None)
    parser.add_argument("--seeds", type=int, nargs="+", default=[1, 2, 3])
    parser.add_argument("--max-candidates", type=int, default=192)
    parser.add_argument("--time-limit", type=float, default=None)
    parser.add_argument("--min-gain-us", type=float, default=250.0)
    fl.add_solver_options(parser)
    parser.add_argument("--shortlist-size", type=int, default=4)
    parser.add_argument(
        "--objective",
        choices=lm.OBJECTIVES,
        default="headroom_value",
        help="Candidate ranking objective (default: headroom_value = sum ln(headroom))",
    )
    parser.add_argument(
        "--no-allow-gated",
        action="store_true",
        help="Disallow relocating hot-layout gated sections during Stage 4 search",
    )
    parser.add_argument("--device-budget-minutes", type=float, default=None)
    parser.add_argument(
        "--workers",
        type=int,
        default=min(8, os.cpu_count() or 1),
        help="Parallel CPU workers for tracing and search (default: up to 8)",
    )
    parser.add_argument("--compiler", default="arm-none-eabi-gcc")
    parser.add_argument(
        "--cache-dir",
        type=Path,
        default=None,
        help="Stage result cache shared across commits (default: <state-dir>/../cache)",
    )
    parser.add_argument("--no-cache", action="store_true", help="Recompute every cached stage result")
    parser.add_argument(
        "--rebuild",
        action="append",
        choices=lc.CACHED_STAGES,
        default=[],
        help="Recompute one cached result kind, replacing its cache entries (repeatable)",
    )
    parser.add_argument(
        "--capture-max-age-days",
        type=float,
        default=7.0,
        help="Oldest board capture reused from the cache; 0 disables reuse (default: 7)",
    )
    return parser


def _pipeline_config(args: argparse.Namespace) -> PipelineConfig:
    return PipelineConfig(
        repo_root=TOOLS_DIR.parent,
        state_dir=args.state_dir,
        model_path=args.model,
        adaptive_coverage=args.adaptive_coverage or args.coverage_bins is not None,
        coverage_phases=args.coverage_phases,
        coverage_failures=args.coverage_failures,
        coverage_bins=8 if args.coverage_bins is None else args.coverage_bins,
        coverage_rounds=args.coverage_rounds,
        coverage_frames=args.coverage_frames,
        coverage_error_us=args.coverage_error_us,
        image_dir=args.image,
        baseline_manifest=args.baseline_manifest,
        traces_path=args.traces,
        profile_path=args.profile,
        device_observations_path=args.device_observations,
        effects=tuple(str(e) for e in args.effects),
        trace_frames=tuple(int(f) for f in args.trace_frames),
        policy_path=args.policy,
        ports=(str(args.ports[0]), str(args.ports[1])),
        from_stage=args.from_stage,
        reset=bool(args.reset),
        dry_run=bool(args.dry_run),
        status_only=bool(args.status),
        seeds=tuple(int(s) for s in args.seeds),
        max_candidates=int(args.max_candidates),
        time_limit_s=args.time_limit,
        min_gain_us=float(args.min_gain_us),
        shortlist_size=int(args.shortlist_size),
        objective=str(args.objective),
        solver=args.solver,
        search_variant=args.search_variant,
        candidate_log_path=args.candidate_log,
        elite_recipes=tuple(load_json(path) for path in args.elite_recipe),
        indexed_replay=bool(args.indexed_replay),
        minimum_margin_us=args.minimum_margin_us,
        max_added_padding_bytes=args.max_added_padding_bytes,
        cpsat_time_limit_s=args.cpsat_time_limit_s,
        max_episodes_per_window=args.max_episodes_per_window,
        allow_gated=not bool(args.no_allow_gated),
        device_budget_minutes=args.device_budget_minutes,
        workers=max(1, int(args.workers)),
        compiler=str(args.compiler),
        cache_dir=args.cache_dir,
        no_cache=bool(args.no_cache),
        rebuild=tuple(args.rebuild),
        max_capture_age_days=float(args.capture_max_age_days),
    )


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        config = _pipeline_config(args)
        outcome = run_pipeline(config)
        return outcome.exit_code
    except (ValueError, TypeError, KeyError) as exc:
        print(f"layout_pipeline usage/validation error: {exc}", file=sys.stderr)
        return EXIT_USAGE
    except (
        OSError,
        RuntimeError,
        subprocess.CalledProcessError,
        hl.LayoutError,
    ) as exc:
        print(f"layout_pipeline failed: {exc}", file=sys.stderr)
        return EXIT_FAILED


if __name__ == "__main__":
    raise SystemExit(main())
