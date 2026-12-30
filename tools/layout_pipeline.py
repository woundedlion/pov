#!/usr/bin/env python3
# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Checkpointed, restartable orchestrator for Phantasm flash layout optimization."""

from __future__ import annotations

import argparse
from collections.abc import Callable, Collection, Mapping, Sequence
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import asdict, dataclass, fields, replace
from functools import partial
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
from flash_layout import guard_output_path, load_json
import hot_layout as hl
import layout_audit
import layout_cache as lc
import layout_capture as lcap
import layout_compact as compact
import layout_coverage as cov
import layout_calibration
import layout_model as lm
import layout_native
import layout_payloads as payloads
import layout_qualify as lq
import layout_records as lr
import layout_relink
import layout_reference as lref
import layout_search as ls
import layout_telemetry as telemetry
from parse_phantasm_profile import receipt_path, sweep_logs
import qualify_phantasm as qp
from teensy_gate import arm_tool
from teensy_memory import CPU_HZ
import teensy_render_hash as trh

TOOLS_DIR = Path(__file__).resolve().parent
#: Shipping recipe relative to the repository, as printed for the user.
SHIPPING_RECIPE_NAME = hl.SHIPPING_RECIPE.relative_to(TOOLS_DIR.parent).as_posix()

PIPELINE_STAGES: tuple[str, ...] = (
    "model_params",
    "build_and_audit",
    "traces_and_floors",
    "search",
    "relink_finalists",
    "device_select",
    "qualify_and_recommend",
)

DEFAULT_PORTS: tuple[str, str] = ("COM3", "COM4")

TRACE_CODE: tuple[str, ...] = (
    "armv7m_trace.py", "elf32.py", "layout_payloads.py", "layout_records.py", "teensy_memory.py",
)
FLOOR_CODE: tuple[str, ...] = (
    "layout_model.py", "layout_records.py", "layout_native.py", "hot_layout.py", "teensy_memory.py",
)
RELINK_CODE: tuple[str, ...] = (
    "teensy_hot_layout.py", "hot_layout.py", "stub_order.py", "cpp_roster.py", "elf32.py",
    "layout_audit.py", "layout_records.py", "phantasm.ld",
    "teensy_gate.py", "teensy_gate_extra.py", "teensy_budget_schema.py", "teensy_budgets.json", "teensy_memory.py",
    "teensy_pre.py", "teensy_map.py", "teensy_isystem.py", "teensy_nano.py", "../platformio.ini",
)
UPLOAD_CODE = ("teensy_flash.sh", "teensy_upload.py")
CAPTURE_CODE: tuple[str, ...] = (
    "profile_one.sh",
    "profile_capture.py",
    "profile_sweep.sh",
    "parse_phantasm_profile.py",
    "parse_profile.py",
    *UPLOAD_CODE,
    "qualify_phantasm.py",
    "layout_capture.py",
)
RENDER_HASH_CODE: tuple[str, ...] = (
    "teensy_render_hash.py", "layout_records.py", *UPLOAD_CODE,
    "../hardware/pov_render_hash_probe.h", "../hardware/pov_segmented.h", "../hardware/pov_handoff.h",
    "../targets/Phantasm/Phantasm.ino",
)

RECIPE_STATUS_FILES: tuple[str, ...] = (
    f"hot_layout/final/{hl.RECIPE_STATUS_NAME}", hl.RECIPE_STATUS_NAME,
)

# Reports that the stages write to the state directory.
IMAGE_RECORD_FILE = "image_record.json"
AUDIT_DIFF_FILE = "audit_diff.json"
FLOORS_FILE = "floors.json"
OBSERVATIONS_FILE = "device_observations.json"
SHORTLIST_FILE = "shortlist.json"
SCHEDULE_FILE = "schedule.json"
SELECTION_REPORT_FILE = "selection_report.json"
REGRESSION_REPORT_FILE = "regression_report.json"
RECOMMENDATION_FILE = "recommendation.json"
WINNER_RECIPE_FILE = "winner_recipe.json"
DECISION_FILES: tuple[str, ...] = (REGRESSION_REPORT_FILE, RECOMMENDATION_FILE, WINNER_RECIPE_FILE)
#: Reports that describe one checkpoint and are deleted when another starts.
RESET_FILES: tuple[str, ...] = (
    lc.TRACES_INDEX, lc.COVERAGE_FILE, FLOORS_FILE, OBSERVATIONS_FILE, SHORTLIST_FILE, lc.TRIAL_RECORD,
    SCHEDULE_FILE, SELECTION_REPORT_FILE, *DECISION_FILES,
)
CHECKPOINT_FILE = "checkpoint.json"
# Ledgers kept across checkpoints.
CAPTURE_LEDGER_FILE = "capture_ledger.json"
BASELINE_LEDGER_FILE = "baseline_ledger.json"

# `PipelineConfig` budgets that take effect only with adaptive coverage.
COVERAGE_BUDGETS: tuple[str, ...] = ("coverage_rounds", "coverage_frames", "coverage_error_us")

NO_GAIN_TARGET_REASON = "no gain target remains after applying workload floors"

EXIT_OK = 0
EXIT_FAILED = 1
EXIT_USAGE = 2
EXIT_BLOCKED = 3


def _phantasm_build(repo_root: Path) -> Path:
    """PlatformIO output directory of the shipping image."""
    return repo_root / ".pio" / "build" / "phantasm"


def _relink_dir(state_dir: Path, candidate_id: str) -> Path:
    """Directory holding the relink of one finalist."""
    return state_dir / "relinks" / candidate_id


def _relink_image(state_dir: Path, candidate_id: str) -> Path:
    """Directory holding the relinked image of one finalist."""
    return _relink_dir(state_dir, candidate_id) / "image"


def _next_attempt(root: Path, first: int = 1) -> tuple[int, Path]:
    """Number and path of the first unused `attempt_NN` directory, which has no `attempt_NN_build` either."""
    attempt = first
    while any((root / f"attempt_{attempt:02d}{suffix}").exists() for suffix in ("", "_build")):
        attempt += 1
    return attempt, root / f"attempt_{attempt:02d}"


def _candidate_key(hex_sha256: str, candidate_id: str = "") -> str:
    """Firmware cache key of an image built outside `fw_cache.sh`."""
    return "-".join(filter(None, ("cand", candidate_id, hex_sha256[:12])))


def _default_git_state(repo_root: Path) -> tuple[str, str]:
    tree = layout_audit.git(repo_root, "rev-parse", "HEAD^{tree}")
    return tree, layout_audit.git(repo_root, "rev-parse", "HEAD")


def _build_flags() -> tuple[str, ...]:
    """Compiler and linker flags that the environment adds to a PlatformIO build."""
    return tuple(os.environ.get("PLATFORMIO_BUILD_FLAGS", "").split())


def _deserialize_capture(
    record: Mapping[str, Any],
) -> tuple[list[lcap.HardwareRun], dict[str, list[lcap.HardwareRun]]]:
    candidates = [lcap.HardwareRun.from_dict(run) for run in record.get("candidate_runs", ())]
    controls = {
        str(name): [lcap.HardwareRun.from_dict(run) for run in runs]
        for name, runs in dict(record.get("extra_controls", {})).items()
    }
    return candidates, controls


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
    #: Why the finalist must be linked again before it counts as relinked. It cannot pass while this is set.
    failure_note: str | None = None


@dataclass(frozen=True)
class QualificationArtifact:
    """Outputs of fresh two-board acceptance capture in Stage 7."""

    evidence_dir: Path
    build_meta: dict[str, Any]
    candidate_runs: tuple[lcap.HardwareRun, ...]
    control_runs: Mapping[str, Sequence[lcap.HardwareRun]]


@dataclass(frozen=True)
class PipelineConfig:
    """Resolved CLI and runtime options for `layout_pipeline.py`."""

    repo_root: Path
    state_dir: Path | None = None
    model_path: Path = layout_calibration.DEFAULT_MODEL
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
    min_gain_us: float = lr.SearchDefaults.min_gain_us
    shortlist_size: int = lr.SearchDefaults.shortlist_size
    objective: str = lr.SearchDefaults.objective
    solver: str = "cpsat"
    search_variant: str = "legacy"
    candidate_log_path: Path | None = None
    elite_recipes: tuple[Mapping[str, Any], ...] = ()
    indexed_replay: bool = False
    minimum_margin_us: float | None = None
    max_added_padding_bytes: int = lr.SearchDefaults.max_added_padding_bytes
    cpsat_time_limit_s: float = lr.SearchDefaults.cpsat_time_limit_s
    max_episodes_per_window: int = lr.SearchDefaults.max_episodes_per_window
    allow_gated: bool = True
    device_budget_minutes: float | None = None
    workers: int = 1
    compiler: str = hl.DEFAULT_COMPILER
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

    @property
    def max_capture_age_s(self) -> float:
        """Maximum age of a reusable device capture in seconds."""
        return self.max_capture_age_days * 86400.0


@dataclass
class PipelineHooks:
    """Injectable replacements for the pipeline's source, build, trace, board and qualification steps."""

    git_state_fn: Callable[[Path], tuple[str, str]] | None = None
    build_and_audit_fn: Callable[[PipelineConfig, Path], BuildAuditResult] | None = None
    load_reference_state_fn: Callable[[BuildAuditResult, PipelineConfig], lref.ReferenceState] | None = None
    relink_fn: Callable[[str, Mapping[str, Any], BuildAuditResult, Path], RelinkArtifact] | None = None
    control_runs_fn: (
        Callable[[BuildAuditResult, lq.EvaluationPolicy], Mapping[str, Sequence[lcap.HardwareRun]]] | None
    ) = None
    measure_workload_fn: (
        Callable[
            [lq.ShortlistFinalist, lq.ProtectedWorkload, BuildAuditResult, Path],
            Sequence[lcap.HardwareRun]
            | tuple[Sequence[lcap.HardwareRun], Mapping[str, Sequence[lcap.HardwareRun]]],
        ]
        | None
    ) = None
    qualify_fn: (
        Callable[
            [lq.FrozenChallenge, BuildAuditResult, Path, tuple[str, str]],
            QualificationArtifact,
        ]
        | None
    ) = None
    workloads_override: Sequence[ls.SearchWorkload] | None = None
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
class PassContext:
    """Inputs and services shared by the stages of one audited pipeline pass."""

    config: PipelineConfig
    build_audit: BuildAuditResult
    model: lr.ModelRecord
    state_dir: Path
    checkpoint_path: Path
    ledger_path: Path
    hooks: PipelineHooks
    cache: lc.StageCache
    save_cp: Callable[[], None]
    out: Any

    def outcome(self, exit_code: int, status: str, **paths: Path | None) -> PipelineOutcome:
        """Return the pass result with its checkpoint, ledger and optional artifacts."""
        return PipelineOutcome(
            exit_code=exit_code,
            status=status,
            state_dir=self.state_dir,
            checkpoint_path=self.checkpoint_path,
            ledger_path=self.ledger_path,
            **paths,
        )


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
    )


def _image_digest(build_audit: BuildAuditResult) -> str:
    """Digest of the built image and its recipe, excluding the source tree and commit."""
    rec = build_audit.image_record
    return lc.digest(
        {
            "elf": rec.elf_sha256,
            "hex": rec.hex_sha256,
            "map": rec.map_sha256,
            "manifest": rec.manifest_sha256,
            "recipe": rec.recipe,
            "recipe_status": rec.recipe_status,
        }
    )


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


def _control_identity(control_runs: Mapping[str, Sequence[lcap.HardwareRun]]) -> list[str]:
    return sorted(
        {run.log_sha256 or run.raw_payload_sha256 for runs in control_runs.values() for run in runs}
    )


def _control_serial(effect: str, control_runs: Mapping[str, Sequence[lcap.HardwareRun]]) -> str | None:
    for run in control_runs.get("reference", ()):
        if run.board_serial and any(slot.effect == effect for slot in run.slots):
            return run.board_serial
    return None


def _cacheable_runs(
    runs: Sequence[lcap.HardwareRun],
    entry_dir: Path,
    files: dict[str, Path],
) -> list[dict[str, Any]]:
    """Serialize `runs` with logs (and `.run.log` receipts) relocated into `entry_dir`."""
    out: list[dict[str, Any]] = []
    for run in runs:
        data = run.to_dict()
        if run.log_path is not None and run.log_path.is_file():
            rel = f"logs/{len(files)}-{run.log_path.name}"
            files[rel] = run.log_path
            receipt = receipt_path(run.log_path)
            if receipt.is_file():
                files[receipt_path(Path(rel)).as_posix()] = receipt
            data["log_path"] = str(entry_dir / rel)
        out.append(data)
    return out


def _resolve_arm_compiler(compiler: str) -> str:
    """Resolve the default compiler from PATH or PlatformIO's Teensy toolchain dir."""
    if compiler != hl.DEFAULT_COMPILER:
        return compiler
    tool = arm_tool("gcc")
    return tool if Path(tool).is_file() else compiler


def _read_recipe_status(*directories: Path) -> str:
    """Read the recipe status recorded by the link step from the first directory that has one."""
    for directory in directories:
        for rel in RECIPE_STATUS_FILES:
            cand = directory / rel
            if cand.is_file():
                first_line = cand.read_text(encoding="utf-8", errors="replace").splitlines()
                if first_line and first_line[0].strip():
                    return first_line[0].strip()
    raise RuntimeError(f"no recipe status in {' or '.join(str(d) for d in directories)}")


def _read_fw_cache_key(image_dir: Path, fallback_hex: str) -> str:
    meta = image_dir / "meta"
    key = layout_audit.read_cache_meta(meta).get("key") if meta.is_file() else None
    return key or _candidate_key(fallback_hex)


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
    hex_path = qp.artifact_path(build_audit.image_dir, "hex")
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


def _collect_object_digests(pio_build: Path) -> dict[str, str]:
    """Hash pre-link `.o` object files so relinking does not churn on ELF relocations or `.a` timestamps."""
    digests = {
        obj.relative_to(pio_build).as_posix(): lc.file_digest(obj)
        for obj in sorted(pio_build.rglob("*.o"))
        if obj.is_file()
    }
    if not digests:
        raise RuntimeError(f"no object files in {pio_build} to identify the build")
    return digests


def _ensure_probe(config: PipelineConfig, hex_sha256: str) -> tuple[Path, Path]:
    """Materialize the two-pass linker inputs on a firmware cache hit."""
    build_dir = _phantasm_build(config.repo_root)
    probe_dir = build_dir / "hot_layout" / "probe"
    elf, link_map = probe_dir / hl.PROBE_ELF_NAME, probe_dir / hl.PROBE_MAP_NAME
    firmware = qp.artifact_path(build_dir, "hex")
    if not (
        elf.is_file() and link_map.is_file() and firmware.is_file()
        and lc.file_digest(firmware) == hex_sha256
    ):
        env = {**os.environ, hl.FORCE_PROBE_ENV: "1"}
        env.pop(hl.RECIPE_ENV, None)
        env.pop("PLATFORMIO_BUILD_DIR", None)
        trh.run_phantasm_build(config.repo_root, env).check_returncode()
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

    flags: tuple[str, ...] = ()
    tree, commit = _default_git_state(config.repo_root)
    if (image_dir / "meta").is_file():
        image_fields = layout_audit.cached_image(image_dir, config.repo_root)
    else:
        flags = _build_flags()
        image_fields = {"tree": tree, **qp.image_digests(image_dir)}

    manifest_src = image_dir / lc.MANIFEST_FILE
    manifest_dst = state_dir / lc.MANIFEST_FILE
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
    affected: tuple[str, ...]
    if config.baseline_manifest is not None:
        before_manifest = load_json(config.baseline_manifest)
        audit_diff = layout_audit.compare(before_manifest, manifest)
        affected = tuple(str(e) for e in audit_diff.get("affected", ()))
    else:
        affected = tuple(str(e) for e in manifest.get("playlist", ()))

    recipe_data: dict[str, Any] = {}
    if hl.SHIPPING_RECIPE.is_file():
        recipe_data = load_json(hl.SHIPPING_RECIPE)

    pio_build = _phantasm_build(config.repo_root)
    _ensure_probe(config, image_fields["hex_sha256"])
    recipe_status = _read_recipe_status(image_dir, pio_build)

    image_record = lr.ImageRecord(
        source_tree=image_fields["tree"],
        source_commit=commit,
        toolchain=compiler,
        flags=flags,
        object_digests=_collect_object_digests(pio_build),
        playlist=tuple(str(e) for e in manifest["playlist"]),
        recipe=recipe_data,
        recipe_status=recipe_status,
        elf_sha256=image_fields["elf_sha256"],
        map_sha256=image_fields["map_sha256"],
        hex_sha256=image_fields["hex_sha256"],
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
) -> lref.ReferenceState:
    compiler = _resolve_arm_compiler(config.compiler)
    probe_elf, probe_map = _ensure_probe(config, build_audit.image_record.hex_sha256)
    tools = hl.Toolchain.beside(compiler)
    program, symbols = hl.load_program(tools, str(probe_elf), str(probe_map))
    flash_keys = hl.flash_keys(program)
    sizes = {hl.input_name(key): program.by_key[key].size for key in flash_keys}
    if sizes != {k: v["size"] for k, v in build_audit.manifest["inputs"].items()}:
        raise hl.LayoutError("probe inputs differ from the incumbent manifest")
    alignments = hl.load_alignments(tools, flash_keys, str(config.repo_root))
    return lref.build_reference_state(
        program,
        symbols,
        hl.roster(str(config.repo_root)),
        alignments,
        incumbent_placement=lm.incumbent_placement(build_audit.manifest),
    )


def _build_meta_from_image(
    image_dir: Path,
    image_record: lr.ImageRecord,
) -> dict[str, str]:
    """Describe a pinned image for `qualify_phantasm`."""
    return {
        "key": _read_fw_cache_key(image_dir, image_record.hex_sha256),
        "commit": image_record.source_commit,
        "tree": image_record.source_tree,
        "hex_sha256": image_record.hex_sha256,
        "elf_sha256": image_record.elf_sha256,
        "map_sha256": image_record.map_sha256,
    }


def _find_matching_sweep_logs(
    directory: Path,
    expected_hex_sha256: str,
    roster: Sequence[str],
    *,
    max_age_s: float | None = None,
    strict: bool = False,
    rejected: list[str] | None = None,
) -> list[lcap.HardwareRun]:
    """Parse the sweep logs of one image, appending the reason for each invalid or wrong-image log to `rejected`."""
    if not directory.is_dir():
        return []
    runs: list[lcap.HardwareRun] = []
    now = time.time()
    for log_path in sweep_logs(directory):
        if max_age_s is not None and now - log_path.stat().st_mtime > max_age_s:
            continue
        try:
            run = lcap.parse_hardware_capture(log_path, roster, run_order=len(runs) + 1)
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
    runs: Sequence[lcap.HardwareRun],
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
            wl_id = lr.workload_id(slot.effect, slot.segment)
            entry = {
                "source": lr.DEVICE_OBSERVATION_SOURCE,
                "frames": frames_obs,
            }
            obs_map[wl_id] = entry
            obs_map[slot.effect] = entry
            peak_frame = max(slot.frames_by_number.items(), key=lambda kv: kv[1])[0]
            peak_map[slot.effect] = cov.peak_trace_frames(peak_frame)
    return obs_map, peak_map


def _covers_full_roster(runs: Sequence[lcap.HardwareRun], roster: Sequence[str]) -> bool:
    if not runs or not roster:
        return False
    seen = {slot.effect for run in runs for slot in run.slots}
    return set(roster).issubset(seen)


def _on_ports(runs: Sequence[lcap.HardwareRun], ports: Sequence[str]) -> bool:
    """Whether every recorded capture port is one of `ports`."""
    attached = {qp.normalize_port(port) for port in ports}
    return all(run.port is None or qp.normalize_port(run.port) in attached for run in runs)


def _profile_runs(
    profile_path: Path,
    expected_hex: str,
    roster: Sequence[str],
) -> tuple[list[lcap.HardwareRun], list[str]]:
    """Read matching captures and rejection reasons from a sweep directory or serial log."""
    rejected: list[str] = []
    runs: list[lcap.HardwareRun] = []
    if profile_path.is_dir():
        runs = _find_matching_sweep_logs(profile_path, expected_hex, roster, rejected=rejected)
    else:
        try:
            run = lcap.parse_hardware_capture(profile_path, roster, run_order=1)
            if run.hex_sha256 == expected_hex:
                runs = [run]
            else:
                rejected.append("wrong HEX digest")
        except (OSError, ValueError) as exc:
            rejected.append(str(exc))
    return runs, rejected


def _profile_baseline_runs(
    profile_path: Path,
    expected_hex: str,
    roster: Sequence[str],
    ports: Sequence[str],
) -> list[lcap.HardwareRun]:
    """Return the baseline sweep held by `profile_path`, or report why it cannot be used."""
    runs, rejected = _profile_runs(profile_path, expected_hex, roster)
    if not _covers_full_roster(runs, roster):
        rejected = rejected or ["incomplete roster"]
    elif not _on_ports(runs, ports):
        rejected.append(f"captured on other ports than {' '.join(ports)}")
    else:
        return runs
    print(
        f"warning: --profile {profile_path} cannot supply the baseline ({'; '.join(rejected)}); "
        "using a cached or fresh sweep",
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
) -> list[lcap.HardwareRun]:
    """Return the full-roster sweep of this HEX on `ports` from the profile, the cache or a new capture.

    `force_fresh` always captures one.
    """
    expected_hex = build_audit.image_record.hex_sha256

    if profile_path is not None and (profile_path.is_dir() or profile_path.suffix.lower() != ".csv"):
        if force_fresh:
            print(
                f"warning: --profile {profile_path} does not supply the baseline, because "
                "--rebuild baseline or --no-cache requires a fresh sweep",
                file=sys.stderr,
            )
        elif matched := _profile_baseline_runs(profile_path, expected_hex, roster, ports):
            return matched

    if not force_fresh and baseline_root.is_dir():
        for cand_dir in [baseline_root, *sorted(baseline_root.glob("attempt_*"), reverse=True)]:
            cached = _find_matching_sweep_logs(cand_dir, expected_hex, roster, max_age_s=max_age_s)
            if _covers_full_roster(cached, roster) and _on_ports(cached, ports):
                return cached

    # Capture a paired sweep in a new attempt directory using the real fw_cache key.
    baseline_root.mkdir(parents=True, exist_ok=True)
    _, attempt_dir = _next_attempt(baseline_root)
    qp.run_pair(
        attempt_dir,
        list(ports),
        build_audit.image_dir,
        _build_meta_from_image(build_audit.image_dir, build_audit.image_record),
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
    relink_dir = _relink_dir(state_dir, candidate_id)
    image_out = _relink_image(state_dir, candidate_id)
    iso_build = relink_dir / "pio_build"
    relink_dir.mkdir(parents=True, exist_ok=True)
    image_out.mkdir(parents=True, exist_ok=True)
    recipe_path = relink_dir / "recipe.json"
    fl.write_json(recipe_path, recipe)

    # The separate build directory keeps unqualified images out of `.pio/build/phantasm`.
    iso_env_dir = iso_build / "phantasm"
    if clean and iso_build.exists():
        raise RuntimeError(f"acceptance build directory already exists: {iso_build}")
    manifest_src = iso_env_dir / "hot_layout" / lc.MANIFEST_FILE
    outputs = (
        *(qp.artifact_path(iso_env_dir, ext) for ext in qp.ARTIFACTS),
        manifest_src,
        iso_env_dir / RECIPE_STATUS_FILES[0],
    )
    for stale in outputs:
        stale.unlink(missing_ok=True)

    env = os.environ.copy()
    env[hl.RECIPE_ENV] = str(recipe_path.resolve())
    env["PLATFORMIO_BUILD_DIR"] = str(iso_build.resolve())
    relink_log = relink_dir / "relink.log"
    proc = trh.run_phantasm_build(repo_root, env, relink_log)
    build_log_text = relink_log.read_text(encoding="utf-8", errors="replace")
    if proc.returncode != 0:
        return RelinkArtifact(
            finalist_image=build_audit.image_record,
            finalist_manifest=build_audit.manifest,
            image_dir=image_out,
            failure_note=f"PlatformIO relink failed with exit code {proc.returncode}. See {relink_log}",
        )

    for src in outputs:
        if not src.is_file():
            raise RuntimeError(f"PlatformIO relink for {candidate_id} did not produce {src}")
    for src in outputs:
        shutil.copy2(src, image_out / src.name)
    finalist_manifest = load_json(image_out / lc.MANIFEST_FILE)
    recipe_status = _read_recipe_status(image_out)

    base = build_audit.image_record
    source_tree, source_commit = _default_git_state(repo_root)
    if source_tree == base.source_tree:
        # A cached baseline can name another commit of the same tree.
        source_commit = base.source_commit
    flags = _build_flags()
    failure_note: str | None = None
    if (source_tree, flags) != (base.source_tree, base.flags):
        failure_note = (
            f"relink of {candidate_id} used commit {source_commit[:12]} with build flags {list(flags)}, "
            f"but the baseline is commit {base.source_commit[:12]} with {list(base.flags)}"
        )

    digests = qp.image_digests(image_out)
    _write_candidate_fw_meta(
        image_out,
        key=_candidate_key(digests["hex_sha256"], candidate_id),
        source_tree=source_tree,
        source_commit=source_commit,
        build_log_text=build_log_text,
        **digests,
    )

    finalist_image = lr.ImageRecord(
        source_tree=source_tree,
        source_commit=source_commit,
        toolchain=resolved_compiler,
        flags=flags,
        object_digests=_collect_object_digests(iso_env_dir),
        playlist=tuple(str(e) for e in finalist_manifest["playlist"]),
        recipe=dict(recipe),
        recipe_status=recipe_status,
        manifest_sha256=lr.record_digest(finalist_manifest),
        **digests,
    )
    return RelinkArtifact(
        finalist_image=finalist_image,
        finalist_manifest=finalist_manifest,
        image_dir=image_out,
        failure_note=failure_note,
    )


def _write_search_outputs(state_dir: Path, payload: Mapping[str, Any]) -> dict[str, Any]:
    """Write `trial_record.json`, candidate recipes and `shortlist.json`; return the shortlist."""
    fl.write_json(state_dir / lc.TRIAL_RECORD, payload["trial_record"])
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
    fl.write_json(state_dir / SHORTLIST_FILE, sl_meta)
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
        image_dir = _relink_image(state_dir, candidate_id)
        if image_dir.exists():
            shutil.rmtree(image_dir)
        shutil.copytree(entry_dir / "image", image_dir)
        build_log = image_dir / "build.log"
        _write_candidate_fw_meta(
            image_dir,
            key=_candidate_key(finalist_image.hex_sha256, candidate_id),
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
) -> tuple[lcap.HardwareRun, ...]:
    """Capture a pinned-image workload and its required entry slot via `profile_one.sh`."""
    image_dir = _relink_image(state_dir, finalist.candidate_id)
    if not qp.artifact_path(image_dir, "hex").is_file():
        raise RuntimeError(f"missing relinked image for {finalist.candidate_id} at {image_dir}")

    captures_dir = state_dir / "captures"
    captures_dir.mkdir(parents=True, exist_ok=True)
    label = re.sub(r"[^A-Za-z0-9_-]", "_", workload.workload_id)[:48]
    log_path = captures_dir / (
        f"{finalist.candidate_id}_{workload.effect}_s{workload.slot_index}"
        f"_seg{workload.segment}_{label}_{lc.digest(workload.workload_id)[:12]}.log"
    )
    run_log = receipt_path(log_path)

    digests = qp.image_digests(image_dir)
    env = os.environ.copy()
    env.update(
        HS_UPLOAD_BACKEND="headless",
        HS_TEENSY_PORT=port,
        HS_PROFILE_TREE=repo_root.as_posix(),
        HS_PROFILE_OUT=log_path.as_posix(),
        HS_PROFILE_PINNED_IMAGE=image_dir.as_posix(),
        HS_PROFILE_PINNED_KEY=_read_fw_cache_key(image_dir, digests["hex_sha256"]),
        HS_PROFILE_PINNED_SOURCE=build_audit.image_record.source_commit,
        **{f"HS_PROFILE_EXPECTED_{ext.upper()}": digests[f"{ext}_sha256"] for ext in qp.ARTIFACTS},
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
        proc = subprocess.run(cmd, cwd=str(repo_root), env=env, stdout=receipt, stderr=subprocess.STDOUT)
    if proc.returncode:
        raise RuntimeError(
            f"capture of {workload.workload_id} for {finalist.candidate_id} failed "
            f"with exit code {proc.returncode}. See {run_log}"
        )
    run = lcap.parse_hardware_capture(log_path, roster, run_order=run_order)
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
    if not qp.artifact_path(winner_image_dir, "hex").is_file():
        raise RuntimeError(f"missing winning finalist image at {winner_image_dir}")
    digests = qp.image_digests(winner_image_dir)
    winner_hex = digests["hex_sha256"]
    winner_meta = _build_meta_from_image(winner_image_dir, replace(
        build_audit.image_record,
        source_commit=challenge.source_commit,
        source_tree=challenge.source_tree,
        **digests,
    ))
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
    qp.run_pair(
        ctrl_dir,
        list(ports),
        build_audit.image_dir,
        _build_meta_from_image(build_audit.image_dir, build_audit.image_record),
        challenge.source_commit,
        dry_run=False,
    )
    ctrl_runs_raw = _find_matching_sweep_logs(ctrl_dir, build_audit.image_record.hex_sha256, roster, strict=True)
    ctrl_runs = [replace(run, run_order=idx + 10) for idx, run in enumerate(ctrl_runs_raw)]
    return QualificationArtifact(
        evidence_dir=evidence_dir,
        build_meta=winner_meta,
        candidate_runs=cand_runs,
        control_runs=dict.fromkeys(lq.PLACEMENT_CONTROLS, ctrl_runs),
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
    return payloads.write_trace_payload(
        cap.trace, cap.frame_records, cap.wall_seconds, slot_idx, frames, Path(trace_file_str),
        lm.incumbent_placement(manifest), active_policy, upper_cost,
    )


def _observation(
    observations: Mapping[str, Any], workload_id: str, effect: str,
) -> Mapping[str, Any] | None:
    """Device observation of a workload, or else of its effect."""
    return observations.get(workload_id) or observations.get(effect)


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
        cur.setdefault("source", lr.DEVICE_OBSERVATION_SOURCE)
        frames_merged = {str(fk): dict(fv) for fk, fv in dict(cur.get("frames", {})).items()}
        for fk, fv in dict(val.get("frames", {})).items():
            frames_merged.setdefault(str(fk), {}).update(dict(fv))
        cur["frames"] = frames_merged
        merged[str(key)] = cur
    return merged


def _trace_workload(data: Mapping[str, Any]) -> ls.SearchWorkload:
    """Search workload of one serialized trace."""
    trace = lr.TraceRecord.from_dict(data)
    return ls.SearchWorkload(
        workload_id=trace.workload_id, effect=lr.workload_effect(trace.workload_id), trace=trace,
    )


def _warn_unused_traces(directory: Path, paths: Sequence[Path]) -> None:
    """Name the JSON files of a trace directory that supply no workload."""
    if paths:
        print(f"warning: {directory}: unused files {', '.join(path.name for path in paths)}", file=sys.stderr)


def load_workloads_from_path(traces_path: Path) -> list[ls.SearchWorkload]:
    """Read a trace, a workload index or a trace directory, preferring the index beside a directory."""
    if traces_path.is_file():
        data = at.read_trace_json(traces_path)
        if "workloads" in data:
            return fl.parse_search_workloads(data["workloads"])
        return [_trace_workload(data)]

    if traces_path.is_dir():
        paths = sorted([*traces_path.glob("*.json"), *traces_path.glob("*.json.gz")])
        index_path = traces_path.parent / lc.TRACES_INDEX
        if index_path.is_file():
            idx_data = load_json(index_path)
            if "workloads" in idx_data:
                indexed = fl.parse_search_workloads(idx_data["workloads"])
                directory = traces_path.resolve()
                if not any(w.trace_path and w.trace_path.resolve().parent == directory for w in indexed):
                    raise ValueError(
                        f"{index_path} indexes no trace in {traces_path}. Pass the index file itself to use it."
                    )
                for workload in indexed:
                    if workload.trace_path is not None and not workload.trace_path.is_file():
                        raise FileNotFoundError(f"missing indexed trace: {workload.trace_path}")
                used = {path.resolve() for w in indexed for path in (w.trace_path, w.warmup_path) if path}
                _warn_unused_traces(traces_path, [path for path in paths if path.resolve() not in used])
                return indexed

        workloads: list[ls.SearchWorkload] = []
        unused: list[Path] = []
        sources: dict[str, Path] = {}
        for path in paths:
            data = at.read_trace_json(path)
            if "workloads" in data:
                found = fl.parse_search_workloads(data["workloads"])
            elif "windows" in data and "workload_id" in data:
                found = [_trace_workload(data)]
            else:
                unused.append(path)
                continue
            for workload in found:
                first = sources.setdefault(workload.workload_id, path)
                if first != path:
                    raise ValueError(
                        f"{path}: {first.name} already holds workload {workload.workload_id}, expected one file per ID"
                    )
            workloads.extend(found)
        _warn_unused_traces(traces_path, unused)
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
        return payloads.is_valid_ordered_trace(wl.trace)
    if wl.trace_path is None or not wl.trace_path.is_file():
        return False
    cmeta = compact.ensure_compact_trace(wl.trace_path, compact_cache_dir)
    return payloads.is_valid_ordered_trace(cmeta)


def _fixed_ledger(
    path: Path,
    policy: lq.EvaluationPolicy,
    approved: Sequence[lcap.HardwareRun],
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
                runs = [lcap.HardwareRun.from_dict(raw) for raw in entries[wid]["runs"]]
                baseline = lq.BaselineEntry.from_runs(workload, runs)
            elif approved:
                baseline = lq.BaselineEntry.from_runs(workload, approved)
                runs = baseline.runs
                for run in runs:
                    for slot in run.slots:
                        lcap.slice_interval(slot, workload.frame_range)
                entries[wid] = {
                    "context": contexts[wid],
                    "runs": [run.to_dict() for run in runs],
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
    missing_workloads: Sequence[str] = (),
) -> tuple[lq.EvaluationPolicy, list[ls.SearchWorkload]]:
    """Apply per-control allowances and remove infeasible gains without dropping protection."""
    by_id = {w.workload_id: w for w in policy.workloads}
    allowances = dict(policy.allowances_us)
    fixed_peaks = {
        wid: max(
            lcap.slice_interval(slot, by_id[wid].frame_range).peak_us
            for run in entry.runs
            for slot in run.slots
        )
        for wid, entry in (ledger.fixed_baseline.items() if ledger is not None else ())
    }
    if config.policy_path is None:
        for wid in fixed_peaks.keys() - {wl.workload_id for wl in workloads}:
            allowances[wid, "fixed_baseline"] = lm.default_allowance_us(
                fixed_peaks[wid], objective=config.objective
            )
    updated = []
    for wl in workloads:
        wid = wl.workload_id
        peaks = dict(wl.control_peaks_us)
        if wl.anchor_peak_us is not None:
            for name in lq.PLACEMENT_CONTROLS:
                peaks.setdefault(name, wl.anchor_peak_us)
        if wid in fixed_peaks:
            peaks["fixed_baseline"] = fixed_peaks[wid]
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
        excluded = set(skipped).union(missing_workloads)
        ranked = sorted((wl for wl in workloads if wl.workload_id not in excluded),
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
    if unknown := sorted({wl.effect for wl in workloads} - roster_index.keys()):
        raise ValueError(f"workload effects not in the playlist: {', '.join(unknown)}")

    for wl in workloads:
        protected.append(
            lq.ProtectedWorkload(
                workload_id=wl.workload_id,
                effect=wl.effect,
                slot_index=roster_index[wl.effect],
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


def _protect_untraced_effects(
    policy: lq.EvaluationPolicy,
    roster: Sequence[str],
    reference_runs: Sequence[lcap.HardwareRun],
    objective: str,
) -> lq.EvaluationPolicy:
    """Protect each effect that has no workload, using its slot in the full-roster control sweep."""
    covered = {w.effect for w in policy.workloads}
    slots = {slot.effect: slot for run in reference_runs for slot in run.slots}
    protected = list(policy.workloads)
    allowances = dict(policy.allowances_us)
    for slot_idx, effect in enumerate(roster):
        if effect in covered:
            continue
        if effect not in slots:
            raise ValueError(f"control sweep has no {effect} slot to protect it without a trace")
        workload = lq.ProtectedWorkload(
            workload_id=lr.workload_id(effect),
            effect=effect,
            slot_index=slot_idx,
            required_predecessor=slots[effect].observed_predecessor,
        )
        peak = lcap.slice_interval(slots[effect], workload.frame_range).peak_us
        protected.append(workload)
        allowances[workload.workload_id, "*"] = lm.default_allowance_us(peak, objective=objective)
    return replace(policy, workloads=tuple(protected), allowances_us=allowances)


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
        if next_stage is None and st != "done":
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
                detail = (
                    f"traced={info.get('traced_count', 0)} validated={info.get('validated_count', 0)} "
                    f"missing={len(info.get('missing_workloads', ()))} "
                    f"skipped_below_floor={len(info.get('skipped_below_floor_workloads', ()))}"
                )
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
            lines.append(f"Next action: review {lc.COVERAGE_FILE} and measure directly or increase --coverage-rounds.")
        elif traces.get("status") == "blocked" and _validation_failures(traces.get("traced_effects", {})):
            lines.append(f"Next action: correct the image or the device checks, because {traces['reason']}.")
        elif traces.get("status") == "blocked" and traces.get("traced_effects"):
            lines.append(
                "Next action: re-run without --dry-run on connected boards, or supply --device-observations, "
                "to validate the captured traces."
            )
        else:
            lines.append("Next action: supply validated shipping ordered traces via --traces and re-run.")
    elif overall == "dry_run_ready":
        lines.append(f"Next action: review {SCHEDULE_FILE} and re-run without --dry-run on connected boards.")
    elif next_stage is not None:
        lines.append(f"Next action: run `just optimize-layout` to resume at `{next_stage}`.")
    else:
        lines.append(
            f"Next action: pipeline complete; review {RECOMMENDATION_FILE} before updating {SHIPPING_RECIPE_NAME}."
        )
    return "\n".join(lines)


def _validation_failures(traced_effects: Mapping[str, Mapping[str, Any]]) -> dict[str, str]:
    """Why the device comparison certified no frame, by workload."""
    return {
        str(meta["workload_id"]): ", ".join(meta["validation_reasons"])
        for meta in traced_effects.values()
        if not meta.get("validated") and meta.get("validation_reasons")
    }


def _write_floors(
    state_dir: Path, floors: Mapping[str, Mapping[str, Any]], min_gain_us: float, revision: str = "",
) -> list[str]:
    """Write `floors.json` and return the workloads whose recoverable time is below `min_gain_us`."""
    skipped = sorted(wid for wid, floor in floors.items() if floor["recoverable_us"] < min_gain_us)
    payload: dict[str, Any] = {"floors": floors, "skipped_below_floor_workloads": skipped}
    if revision:
        payload["coverage_revision"] = revision
    fl.write_json(state_dir / FLOORS_FILE, payload)
    return skipped


def _coverage_slot(slot: lcap.SlotCapture) -> dict[str, Any]:
    return {
        "slot": slot.slot_index, "predecessor": slot.observed_predecessor,
        "timings": {str(f): t for f, t in slot.frames_by_number.items() if f >= lr.FIRST_LIVE_FRAME},
        "observed": True, "setup_us": slot.setup_us, "incomplete": not slot.has_contiguous_live_frames(),
    }


def _external_slot(obs: Mapping[str, Any], slot_index: int, predecessor: str) -> dict[str, Any]:
    """Coverage context of a supplied observation, defaulting to `predecessor` when it names none."""
    return {
        "slot": slot_index, "predecessor": obs.get("predecessor", predecessor),
        "timings": {
            str(f): float(data["anchor_us"]) for f, data in obs.get("frames", {}).items()
            if int(f) >= lr.FIRST_LIVE_FRAME and data.get("anchor_us") is not None
        },
        "observed": bool(obs.get("predecessor")), "setup_us": obs.get("setup_us"),
        "incomplete": not obs.get("complete", False),
    }


def _check_observation_keys(
    observations: Mapping[str, Any], roster: Sequence[str], workload_ids: Collection[str],
) -> None:
    """Reject device observations that no effect or workload would read."""
    known = {*roster, *map(lr.workload_id, roster), *workload_ids}
    if unknown := sorted(observations.keys() - known):
        raise ValueError(f"--device-observations name no playlist effect or workload: {', '.join(unknown)}")


def _search_options(config: PipelineConfig) -> dict[str, Any]:
    """Search settings that decide a shortlist, for the keys of its cached results."""
    return {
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
        "minimum_margin_us": config.minimum_margin_us,
        **ls.solver_identity(config.solver),
        "max_added_padding_bytes": config.max_added_padding_bytes,
        "cpsat_time_limit_s": config.cpsat_time_limit_s,
        "max_episodes_per_window": config.max_episodes_per_window,
        "workers": config.workers,
    }


def _store_coverage_trace(
    state_dir: Path, trace: lr.TraceRecord, identity: str, workload_id: str, rounds: int,
) -> dict[str, str]:
    """Write the trace of one coverage round and return its context fields."""
    folder = state_dir / "coverage"
    folder.mkdir(exist_ok=True)
    target = folder / f"{lc.digest([identity, workload_id, rounds])}.json.gz"
    at.write_trace_json(target, trace.to_dict())
    return {"path": str(target), "digest": lc.file_digest(target)}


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
    key = lc.digest({
        "stage": st3["key"], "policy": policy.policy_digest(), "image": _image_digest(build),
        "dry_run": config.dry_run,
        "workloads": _workloads_material(workloads), "roster": st3.get("slots", {}),
        "error": config.coverage_error_us, "frames": config.coverage_frames,
        "phases": _path_digest(config.coverage_phases), "bins": config.coverage_bins,
        "failures": _path_digest(config.coverage_failures),
        "code": lc.code_digest(("layout_coverage.py", "layout_pipeline.py")),
        "search": _search_options(config),
    })
    path = state_dir / lc.COVERAGE_FILE
    state = load_json(path) if path.is_file() else {}
    if state.get("identity") != key:
        state = {"schema": 1, "identity": key, "rounds": 0, "status": "new",
                 "contexts": {}, "requests": [], "revision": key}
        protected = {w.workload_id: w for w in policy.workloads}
        obs = load_json(config.device_observations_path) if config.device_observations_path else {}
        _check_observation_keys(obs, build.image_record.playlist, {w.workload_id for w in workloads})
        baseline_hex = build.image_record.hex_sha256
        phases = cov.read_phases(config.coverage_phases, baseline_hex) if config.coverage_phases else {}
        failures = cov.read_failures(config.coverage_failures, baseline_hex) if config.coverage_failures else {}
        roster = build.image_record.playlist
        if set(failures) - set(roster):
            raise ValueError("coverage failures reference unknown effects")
        saved_slots = {}
        if not st3.get("slots") and config.profile_path:
            runs, rejected = _profile_runs(config.profile_path, baseline_hex, roster)
            if not runs:
                reason = "; ".join(rejected) or "no sweep logs"
                print(
                    f"warning: --profile {config.profile_path} cannot supply coverage timings ({reason})",
                    file=sys.stderr,
                )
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
            if saved and not spec.is_subgroup and saved.conditions == spec.conditions:
                context = _coverage_slot(saved)
            external = _observation(obs, wid, wl.effect)
            if not context and external:
                context = _external_slot(external, roster.index(wl.effect), wl.predecessor)
            trace = cov.read_trace(wl)
            timings = context.get("timings", {})
            if not timings:
                timings = {str(w.frame): w.anchor_us for w in trace.windows if w.anchor_us is not None}
                context["incomplete"] = True
            active = sorted(w.frame for w in trace.windows)
            if (
                not payloads.is_valid_ordered_trace(trace)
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
                aligned = replace(trace, windows=tuple(
                    replace(w, anchor_us=timings[str(w.frame)]) for w in trace.windows
                ))
                context.update(_store_coverage_trace(state_dir, aligned, key, wid, 0))
                del aligned
            state["contexts"][wid] = context
            del trace
        fl.write_json(path, state)

    updated = []
    if "base_floors" not in st3:
        st3["base_floors"] = load_json(state_dir / FLOORS_FILE)["floors"]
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
            wl = replace(wl, untraced_anchor_peak_us=cov.untraced_peak(ctx["timings"], ctx["certified"]))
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
                placement = lm.incumbent_placement(build.manifest)
                context["warm_floor"] = lm.trace_floor(
                    cov.read_trace(wl), placement,
                    model.active_policy, model.upper_refill_cost_us(),
                    warmup_lines=ls.physical_warmup(updated[index], placement, trace_cache_dir),
                )
                context["warm_revision"] = state["revision"]
            floors[wl.workload_id] = context["warm_floor"]
        fl.write_json(path, state)
    st3["coverage_revision"] = state["revision"]
    st3["coverage_elites"] = state.get("elites", [])
    st3["skipped_below_floor_workloads"] = _write_floors(
        state_dir, floors, config.min_gain_us, state["revision"]
    )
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
    *, trace_cache_dir: Path | None = None,
) -> None:
    """Certify and commit pending requests per workload before the next search."""
    path = state_dir / lc.COVERAGE_FILE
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
                tracer = at.UnicornPhantasmTracer(qp.artifact_path(build.image_dir, "elf"), build.manifest)
            capture = tracer.trace_effect(wl.effect, frames=frames, workload_id=wid)
        trace = capture.trace if isinstance(capture, at.UnicornTraceCapture) else capture
        if not payloads.is_valid_ordered_trace(trace):
            observed = _observation(observations, wid, wl.effect)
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
        stored = _store_coverage_trace(state_dir, merged, state["identity"], wid, state["rounds"])
        placement = lm.incumbent_placement(build.manifest)
        floor = lm.trace_floor(
            merged, placement, model.active_policy, model.upper_refill_cost_us(),
            warmup_lines=ls.physical_warmup(wl, placement, trace_cache_dir),
        )
        ctx.update(stored, floor=floor, certified=sorted(w.frame for w in merged.windows))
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
    *, trace_cache_dir: Path | None = None,
) -> str:
    """Check all finalists, scheduling only previously uncaptured live windows."""
    path = state_dir / lc.COVERAGE_FILE
    contexts = state["contexts"]
    evidence = lc.digest([state["revision"], entries, [
        (wl.workload_id, wl.control_peaks_us, wl.allowances_us) for wl in workloads
    ]])
    if state["status"] in ("converged", "incomplete") and state.get("evidence") == evidence:
        return state["status"]
    state["evidence"] = evidence

    peaks = {e["candidate_id"]: e["peaks"] for e in entries}
    recipes = [load_json(Path(e["recipe_path"])) for e in entries]
    base = {wl.workload_id: float(wl.anchor_peak_us or 0) for wl in workloads}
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
        placements = {"reference": lm.incumbent_placement(build.manifest)}
        for entry in entries:
            placements[entry["candidate_id"]] = lm.placement_from_json(entry["predicted_placement"])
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
                violations.extend(lm.check_control_allowances(wid, ev, base[wid], config.objective))
                reference = wl.control_peaks_us.get("reference", base[wid])
                if base[wid] < lm.QUALIFICATION_LIMIT_US <= min(reference, measured[wid]):
                    violations.append(f"{wid}: live limit")
        if not requests and violations:
            missing.extend(violations)
        state["replay_peaks"] = verified
    state["status"] = cov.resolve_round(state, requests, missing, config.coverage_rounds)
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
        _expand_coverage(
            config, hooks, state_dir, build, workloads, model, state, out, trace_cache_dir=trace_cache_dir,
        )
        return "expanding"
    fl.write_json(path, state)
    return state["status"]


def _validate_budgets(config: PipelineConfig) -> None:
    """Reject invalid limits before opening the pipeline state."""
    if any(frame < lr.FIRST_LIVE_FRAME for frame in config.trace_frames):
        raise ValueError(f"--trace-frames must be {lr.FIRST_LIVE_FRAME} or later")
    if len(set(config.effects)) != len(config.effects):
        raise ValueError("--effects must not contain duplicates")
    for value, name in (
        (config.workers, "--workers"), (config.shortlist_size, "--shortlist-size"),
        (config.max_episodes_per_window, "--max-episodes-per-window"), (config.coverage_frames, "--coverage-frames"),
    ):
        if value < 1:
            raise ValueError(f"{name} must be positive")
    for value, name in (
        (config.max_candidates, "--max-candidates"), (config.max_added_padding_bytes, "--max-added-padding-bytes"),
        (config.coverage_rounds, "--coverage-rounds"),
    ):
        if value < 0:
            raise ValueError(f"{name} must be non-negative")
    lr.require_nonnegative(config.min_gain_us, "--min-gain-us")
    lr.require_nonnegative(config.cpsat_time_limit_s, "--cpsat-time-limit-s")
    lr.require_nonnegative(config.coverage_bins, "--coverage-bins")
    lr.require_nonnegative(config.coverage_error_us, "--coverage-error-us")
    lr.require_nonnegative(config.max_capture_age_days, "--capture-max-age-days")
    if config.minimum_margin_us is not None:
        lr.require_nonnegative(config.minimum_margin_us, "--minimum-margin-us")
    if config.time_limit_s is not None:
        lr.require_nonnegative(config.time_limit_s, "--time-limit")
    if config.device_budget_minutes is not None:
        qp.require(config.device_budget_minutes >= 0.0, "--device-budget-minutes must be non-negative")


def run_pipeline(
    config: PipelineConfig, *, hooks: PipelineHooks | None = None, stream: Any | None = None,
) -> PipelineOutcome:
    """Continue through committed coverage revisions until terminal or blocked."""
    _validate_budgets(config)
    ports = sorted(map(qp.normalize_port, config.ports), key=lambda port: (len(port), port))
    qp.require(len(set(ports)) == len(ports), "--ports must name distinct ports")
    config = replace(config, ports=tuple(ports))
    if config.coverage_phases or config.coverage_failures:
        config = replace(config, adaptive_coverage=True)
    if config.traces_path is not None:
        ignored = [flag for flag, given in (
            ("--effects", bool(config.effects)),
            ("--trace-frames", config.trace_frames != at.DEFAULT_TRACE_FRAMES),
            ("--device-observations without adaptive coverage",
             config.device_observations_path is not None and not config.adaptive_coverage),
            ("a CSV --profile", config.profile_path is not None and config.profile_path.suffix.lower() == ".csv"),
            *((f"--rebuild {kind} without adaptive coverage",
               kind in config.rebuild and not config.adaptive_coverage) for kind in ("traces", "render_hashes")),
        ) if given]
        if ignored:
            raise ValueError(f"--traces supplies the traces, so it cannot be combined with {', '.join(ignored)}")
    if config.device_observations_path is not None and "render_hashes" in config.rebuild:
        raise ValueError("--device-observations supplies the render hashes, "
                         "so it cannot be combined with --rebuild render_hashes")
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
    baseline_memo: dict[Path, list[lcap.HardwareRun]] = {}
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
    meta["anchor_peak_us"] = payloads.anchor_peak(anchors)


def unicorn_identity() -> str:
    """Name the installed Unicorn engine, whose version decides which blocks a trace records."""
    try:
        return f"unicorn {metadata.version('unicorn')}"
    except metadata.PackageNotFoundError:
        return "unicorn"


def _model_stage(
    config: PipelineConfig,
    state_dir: Path,
    checkpoint: dict[str, Any],
    save_cp: Callable[[], None],
) -> tuple[PipelineConfig, lr.ModelRecord]:
    """Restore or load the cache model and apply its calibrated coverage error to `config`."""
    st1 = checkpoint["stages"]["model_params"]
    model_sha256 = lc.file_digest(config.model_path)
    if (
        st1.get("status") == "done"
        and st1.get("model_sha256") == model_sha256
        and (state_dir / lc.MODEL_FILE).is_file()
    ):
        model = lr.ModelRecord.from_dict(load_json(state_dir / lc.MODEL_FILE))
    else:
        st1["status"] = "in_progress"
        save_cp()
        model = lr.ModelRecord.from_dict(load_json(config.model_path))
        fl.write_json(state_dir / lc.MODEL_FILE, model.to_dict())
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
    if model.calibrated:
        if model.calibration_report["f_cpu_hz"] != CPU_HZ:
            raise ValueError("calibration clock does not match the 600 MHz Phantasm build")
        if model.calibration_report["objective"] != config.objective:
            raise ValueError("calibration objective does not match the pipeline objective")
        config = replace(config, coverage_error_us=max(
            config.coverage_error_us, model.calibration_report["positive_error_p95_us"]
        ))
    return config, model


def _build_stage(
    config: PipelineConfig,
    state_dir: Path,
    checkpoint: dict[str, Any],
    save_cp: Callable[[], None],
    hooks: PipelineHooks,
) -> BuildAuditResult:
    """Restore or run the image build and manifest audit."""
    if config.image_dir is not None and not config.dry_run and not all(
        (config.image_dir / name).is_file() for name in ("meta", "build.log")
    ):
        raise ValueError(f"{config.image_dir}: live runs need a firmware cache entry with meta and build.log")
    st2 = checkpoint["stages"]["build_and_audit"]
    audit_diff_path = state_dir / AUDIT_DIFF_FILE
    build_inputs = lc.digest(
        {
            "image_dir": config.image_dir.resolve() if config.image_dir is not None else None,
            "image_files": {
                path.relative_to(config.image_dir).as_posix(): lc.file_digest(path) if path.is_file() else None
                for path in (
                    *(qp.artifact_path(config.image_dir, ext) for ext in qp.ARTIFACTS),
                    *(config.image_dir / name for name in (lc.MANIFEST_FILE, "meta", *RECIPE_STATUS_FILES)),
                )
            } if config.image_dir is not None else None,
            "baseline_manifest": (
                lc.file_digest(config.baseline_manifest) if config.baseline_manifest is not None else None
            ),
            "shipping_recipe": (
                lc.file_digest(hl.SHIPPING_RECIPE) if hl.SHIPPING_RECIPE.is_file() else None
            ),
            "compiler": config.compiler,
            "code": lc.code_digest(layout_audit.MANIFEST_CODE),
        }
    )
    if (
        st2.get("status") == "done"
        and st2.get("inputs") == build_inputs
        and (state_dir / lc.MANIFEST_FILE).is_file()
        and (state_dir / IMAGE_RECORD_FILE).is_file()
        and qp.artifact_path(Path(st2["image_dir"]), "hex").is_file()
    ):
        manifest = load_json(state_dir / lc.MANIFEST_FILE)
        image_record = lr.ImageRecord.from_dict(load_json(state_dir / IMAGE_RECORD_FILE))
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
        build_fn = hooks.build_and_audit_fn or _default_build_and_audit
        build_audit = build_fn(config, state_dir)
        fl.write_json(state_dir / lc.MANIFEST_FILE, build_audit.manifest)
        fl.write_json(state_dir / IMAGE_RECORD_FILE, build_audit.image_record.to_dict())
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
    return build_audit


def _certify_trace(
    trace: lr.TraceRecord,
    meta: dict[str, Any],
    observation: Mapping[str, Any] | None,
    placement: lm.Placement,
    model: lr.ModelRecord,
    *,
    recheck: bool,
    render_hash_code: str | None,
    store: Callable[[dict[str, Any], str], None],
) -> tuple[lr.TraceRecord, dict[str, Any]]:
    """Return the local trace and its checkpoint record, including the floor of the retained windows."""
    if observation is None:
        if recheck:
            raise RuntimeError(f"missing fresh render hashes for {trace.workload_id}")
        return trace, meta

    path = Path(meta["trace_path"])
    hashes = {int(k): str(v) for k, v in dict(meta.get("render_hashes", {})).items()}
    result = at.validate_ordered_trace_against_device(
        trace, observation,
        recorded_block_counts=at.read_trace_json(payloads.block_counts_path(path)),
        recorded_render_hashes=hashes or None,
    )
    narrowed = len(result.trace.windows) < len(trace.windows)
    key = str(meta.get("trace_key") or "")
    if recheck and narrowed and key:
        # Withdraw certification of the complete cache entry before narrowing the local copy.
        uncertified = at.validate_ordered_trace_against_device(trace, None).trace
        at.write_trace_json(path, uncertified.to_dict())
        store({**meta, "validated": False}, key)

    floor = dict(meta.get("floor", {}))
    if narrowed and result.trace.windows:
        floor = lm.trace_floor(result.trace, placement, model.active_policy, model.upper_refill_cost_us())
    at.write_trace_json(path, result.trace.to_dict())
    updated = {
        **payloads.validated_trace_payload(meta, result.trace, floor),
        "render_hash_code": render_hash_code,
        "validation_reasons": list(result.reasons),
    }
    store(updated, key if updated["validated"] and not narrowed else "")
    return result.trace, updated


def _run_pending_traces(
    ctx: PassContext,
    pending_traces: Sequence[tuple[int, int, str, tuple[int, ...], str]],
    traces_dir: Path,
    ref_placement: lm.Placement,
    finish_trace: Callable[[int, str, str, dict[str, Any]], None],
) -> None:
    """Trace cache misses and checkpoint each success, including after a worker failure."""
    config, hooks, build_audit = ctx.config, ctx.hooks, ctx.build_audit
    active_policy = ctx.model.active_policy
    upper_cost = ctx.model.upper_refill_cost_us()
    manifest_for_workers = ctx.state_dir / lc.MANIFEST_FILE
    if (
        pending_traces
        and hooks.trace_effect_fn is None
        and config.workers > 1
        and len(pending_traces) > 1
    ):
        elf_str = str(qp.artifact_path(build_audit.image_dir, "elf"))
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
            first_error: Exception | None = None
            for fut in as_completed(fut_map):
                pos, eff, tkey = fut_map[fut]
                try:
                    meta = fut.result()
                except Exception as exc:
                    if first_error is None:
                        first_error = exc
                    continue
                finish_trace(pos, eff, tkey, meta)
            if first_error is not None:
                raise first_error
    else:
        unicorn_tracer: at.UnicornPhantasmTracer | None = None
        for pos, slot_idx, eff, frames, tkey in pending_traces:
            if hooks.trace_effect_fn is not None:
                raw_cap = hooks.trace_effect_fn(eff, slot_idx, build_audit, frames)
            else:
                if unicorn_tracer is None:
                    unicorn_tracer = at.UnicornPhantasmTracer(
                        qp.artifact_path(build_audit.image_dir, "elf"),
                        build_audit.manifest,
                    )
                raw_cap = unicorn_tracer.trace_effect(eff, frames=frames)

            if isinstance(raw_cap, at.UnicornTraceCapture):
                trace, records, wall_seconds = raw_cap.trace, raw_cap.frame_records, raw_cap.wall_seconds
            else:
                trace, records, wall_seconds = raw_cap, (), 0.0
            meta = payloads.write_trace_payload(
                trace, records, wall_seconds, slot_idx, frames, traces_dir / f"{eff}.json.gz",
                ref_placement, active_policy, upper_cost,
            )
            finish_trace(pos, eff, tkey, meta)


def _auto_trace_workloads(
    ctx: PassContext,
    *,
    stage: dict[str, Any],
    shipping_baseline_runs: Callable[[], list[lcap.HardwareRun]],
) -> tuple[list[ls.SearchWorkload], list[str]]:
    """Capture or restore Stage 3 traces, validate them and record their floors."""
    config, build_audit, state_dir = ctx.config, ctx.build_audit, ctx.state_dir
    cache, hooks = ctx.cache, ctx.hooks
    base_rec = build_audit.image_record
    roster = tuple(base_rec.playlist)
    if unknown := [eff for eff in config.effects if eff not in roster]:
        raise ValueError(f"--effects not in the playlist: {', '.join(unknown)}")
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
    cached_obs_path = state_dir / OBSERVATIONS_FILE
    render_hash_code = lc.code_digest(RENDER_HASH_CODE)
    rhash_key = cache.key("render_hashes", {"hex": base_rec.hex_sha256, "code": render_hash_code})
    cached_rhash_obs: dict[str, Any] = dict(
        (cache.get("render_hashes", rhash_key) or {}).get("observations", {})
    )
    device_obs_map = _merge_device_observations({}, cached_rhash_obs)
    supplied_obs: dict[str, Any] = {}
    baseline_runs_s3: list[lcap.HardwareRun] = []
    if config.device_observations_path is not None:
        supplied_obs = load_json(config.device_observations_path)
    if hooks.trace_effect_fn is None and qp.artifact_path(build_audit.image_dir, "hex").is_file():
        if config.dry_run:
            stage["baseline_deferred" if config.device_observations_path is None else "baseline_unread"] = True
        else:
            baseline_runs_s3 = shipping_baseline_runs()
            stage["baseline"] = _control_identity({"reference": baseline_runs_s3})
        if baseline_runs_s3:
            s3_ledger = lq.CaptureLedger.load(ctx.ledger_path)
            s3_ledger.register_runs(baseline_runs_s3)
            s3_ledger.save(ctx.ledger_path)
        if config.device_observations_path is None:
            hw_obs, hw_peaks = _observations_and_peaks_from_runs(baseline_runs_s3)
            device_obs_map = _merge_device_observations(device_obs_map, hw_obs)
            for eff_name, pframes in hw_peaks.items():
                peak_frames_by_effect.setdefault(eff_name, pframes)

    slot_by_effect: dict[str, lcap.SlotCapture] = {}
    for run in baseline_runs_s3:
        for sl in run.slots:
            slot_by_effect[sl.effect] = sl

    traced_effects: dict[str, dict[str, Any]] = dict(stage.get("traced_effects", {}))
    stage["traced_effects"] = traced_effects
    stage["total_effects"] = len(target_effects)
    ctx.save_cp()

    ref_placement = lm.incumbent_placement(build_audit.manifest)
    active_policy = ctx.model.active_policy
    upper_cost = ctx.model.upper_refill_cost_us()
    traces_dir = state_dir / "traces"
    traces_dir.mkdir(parents=True, exist_ok=True)

    trace_code = lc.code_digest(TRACE_CODE)
    tracer_id = "hook" if hooks.trace_effect_fn is not None else unicorn_identity()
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

    def store_trace(eff: str, meta: dict[str, Any], tkey: str) -> None:
        traced_effects[eff] = meta
        if not tkey:
            ctx.save_cp()
            return
        trace_file = Path(meta["trace_path"])
        meta.update({"trace_key": tkey, "floor_key": floor_key})
        ctx.save_cp()
        cache.put(
            "traces",
            tkey,
            {k: v for k, v in meta.items() if k not in ("trace_path", "validation_reasons")},
            files={"trace.json.gz": trace_file, "blocks.gz": payloads.block_counts_path(trace_file)},
            replace=True,
        )

    # Restore cached traces; collect effects that still need Unicorn tracing.
    pending_traces: list[tuple[int, int, str, tuple[int, ...], str]] = []
    for pos, eff in enumerate(target_effects, start=1):
        slot_idx = roster_idx[eff]
        frames = tuple(peak_frames_by_effect.get(eff, config.trace_frames))
        tkey = cache.key(
            "traces",
            {
                "schema": 3,
                "elf": base_rec.elf_sha256,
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
        if cached_meta is None or set(cached_meta["traced_frames"]) != set(frames):
            pending_traces.append((pos, slot_idx, eff, frames, tkey))
            continue
        trace_file = traces_dir / f"{eff}.json.gz"
        shutil.copyfile(cache.entry_dir("traces", tkey) / "trace.json.gz", trace_file)
        shutil.copyfile(cache.entry_dir("traces", tkey) / "blocks.gz", payloads.block_counts_path(trace_file))
        if cached_meta.get("floor_key") != floor_key:
            cached_meta["floor"] = lm.trace_floor(
                at.read_trace_record(trace_file),
                ref_placement,
                active_policy,
                upper_cost,
            )
            cached_meta["floor_key"] = floor_key
        traced_effects[eff] = {**cached_meta, "trace_path": str(trace_file)}
        ctx.save_cp()
        print(f"[{pos}/{len(target_effects)}] {eff} frames={list(frames)} cached", file=ctx.out)

    def finish_trace(pos: int, eff: str, tkey: str, meta: dict[str, Any]) -> None:
        store_trace(eff, {**meta, "render_hash_code": render_hash_code}, tkey)
        floor = meta["floor"]
        print(
            f"[{pos}/{len(target_effects)}] {eff} frames={meta['traced_frames']} "
            f"wall={meta['wall_seconds']:.2f}s 2way={floor['two_way_refills']} "
            f"opt={floor['optimal_refills']} recov={floor['recoverable_us']:.1f}us",
            file=ctx.out,
        )

    _run_pending_traces(ctx, pending_traces, traces_dir, ref_placement, finish_trace)

    _check_observation_keys(
        supplied_obs, roster, {str(meta.get("workload_id")) for meta in traced_effects.values()},
    )
    for eff in target_effects:
        wl_id = str(traced_effects[eff].get("workload_id") or lr.workload_id(eff))
        supplied = _observation(supplied_obs, wl_id, eff)
        if supplied:
            device_obs_map = _merge_device_observations(device_obs_map, {wl_id: supplied, eff: supplied})

    # Validate framebuffer hashes against the Teensy 4.0.
    probe_hashes = not config.dry_run and config.device_observations_path is None
    refresh_hashes = probe_hashes and "render_hashes" in cache.bypass

    def supplied_check(eff: str, meta: Mapping[str, Any]) -> bool:
        """Whether the supplied observations check the trace of `eff` rather than only time it."""
        obs = _observation(supplied_obs, str(meta.get("workload_id")), eff)
        return obs is not None and at.read_device_observation(obs).checks_any(meta["traced_frames"])

    def needs_comparison(eff: str, meta: Mapping[str, Any]) -> bool:
        """Whether a validated trace has device evidence that it was not compared with in this stage."""
        if refresh_hashes:
            return True
        if not meta.get("validated") or "validation_reasons" in meta:
            return False
        if supplied_check(eff, meta):
            return True
        # An unstamped trace was validated by a supplied file, which only a probe run compares again.
        probe_code = meta.get("render_hash_code")
        return not config.dry_run and probe_code != render_hash_code and (probe_hashes or probe_code is not None)

    if probe_hashes:
        need_rhash: list[tuple[int, str, tuple[int, ...]]] = []
        for eff in target_effects:
            meta = traced_effects.get(eff, {})
            if meta.get("validated") and not needs_comparison(eff, meta):
                continue
            wl_id = str(meta.get("workload_id") or lr.workload_id(eff))
            existing_obs = _observation(device_obs_map, wl_id, eff)
            has_rhash = bool(
                isinstance(existing_obs, Mapping)
                and all(
                    existing_obs.get("frames", {}).get(str(f), {}).get("render_hash")
                    for f in meta["traced_frames"]
                )
            )
            if not has_rhash:
                slot_idx = int(meta.get("slot_index", roster_idx[eff]))
                frames = tuple(int(f) for f in meta.get("traced_frames", config.trace_frames))
                need_rhash.append((slot_idx, eff, frames))

        if need_rhash and (
            hooks.render_hash_fn is not None
            or (
                hooks.trace_effect_fn is None
                and qp.artifact_path(build_audit.image_dir, "hex").is_file()
            )
        ):
            rhash_obs = _probe_render_hashes(config, hooks, build_audit, state_dir, need_rhash, ctx.out)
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

    for eff in target_effects:
        meta = traced_effects[eff]
        recheck = needs_comparison(eff, meta)
        reuse_validation = meta.get("validated") and not recheck
        slot_idx = int(meta["slot_index"])
        trace_file = Path(meta["trace_path"])
        sl_cap = slot_by_effect.get(eff)

        # Fast path: trace was already certified against hardware render_hashes and cached.
        if (
            reuse_validation
            and meta.get("workload_id")
            and meta.get("traced_frames")
            and (sl_cap is not None or meta.get("anchor_peak_us") is not None)
        ):
            wl_id = str(meta["workload_id"])
            traced_set = {int(f) for f in meta["traced_frames"]}
            trace_obj: lr.TraceRecord | None = None
        else:
            trace_obj = at.read_trace_record(trace_file)
            wl_id = trace_obj.workload_id
            if recheck or (trace_obj.windows and not payloads.is_valid_ordered_trace(trace_obj)):
                trace_obj, meta = _certify_trace(
                    trace_obj, meta, _observation(device_obs_map, wl_id, eff), ref_placement, ctx.model,
                    recheck=recheck, render_hash_code=None if supplied_check(eff, meta) else render_hash_code,
                    store=partial(store_trace, eff),
                )
            traced_set = {w.frame for w in trace_obj.windows}

        obs = _observation(device_obs_map, wl_id, eff) or {}
        pred_name = lq.slot_predecessor(roster, slot_idx)
        context = _coverage_slot(sl_cap) if sl_cap else _external_slot(obs, slot_idx, pred_name)
        timings = context["timings"]
        if sl_cap is not None:
            _refresh_trace_anchors(meta, {str(f): sl_cap.frames_by_number.get(f) for f in traced_set})
        elif reuse_validation and timings:
            _refresh_trace_anchors(meta, timings)

        floors_out[wl_id] = dict(meta.get("floor", {}))

        anchor_peak_us: float | None = None
        untraced_peak_us: float | None = None
        ctrl_peaks: dict[str, float] = {}
        if sl_cap is not None and sl_cap.frames_by_number:
            pred_name = sl_cap.observed_predecessor
            anchor_peak_us = float(max(sl_cap.frames_by_number.values()))
            untraced_peak_us = cov.untraced_peak(sl_cap.frames_by_number, traced_set)
            ctrl_peaks = dict.fromkeys(lq.PLACEMENT_CONTROLS, anchor_peak_us)
        elif meta.get("anchor_peak_us") is not None:
            anchor_peak_us = float(meta["anchor_peak_us"])
        elif trace_obj is not None:
            anchor_peak_us = payloads.anchor_peak(payloads.frame_anchors(trace_obj))

        if not sl_cap and timings:
            pred_name = context["predecessor"]
            anchor_peak_us = max(timings.values())
            untraced_peak_us = cov.untraced_peak(timings, traced_set)
        stage.setdefault("slots", {})[wl_id] = context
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
                "certified_frames": sorted(traced_set) if meta.get("validated") else [],
                "anchor_peak_us": anchor_peak_us,
                "untraced_anchor_peak_us": untraced_peak_us,
                "control_peaks_us": ctrl_peaks,
            }
        )

    fl.write_json(state_dir / lc.TRACES_INDEX, {"workloads": index_entries})
    return collected_workloads, _write_floors(state_dir, floors_out, config.min_gain_us)


def _trace_stage(
    ctx: PassContext,
    *,
    checkpoint: dict[str, Any],
    reset_stages_if_changed: Callable[[str, str], None],
    shipping_baseline_runs: Callable[[], list[lcap.HardwareRun]],
    image_digest: str,
    model_digest: str,
) -> list[ls.SearchWorkload] | PipelineOutcome:
    """Restore or collect trace workloads and checkpoint their floors, blocking if none validate."""
    config, build_audit, state_dir = ctx.config, ctx.build_audit, ctx.state_dir
    recorded = checkpoint["stages"]["traces_and_floors"]
    if not config.dry_run and (recorded.get("baseline_deferred") or recorded.get("baseline_unread")):
        checkpoint["stages"]["traces_and_floors"] = {"status": "pending"}
    if config.profile_path is not None and not config.profile_path.exists():
        raise FileNotFoundError(f"--profile path not found: {config.profile_path}")
    supplied_workloads = ctx.hooks.workloads_override
    if supplied_workloads is None and config.traces_path is not None:
        if not config.traces_path.exists():
            raise FileNotFoundError(f"--traces path not found: {config.traces_path}")
        supplied_workloads = load_workloads_from_path(config.traces_path)
        _require_trace_image(supplied_workloads, build_audit.image_record.elf_sha256)
    trace_key = lc.digest(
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
            "unicorn": unicorn_identity(),
            "code": lc.code_digest((*TRACE_CODE, *FLOOR_CODE)),
            "render_hash_code": lc.code_digest(RENDER_HASH_CODE),
        }
    )
    reset_stages_if_changed("traces_and_floors", trace_key)
    st3 = checkpoint["stages"]["traces_and_floors"]
    if (
        not config.dry_run
        and "baseline" in st3
        and st3["baseline"] != _control_identity({"reference": shipping_baseline_runs()})
    ):
        print("traces_and_floors: the baseline sweep changed, so its peaks are read again", file=ctx.out)
        del st3["key"]
        reset_stages_if_changed("traces_and_floors", trace_key)
        st3 = checkpoint["stages"]["traces_and_floors"]
    traced_effects = st3.get("traced_effects", {})
    if traced_effects and (
        not (state_dir / lc.TRACES_INDEX).is_file()
        or any(not Path(meta["trace_path"]).is_file() for meta in traced_effects.values())
    ):
        st3["status"] = "pending"
    run_stage3 = st3.get("status") != "done"
    if run_stage3:
        st3["status"] = "in_progress"
        ctx.save_cp()

    untraced_reason = ""
    if run_stage3 and supplied_workloads is None and ctx.hooks.trace_effect_fn is None:
        elf = qp.artifact_path(build_audit.image_dir, "elf")
        if not at.unicorn_available():
            untraced_reason = at.UNICORN_MISSING
        elif not elf.is_file():
            untraced_reason = f"missing {elf}"
    use_auto_trace = run_stage3 and supplied_workloads is None and not untraced_reason
    if use_auto_trace:
        workloads, skipped_below_floor = _auto_trace_workloads(
            ctx,
            stage=st3,
            shipping_baseline_runs=shipping_baseline_runs,
        )
    elif supplied_workloads is not None:
        workloads = list(supplied_workloads)
    else:
        workloads = load_workloads_from_path(state_dir / "traces")
        if untraced_reason and workloads:
            print(f"traces_and_floors: reusing {state_dir / 'traces'}, because {untraced_reason}", file=ctx.out)
            _require_trace_image(workloads, build_audit.image_record.elf_sha256)

    if run_stage3:
        compact_traces_dir = ctx.cache.compact_traces
        failures = _validation_failures(st3.get("traced_effects", {}))
        valid_workloads = [
            wl for wl in workloads if _is_valid_ordered_workload(wl, compact_traces_dir)
        ]
        if not valid_workloads:
            target_missing = list(build_audit.affected or build_audit.image_record.playlist)
            traced_n = len(st3.get("traced_effects", {}))
            if failures:
                reason = "device validation failed for " + "; ".join(
                    f"{wid} ({why})" for wid, why in sorted(failures.items())
                )
            elif traced_n > 0:
                reason = (
                    f"captured shipping Unicorn traces and Belady floors for {traced_n} effects; "
                    f"supply --device-observations with control-flow/render checks to validate before search"
                )
            else:
                reason = "no validated shipping ordered traces available for current image"
                if untraced_reason:
                    reason += f": {untraced_reason}"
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
            ctx.save_cp()
            print(f"traces_and_floors blocked: {reason}", file=ctx.out)
            print(ctx.cache.summary(), file=ctx.out)
            return ctx.outcome(EXIT_BLOCKED, "blocked")

        if not use_auto_trace:
            skipped_below_floor = _supplied_trace_floors(
                config, build_audit, ctx.model, state_dir, valid_workloads, compact_traces_dir
            )
        valid_ids = {wl.workload_id for wl in valid_workloads}
        unvalidated = [wl.workload_id for wl in workloads if wl.workload_id not in valid_ids]
        if unvalidated:
            named = (f"{wid} ({failures[wid]})" if wid in failures else wid for wid in unvalidated)
            print(f"traces_and_floors: no validated trace for {', '.join(named)}", file=ctx.out)
        st3.update(
            {
                "status": "done",
                "traced_count": len(workloads),
                "validated_count": len(valid_workloads),
                "missing_workloads": unvalidated,
                "skipped_below_floor_workloads": skipped_below_floor,
            }
        )
        checkpoint["status"] = "in_progress"
        ctx.save_cp()

    return workloads


def _search_stage(
    ctx: PassContext,
    *,
    checkpoint: dict[str, Any],
    reset_stages_if_changed: Callable[[str, str], None],
    workloads: Sequence[ls.SearchWorkload],
    image_digest: str,
    model_digest: str,
    margin: float | None,
) -> dict[str, Any]:
    """Restore or run the search and checkpoint its shortlist."""
    config, build_audit, state_dir = ctx.config, ctx.build_audit, ctx.state_dir
    cache = ctx.cache
    st3 = checkpoint["stages"]["traces_and_floors"]
    base_rec = build_audit.image_record
    incumbent = dict(base_rec.recipe) if base_rec.recipe else None
    candidate_log = guard_output_path(config.candidate_log_path or state_dir / lc.CANDIDATE_LOG)
    search_material: dict[str, Any] = {
        "coverage_revision": st3.get("coverage_revision", ""),
        "coverage_elites": st3.get("coverage_elites", []),
        "image": image_digest,
        "workloads": _workloads_material(workloads),
        "model": model_digest,
        **_search_options(config),
        "minimum_margin_us": margin,
        "incumbent": incumbent,
    }
    reset_stages_if_changed("search", lc.digest({**search_material, "candidate_log": str(candidate_log.resolve())}))
    st4 = checkpoint["stages"]["search"]
    shortlist_meta_path = state_dir / SHORTLIST_FILE
    if st4.get("status") == "done" and shortlist_meta_path.is_file() and candidate_log.is_file():
        sl_meta = load_json(shortlist_meta_path)
    else:
        st4["status"] = "in_progress"
        ctx.save_cp()
        ref_loader = ctx.hooks.load_reference_state_fn or _default_load_reference_state
        ref_state = ref_loader(build_audit, config)
        search_key = cache.key(
            "search", {**search_material, "reference_state": lref.reference_state_material(ref_state)}
        )
        search_payload = cache.get("search", search_key) if "trg" not in cache.bypass else None
        cached_log = cache.entry_dir("search", search_key) / lc.CANDIDATE_LOG
        if search_payload is not None and cached_log.is_file():
            telemetry.restore_journal(cached_log, candidate_log)
            search_payload["trial_record"]["candidate_log"] = str(candidate_log)
        else:
            replace_entry = "trg" in cache.bypass or search_payload is not None
            floors_path = state_dir / FLOORS_FILE
            pre_floors = (
                load_json(floors_path).get("floors")
                if floors_path.is_file()
                else None
            )
            search_res = ls.run_layout_search(
                ref_state,
                workloads,
                model=ctx.model,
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
                checkpoint_path=state_dir / lc.SEARCH_CHECKPOINT,
                trace_cache_dir=cache.compact_traces,
                progress_stream=ctx.out,
                precomputed_floors=pre_floors,
                workers=config.workers,
                allow_gated=config.allow_gated,
                solver=config.solver,
                search_variant=config.search_variant,
                candidate_log_path=candidate_log,
                coverage_revision=st3.get("coverage_revision", ""),
                elite_recipes=(*config.elite_recipes, *st3.get("coverage_elites", ()))
                if ls.SEARCH_VARIANTS[config.search_variant].population else config.elite_recipes,
                indexed_replay=config.indexed_replay,
                minimum_margin_us=margin,
                max_added_padding_bytes=config.max_added_padding_bytes,
                cpsat_time_limit_s=config.cpsat_time_limit_s,
                max_episodes_per_window=config.max_episodes_per_window,
                cache=cache,
                incumbent_placement=lm.incumbent_placement(build_audit.manifest),
                hex_sha256=base_rec.hex_sha256,
                manifest_sha256=base_rec.manifest_sha256,
                flash_bytes=fl.flash_bytes(build_audit.manifest),
            )
            search_payload = payloads.search_payload(search_res, ref_state)
            cache.put(
                "search", search_key, search_payload, files={lc.CANDIDATE_LOG: candidate_log},
                replace=replace_entry,
            )
        sl_meta = _write_search_outputs(state_dir, search_payload)
        st4.update(
            {
                "status": "done",
                "decision": sl_meta["decision"],
                "shortlist_ids": [e["candidate_id"] for e in sl_meta["candidates"]],
                "trial_record_path": str(state_dir / lc.TRIAL_RECORD),
                "search_key": search_key,
            }
        )
        ctx.save_cp()
    return sl_meta


def _relink_finalists(
    ctx: PassContext,
    *,
    stage: dict[str, Any],
    sl_meta: Mapping[str, Any],
    workloads: Sequence[ls.SearchWorkload],
    margin: float | None,
) -> list[lq.ShortlistFinalist]:
    """Checkpoint each relink and return the finalists eligible for device selection."""
    config, build_audit, state_dir = ctx.config, ctx.build_audit, ctx.state_dir
    cache = ctx.cache
    base_rec = build_audit.image_record
    shortlist_entries = sl_meta.get("candidates", ())
    extra_placement = lm.placement_from_json(sl_meta["extra_placement"])
    cold_selectors_for_verify = tuple(str(s) for s in sl_meta.get("cold_selectors", ()))

    if stage.get("status") != "done":
        stage["status"] = "in_progress"
        stage["total_finalists"] = len(shortlist_entries)
        relinked_map: dict[str, dict[str, Any]] = dict(stage.get("relinked_finalists", {}))
        stage["relinked_finalists"] = relinked_map
        ctx.save_cp()
        relink_code = lc.code_digest(RELINK_CODE)
        relinker_id = "hook" if ctx.hooks.relink_fn is not None else "pio"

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

            predicted_placement = lm.placement_from_json(entry.get("predicted_placement", {}))
            cached_relink = cache.get("relink", rkey)
            if cached_relink is not None:
                art = _restore_relink(
                    cache.entry_dir("relink", rkey), cached_relink, cand_id, build_audit, state_dir
                )
            else:
                if ctx.hooks.relink_fn is not None:
                    art = ctx.hooks.relink_fn(cand_id, recipe, build_audit, state_dir)
                else:
                    art = _default_relink_finalist(
                        cand_id, recipe, build_audit, state_dir, config.compiler, config.repo_root
                    )
                if art.failure_note is None:
                    image_files = (
                        {"image": art.image_dir}
                        if art.image_dir is not None and qp.artifact_path(art.image_dir, "hex").is_file()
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
                model=ctx.model,
                cold_selectors=() if recipe["schema"] == 2 else cold_selectors_for_verify,
                schema2_extra_placement=extra_placement if recipe["schema"] == 2 else None,
                minimum_margin_us=margin,
                trace_cache_dir=cache.compact_traces,
                objective=config.objective,
            )
            if art.failure_note is not None:
                ver = replace(
                    ver, passed=False, reasons=(*ver.reasons, art.failure_note), shortlist_finalist=None,
                )
            relinked_map[cand_id] = {
                "completed": art.failure_note is None,
                "relink_key": rkey,
                "passed": ver.passed,
                "recomputed_floors": {wid: asdict(floor) for wid, floor in ver.recomputed_floors.items()},
                "reasons": list(ver.reasons),
                "finalist_hex_sha256": art.finalist_image.hex_sha256,
                "shortlist_finalist": (
                    ver.shortlist_finalist.to_dict()
                    if ver.shortlist_finalist is not None
                    else None
                ),
            }
            ctx.save_cp()

        if all(relinked_map[str(entry["candidate_id"])]["completed"] for entry in shortlist_entries):
            stage["status"] = "done"
        ctx.save_cp()

    verified_finalists: list[lq.ShortlistFinalist] = []
    for entry in shortlist_entries:
        rec = stage.get("relinked_finalists", {}).get(entry["candidate_id"], {})
        if rec.get("passed") and rec.get("shortlist_finalist") is not None:
            verified_finalists.append(lq.ShortlistFinalist.from_dict(rec["shortlist_finalist"]))

    qualification = layout_relink.relink_qualification(
        {entry["candidate_id"]: stage.get("relinked_finalists", {}).get(entry["candidate_id"], {})
         for entry in shortlist_entries},
        build_audit.manifest,
        workloads,
        expected_finalists=len(shortlist_entries),
    )
    stage["qualification"] = qualification
    ctx.save_cp()
    if (shortlist_entries and set(base_rec.playlist) <= {wl.effect for wl in workloads}
            and qualification["status"] != "pass"):
        print(f"Relink qualification incomplete: {qualification['reasons']}", file=ctx.out)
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
    declared = {workload.workload_id for workload in policy.workloads}
    rows: list[dict[str, Any]] = []
    for finalist in finalists:
        ordered = [wid for wid in finalist.ordered_workloads(targets) if wid in declared]
        for item in lq.plan_measurements(
            policy, roster=roster, boards=ports, high_risk_workloads=ordered,
        ):
            if item.workload_id not in ordered:
                continue
            row = {"candidate_id": finalist.candidate_id, **item.to_dict()}
            # The control sweep decides which board measures an effect.
            del row["board_serial"]
            if policy.repeat_count == 1:
                del row["image_order"]
            rows.append(row)
    return rows


def _select_on_device(
    ctx: PassContext,
    *,
    stage: dict[str, Any],
    policy: lq.EvaluationPolicy,
    finalists_to_measure: Sequence[lq.ShortlistFinalist],
    control_runs: Mapping[str, Sequence[lcap.HardwareRun]],
    capture_code: str,
    measurer_id: str,
    calibration_digests: frozenset[str],
    eligible_boards: frozenset[str],
    margin: float | None,
) -> None:
    """Checkpoint device captures and select a finalist against the controls."""
    config, build_audit, state_dir = ctx.config, ctx.build_audit, ctx.state_dir
    cache = ctx.cache
    roster = tuple(build_audit.image_record.playlist)
    report = ctx.model.calibration_report or {}
    stage["status"] = "in_progress"
    saved_captures: dict[str, dict[str, Any]] = dict(stage.get("captures", {}))
    stage["captures"] = saved_captures
    ctx.save_cp()

    ledger = lq.CaptureLedger.load(ctx.ledger_path)
    port_by_effect: dict[str, str] = {}
    used_real_boards = False
    ledger.register_runs((), control_runs)
    ledger.save(ctx.ledger_path)
    for run in control_runs.get("reference", ()):
        if run.port:
            for slot in run.slots:
                port_by_effect[slot.effect] = run.port

    measure_seq = 0
    control_ids = _control_identity(control_runs)

    def checkpointed_provider(
        finalist: lq.ShortlistFinalist,
        workload: lq.ProtectedWorkload,
    ) -> tuple[list[lcap.HardwareRun], dict[str, list[lcap.HardwareRun]]]:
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
        reused = cache.get("captures", capture_key, max_age_s=config.max_capture_age_s)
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
            ctx.save_cp()
            reused_cand, reused_ctrl = _deserialize_capture(reused)
            ledger.register_runs(reused_cand, reused_ctrl)
            ledger.save(ctx.ledger_path)
            print(f"device_select: reused cached capture for {cap_key}", file=ctx.out)
            return reused_cand, reused_ctrl

        if ctx.hooks.measure_workload_fn is not None:
            provided = ctx.hooks.measure_workload_fn(finalist, workload, build_audit, state_dir)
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
        cand_runs, extra_ctrl = lq.unpack_measurement(provided)
        ledger.register_runs(cand_runs, extra_ctrl)
        ledger.save(ctx.ledger_path)

        saved_captures[cap_key] = {
            "candidate_runs": [r.to_dict() for r in cand_runs],
            "extra_controls": {
                k: [r.to_dict() for r in v]
                for k, v in extra_ctrl.items()
            },
        }
        ctx.save_cp()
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
            repeatability_us=float(report.get("repeatability_p95_us", 0.0)) if ctx.model.calibrated else 0.0,
            device_budget_minutes=config.device_budget_minutes,
            objective=config.objective,
        )
    finally:
        if used_real_boards:
            _restore_baseline_boards(build_audit, config.ports, config.repo_root)
    ledger.save(ctx.ledger_path)

    selection_payload = selection.to_dict()
    if not policy.target_min_gains_us:
        selection_payload["reason"] = NO_GAIN_TARGET_REASON
    fl.write_json(state_dir / SELECTION_REPORT_FILE, selection_payload)
    stage.update(
        {
            "status": "done",
            "winner_id": selection.winner_id,
            "winner_hex_sha256": selection.winner_hex_sha256,
            "retain_incumbent": selection.retain_incumbent,
            "budget_exhausted": selection.budget_exhausted,
            "policy_issues": list(selection.policy_issues),
            "trial_statuses": [trial.status for trial in selection.trials],
            "selection_report_path": str(state_dir / SELECTION_REPORT_FILE),
        }
    )
    ctx.save_cp()


def _supplied_trace_floors(
    config: PipelineConfig,
    build_audit: BuildAuditResult,
    model: lr.ModelRecord,
    state_dir: Path,
    workloads: Sequence[ls.SearchWorkload],
    compact_dir: Path,
) -> list[str]:
    """Write `floors.json` for supplied or reloaded traces; return the workloads below the minimum gain."""
    ref_placement = lm.incumbent_placement(build_audit.manifest)
    active_policy = model.active_policy
    upper_cost = model.upper_refill_cost_us()
    floors_out = {}

    for wl in workloads:
        trace_for_floor = cov.read_trace(wl)
        lr.transfer_trace(
            trace_for_floor,
            build_audit.manifest,
            build_audit.manifest,
            recipe_status=build_audit.image_record.recipe_status,
        )
        floors_out[wl.workload_id] = lm.trace_floor(
            trace_for_floor,
            ref_placement,
            active_policy,
            upper_cost,
            warmup_lines=ls.physical_warmup(wl, ref_placement, compact_dir),
        )
        del trace_for_floor
    return _write_floors(state_dir, floors_out, config.min_gain_us)


def _reset_stage_files(config: PipelineConfig, state_dir: Path) -> None:
    """Remove previous reports and traces unless a supplied input would be lost."""
    reports = [state_dir / name for name in RESET_FILES]
    traces = state_dir / "traces"
    for option, path in (
        ("--traces", config.traces_path),
        ("--device-observations", config.device_observations_path),
    ):
        if path is None:
            continue
        if any(p in reports or p.is_relative_to(traces) for p in (path.absolute(), path.resolve())):
            raise ValueError(f"{option} input would be deleted by reset: {path}")
    for report in reports:
        report.unlink(missing_ok=True)
    if traces.is_dir():
        shutil.rmtree(traces, ignore_errors=True)


def _run_pipeline_pass(
    config: PipelineConfig,
    *,
    baseline_memo: dict[Path, list[lcap.HardwareRun]],
    hooks: PipelineHooks | None,
    stream: Any | None,
) -> PipelineOutcome:
    """Execute or resume the 7-stage checkpointed Phantasm layout optimization workflow."""
    out = stream if stream is not None else sys.stdout
    active_hooks = hooks or PipelineHooks()
    git_fn = active_hooks.git_state_fn or _default_git_state
    current_tree, current_commit = git_fn(config.repo_root)
    state_dir = _resolve_state_dir(config, current_tree)
    checkpoint_path = state_dir / CHECKPOINT_FILE
    ledger_path = state_dir.parent / CAPTURE_LEDGER_FILE

    def source_changed(cp: Mapping[str, Any]) -> bool:
        return cp.get("source_tree") != current_tree or cp.get("source_commit") != current_commit

    if config.status_only:
        if checkpoint_path.is_file():
            cp = load_json(checkpoint_path)
            if source_changed(cp):
                cp["status"] = "superseded"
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
        if source_changed(checkpoint):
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
        if fresh_run:
            _reset_stage_files(config, state_dir)
        checkpoint = _empty_checkpoint(current_tree, current_commit)
        fl.write_json(checkpoint_path, checkpoint)

    def reset_from(name: str) -> None:
        """Mark stage `name` and every later one pending and discard the published decision."""
        for later in PIPELINE_STAGES[PIPELINE_STAGES.index(name) :]:
            checkpoint["stages"][later] = {"status": "pending"}
        checkpoint["status"] = "in_progress"
        for decision_file in DECISION_FILES:
            (state_dir / decision_file).unlink(missing_ok=True)

    if config.from_stage is not None:
        if config.from_stage not in PIPELINE_STAGES:
            raise ValueError(f"unknown stage: {config.from_stage!r}")
        reset_from(config.from_stage)
        # Only the first pass names a stage, so later passes keep the rounds it commits.
        if cache.bypass & {"traces", "render_hashes"}:
            (state_dir / lc.COVERAGE_FILE).unlink(missing_ok=True)
        fl.write_json(checkpoint_path, checkpoint)

    def save_cp() -> None:
        fl.write_json(checkpoint_path, checkpoint)

    def reset_stages_if_changed(name: str, key: str) -> None:
        """Record `key` for stage `name`; a changed key resets it and every later stage."""
        if checkpoint["stages"][name].get("key") == key:
            return
        reset_from(name)
        checkpoint["stages"][name]["key"] = key
        save_cp()

    # Stage 1: model_params
    config, model = _model_stage(config, state_dir, checkpoint, save_cp)
    model_digest = lr.record_digest(model)
    margin = ls.effective_margin(model, config.minimum_margin_us)
    calibration_digests = layout_calibration.evidence_digests(model)
    report = model.calibration_report or {}
    eligible_boards = frozenset(report.get("boards", ())) if model.calibrated else frozenset()

    # Stage 2: build_and_audit (fw_cache reuses the image; only its inputs are compared here)
    build_audit = _build_stage(config, state_dir, checkpoint, save_cp, active_hooks)
    ctx = PassContext(
        config=config,
        build_audit=build_audit,
        model=model,
        state_dir=state_dir,
        checkpoint_path=checkpoint_path,
        ledger_path=ledger_path,
        hooks=active_hooks,
        cache=cache,
        save_cp=save_cp,
        out=out,
    )

    roster = tuple(build_audit.image_record.playlist)
    image_digest = _image_digest(build_audit)
    base_rec = build_audit.image_record
    capture_code = lc.code_digest(CAPTURE_CODE)
    baseline_root = cache.entry_dir(
        "baseline", cache.key("baseline", {"hex": base_rec.hex_sha256, "code": capture_code})
    )

    def shipping_baseline_runs() -> list[lcap.HardwareRun]:
        if baseline_root not in baseline_memo:
            baseline_memo[baseline_root] = _default_baseline_runs(
                build_audit,
                baseline_root,
                config.ports,
                roster,
                profile_path=config.profile_path,
                force_fresh="baseline" in cache.bypass,
                max_age_s=config.max_capture_age_s,
            )
        return baseline_memo[baseline_root]

    # Stage 3: traces_and_floors (checkpointed per effect, traces cached by image and frames)
    workloads = _trace_stage(
        ctx,
        checkpoint=checkpoint,
        reset_stages_if_changed=reset_stages_if_changed,
        shipping_baseline_runs=shipping_baseline_runs,
        image_digest=image_digest,
        model_digest=model_digest,
    )
    if isinstance(workloads, PipelineOutcome):
        return workloads
    st3 = checkpoint["stages"]["traces_and_floors"]
    if policy is None:
        policy = _build_default_policy(config, roster, workloads)
    if config.adaptive_coverage:
        coverage, workloads = _start_coverage(
            config, st3, policy, workloads, build_audit, model, state_dir,
            trace_cache_dir=cache.compact_traces,
        )
        if coverage["status"] == "incomplete" and config.coverage_rounds > coverage["round_limit"]:
            coverage["status"] = "new"
        if coverage["status"] == "expand":
            _expand_coverage(
                config, active_hooks, state_dir, build_audit, workloads, model, coverage, out,
                trace_cache_dir=cache.compact_traces,
            )
            return ctx.outcome(EXIT_OK, "expanding")
    baseline_path = (state_dir if config.state_dir else state_dir.parent) / BASELINE_LEDGER_FILE
    control_runs: dict[str, list[lcap.HardwareRun]] = {}
    if not config.dry_run:
        if active_hooks.control_runs_fn is not None:
            raw_controls = active_hooks.control_runs_fn(build_audit, policy)
            control_runs = {name: list(runs) for name, runs in raw_controls.items()}
        else:
            baseline_runs = shipping_baseline_runs()
            control_runs = dict.fromkeys(lq.PLACEMENT_CONTROLS, baseline_runs)
        if config.policy_path is None:
            policy = _protect_untraced_effects(
                policy, roster, control_runs.get("reference", ()), config.objective
            )
    ledger_policy = policy
    if st3.get("baseline_unread"):
        observed = {
            wid for wid, slot in st3["slots"].items() if slot["observed"] and slot["timings"]
        }
        ledger_policy = replace(policy, workloads=tuple(w for w in policy.workloads if w.workload_id in observed))
    fixed = None if st3.get("baseline_deferred") else _fixed_ledger(
        baseline_path, ledger_policy, control_runs.get("fixed_baseline", control_runs.get("reference", ()))
    )
    if fixed is not None:
        control_runs["fixed_baseline"] = list(fixed.fixed_baseline_runs())
    policy, workloads = _protected_search_inputs(
        config, policy, workloads, fixed, st3["skipped_below_floor_workloads"], st3["missing_workloads"]
    )

    # Stage 4: search
    sl_meta = _search_stage(
        ctx,
        checkpoint=checkpoint,
        reset_stages_if_changed=reset_stages_if_changed,
        workloads=workloads,
        image_digest=image_digest,
        model_digest=model_digest,
        margin=margin,
    )
    shortlist_entries = list(sl_meta.get("candidates", ()))
    if config.adaptive_coverage:
        status = _advance_coverage(
            config, active_hooks, state_dir, build_audit, workloads, model, coverage, shortlist_entries, out,
            trace_cache_dir=cache.compact_traces,
        )
        st3["coverage_status"] = status
        if status != "converged":
            blocked = status == "incomplete"
            checkpoint["status"] = "blocked" if blocked else "expanding"
            msg = f"Adaptive trace coverage {status}, round {coverage['rounds']}"
            if blocked:
                msg += f". Direct measurement required. See {lc.COVERAGE_FILE}"
            print(msg, file=out)
            save_cp()
            return ctx.outcome(EXIT_BLOCKED if blocked else EXIT_OK, checkpoint["status"])
        save_cp()

    # Stage 5: relink_finalists (checkpointed per finalist, relinks cached by base image and recipe)
    reset_stages_if_changed(
        "relink_finalists",
        lc.digest({
            "search": checkpoint["stages"]["search"].get("key"),
            "compiler": config.compiler,
            "verification": lc.code_digest(("layout_relink.py", "layout_qualify.py", *RELINK_CODE)),
        }),
    )
    st5 = checkpoint["stages"]["relink_finalists"]
    verified_finalists = _relink_finalists(
        ctx,
        stage=st5,
        sl_meta=sl_meta,
        workloads=workloads,
        margin=margin,
    )

    # Stage 6: device_select (checkpointed per finalist/workload capture + persistent ledger)
    measurer_id = "hook" if active_hooks.measure_workload_fn is not None else "profile_one_with_predecessor"
    no_gain_target = not policy.target_min_gains_us
    finalists_to_measure = () if no_gain_target else verified_finalists
    if not config.dry_run:
        reset_stages_if_changed(
            "device_select",
            lc.digest(
                {
                    "finalists": [f.to_dict() for f in verified_finalists],
                    "model": model_digest,
                    "minimum_margin_us": margin,
                    "policy": policy.policy_digest(),
                    "controls": _control_identity(control_runs),
                    "image": image_digest,
                    "ports": list(config.ports),
                    "budget_minutes": config.device_budget_minutes,
                    "measurer": measurer_id,
                    "code": capture_code,
                }
            ),
        )
    st6 = checkpoint["stages"]["device_select"]
    if config.dry_run:
        schedule = _planned_captures(policy, finalists_to_measure, roster=roster, ports=config.ports)
        schedule_path = state_dir / SCHEDULE_FILE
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
            ctx,
            stage=st6,
            policy=policy,
            finalists_to_measure=finalists_to_measure,
            control_runs=control_runs,
            capture_code=capture_code,
            measurer_id=measurer_id,
            calibration_digests=calibration_digests,
            eligible_boards=eligible_boards,
            margin=margin,
        )

    # Stage 7: qualify_and_recommend
    st7 = checkpoint["stages"]["qualify_and_recommend"]
    recommendation_path = state_dir / RECOMMENDATION_FILE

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
        return ctx.outcome(EXIT_OK, "dry_run_ready", recommendation_path=recommendation_path)

    return _qualify_and_recommend(
        ctx,
        checkpoint=checkpoint,
        policy=policy,
        shortlist_entries=shortlist_entries,
        verified_finalists=verified_finalists,
        control_runs=control_runs,
        recommendation_path=recommendation_path,
        git_fn=git_fn,
        calibration_digests=calibration_digests,
        eligible_boards=eligible_boards,
        margin=margin,
    )


def _qualify_and_recommend(
    ctx: PassContext,
    *,
    checkpoint: dict[str, Any],
    policy: lq.EvaluationPolicy,
    shortlist_entries: Sequence[Mapping[str, Any]],
    verified_finalists: Sequence[lq.ShortlistFinalist],
    control_runs: Mapping[str, Sequence[lcap.HardwareRun]],
    recommendation_path: Path,
    git_fn: Callable[[Path], tuple[str, str]],
    calibration_digests: frozenset[str],
    eligible_boards: frozenset[str],
    margin: float | None,
) -> PipelineOutcome:
    """Qualify the selected image on fresh captures and publish the decision."""
    config, build_audit, state_dir = ctx.config, ctx.build_audit, ctx.state_dir
    st5 = checkpoint["stages"]["relink_finalists"]
    st6 = checkpoint["stages"]["device_select"]
    st7 = checkpoint["stages"]["qualify_and_recommend"]
    roster = tuple(build_audit.image_record.playlist)
    winner_recipe_path: Path | None = None

    if st7.get("status") != "done" or st7.get("decision_status") == "superseded":
        for decision_file in DECISION_FILES:
            (state_dir / decision_file).unlink(missing_ok=True)
        checkpoint["status"] = "in_progress"
        st7.pop("decision_status", None)
        st7["status"] = "in_progress"
        ctx.save_cp()
        winner_id = st6.get("winner_id")
        winner_finalist = next((f for f in verified_finalists if f.candidate_id == winner_id), None)

        if winner_finalist is None or st6.get("retain_incumbent", True):
            recommendation: dict[str, Any] = {
                "status": "retain_incumbent",
                "recommend": False,
                "preserve_baseline": True,
            }
            if not policy.target_min_gains_us:
                recommendation["reason"] = NO_GAIN_TARGET_REASON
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
            ctx.save_cp()
            print(ctx.cache.summary(), file=ctx.out)
            return ctx.outcome(EXIT_OK, "done", recommendation_path=recommendation_path)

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
        attempt_num, evidence_dir = _next_attempt(
            state_dir / "acceptance", int(st7.get("attempt_count", 0)) + 1
        )
        build_dir = evidence_dir.with_name(f"{evidence_dir.name}_build")
        st7["attempt_count"] = attempt_num
        evidence_dir.parent.mkdir(parents=True, exist_ok=True)
        ctx.save_cp()

        used_real_boards = False
        try:
            if ctx.hooks.qualify_fn is not None:
                evidence_dir.mkdir(parents=True, exist_ok=True)
                qual_art = ctx.hooks.qualify_fn(challenge, build_audit, evidence_dir, config.ports)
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
                if clean.failure_note is not None:
                    raise RuntimeError(f"clean qualification build failed: {clean.failure_note}")
                if not (
                    clean.image_dir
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
        fl.write_json(state_dir / REGRESSION_REPORT_FILE, reg_report.to_dict())
        ledger = lq.CaptureLedger.load(ctx.ledger_path)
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
            calibration_digests=calibration_digests,
            eligible_boards=eligible_boards,
            minimum_margin_us=margin,
            candidate_runs=qual_art.candidate_runs if used_real_boards else None,
            fresh_controls=qual_art.control_runs if used_real_boards else None,
        )
        # Record acceptance captures as consumed.
        ledger.register_runs(qual_art.candidate_runs, qual_art.control_runs)
        ledger.save(ctx.ledger_path)

        fl.write_json(recommendation_path, {**decision.to_dict(), "winner_id": winner_finalist.candidate_id})

        if decision.recommend and decision.winner_recipe is not None:
            winner_recipe_path = state_dir / WINNER_RECIPE_FILE
            fl.write_json(winner_recipe_path, lq.thaw_json_value(decision.winner_recipe))
            print(
                f"RECOMMENDED winner `{winner_finalist.candidate_id}` "
                f"(hex={decision.winner_hex_sha256}).\n"
                f"Review {recommendation_path} and copy explicitly when ready:\n"
                f"  cp {winner_recipe_path} {SHIPPING_RECIPE_NAME}",
                file=ctx.out,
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
        ctx.save_cp()
    else:
        raw_winner = st7.get("winner_recipe_path")
        winner_recipe_path = Path(raw_winner) if raw_winner else None

    print(ctx.cache.summary(), file=ctx.out)
    return ctx.outcome(
        EXIT_OK,
        str(checkpoint["status"]),
        recommendation_path=recommendation_path if recommendation_path.is_file() else None,
        winner_recipe_path=winner_recipe_path,
    )


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--status", action="store_true", help="Print checkpoint status table and exit")
    parser.add_argument("--dry-run", action="store_true", help="Run offline stages and dry-run hardware staging")
    parser.add_argument("--ports", type=qp.normalize_port, nargs=2, metavar=("P1", "P2"), default=list(DEFAULT_PORTS),
                        help=f"Board ports for paired sweeps, used in numeric order (default {' '.join(DEFAULT_PORTS)})")
    parser.add_argument("--from-stage", choices=PIPELINE_STAGES, default=None,
                        help="Restart at this stage (default resume from checkpoint)")
    parser.add_argument("--reset", action="store_true",
                        help=f"Reset per-run checkpoint (preserves {CAPTURE_LEDGER_FILE} and {BASELINE_LEDGER_FILE})")
    parser.add_argument("--state-dir", type=Path, default=None,
                        help="Checkpoint and report directory (default build/layout_opt/<12-character tree prefix>)")
    parser.add_argument("--image", type=Path, default=None,
                        help="Phantasm firmware directory (default build or reuse the shipping cache entry)")
    parser.add_argument(
        "--baseline-manifest",
        type=Path,
        default=None,
        help=(f"Manifest of an earlier image to compare in {AUDIT_DIFF_FILE}. Limits the reported affected and "
              "missing effects to those that changed, but not the traces, search or schedule."),
    )
    parser.add_argument(
        "--traces",
        type=Path,
        default=None,
        help=("Trace, index or directory to use instead of tracing. Excludes --effects, --trace-frames and "
              "a CSV --profile, and --device-observations unless adaptive coverage is enabled."),
    )
    parser.add_argument(
        "--profile",
        type=Path,
        default=None,
        help=("CSV, serial log or paired-sweep directory. Selects peak frames. "
              "A complete sweep of the same HEX and roster on --ports also supplies the baseline controls, "
              "unless --rebuild baseline or --no-cache requires a fresh sweep."),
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
        help=("Optional subset of playlist effects to trace and optimize (defaults to all effects). "
              "The default policy protects the other effects using the full control sweeps."),
    )
    parser.add_argument(
        "--trace-frames",
        type=int,
        nargs="+",
        default=list(at.DEFAULT_TRACE_FRAMES),
        help=(f"Fallback live frames ({lr.FIRST_LIVE_FRAME} or later) to trace for effects without peaks "
              "from --profile or the live baseline sweep"),
    )
    parser.add_argument("--model", type=Path, default=layout_calibration.DEFAULT_MODEL,
                        help=f"Instruction cache model JSON (default tools/{layout_calibration.DEFAULT_MODEL.name})")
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
        help=("Enable adaptive coverage and sample each interval's peak "
              f"(default {PipelineConfig.coverage_bins}, 0 disables interval sampling)"),
    )
    parser.add_argument(
        "--coverage-rounds", type=int,
        help=f"Expansion rounds allowed with adaptive coverage (default {PipelineConfig.coverage_rounds})",
    )
    parser.add_argument(
        "--coverage-frames", type=int,
        help=("Additional frames per workload and round with adaptive coverage "
              f"(default {PipelineConfig.coverage_frames})"),
    )
    parser.add_argument(
        "--coverage-error-us", type=float,
        help=("Model error allowed for untraced peaks with adaptive coverage "
              f"(default {PipelineConfig.coverage_error_us:g}, a calibrated model can raise it)"),
    )
    parser.add_argument("--policy", type=Path, default=None,
                        help="Workload protection and gain targets JSON (default derive from the playlist and traces)")
    parser.add_argument("--seeds", type=int, nargs="+",
                        help=fl.SEEDS_HELP + " (default 1 2 3, or 1 for the other variants)")
    parser.add_argument("--max-candidates", type=int, default=PipelineConfig.max_candidates,
                        help="Maximum candidate layouts to evaluate per search (default %(default)s)")
    parser.add_argument("--time-limit", type=float, default=None,
                        help="Search time budget in seconds (default no overall limit)")
    parser.add_argument("--min-gain-us", type=float, default=PipelineConfig.min_gain_us,
                        help="Minimum recoverable gain in microseconds for a target (default %(default)g)")
    fl.add_solver_options(parser)
    parser.add_argument("--shortlist-size", type=int, default=PipelineConfig.shortlist_size,
                        help="Maximum finalists to relink (default %(default)s)")
    parser.add_argument(
        "--objective",
        choices=lm.OBJECTIVES,
        default=PipelineConfig.objective,
        help="Candidate ranking objective (default: %(default)s; headroom_value = sum ln(headroom))",
    )
    parser.add_argument(
        "--no-allow-gated",
        action="store_true",
        help="Keep hot-layout gated sections at their reference addresses during Stage 4 search",
    )
    parser.add_argument("--device-budget-minutes", type=float, default=None,
                        help="Board minutes available for finalist selection (default unlimited)")
    parser.add_argument(
        "--workers",
        type=int,
        default=min(8, os.cpu_count() or 1),
        help="Parallel CPU workers for tracing and search (default: up to 8)",
    )
    parser.add_argument("--compiler", default=PipelineConfig.compiler,
                        help="ARM compiler for layout tools (default %(default)s from PATH or PlatformIO)")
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
        default=PipelineConfig.max_capture_age_days,
        help=("Oldest board capture reused from the cache; 0 disables reuse "
              f"(default: {PipelineConfig.max_capture_age_days:g})"),
    )
    return parser


def _check_coverage_options(parser: argparse.ArgumentParser, args: argparse.Namespace) -> None:
    """Reject a coverage budget when no option enables adaptive coverage."""
    if args.adaptive_coverage or args.coverage_phases or args.coverage_failures or args.coverage_bins is not None:
        return
    for name in COVERAGE_BUDGETS:
        if getattr(args, name) is not None:
            parser.error(
                f"--{name.replace('_', '-')} requires --adaptive-coverage, --coverage-bins, "
                "--coverage-phases or --coverage-failures"
            )


def _pipeline_config(args: argparse.Namespace) -> PipelineConfig:
    phases = ls.SEARCH_VARIANTS[args.search_variant]
    seeds = args.seeds or (PipelineConfig.seeds if phases.local else PipelineConfig.seeds[:1])
    fl.check_variant_seeds(args.search_variant, seeds)
    return PipelineConfig(
        repo_root=TOOLS_DIR.parent,
        state_dir=args.state_dir,
        model_path=args.model,
        adaptive_coverage=args.adaptive_coverage or args.coverage_bins is not None,
        coverage_phases=args.coverage_phases,
        coverage_failures=args.coverage_failures,
        coverage_bins=PipelineConfig.coverage_bins if args.coverage_bins is None else args.coverage_bins,
        **{name: value for name in COVERAGE_BUDGETS if (value := getattr(args, name)) is not None},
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
        seeds=tuple(seeds),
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
        workers=args.workers,
        compiler=str(args.compiler),
        cache_dir=args.cache_dir,
        no_cache=bool(args.no_cache),
        rebuild=tuple(args.rebuild),
        max_capture_age_days=float(args.capture_max_age_days),
    )


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    _check_coverage_options(parser, args)
    try:
        config = _pipeline_config(args)
        outcome = run_pipeline(config)
        return outcome.exit_code
    except (ValueError, TypeError, KeyError) as exc:
        print(f"layout_pipeline usage/validation error: {lc.error_message(exc)}", file=sys.stderr)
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
