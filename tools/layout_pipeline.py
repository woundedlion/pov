#!/usr/bin/env python3
# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Checkpointed, restartable orchestrator for Phantasm flash layout optimization."""

from __future__ import annotations

import argparse
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from typing import Any

import armv7m_trace as at
import flash_layout as fl
import hot_layout as hl
import layout_audit
import layout_model as lm
import layout_qualify as lq
import layout_records as lr
import layout_search as ls
import qualify_phantasm as qp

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

SHIPPING_BASELINE_RECIPE = TOOLS_DIR / "phantasm_layout.json"
DEFAULT_MODEL_PATH = TOOLS_DIR / "phantasm_icache_model.json"
DEFAULT_PORTS: tuple[str, str] = ("COM3", "COM4")

EXIT_OK = 0
EXIT_FAILED = 1
EXIT_USAGE = 2
EXIT_BLOCKED = 3
EXIT_SUPERSEDED = 4


def _guard_output_path(path: Path) -> Path:
    resolved = path.resolve()
    if resolved == SHIPPING_BASELINE_RECIPE or (
        resolved.name == "phantasm_layout.json" and resolved.parent.name == "tools"
    ):
        raise ValueError(f"refusing to overwrite shipping baseline recipe: {resolved}")
    return path


def _atomic_write_json(path: Path, payload: Mapping[str, Any]) -> None:
    """Write JSON atomically with fsync and replace; never overwrites shipping baseline."""
    _guard_output_path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = path.with_name(f"{path.name}.tmp.{os.getpid()}")
    encoded = (json.dumps(payload, indent=2, sort_keys=True) + "\n").encode("utf-8")
    try:
        with open(tmp_path, "wb") as handle:
            handle.write(encoded)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(tmp_path, path)
    except Exception:
        if tmp_path.exists():
            try:
                tmp_path.unlink()
            except OSError:
                pass
        raise


def _load_json(path: Path) -> dict[str, Any]:
    data = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(data, dict):
        raise ValueError(f"{path}: expected top-level JSON object")
    return data


def _file_sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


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
        data = _load_json(ledger_path)
        ledger.capture_names.update(str(x) for x in data.get("capture_names", ()))
        ledger.log_sha256s.update(str(x) for x in data.get("log_sha256s", ()))
        ledger.raw_payload_sha256s.update(str(x) for x in data.get("raw_payload_sha256s", ()))
        ledger.receipt_sha256s.update(str(x) for x in data.get("receipt_sha256s", ()))
    return ledger


def _save_capture_ledger(ledger_path: Path, ledger: lq.CaptureLedger) -> None:
    existing = _load_capture_ledger(ledger_path)
    merged_names = sorted(existing.capture_names | ledger.capture_names)
    merged_logs = sorted(existing.log_sha256s | ledger.log_sha256s)
    merged_payloads = sorted(existing.raw_payload_sha256s | ledger.raw_payload_sha256s)
    merged_receipts = sorted(existing.receipt_sha256s | ledger.receipt_sha256s)
    _atomic_write_json(
        ledger_path,
        {
            "schema": 1,
            "capture_names": merged_names,
            "log_sha256s": merged_logs,
            "raw_payload_sha256s": merged_payloads,
            "receipt_sha256s": merged_receipts,
        },
    )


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
    numerical_gates_passed: bool = True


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
    max_candidates: int = 64
    time_limit_s: float | None = None
    min_gain_us: float = 250.0
    shortlist_size: int = 4
    device_budget_minutes: float | None = None
    compiler: str = "arm-none-eabi-gcc"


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


def _default_build_and_audit(config: PipelineConfig, state_dir: Path) -> BuildAuditResult:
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

    fields = layout_audit.cached_image(image_dir, config.repo_root)
    manifest_src = image_dir / "manifest.json"
    manifest_dst = state_dir / "manifest.json"
    if manifest_src.is_file():
        manifest = _load_json(manifest_src)
    else:
        subprocess.run(
            [
                sys.executable,
                str(TOOLS_DIR / "layout_audit.py"),
                "capture",
                str(image_dir),
                "--compiler",
                config.compiler,
                "--output",
                str(manifest_dst),
            ],
            cwd=str(config.repo_root),
            check=True,
        )
        manifest = _load_json(manifest_dst)

    audit_diff: dict[str, Any] | None = None
    affected: tuple[str, ...] = ()
    if config.baseline_manifest is not None:
        before_manifest = _load_json(config.baseline_manifest)
        audit_diff = layout_audit.compare(before_manifest, manifest)
        affected = tuple(str(e) for e in audit_diff.get("affected", ()))
    else:
        affected = tuple(str(e) for e in manifest.get("playlist", ()))

    recipe_data: dict[str, Any] = {}
    if SHIPPING_BASELINE_RECIPE.is_file():
        recipe_data = _load_json(SHIPPING_BASELINE_RECIPE)

    image_record = lr.ImageRecord(
        source_tree=fields["tree"],
        source_commit=fields["commit"],
        toolchain=config.compiler,
        flags=(),
        object_digests={
            sel: str(ent["sha256"])
            for sel, ent in manifest.get("inputs", {}).items()
            if ent.get("sha256")
        },
        playlist=tuple(str(e) for e in manifest["playlist"]),
        recipe=recipe_data,
        recipe_status="applied",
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
    elf_path = build_audit.image_dir / "firmware.elf"
    map_path = build_audit.image_dir / "firmware.map"
    tools = hl.Toolchain.beside(config.compiler)
    program, symbols = hl.load_program(tools, str(elf_path), str(map_path))
    effects = list(build_audit.manifest["playlist"])
    hot_sets = program.hot_sets(effects)
    warm = program.warm(hot_sets, hl.column_range(symbols))
    placeable = {key for hot in hot_sets.values() for _, key in hot.ranked}
    placeable |= {
        s.key
        for s in program.sections
        if s.output == hl.FLASH_OUTPUT
        and s.origin.path != "linker stubs"
        and s.name.startswith((".text.hot", ".text.unlikely"))
    }
    alignments = hl.load_alignments(tools, placeable | set(warm), str(config.repo_root))
    return ls.build_reference_state(program, symbols, effects, alignments)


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
) -> list[lq.HardwareRun]:
    if not directory.is_dir():
        return []
    runs: list[lq.HardwareRun] = []
    for log_path in sorted(directory.glob("full-sweep-*.log")):
        if log_path.name.endswith(".run.log"):
            continue
        try:
            run = lq.parse_hardware_capture(log_path, roster, run_order=len(runs) + 1)
        except Exception:
            continue
        if run.hex_sha256 == expected_hex_sha256:
            runs.append(run)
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
            peaks = {peak_frame}
            if peak_frame > 2:
                peaks.add(peak_frame - 1)
            peak_map[slot.effect] = tuple(sorted(peaks))
    return obs_map, peak_map


def _default_baseline_runs(
    build_audit: BuildAuditResult,
    state_dir: Path,
    ports: tuple[str, str],
    roster: Sequence[str],
    *,
    profile_path: Path | None = None,
) -> list[lq.HardwareRun]:
    """Reuse or capture paired baseline sweeps for the current shipping image."""
    expected_hex = build_audit.image_record.hex_sha256
    baseline_dir = state_dir / "baseline_capture"

    # 1. Reuse already-checkpointed baseline capture for this exact HEX.
    cached = _find_matching_sweep_logs(baseline_dir, expected_hex, roster)
    if cached:
        return cached

    # 2. Reuse --profile if it is a matching-HEX sweep directory or serial log.
    if profile_path is not None:
        if profile_path.is_dir():
            matched = _find_matching_sweep_logs(profile_path, expected_hex, roster)
            if matched:
                return matched
        elif profile_path.is_file() and profile_path.suffix.lower() != ".csv":
            try:
                run = lq.parse_hardware_capture(profile_path, roster, run_order=1)
                if run.hex_sha256 == expected_hex:
                    return [run]
            except Exception:
                pass

    # 3. Capture a fresh paired baseline sweep on both boards.
    build_meta = _build_meta_from_image(
        build_audit.image_dir,
        build_audit.image_record,
        key=f"baseline-{expected_hex[:12]}",
    )
    qp.run_pair(
        baseline_dir,
        list(ports),
        build_audit.image_dir,
        build_meta,
        build_audit.image_record.source_commit,
        dry_run=False,
    )
    return _find_matching_sweep_logs(baseline_dir, expected_hex, roster)


def _default_relink_finalist(
    candidate_id: str,
    recipe: Mapping[str, Any],
    build_audit: BuildAuditResult,
    state_dir: Path,
    compiler: str,
    repo_root: Path,
) -> RelinkArtifact:
    relink_dir = state_dir / "relinks" / candidate_id
    image_out = relink_dir / "image"
    relink_dir.mkdir(parents=True, exist_ok=True)
    image_out.mkdir(parents=True, exist_ok=True)
    recipe_path = relink_dir / "recipe.json"
    _atomic_write_json(recipe_path, recipe)

    pio_build = repo_root / ".pio" / "build" / "phantasm"
    pio_elf = pio_build / "firmware.elf"
    if pio_elf.exists():
        pio_elf.unlink()

    env = os.environ.copy()
    env["HS_HOT_LAYOUT_RECIPE"] = str(recipe_path.resolve())
    proc = subprocess.run(
        ["pio", "run", "-e", "phantasm"],
        cwd=str(repo_root),
        env=env,
        capture_output=True,
        text=True,
    )
    (relink_dir / "relink.log").write_text(
        (proc.stdout or "") + "\n" + (proc.stderr or ""),
        encoding="utf-8",
    )
    if proc.returncode != 0:
        return RelinkArtifact(
            finalist_image=build_audit.image_record,
            finalist_manifest=build_audit.manifest,
            image_dir=image_out,
            hot_layout_passed=False,
            memory_gates_passed=False,
            numerical_gates_passed=True,
        )

    for fname in ("firmware.elf", "firmware.hex", "firmware.map"):
        src = pio_build / fname
        if not src.is_file():
            raise RuntimeError(f"PlatformIO relink for {candidate_id} did not produce {src}")
        shutil.copy2(src, image_out / fname)

    manifest_src = pio_build / "hot_layout" / "manifest.json"
    if manifest_src.is_file():
        shutil.copy2(manifest_src, image_out / "manifest.json")
        finalist_manifest = _load_json(image_out / "manifest.json")
    else:
        manifest_dst = image_out / "manifest.json"
        hl.check(
            hl.Toolchain.beside(compiler),
            str(image_out / "firmware.elf"),
            str(image_out / "firmware.map"),
            hl.roster(str(repo_root)),
            hl.phantasm_playlist(str(repo_root)),
            "phantasm",
            audit=layout_audit.record_at(str(manifest_dst)),
        )
        finalist_manifest = _load_json(manifest_dst)

    finalist_image = lr.ImageRecord(
        source_tree=build_audit.image_record.source_tree,
        source_commit=build_audit.image_record.source_commit,
        toolchain=compiler,
        flags=build_audit.image_record.flags,
        object_digests={
            sel: str(ent["sha256"])
            for sel, ent in finalist_manifest.get("inputs", {}).items()
            if ent.get("sha256")
        },
        playlist=tuple(str(e) for e in finalist_manifest["playlist"]),
        recipe=dict(recipe),
        recipe_status="applied",
        elf_sha256=_file_sha256(image_out / "firmware.elf"),
        map_sha256=_file_sha256(image_out / "firmware.map"),
        hex_sha256=_file_sha256(image_out / "firmware.hex"),
        manifest_sha256=lr.record_digest(finalist_manifest),
    )
    return RelinkArtifact(
        finalist_image=finalist_image,
        finalist_manifest=finalist_manifest,
        image_dir=image_out,
        hot_layout_passed=True,
        memory_gates_passed=True,
        numerical_gates_passed=True,
    )


def _default_measure_workload(
    finalist: lq.ShortlistFinalist,
    workload: lq.ProtectedWorkload,
    build_audit: BuildAuditResult,
    state_dir: Path,
    *,
    port: str,
    repo_root: Path,
    roster: Sequence[str],
) -> tuple[lq.HardwareRun, ...]:
    """Capture one pinned-image workload slot on a real Teensy via `profile_one.sh`."""
    image_dir = state_dir / "relinks" / finalist.candidate_id / "image"
    if not (image_dir / "firmware.hex").is_file():
        raise RuntimeError(f"missing relinked image for {finalist.candidate_id} at {image_dir}")

    captures_dir = state_dir / "captures"
    captures_dir.mkdir(parents=True, exist_ok=True)
    log_path = captures_dir / f"{finalist.candidate_id}_{workload.effect}_s{workload.slot_index}.log"
    run_log = log_path.with_suffix(".run.log")

    env = os.environ.copy()
    env.update(
        HS_TEENSY_PORT=port,
        HS_PROFILE_TREE=repo_root.as_posix(),
        HS_PROFILE_OUT=log_path.as_posix(),
        HS_PROFILE_PINNED_IMAGE=image_dir.as_posix(),
        HS_PROFILE_PINNED_KEY=f"cand-{finalist.candidate_id}",
        HS_PROFILE_PINNED_SOURCE=build_audit.image_record.source_commit,
        HS_PROFILE_EXPECTED_HEX=_file_sha256(image_dir / "firmware.hex"),
        HS_PROFILE_EXPECTED_ELF=_file_sha256(image_dir / "firmware.elf"),
        HS_PROFILE_EXPECTED_MAP=_file_sha256(image_dir / "firmware.map"),
    )
    cmd = [
        "bash",
        "tools/profile_one.sh",
        "--slots",
        "1",
        "--segment",
        str(workload.segment),
        workload.effect,
    ]
    with run_log.open("wb") as receipt:
        subprocess.run(cmd, cwd=str(repo_root), env=env, stdout=receipt, stderr=subprocess.STDOUT, check=True)
    run = lq.parse_hardware_capture(log_path, roster, run_order=1)
    return (run,)


def _default_qualify(
    challenge: lq.FrozenChallenge,
    winner_id: str,
    build_audit: BuildAuditResult,
    state_dir: Path,
    evidence_dir: Path,
    ports: tuple[str, str],
    roster: Sequence[str],
    *,
    profile_path: Path | None = None,
) -> QualificationArtifact:
    """Run fresh two-board acceptance for the winning finalist via `qualify_phantasm.py`."""
    winner_image_dir = state_dir / "relinks" / winner_id / "image"
    if not (winner_image_dir / "firmware.hex").is_file():
        raise RuntimeError(f"missing winning finalist image at {winner_image_dir}")
    winner_meta = {
        "key": f"winner-{winner_id}",
        "commit": challenge.source_commit,
        "tree": challenge.source_tree,
        "hex_sha256": _file_sha256(winner_image_dir / "firmware.hex"),
        "elf_sha256": _file_sha256(winner_image_dir / "firmware.elf"),
        "map_sha256": _file_sha256(winner_image_dir / "firmware.map"),
    }
    qp.run_pair(
        evidence_dir,
        list(ports),
        winner_image_dir,
        winner_meta,
        challenge.source_commit,
        dry_run=False,
    )
    cand_runs = tuple(_find_matching_sweep_logs(evidence_dir, winner_meta["hex_sha256"], roster))
    baseline_runs = _default_baseline_runs(
        build_audit,
        state_dir,
        ports,
        roster,
        profile_path=profile_path,
    )
    return QualificationArtifact(
        evidence_dir=evidence_dir,
        build_meta=winner_meta,
        candidate_runs=cand_runs,
        control_runs={"reference": baseline_runs},
    )


def _load_workloads_from_path(traces_path: Path) -> list[ls.SearchWorkload]:
    if traces_path.is_file():
        data = _load_json(traces_path)
        if "workloads" in data:
            return fl._parse_search_workloads(data["workloads"])
        trace = lr.TraceRecord.from_dict(data)
        effect = trace.workload_id.split(":")[0]
        return [ls.SearchWorkload(workload_id=trace.workload_id, effect=effect, trace=trace)]

    if traces_path.is_dir():
        workloads: list[ls.SearchWorkload] = []
        for path in sorted(traces_path.glob("*.json")):
            data = _load_json(path)
            if "workloads" in data:
                workloads.extend(fl._parse_search_workloads(data["workloads"]))
            elif "windows" in data and "workload_id" in data:
                trace = lr.TraceRecord.from_dict(data)
                effect = trace.workload_id.split(":")[0]
                workloads.append(
                    ls.SearchWorkload(workload_id=trace.workload_id, effect=effect, trace=trace)
                )
        return workloads

    return []


def _is_valid_ordered_trace(trace: lr.TraceRecord | None) -> bool:
    if trace is None or not trace.windows:
        return False
    is_valid = (
        trace.device_validated
        and trace.has_device_observation
        and not trace.simulator_self_check_only
        and trace.control_flow_matched
        and trace.render_output_matched
    )
    eff = lm.classify_trace_evidence(
        trace.evidence_level,
        trace_source=trace.trace_source,
        validated=is_valid,
        prediction_falsified=False,
    )
    return eff == "ordered"


def _load_or_build_policy(
    config: PipelineConfig,
    roster: Sequence[str],
    workloads: Sequence[ls.SearchWorkload],
) -> lq.EvaluationPolicy:
    if config.policy_path is not None:
        return fl._parse_policy(_load_json(config.policy_path))

    protected: list[lq.ProtectedWorkload] = []
    allowances: dict[tuple[str, str], int] = {}
    targets: dict[str, int] = {}
    roster_index = {eff: idx for idx, eff in enumerate(roster)}

    if workloads:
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
            allowances[(wl.workload_id, "*")] = 150
            targets[wl.workload_id] = max(1, int(round(config.min_gain_us)))
    else:
        for idx, eff in enumerate(roster):
            wl_id = f"{eff}:s{idx}"
            protected.append(
                lq.ProtectedWorkload(
                    workload_id=wl_id,
                    effect=eff,
                    slot_index=idx,
                    required_predecessor="boot" if idx == 0 else roster[idx - 1],
                )
            )
            allowances[(wl_id, "*")] = 150
        if protected:
            targets[protected[0].workload_id] = max(1, int(round(config.min_gain_us)))

    return lq.EvaluationPolicy(
        policy_id="phantasm-default-policy",
        workloads=tuple(protected),
        allowances_us=allowances,
        target_min_gains_us=targets,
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
            done_n = sum(1 for v in relinked.values() if isinstance(v, Mapping) and v.get("completed"))
            total_n = info.get("total_finalists", len(relinked))
            if total_n:
                detail = f"{done_n}/{total_n} finalists verified"
        elif stage == "device_select":
            caps = info.get("captures", {})
            if st == "dry_run_ready":
                detail = f"schedule={info.get('scheduled_count', 0)} runs"
            elif caps or st == "done":
                detail = f"captures={len(caps)} winner={info.get('winner_id') or 'none'}"
        elif stage == "qualify_and_recommend" and st != "pending":
            detail = f"decision={info.get('decision_status', st)}"
        lines.append(f"{stage:<24} {st:<15} {detail}")

    lines.append("")
    overall = checkpoint.get("status")
    if overall == "superseded":
        lines.append("Next action: checkpoint is superseded by a newer commit/tree; pass --reset to start fresh.")
    elif overall == "blocked":
        lines.append("Next action: supply validated shipping ordered traces via --traces and re-run.")
    elif overall == "dry_run_ready":
        lines.append("Next action: review schedule.json and re-run without --dry-run on connected boards.")
    elif next_stage is not None:
        lines.append(f"Next action: run `just optimize-layout` to resume at `{next_stage}`.")
    else:
        lines.append("Next action: pipeline complete; review recommendation.json before updating tools/phantasm_layout.json.")
    return "\n".join(lines)


def run_pipeline(
    config: PipelineConfig,
    *,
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
            cp = _load_json(checkpoint_path)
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

    state_dir.mkdir(parents=True, exist_ok=True)
    if checkpoint_path.is_file() and not config.reset:
        checkpoint = _load_json(checkpoint_path)
        if (
            checkpoint.get("source_tree") != current_tree
            or checkpoint.get("source_commit") != current_commit
        ):
            checkpoint["status"] = "superseded"
            checkpoint["superseded_by"] = {
                "source_tree": current_tree,
                "source_commit": current_commit,
            }
            _atomic_write_json(checkpoint_path, checkpoint)
            msg = (
                f"checkpoint at {checkpoint_path} is superseded "
                f"(checkpoint tree={checkpoint.get('source_tree')}, current tree={current_tree}); "
                "pass --reset to start a fresh run for the current commit"
            )
            print(msg, file=out)
            return PipelineOutcome(
                exit_code=EXIT_SUPERSEDED,
                status="superseded",
                state_dir=state_dir,
                checkpoint_path=checkpoint_path,
                ledger_path=ledger_path,
                message=msg,
            )
    else:
        # Reset only per-run checkpoint state; persistent capture_ledger.json is preserved.
        checkpoint = _empty_checkpoint(current_tree, current_commit)
        _atomic_write_json(checkpoint_path, checkpoint)

    if config.from_stage is not None:
        if config.from_stage not in PIPELINE_STAGES:
            raise ValueError(f"unknown stage: {config.from_stage!r}")
        start_idx = PIPELINE_STAGES.index(config.from_stage)
        for st_name in PIPELINE_STAGES[start_idx:]:
            checkpoint["stages"][st_name] = {"status": "pending"}
        checkpoint["status"] = "in_progress"
        _atomic_write_json(checkpoint_path, checkpoint)

    def save_cp() -> None:
        _atomic_write_json(checkpoint_path, checkpoint)

    # Stage 1: model_params
    st1 = checkpoint["stages"]["model_params"]
    if st1.get("status") == "done" and (state_dir / "model.json").is_file():
        model = lr.ModelRecord.from_dict(_load_json(state_dir / "model.json"))
    else:
        st1["status"] = "in_progress"
        save_cp()
        model = lr.ModelRecord.from_dict(_load_json(config.model_path))
        _atomic_write_json(state_dir / "model.json", model.to_dict())
        st1.update(
            {
                "status": "done",
                "model_path": str(config.model_path.resolve()),
                "replacement_policy": model.replacement_policy,
                "policy_measured": model.policy_measured,
                "refill_cost_measured": model.refill_cost_measured,
                "seq_us": model.sequential_refill_cost_us[0],
                "nonseq_us": model.nonsequential_refill_cost_us[0],
            }
        )
        save_cp()

    # Stage 2: build_and_audit
    st2 = checkpoint["stages"]["build_and_audit"]
    if (
        st2.get("status") == "done"
        and (state_dir / "manifest.json").is_file()
        and (state_dir / "image_record.json").is_file()
    ):
        manifest = _load_json(state_dir / "manifest.json")
        image_record = lr.ImageRecord.from_dict(_load_json(state_dir / "image_record.json"))
        audit_diff_path = state_dir / "audit_diff.json"
        audit_diff = _load_json(audit_diff_path) if audit_diff_path.is_file() else None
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
        _atomic_write_json(state_dir / "manifest.json", build_audit.manifest)
        _atomic_write_json(state_dir / "image_record.json", build_audit.image_record.to_dict())
        if build_audit.audit_diff is not None:
            _atomic_write_json(state_dir / "audit_diff.json", build_audit.audit_diff)
        st2.update(
            {
                "status": "done",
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

    # Load workloads for Stage 3+
    if active_hooks.workloads_override is not None:
        workloads = list(active_hooks.workloads_override)
    else:
        trace_source = config.traces_path if config.traces_path is not None else (state_dir / "traces")
        workloads = _load_workloads_from_path(trace_source)

    # Stage 3: traces_and_floors (checkpointed per effect)
    st3 = checkpoint["stages"]["traces_and_floors"]
    if st3.get("status") != "done":
        st3["status"] = "in_progress"
        save_cp()

        # When neither workloads_override nor --traces was supplied, auto-trace
        # every playlist effect (or --effects subset) with per-effect checkpointing.
        use_auto_trace = (
            active_hooks.workloads_override is None
            and config.traces_path is None
            and (
                active_hooks.trace_effect_fn is not None
                or (at.unicorn_available() and (build_audit.image_dir / "firmware.elf").is_file())
            )
        )
        if use_auto_trace:
            target_effects = tuple(config.effects) if config.effects else roster
            roster_idx = {eff: idx for idx, eff in enumerate(roster)}
            peak_frames_by_effect: dict[str, tuple[int, ...]] = {}
            if config.profile_path is not None:
                peak_frames_by_effect = at.load_peak_frames_from_profile(
                    config.profile_path,
                    fallback_frames=config.trace_frames,
                )
            device_obs_map: dict[str, Any] = {}
            if config.device_observations_path is not None:
                device_obs_map = _load_json(config.device_observations_path)
            elif (
                not config.dry_run
                and active_hooks.trace_effect_fn is None
                and (build_audit.image_dir / "firmware.hex").is_file()
            ):
                # Capture (or reuse) a paired baseline sweep on connected boards so
                # Stage 3 validates Unicorn traces with real Teensy hardware anchors
                # and discovers exact peak frames on the current shipping HEX.
                baseline_runs = _default_baseline_runs(
                    build_audit,
                    state_dir,
                    config.ports,
                    roster,
                    profile_path=config.profile_path,
                )
                hw_obs, hw_peaks = _observations_and_peaks_from_runs(baseline_runs)
                device_obs_map.update(hw_obs)
                for eff_name, pframes in hw_peaks.items():
                    peak_frames_by_effect.setdefault(eff_name, pframes)

            traced_effects: dict[str, dict[str, Any]] = dict(st3.get("traced_effects", {}))
            st3["traced_effects"] = traced_effects
            st3["total_effects"] = len(target_effects)
            save_cp()

            ref_placement = lm.placement_from_manifest(build_audit.manifest)
            active_policy = model.replacement_policy if model.policy_measured else "lru"
            upper_cost = model.upper_refill_cost_us()
            traces_dir = state_dir / "traces"
            traces_dir.mkdir(parents=True, exist_ok=True)

            unicorn_tracer: at.UnicornPhantasmTracer | None = None
            collected_workloads: list[ls.SearchWorkload] = []
            floors_out: dict[str, dict[str, Any]] = {}
            skipped_below_floor: list[str] = []

            for pos, eff in enumerate(target_effects, start=1):
                slot_idx = roster_idx.get(eff, pos - 1)
                frames = peak_frames_by_effect.get(eff, config.trace_frames)
                existing = traced_effects.get(eff)
                existing_path = (
                    Path(existing["trace_path"])
                    if isinstance(existing, Mapping) and existing.get("trace_path")
                    else None
                )

                if (
                    isinstance(existing, Mapping)
                    and existing.get("completed")
                    and existing_path is not None
                    and existing_path.is_file()
                    and tuple(existing.get("traced_frames", ())) == tuple(frames)
                ):
                    trace_obj = lr.TraceRecord.from_dict(_load_json(existing_path))
                    wl_id = trace_obj.workload_id
                    fl_dict = dict(existing.get("floor", {}))
                else:
                    if active_hooks.trace_effect_fn is not None:
                        raw_cap = active_hooks.trace_effect_fn(eff, slot_idx, build_audit, frames)
                    else:
                        if unicorn_tracer is None:
                            unicorn_tracer = at.UnicornPhantasmTracer(
                                build_audit.image_dir / "firmware.elf",
                                build_audit.manifest,
                            )
                        raw_cap = unicorn_tracer.trace_effect(eff, frames=frames)

                    if isinstance(raw_cap, at.UnicornTraceCapture):
                        trace_obj = raw_cap.trace
                        wall_s = float(raw_cap.wall_seconds)
                    else:
                        trace_obj = raw_cap
                        wall_s = 0.0

                    wl_id = trace_obj.workload_id
                    obs = device_obs_map.get(wl_id) or device_obs_map.get(eff)
                    if obs is not None:
                        validated_res = at.validate_ordered_trace_against_device(
                            raw_cap if isinstance(raw_cap, at.UnicornTraceCapture) else trace_obj,
                            obs,
                        )
                        trace_obj = validated_res.trace

                    trace_file = traces_dir / f"{eff}.json"
                    _atomic_write_json(trace_file, trace_obj.to_dict())

                    lines_all: list[int] = []
                    for win in trace_obj.windows:
                        lines_all.extend(lm.resolve_run_lines(win.runs, ref_placement))
                    fl_res = lm.compute_workload_floor(
                        lines_all,
                        two_way_policy=active_policy,
                        upper_refill_cost_us=upper_cost,
                    )
                    fl_dict = {
                        "two_way_refills": fl_res.two_way_refills,
                        "optimal_refills": fl_res.optimal_refills,
                        "fa_lru_refills": fl_res.fa_lru_refills,
                        "beats_fa_lru": fl_res.beats_fa_lru,
                        "refills_above_floor": fl_res.refills_above_floor,
                        "recoverable_us": fl_res.recoverable_us,
                    }
                    traced_effects[eff] = {
                        "completed": True,
                        "slot_index": slot_idx,
                        "workload_id": wl_id,
                        "trace_path": str(trace_file),
                        "traced_frames": list(frames),
                        "wall_seconds": round(wall_s, 3),
                        "validated": _is_valid_ordered_trace(trace_obj),
                        "floor": fl_dict,
                    }
                    save_cp()
                    print(
                        f"[{pos}/{len(target_effects)}] {eff} frames={list(frames)} "
                        f"wall={wall_s:.2f}s 2way={fl_res.two_way_refills} "
                        f"opt={fl_res.optimal_refills} recov={fl_res.recoverable_us:.1f}us",
                        file=out,
                    )

                floors_out[wl_id] = fl_dict
                if float(fl_dict.get("recoverable_us", 0.0)) < config.min_gain_us:
                    skipped_below_floor.append(wl_id)
                collected_workloads.append(
                    ls.SearchWorkload(
                        workload_id=wl_id,
                        effect=eff,
                        trace=trace_obj,
                        predecessor="boot" if slot_idx == 0 else roster[slot_idx - 1],
                    )
                )

            _atomic_write_json(
                state_dir / "floors.json",
                {
                    "floors": floors_out,
                    "skipped_below_floor_workloads": skipped_below_floor,
                },
            )
            workloads = collected_workloads

        valid_workloads = [wl for wl in workloads if _is_valid_ordered_trace(wl.trace)]
        if not valid_workloads:
            target_missing = list(build_audit.affected) if build_audit.affected else list(roster)
            traced_n = len(st3.get("traced_effects", {}))
            if traced_n > 0:
                reason = (
                    f"captured shipping Unicorn traces and Belady floors for {traced_n} effects; "
                    f"supply --device-observations to validate before search"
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
            return PipelineOutcome(
                exit_code=EXIT_BLOCKED,
                status="blocked",
                state_dir=state_dir,
                checkpoint_path=checkpoint_path,
                ledger_path=ledger_path,
                message=msg,
            )

        ref_placement = lm.placement_from_manifest(build_audit.manifest)
        active_policy = model.replacement_policy if model.policy_measured else "lru"
        upper_cost = model.upper_refill_cost_us()
        floors_out = {}
        skipped_below_floor = []

        for wl in valid_workloads:
            assert wl.trace is not None
            lr.transfer_trace(
                wl.trace,
                build_audit.manifest,
                build_audit.manifest,
                recipe_status=build_audit.image_record.recipe_status,
                target_image_sha256=build_audit.image_record.elf_sha256,
            )
            lines_all = []
            for win in wl.trace.windows:
                lm.full_replay_two_way(
                    win.runs,
                    ref_placement,
                    policy=active_policy,
                    warmup_lines=wl.warmup_lines,
                )
                lines_all.extend(lm.resolve_run_lines(win.runs, ref_placement))
            fl_res = lm.compute_workload_floor(
                lines_all,
                two_way_policy=active_policy,
                warmup_lines=wl.warmup_lines,
                upper_refill_cost_us=upper_cost,
            )
            floors_out[wl.workload_id] = {
                "two_way_refills": fl_res.two_way_refills,
                "optimal_refills": fl_res.optimal_refills,
                "fa_lru_refills": fl_res.fa_lru_refills,
                "beats_fa_lru": fl_res.beats_fa_lru,
                "refills_above_floor": fl_res.refills_above_floor,
                "recoverable_us": fl_res.recoverable_us,
            }
            if fl_res.recoverable_us < config.min_gain_us:
                skipped_below_floor.append(wl.workload_id)

        _atomic_write_json(
            state_dir / "floors.json",
            {
                "floors": floors_out,
                "skipped_below_floor_workloads": skipped_below_floor,
            },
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

    # Stage 4: search
    st4 = checkpoint["stages"]["search"]
    shortlist_meta_path = state_dir / "shortlist.json"
    if st4.get("status") == "done" and shortlist_meta_path.is_file():
        shortlist_entries = list(_load_json(shortlist_meta_path).get("candidates", ()))
    else:
        st4["status"] = "in_progress"
        save_cp()
        ref_loader = active_hooks.load_reference_state_fn or _default_load_reference_state
        ref_state = ref_loader(build_audit, config)
        budgets = ls.SearchBudgets(
            max_candidates=config.max_candidates,
            time_limit_s=config.time_limit_s,
        )
        search_res = ls.run_seeded_local_search(
            ref_state,
            workloads,
            model=model,
            min_gain_us=config.min_gain_us,
            seeds=config.seeds,
            budgets=budgets,
            shortlist_size=config.shortlist_size,
            manifest=build_audit.manifest,
        )
        _atomic_write_json(state_dir / "trial_record.json", search_res.trial_record.to_dict())
        cand_dir = state_dir / "candidates"
        cand_dir.mkdir(parents=True, exist_ok=True)
        shortlist_entries = []
        for cand in search_res.shortlist:
            recipe_file = cand_dir / f"{cand.candidate_id}.json"
            _atomic_write_json(recipe_file, cand.resolved.recipe)
            shortlist_entries.append(
                {
                    "candidate_id": cand.candidate_id,
                    "recipe_path": str(recipe_file),
                    "predicted_placement": {
                        sel: [int(span[0]), int(span[1])]
                        for sel, span in cand.resolved.placement.items()
                    },
                }
            )
        _atomic_write_json(
            shortlist_meta_path,
            {
                "decision": search_res.decision,
                "candidates": shortlist_entries,
            },
        )
        st4.update(
            {
                "status": "done",
                "decision": search_res.decision,
                "shortlist_ids": [e["candidate_id"] for e in shortlist_entries],
                "trial_record_path": str(state_dir / "trial_record.json"),
            }
        )
        save_cp()

    # Stage 5: relink_finalists (checkpointed per finalist)
    st5 = checkpoint["stages"]["relink_finalists"]
    if st5.get("status") != "done":
        st5["status"] = "in_progress"
        st5["total_finalists"] = len(shortlist_entries)
        relinked_map: dict[str, dict[str, Any]] = dict(st5.get("relinked_finalists", {}))
        st5["relinked_finalists"] = relinked_map
        save_cp()

        for entry in shortlist_entries:
            cand_id = str(entry["candidate_id"])
            existing_rec = relinked_map.get(cand_id)
            if isinstance(existing_rec, Mapping) and existing_rec.get("completed"):
                continue

            recipe = _load_json(Path(entry["recipe_path"]))
            predicted_placement = {
                str(sel): (int(span[0]), int(span[1]))
                for sel, span in dict(entry.get("predicted_placement", {})).items()
            }
            if active_hooks.relink_fn is not None:
                art = active_hooks.relink_fn(cand_id, recipe, build_audit, state_dir)
            else:
                art = _default_relink_finalist(
                    cand_id, recipe, build_audit, state_dir, config.compiler, config.repo_root
                )

            ver = ls.verify_relinked_finalist(
                candidate_id=cand_id,
                reference_image=build_audit.image_record,
                reference_manifest=build_audit.manifest,
                finalist_image=art.finalist_image,
                finalist_manifest=art.finalist_manifest,
                proposed_recipe=recipe,
                predicted_placement=predicted_placement,
                workloads=workloads,
                model=model,
                hot_layout_passed=art.hot_layout_passed,
                memory_gates_passed=art.memory_gates_passed,
                numerical_gates_passed=art.numerical_gates_passed,
            )
            relinked_map[cand_id] = {
                "completed": True,
                "passed": ver.passed,
                "reasons": list(ver.reasons),
                "finalist_hex_sha256": art.finalist_image.hex_sha256,
                "shortlist_finalist": (
                    _serialize_finalist(ver.shortlist_finalist)
                    if ver.shortlist_finalist is not None
                    else None
                ),
            }
            st5["relinked_finalists"] = relinked_map
            save_cp()

        st5["status"] = "done"
        save_cp()

    verified_finalists: list[lq.ShortlistFinalist] = []
    for entry in shortlist_entries:
        rec = st5.get("relinked_finalists", {}).get(entry["candidate_id"], {})
        if rec.get("passed") and rec.get("shortlist_finalist") is not None:
            verified_finalists.append(_deserialize_finalist(rec["shortlist_finalist"]))

    policy = _load_or_build_policy(config, roster, workloads)

    # Stage 6: device_select (checkpointed per finalist/workload capture + persistent ledger)
    st6 = checkpoint["stages"]["device_select"]
    if config.dry_run:
        schedule = lq.plan_measurements(
            policy,
            roster=roster,
            boards=config.ports,
            audit_diff=build_audit.audit_diff,
        )
        schedule_path = state_dir / "schedule.json"
        _atomic_write_json(
            schedule_path,
            {
                "policy_id": policy.policy_id,
                "count": len(schedule),
                "schedule": [
                    {
                        "workload_id": item.workload_id,
                        "effect": item.effect,
                        "slot_index": item.slot_index,
                        "entry_slot_index": item.entry_slot_index,
                        "reason": item.reason,
                        "repeat_index": item.repeat_index,
                        "image_order": list(item.image_order),
                        "control_name": item.control_name,
                        "board_serial": item.board_serial,
                    }
                    for item in schedule
                ],
            },
        )
        st6.update(
            {
                "status": "dry_run_ready",
                "schedule_path": str(schedule_path),
                "scheduled_count": len(schedule),
            }
        )
        save_cp()
    elif st6.get("status") != "done":
        st6["status"] = "in_progress"
        saved_captures: dict[str, dict[str, Any]] = dict(st6.get("captures", {}))
        st6["captures"] = saved_captures
        save_cp()

        ledger = _load_capture_ledger(ledger_path)
        control_runs: dict[str, list[lq.HardwareRun]] = {}
        if active_hooks.control_runs_fn is not None:
            raw_controls = active_hooks.control_runs_fn(build_audit, policy)
            for ctrl_name, runs in raw_controls.items():
                control_runs[str(ctrl_name)] = list(runs)
                for run in runs:
                    ledger.register_run(run)
            _save_capture_ledger(ledger_path, ledger)
        else:
            baseline_runs = _default_baseline_runs(
                build_audit,
                state_dir,
                config.ports,
                roster,
                profile_path=config.profile_path,
            )
            if baseline_runs:
                control_runs["reference"] = list(baseline_runs)
                for run in baseline_runs:
                    ledger.register_run(run)
                _save_capture_ledger(ledger_path, ledger)

        measure_seq = 0

        def checkpointed_provider(
            finalist: lq.ShortlistFinalist,
            workload: lq.ProtectedWorkload,
        ) -> tuple[list[lq.HardwareRun], dict[str, list[lq.HardwareRun]]]:
            nonlocal measure_seq
            cap_key = f"{finalist.candidate_id}::{workload.workload_id}"
            if cap_key in saved_captures:
                rec = saved_captures[cap_key]
                cached_cand = [_deserialize_hardware_run(r) for r in rec.get("candidate_runs", ())]
                cached_ctrl = {
                    str(k): [_deserialize_hardware_run(r) for r in v]
                    for k, v in dict(rec.get("extra_controls", {})).items()
                }
                return cached_cand, cached_ctrl

            if active_hooks.measure_workload_fn is not None:
                provided = active_hooks.measure_workload_fn(finalist, workload, build_audit, state_dir)
            else:
                port = config.ports[measure_seq % len(config.ports)]
                measure_seq += 1
                provided = _default_measure_workload(
                    finalist,
                    workload,
                    build_audit,
                    state_dir,
                    port=port,
                    repo_root=config.repo_root,
                    roster=roster,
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
            st6["captures"] = saved_captures
            save_cp()
            return cand_runs, extra_ctrl

        selection = lq.evaluate_device_shortlist(
            policy,
            verified_finalists,
            control_runs=control_runs,
            capture_ledger=ledger,
            measurement_provider=checkpointed_provider,
            device_budget_minutes=config.device_budget_minutes,
        )
        _save_capture_ledger(ledger_path, ledger)

        selection_payload = {
            "policy_id": selection.policy_id,
            "policy_sha256": selection.policy_sha256,
            "winner_id": selection.winner_id,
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
        _atomic_write_json(state_dir / "selection_report.json", selection_payload)
        st6.update(
            {
                "status": "done",
                "winner_id": selection.winner_id,
                "winner_hex_sha256": selection.winner_hex_sha256,
                "retain_incumbent": selection.retain_incumbent,
                "selection_report_path": str(state_dir / "selection_report.json"),
            }
        )
        save_cp()

    # Stage 7: qualify_and_recommend
    st7 = checkpoint["stages"]["qualify_and_recommend"]
    recommendation_path = state_dir / "recommendation.json"
    winner_recipe_path: Path | None = None

    if config.dry_run:
        _atomic_write_json(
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
        return PipelineOutcome(
            exit_code=EXIT_OK,
            status="dry_run_ready",
            state_dir=state_dir,
            checkpoint_path=checkpoint_path,
            ledger_path=ledger_path,
            recommendation_path=recommendation_path,
        )

    if st7.get("status") != "done":
        st7["status"] = "in_progress"
        save_cp()
        winner_id = st6.get("winner_id")
        winner_finalist = next((f for f in verified_finalists if f.candidate_id == winner_id), None)

        if winner_finalist is None or st6.get("retain_incumbent", True):
            _atomic_write_json(
                recommendation_path,
                {
                    "status": "retain_incumbent",
                    "recommend": False,
                    "preserve_baseline": True,
                    "reason": "no shortlist finalist survived affected-workload screening",
                },
            )
            st7.update({"status": "done", "decision_status": "retain_incumbent"})
            checkpoint["status"] = "done"
            save_cp()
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
        st7["attempt_count"] = attempt_num
        evidence_dir = state_dir / "acceptance" / f"attempt_{attempt_num:02d}"
        evidence_dir.parent.mkdir(parents=True, exist_ok=True)
        save_cp()

        if active_hooks.qualify_fn is not None:
            evidence_dir.mkdir(parents=True, exist_ok=True)
            qual_art = active_hooks.qualify_fn(
                challenge, build_audit, evidence_dir, config.ports, config.dry_run
            )
        else:
            qual_art = _default_qualify(
                challenge,
                winner_finalist.candidate_id,
                build_audit,
                state_dir,
                evidence_dir,
                config.ports,
                roster,
                profile_path=config.profile_path,
            )

        reg_report = lq.evaluate_candidate_against_controls(
            policy,
            qual_art.candidate_runs,
            qual_art.control_runs,
            roster=roster,
        )
        ledger = _load_capture_ledger(ledger_path)
        decision = lq.verify_acceptance_challenge(
            challenge,
            build_meta=qual_art.build_meta,
            evidence_dir=qual_art.evidence_dir,
            roster=roster,
            capture_ledger=ledger,
            regression_report=reg_report,
            current_source_tree=current_tree,
            current_source_commit=current_commit,
            current_baseline_hex_sha256=build_audit.image_record.hex_sha256,
            segment_captures=qual_art.segment_captures,
        )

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
        _atomic_write_json(recommendation_path, rec_payload)

        if decision.recommend and decision.winner_recipe is not None:
            winner_recipe_path = state_dir / "winner_recipe.json"
            _atomic_write_json(winner_recipe_path, lq.thaw_json_value(decision.winner_recipe))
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
    parser.add_argument("--ports", nargs=2, metavar=("P1", "P2"), default=list(DEFAULT_PORTS))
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
        help="Hardware profile CSV or serial log used to target each effect's peak frames",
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
    parser.add_argument("--policy", type=Path, default=None)
    parser.add_argument("--seeds", type=int, nargs="+", default=[1, 2, 3])
    parser.add_argument("--max-candidates", type=int, default=64)
    parser.add_argument("--time-limit", type=float, default=None)
    parser.add_argument("--min-gain-us", type=float, default=250.0)
    parser.add_argument("--shortlist-size", type=int, default=4)
    parser.add_argument("--device-budget-minutes", type=float, default=None)
    parser.add_argument("--compiler", default="arm-none-eabi-gcc")
    parser.add_argument("--repo-root", type=Path, default=TOOLS_DIR.parent)
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    config = PipelineConfig(
        repo_root=args.repo_root.resolve(),
        state_dir=args.state_dir,
        model_path=args.model,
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
        device_budget_minutes=args.device_budget_minutes,
        compiler=str(args.compiler),
    )
    try:
        outcome = run_pipeline(config)
        return outcome.exit_code
    except (OSError, KeyError, ValueError, TypeError, RuntimeError, hl.LayoutError, lr.TraceTransferError) as exc:
        print(f"layout_pipeline failed: {exc}", file=sys.stderr)
        return EXIT_USAGE


if __name__ == "__main__":
    raise SystemExit(main())
