# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Shared configuration, artifacts and evidence for the layout pipeline stages."""

from __future__ import annotations

from collections.abc import Callable, Collection, Mapping, Sequence
from dataclasses import dataclass, fields
from pathlib import Path
import time
from typing import Any

import armv7m_trace as at
import flash_layout as fl
import hot_layout as hl
import layout_cache as lc
import layout_calibration
import layout_capture as lcap
import layout_qualify as lq
import layout_records as lr
import layout_reference as lref
import layout_search as ls
from parse_phantasm_profile import sweep_logs
import teensy_render_hash as trh

DEFAULT_PORTS: tuple[str, str] = ("COM3", "COM4")
FLOORS_FILE = "floors.json"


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


def image_digest(build_audit: BuildAuditResult) -> str:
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


def workloads_material(workloads: Sequence[ls.SearchWorkload]) -> list[dict[str, Any]]:
    """Search workload key material with trace and warmup files identified by content."""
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
            entry["trace"] = path_digest(wl.trace_path)
        else:
            entry["trace"] = None
        if entry.get("warmup_path") is not None:
            entry["warmup_path"] = path_digest(entry["warmup_path"])
        out.append(entry)
    return out


def find_matching_sweep_logs(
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


def profile_runs(
    profile_path: Path,
    expected_hex: str,
    roster: Sequence[str],
) -> tuple[list[lcap.HardwareRun], list[str]]:
    """Read matching captures and rejection reasons from a sweep directory or serial log."""
    rejected: list[str] = []
    runs: list[lcap.HardwareRun] = []
    if profile_path.is_dir():
        runs = find_matching_sweep_logs(profile_path, expected_hex, roster, rejected=rejected)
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


def path_digest(path: Path | None) -> str | None:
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


def observation(
    observations: Mapping[str, Any], workload_id: str, effect: str,
) -> Mapping[str, Any] | None:
    """Device observation of a workload, or else of its effect."""
    return observations.get(workload_id) or observations.get(effect)


def merge_device_observations(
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


def write_floors(
    state_dir: Path, floors: Mapping[str, Mapping[str, Any]], min_gain_us: float, revision: str = "",
) -> list[str]:
    """Write `floors.json` and return the workloads whose recoverable time is below `min_gain_us`."""
    skipped = sorted(
        wid for wid, floor in floors.items()
        if max(floor["recoverable_us"], floor.get("alias_opportunity_us", 0)) < min_gain_us
    )
    payload: dict[str, Any] = {"floors": floors, "skipped_below_floor_workloads": skipped}
    if revision:
        payload["coverage_revision"] = revision
    fl.write_json(state_dir / FLOORS_FILE, payload)
    return skipped


def check_observation_keys(
    observations: Mapping[str, Any], roster: Sequence[str], workload_ids: Collection[str],
) -> None:
    """Reject device observations that no effect or workload would read."""
    known = {*roster, *map(lr.workload_id, roster), *workload_ids}
    if unknown := sorted(observations.keys() - known):
        raise ValueError(f"--device-observations name no playlist effect or workload: {', '.join(unknown)}")


def search_options(config: PipelineConfig) -> dict[str, Any]:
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


def probe_render_hashes(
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
