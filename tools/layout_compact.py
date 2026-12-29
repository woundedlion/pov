# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""On-disk compact trace metadata and binary window runs."""

from __future__ import annotations

from array import array
from collections import Counter
from collections.abc import Iterable, Mapping
from contextlib import suppress
from dataclasses import dataclass
import gc
import json
import os
from pathlib import Path
from typing import Any

import armv7m_trace as at
import layout_cache as lc
import layout_model as lm
import layout_records as lr

COMPACT_TRACE_SCHEMA = 4
NON_SECTION_PREFIXES = (lr.VENEER_PREFIX, lr.ITCM_PREFIX)


@dataclass(frozen=True)
class CompactWindowMeta:
    """On-disk byte-offset index for one frame window in a compact binary trace."""

    frame: int
    anchor_us: float | None
    byte_offset: int
    n_runs: int


@dataclass(frozen=True)
class CompactTraceMeta:
    """Lightweight metadata for a workload trace stored as a compact binary array on disk."""

    workload_id: str
    evidence_level: str
    trace_source: str
    device_validated: bool
    has_device_observation: bool
    control_flow_matched: bool
    render_output_matched: bool
    simulator_self_check_only: bool
    unknowns: tuple[str, ...]
    selectors: tuple[str, ...]
    windows: tuple[CompactWindowMeta, ...]
    edges: tuple[tuple[str, str, float], ...]
    runs_bin_path: Path


def compact_trace_paths(
    trace_path: Path, cache_dir: Path, *, version: list[int]
) -> tuple[Path, Path]:
    """Return metadata and binary paths for this `file_version` of a source trace."""
    key = [str(trace_path.resolve()), version]
    digest = lc.digest(key)[:16]
    stem = f"{trace_path.name.split('.')[0]}_{digest}"
    meta_path = cache_dir / f"{stem}.meta.json"
    return meta_path, compact_runs_path(meta_path)


def compact_runs_path(meta_path: Path) -> Path:
    """Binary run file that belongs to a compact metadata file."""
    return meta_path.with_name(meta_path.name.removesuffix(".meta.json") + ".runs.bin")


def _compact_meta_from_dict(meta: Mapping[str, Any], runs_path: Path) -> CompactTraceMeta:
    return CompactTraceMeta(
        workload_id=str(meta["workload_id"]),
        evidence_level=str(meta["evidence_level"]),
        trace_source=str(meta["trace_source"]),
        device_validated=bool(meta["device_validated"]),
        has_device_observation=bool(meta["has_device_observation"]),
        control_flow_matched=bool(meta["control_flow_matched"]),
        render_output_matched=bool(meta["render_output_matched"]),
        simulator_self_check_only=bool(meta["simulator_self_check_only"]),
        unknowns=tuple(str(u) for u in meta["unknowns"]),
        selectors=tuple(str(s) for s in meta["selectors"]),
        windows=tuple(
            CompactWindowMeta(
                frame=int(w["frame"]),
                anchor_us=float(w["anchor_us"]) if w["anchor_us"] is not None else None,
                byte_offset=int(w["byte_offset"]),
                n_runs=int(w["n_runs"]),
            )
            for w in meta["windows"]
        ),
        edges=tuple((str(e[0]), str(e[1]), float(e[2])) for e in meta["edges"]),
        runs_bin_path=runs_path,
    )


def count_section_edges(sections: Iterable[Any], edges: Counter[tuple[Any, Any]]) -> None:
    """Add each change of section in execution order to `edges`, bridging over the None entries."""
    previous = None
    for section in sections:
        if section is None:
            continue
        if previous is not None and section != previous:
            edges[previous, section] += 1.0
        previous = section


def count_run_edges(runs: Iterable[lr.ByteRun], edges: Counter[tuple[str, str]]) -> None:
    """Count section changes across veneer and ITCM runs."""
    count_section_edges(
        (run.selector for run in runs if not run.selector.startswith(NON_SECTION_PREFIXES)),
        edges,
    )


def ensure_compact_trace(trace_path: Path, cache_dir: Path | None = None) -> CompactTraceMeta:
    """Convert a `.json`/`.json.gz` trace once into a compact binary `runs.bin` + tiny `meta.json`.

    Without `cache_dir` the files go to `.compact_traces` beside the trace.
    """
    if cache_dir is None:
        cache_dir = trace_path.parent / ".compact_traces"
    version = lc.file_version(trace_path)
    meta_path, runs_path = compact_trace_paths(trace_path, cache_dir, version=version)
    cache_dir.mkdir(parents=True, exist_ok=True)

    if meta_path.is_file() and runs_path.is_file():
        meta = json.loads(meta_path.read_text(encoding="utf-8"))
        if (
            meta.get("schema") == COMPACT_TRACE_SCHEMA
            and meta.get("source_version") == version
        ):
            try:
                cached = _compact_meta_from_dict(meta, runs_path)
                if runs_path.stat().st_size == lm.RUN.size * sum(w.n_runs for w in cached.windows):
                    return cached
            except KeyError as exc:
                raise ValueError(f"{meta_path}: missing key {exc}; delete the file to rebuild it") from exc

    raw = at.read_trace_json(trace_path)
    header = lr.TraceRecord.header_from_dict(raw)
    frames = [int(win["frame"]) for win in raw.get("windows", ())]
    if len(set(frames)) != len(frames):
        raise ValueError(f"{trace_path}: windows must have distinct frame numbers")
    sel_to_id: dict[str, int] = {}
    selectors: list[str] = []

    def intern_sel(sel: str) -> int:
        idx = sel_to_id.get(sel)
        if idx is None:
            idx = len(selectors)
            sel_to_id[sel] = idx
            selectors.append(sel)
        return idx

    for span in raw.get("spans", ()):
        if isinstance(span, Mapping) and span.get("selector"):
            intern_sel(str(span["selector"]))

    edge_counts: Counter[tuple[int, int]] = Counter()
    win_metas: list[dict[str, Any]] = []
    tmp_runs = runs_path.with_name(f".{runs_path.name}.tmp-{os.getpid()}")
    byte_offset = 0

    try:
        with tmp_runs.open("wb") as handle:
            for win in raw.get("windows", ()):
                raw_runs = win.get("runs", ())
                arr = array("I")
                n_runs = 0
                for item in raw_runs:
                    sid = intern_sel(str(item["selector"]))
                    off = int(item["offset"])
                    length = int(item["length"])
                    rep = int(item.get("repeat", 1))
                    lm.check_compact_run(selectors[sid], length, rep)
                    try:
                        arr.extend((sid, off, length, rep))
                    except OverflowError as exc:
                        raise ValueError(
                            f"{trace_path}: compact run out of range for {selectors[sid]!r}: "
                            f"offset={off}, length={length}, repeat={rep}"
                        ) from exc
                    n_runs += 1
                count_section_edges(
                    (None if selectors[sid].startswith(NON_SECTION_PREFIXES) else sid for sid in arr[0::4]),
                    edge_counts,
                )
                arr.tofile(handle)
                win_metas.append(
                    {
                        "frame": int(win["frame"]),
                        "anchor_us": float(win["anchor_us"]) if win.get("anchor_us") is not None else None,
                        "byte_offset": byte_offset,
                        "n_runs": n_runs,
                    }
                )
                byte_offset += len(arr) * arr.itemsize
                del arr
        os.replace(tmp_runs, runs_path)
    except BaseException:
        with suppress(OSError):
            os.unlink(tmp_runs)
        raise
    edges_list = [
        [selectors[a], selectors[b], float(w)] for (a, b), w in edge_counts.items()
    ]
    meta_payload = {
        "schema": COMPACT_TRACE_SCHEMA,
        "source_version": version,
        "workload_id": header.workload_id,
        "evidence_level": header.evidence_level,
        "trace_source": header.trace_source,
        "device_validated": header.device_validated,
        "has_device_observation": header.has_device_observation,
        "control_flow_matched": header.control_flow_matched,
        "render_output_matched": header.render_output_matched,
        "simulator_self_check_only": header.simulator_self_check_only,
        "unknowns": list(header.unknowns),
        "selectors": selectors,
        "windows": win_metas,
        "edges": edges_list,
    }
    lc.write_json_atomic(meta_path, meta_payload)
    del raw
    gc.collect()

    return _compact_meta_from_dict(meta_payload, runs_path)


def pack_runs(runs: Iterable[lr.ByteRun], ids: dict[str, int]) -> array:
    """Pack runs as `(selector ID, offset, length, repeat)` rows, adding unseen selectors to `ids`."""
    packed = array("I")
    for run in runs:
        packed.extend((ids.setdefault(run.selector, len(ids)), run.offset, run.length, run.repeat))
    return packed


def load_runs(path: Path, offset: int, count: int) -> array:
    """Read `count` packed runs from byte `offset` of a compact trace."""
    runs = array("I")
    if count > 0:
        with path.open("rb") as handle:
            handle.seek(offset)
            runs.fromfile(handle, count * lm.RUN.size // runs.itemsize)
    return runs


def load_compact_window_runs(meta: CompactTraceMeta, win: CompactWindowMeta) -> array:
    return load_runs(meta.runs_bin_path, win.byte_offset, win.n_runs)
