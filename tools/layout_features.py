# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Physical layout features for matching a measured frame to a proposed relink."""

from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
import hashlib
import json
import os
from pathlib import Path
import sqlite3

import numpy as np

import layout_model as lm
import layout_native as native
import layout_replay as replay
import layout_search as search


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def projected(selectors, placement):
    return digest(replay._trace_placement(selectors, placement))


def _geometry(starts, lengths, weights):
    """Run entry and transfer statistics. Repeated entries have self-edges."""
    lines = starts // lm.CACHE_LINE_BYTES
    unique = np.unique(lines)
    occupancy = np.bincount(unique % lm.CACHE_SETS, minlength=lm.CACHE_SETS)
    conflicts = np.maximum(occupancy - 2, 0)
    result = dict(entry_lines=len(unique), overloaded_sets=int(np.count_nonzero(conflicts)),
                  excess_lines=int(conflicts.sum()), max_occupancy=int(occupancy.max()),
                  conflict_pressure=float(weights @ conflicts[lines % lm.CACHE_SETS]))
    ends = starts + lengths - 1
    for width in (8, 32, 64, 128, 1024, 16384):
        result[f"cross_{width}"] = float(weights @ (ends // width - starts // width))
        result[f"aligned_{width}"] = float(weights @ (starts % width == 0))
        result[f"transfer_{width}"] = int(np.count_nonzero(ends[:-1] // width != starts[1:] // width)
                                         + (weights - 1) @ (ends // width != starts // width))
    return result


def physical(runs, selectors, layouts):
    """Only continuous spans are sampled so synthetic edges never join distant runs."""
    raw = np.frombuffer(runs, dtype=np.uint32).reshape(-1, 4)
    spans = np.array_split(raw, min(8, len(raw)))
    result = [dict() for _ in layouts]
    for span in spans:
        start = max(0, (len(span) - 1024) // 2)
        sid, off, lengths, weights = span[start:start + 1024].astype(np.int64).T
        for i, layout in enumerate(layouts):
            bases = np.array([layout[name][0] for name in selectors], dtype=np.int64)
            pc = bases[sid] + off
            geometry = _geometry(pc, lengths, weights)
            if i == 0:
                original, before = pc, geometry
            shift = np.abs(pc - original)
            features = {k: v - before[k] for k, v in geometry.items()}
            features.update(moved_entries=weights @ (shift != 0), byte_distance=weights @ shift,
                            changed_sets=weights @ ((pc // 32 - original // 32) % lm.CACHE_SETS != 0),
                            realigned=weights @ (shift % 32 != 0))
            for key, value in features.items():
                result[i][key] = result[i].get(key, 0.0) + float(value)
    return result


def extract(runs, selectors, layouts, model, program=None):
    """Exact ordered replay on the full frame, including both fetch stresses."""
    features = physical(runs, selectors, layouts)
    policy = model.replacement_policy if model.policy_measured else "lru"
    for extra in (0, 32, 64):
        counts = replay.fetch_footprint_counts(runs, selectors, layouts, policy=policy, extra_bytes=extra)
        for row, count in zip(features, counts, strict=True):
            gain = -lm.predict_workload_headroom(
                [lm.FrameRefillDelta(0, 0, *counts[0], *count)], calibrated=False,
                seq_cost_us=model.sequential_refill_cost_us, nonseq_cost_us=model.nonsequential_refill_cost_us,
            ).predicted_peak_u_us
            if extra:
                row[f"stress{extra}_gain_us"] = gain
            else:
                row.update(replay_gain_us=gain, seq_saved=counts[0][0] - count[0],
                           other_saved=counts[0][1] - count[1])
    if program is not None:
        window = program.window(selectors, runs)
        # The measured short-chain fit is almost invariant under relocation.
        # Treat indexed aliasing as a separate hypothesis, never a measured cost.
        configs = [native.Predictor(), native.Predictor(sets=8, ways=2, shift=3)]
        stats = replay.compare_branches(window, layouts, configs)
        for row, predictions in zip(features, stats, strict=True):
            for prefix, current, before in zip(("branch", "alias"), predictions, stats[0], strict=True):
                for key, value in current.items():
                    if key != "delta_errors":
                        row[f"{prefix}_{key}_saved"] = before[key] - value
    return features


class FeatureCache:
    """Memoize ordered frame comparisons. Never cache measured labels as features."""

    def __init__(self, path, model, program=None, workers=1):
        self.path, self.model, self.program, self.workers = path, model, program, workers
        kernel = os.environ.get("HS_LAYOUT_NATIVE")
        sha = hashlib.sha256()
        for filename in (__file__, native.__file__, replay.__file__, lm.__file__, kernel):
            if filename:
                sha.update(Path(filename).read_bytes())
        if program is not None:
            for data in (program.pc, program.width, program.kind, program.target):
                sha.update(data.tobytes())
            sha.update(digest(program.placement).encode())
        self.version = digest((sha.hexdigest(), repr(model)))
        with closing(sqlite3.connect(path)) as db, db:
            db.execute("PRAGMA journal_mode=WAL")
            db.execute("CREATE TABLE IF NOT EXISTS features(key TEXT PRIMARY KEY, data TEXT NOT NULL)")

    def frame(self, meta, window, layouts):
        runs = search._load_compact_window_runs(meta, window)
        names = meta.selectors
        views = [replay._trace_placement(names, p) for p in layouts]
        if any(name.startswith("itcm:") for name in names):
            raise ValueError("physical replay needs flash-only runs")
        context = digest((self.version, hashlib.sha256(runs).hexdigest(), names, views[0]))
        keys = [digest((context, v)) for v in views]
        values, missing = {}, {}
        with closing(sqlite3.connect(self.path, timeout=60)) as db, db:
            for key, view in zip(keys[1:], views[1:], strict=True):
                cached = db.execute("SELECT data FROM features WHERE key=?", (key,)).fetchone()
                if cached:
                    values[key] = json.loads(cached[0])
                else:
                    missing[key] = view
            if missing:
                computed = extract(runs, names, [views[0], *missing.values()], self.model, self.program)
                values.update(zip(missing, computed[1:], strict=True))
                db.executemany("INSERT OR IGNORE INTO features VALUES (?,?)",
                               ((k, json.dumps(values[k], allow_nan=False)) for k in missing))
        return [values[k] for k in keys[1:]]

    def compare(self, meta, layouts, frames=None):
        """Return frame -> rows aligned with layouts[1:]. The control is layouts[0]."""
        windows = [w for w in meta.windows if frames is None or w.frame in frames]
        with ThreadPoolExecutor(max_workers=self.workers) as pool:
            results = pool.map(lambda w: self.frame(meta, w, layouts), windows)
            return dict(zip((w.frame for w in windows), results, strict=True))
