# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Physical layout features for matching a measured frame to a proposed relink."""

from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
import hashlib
import json
from pathlib import Path
import sqlite3

import numpy as np

from layout_cache import file_version
import layout_compact as compact
import layout_model as lm
import layout_native as native
import layout_records as records
import layout_replay as replay
import teensy_memory


def projected(selectors, placement):
    return records.json_digest(replay.trace_placement(selectors, placement))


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
    bases = [np.array([layout[name][0] for name in selectors], dtype=np.int64) for layout in layouts]
    result = [dict() for _ in layouts]
    for span in spans:
        start = max(0, (len(span) - 1024) // 2)
        sid, off, lengths, weights = span[start:start + 1024].astype(np.int64).T
        for i, base in enumerate(bases):
            pc = base[sid] + off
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
    """Ordered replay with a half-line learning probe and two fetch stresses."""
    features = physical(runs, selectors, layouts)
    policy = model.active_policy
    for extra in (0, 16, 32, 64):
        counts = replay.fetch_footprint_counts(runs, selectors, layouts, policy=policy, extra_bytes=extra)
        for row, count in zip(features, counts, strict=True):
            gain = -lm.predict_workload_headroom(
                [lm.FrameRefillDelta(0, 0, *counts[0], *count)], calibrated=False,
                seq_cost_us=model.sequential_refill_cost_us, nonseq_cost_us=model.nonsequential_refill_cost_us,
            ).predicted_peak_u_us
            if extra:
                row["fetch16_gain_us" if extra == 16 else f"stress{extra}_gain_us"] = gain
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

    def __init__(self, path, model, program=None, workers=1, *, fetch_stalls=False, prefetch_bytes=1024):
        self.path, self.model, self.program, self.workers = path, model, program, workers
        self.fetch_stalls = fetch_stalls
        self.fetch_config = None
        sha = hashlib.sha256()
        if fetch_stalls:
            if program is None:
                raise ValueError("flash stall replay requires a branch program")
            import layout_fetch

            sha.update(Path(layout_fetch.__file__).read_bytes())
            self.fetch_window = layout_fetch.fetch_window
            self.fetch_config = native.FetchConfig(prefetch_bytes=prefetch_bytes)
            sha.update(repr(self.fetch_config).encode())
        for filename in (__file__, native.__file__, replay.__file__, lm.__file__, records.__file__,
                         teensy_memory.__file__):
            sha.update(Path(filename).read_bytes())
        sha.update(repr((lm.CACHE_LINE_BYTES, lm.CACHE_SETS, lm.CACHE_WAYS)).encode())
        sha.update(native.build_digest().encode())
        if program is not None:
            for data in (program.pc, program.width, program.kind, program.target):
                sha.update(data.tobytes())
            sha.update(records.json_digest(program.placement).encode())
        self.version = records.json_digest((sha.hexdigest(), repr(model)))
        with closing(sqlite3.connect(path)) as db, db:
            db.execute("PRAGMA journal_mode=WAL")
            db.execute("CREATE TABLE IF NOT EXISTS features(key TEXT PRIMARY KEY, data TEXT NOT NULL)")
            db.execute("CREATE TABLE IF NOT EXISTS windows(key TEXT PRIMARY KEY, sha TEXT NOT NULL)")

    def compare(self, meta, layouts, frames=None):
        """Return frame -> rows aligned with layouts[1:]. The control is layouts[0]."""
        names = meta.selectors
        if any(name.startswith("itcm:") for name in names):
            raise ValueError("physical replay needs flash-only runs")
        windows = [w for w in meta.windows if frames is None or w.frame in frames]
        control = replay.trace_placement(names, layouts[0])
        views, order = {}, []
        for layout in layouts[1:]:
            view = replay.trace_placement(names, layout)
            key = records.json_digest(view)
            views[key] = view
            order.append(key)
        context = records.json_digest((self.version, names, control))
        path = getattr(meta, "runs_bin_path", None)
        stamp = file_version(path) if path else None
        result, pending, inserts = {}, [], []

        def calculate(job):
            window, token, runs, missing = job
            if runs is None:
                runs = compact.load_compact_window_runs(meta, window)
            batch = [control, *(views[key] for key in missing)]
            computed = extract(runs, names, batch, self.model, self.program)
            if self.fetch_stalls:
                stream = self.fetch_window(self.program, names, runs)
                for row, candidate in zip(computed[1:], batch[1:], strict=True):
                    row.update(stream.features(control, candidate, self.fetch_config))
            return token, missing, computed[1:]

        with closing(sqlite3.connect(self.path, timeout=60)) as db, db:
            stamps = []
            for window in windows:
                ref = records.json_digest((str(path), stamp, window.byte_offset, window.n_runs)) if stamp else None
                saved = db.execute("SELECT sha FROM windows WHERE key=?", (ref,)).fetchone() if ref else None
                runs = None
                if saved:
                    content = saved[0]
                else:
                    runs = compact.load_compact_window_runs(meta, window)
                    content = hashlib.sha256(runs).hexdigest()
                    if ref:
                        stamps.append((ref, content))
                token = records.json_digest((context, content))
                values, missing = {}, []
                for key in views:
                    record = db.execute("SELECT data FROM features WHERE key=?", (token + key,)).fetchone()
                    if record:
                        values[key] = json.loads(record[0])
                    else:
                        missing.append(key)
                result[window.frame] = values
                if missing:
                    pending.append((window, token, runs, missing))
            if pending:
                with ThreadPoolExecutor(max_workers=self.workers) as pool:
                    for job, (token, missing, computed) in zip(pending, pool.map(calculate, pending), strict=True):
                        for key, value in zip(missing, computed, strict=True):
                            result[job[0].frame][key] = value
                            inserts.append((token + key, json.dumps(value, allow_nan=False)))
            if path and file_version(path) != stamp:
                raise ValueError(f"trace changed during replay: {path}")
            if stamps:
                db.executemany("INSERT OR IGNORE INTO windows VALUES (?,?)", stamps)
            if inserts:
                db.executemany("INSERT OR IGNORE INTO features VALUES (?,?)", inserts)
        return {f: [values[key] for key in order] for f, values in result.items()}
