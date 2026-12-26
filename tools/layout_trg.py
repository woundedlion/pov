# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Placement-independent temporal reuse graphs for the Phantasm instruction cache."""

from __future__ import annotations

from array import array
from collections import Counter
from collections.abc import Mapping, Sequence
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
import json
from pathlib import Path
import struct
from tempfile import TemporaryDirectory

import hot_layout as hl
import layout_cache as lc
import layout_compact as compact
import layout_model as lm
from layout_records import SearchDefaults, is_itcm
import layout_reference as lref
from teensy_memory import REGION_BOUNDS, region_for_address

TRG_SCHEMA_VERSION = 1
TRG_CODE: tuple[str, ...] = ("hot_layout.py", "layout_compact.py", "layout_trg.py", "teensy_memory.py")
VirtualLine = tuple[str | int, int]
EpisodeRows = tuple[tuple[tuple[int, int], ...], ...]


@dataclass(frozen=True)
class TrgWindow:
    """Dense virtual lines, per-reused-line (intervening mask, count) rows and loop frequencies."""

    workload_id: str
    frame: int
    lines: tuple[VirtualLine, ...]
    episodes: EpisodeRows
    clusters: dict[int, float]
    unmodeled_reuses: int = 0

    def lru_refills(self, colors: Mapping[str, int]) -> int:
        """Cold two-way LRU misses from compulsory touches and retained episodes."""
        sets = [((colors[f] if isinstance(f, str) else 0) + k) % hl.CACHE_SETS for f, k in self.lines]
        masks = [0] * hl.CACHE_SETS
        for u, s in enumerate(sets):
            masks[s] |= 1 << u
        return len(self.lines) + sum(
            count for s, row in zip(sets, self.episodes)
            for mask, count in row if (mask & masks[s]).bit_count() >= 2
        )


def seed_colors(ref_state: lref.ReferenceState, active: set[str]) -> dict[str, int]:
    """Replan gated and warm orders with line-aligned active sections."""
    alignments = {
        key: max(hl.CACHE_LINE_BYTES, a) if ref_state.selector_by_key.get(key) in active else a
        for key, a in ref_state.alignments.items()
    }
    hot_sets = ref_state.hot_sets
    if hot_sets is None:
        hot_sets = {}
        for name, gate in ref_state.gated_by_effect.items():
            group = hl.EffectHotSet(name)
            group.gated = sorted(gate, key=ref_state.selector_by_key.get)
            group.ranked = [(0, key) for key in group.gated]
            group.order = {key: i for i, key in enumerate(group.gated)}
            hot_sets[name] = group
    hot, warm = hl.plan_layout(
        ref_state.program, hot_sets, ref_state.warm or [], ref_state.warm_sets or {},
        alignments, ref_state.start,
    )
    order = hot + warm
    addresses = hl.section_addresses(ref_state.program, order, alignments, ref_state.start)
    rest = [key for key, sel in ref_state.selector_by_key.items() if key not in addresses and sel in active]
    cold = hl.planned_end(ref_state.program, order, alignments, ref_state.start) + ref_state.cold_offset
    addresses.update(hl.placed(ref_state.program, rest, alignments, cold))
    colors = {}
    for key, address in addresses.items():
        sel = ref_state.selector_by_key.get(key)
        if sel in active:
            colors[sel] = address // hl.CACHE_LINE_BYTES % hl.CACHE_SETS
    for name, gate in ref_state.gated_by_effect.items():
        if not active.issuperset(map(ref_state.selector_by_key.get, gate)):
            continue
        depth = Counter(
            (colors[ref_state.selector_by_key[key]] + k) % hl.CACHE_SETS
            for key in gate for k in hl.lines_of(0, ref_state.program.by_key[key].size)
        )
        if max(depth.values(), default=0) > hl.MAX_LINES_PER_SET:
            raise hl.LayoutError(f"no line-aligned seed satisfying gate {name}")
    return colors


@dataclass
class _Block:
    """Line union and masks before the first and after the last touch of each line."""

    mask: int
    before: dict[int, int]
    after: dict[int, int]


def _join(blocks: Sequence[_Block], count: int, rows: list[dict[int, int]]) -> _Block:
    """Count reuses crossing block boundaries once per occurrence of this sequence."""
    first = blocks[0]
    before = first.before.copy()
    mask = first.mask
    last = dict.fromkeys(before, 0)
    following = [0]
    for index, block in enumerate(blocks[1:], start=1):
        for u, prefix in block.before.items():
            prev = last.get(u)
            if prev is None:
                before[u] = prefix | mask
            else:
                competitors = blocks[prev].after[u] | following[prev] | prefix
                if competitors.bit_count() >= 2:
                    row = rows[u]
                    row[competitors] = row.get(competitors, 0) + count
            last[u] = index
        mask |= block.mask
        for k in range(index):
            following[k] |= block.mask
        following.append(0)
    after = blocks[-1].after.copy()
    for u, k in last.items():
        if u not in after:
            after[u] = blocks[k].after[u] | following[k]
    return _Block(mask, before, after)


def _episodes(
    runs: array, bases: Sequence[tuple[str | int, int] | None],
) -> tuple[tuple[VirtualLine, ...], list[dict[int, int]]]:
    """Fold repeated run sequences, retaining only window-local line indices."""
    run_ids: dict[bytes, int] = {}
    stream = [run_ids.setdefault(item, len(run_ids)) for item, in struct.iter_unpack(f"{lm.RUN.size}s", runs)]
    lines: dict[VirtualLine, int] = {}
    rows: list[dict[int, int]] = []
    blocks = []
    counts = None
    for raw, run_id in run_ids.items():
        sid, offset, length, repeat = lm.RUN.unpack(raw)
        base = bases[sid]
        mask = 0
        before = {}
        if base is not None:
            owner, start = base
            for line in hl.lines_of(start + offset, length):
                u = lines.setdefault((owner, line), len(lines))
                if u == len(rows):
                    rows.append({})
                before[u] = mask
                mask |= 1 << u
        after = {u: mask ^ prefix ^ (1 << u) for u, prefix in before.items()}
        # Consecutive lines within one cache way always occupy distinct sets.
        if repeat > 1 and len(before) > hl.CACHE_SETS:
            if counts is None:
                counts = Counter(stream)
            for u in before:
                competitors = mask ^ (1 << u)
                row = rows[u]
                row[competitors] = row.get(competitors, 0) + (repeat - 1) * counts[run_id]
        blocks.append(_Block(mask, before, after))

    while len(stream) > 1:
        groups = {}
        next_stream = []
        start = 0
        # Splits at local minima keep recurring loops aligned across iterations.
        for i in range(2, len(stream) - 1):
            if i - start >= 8 or (i - start >= 2 and stream[i - 1] > stream[i] <= stream[i + 1]):
                next_stream.append(groups.setdefault(tuple(stream[start:i]), len(groups)))
                start = i
        next_stream.append(groups.setdefault(tuple(stream[start:]), len(groups)))
        stream = next_stream
        counts = Counter(stream)
        blocks = [_join([blocks[j] for j in group], counts[idx], rows)
                  for group, idx in groups.items()]
    return tuple(lines), rows


def extract_window(
    meta: compact.CompactTraceMeta,
    win: compact.CompactWindowMeta,
    bases: Sequence[tuple[str | int, int] | None],
    max_episodes_per_window: int,
) -> TrgWindow:
    """Extract the most frequent reuses and cycle-normalized clusters across a whole frame."""
    lines, rows = _episodes(compact.load_compact_window_runs(meta, win), bases)
    dropped = 0
    if sum(map(len, rows)) > max_episodes_per_window:
        frequencies = Counter(n for row in rows for n in row.values())
        remaining = max_episodes_per_window
        for cutoff in sorted(frequencies, reverse=True):
            if frequencies[cutoff] >= remaining:
                break
            remaining -= frequencies[cutoff]
        for u, row in enumerate(rows):
            keep = {mask: n for mask, n in row.items() if n > cutoff}
            if remaining:
                for mask in sorted(mask for mask, n in row.items() if n == cutoff)[:remaining]:
                    keep[mask] = cutoff
                    remaining -= 1
            dropped += sum(row.values()) - sum(keep.values())
            rows[u] = keep
    totals = Counter()
    for u, row in enumerate(rows):
        bit = 1 << u
        for mask, n in row.items():
            if mask.bit_count() < 16:
                totals[mask | bit] += n
    clusters = {mask: n / mask.bit_count() for mask, n in totals.items()}
    return TrgWindow(meta.workload_id, win.frame, lines,
                     tuple(tuple(row.items()) for row in rows), clusters, dropped)


def repair_window(ref: lref.ReferenceState, meta: compact.CompactTraceMeta,
                  win: compact.CompactWindowMeta, limit: int, *, pin_gated: bool = False) -> TrgWindow:
    """Sample across the reuse tail when high-frequency episodes missed a peak regression."""
    lines, rows = _episodes(compact.load_compact_window_runs(meta, win), _bases(ref, meta, pin_gated))
    stride = max(1, (sum(map(len, rows)) + limit - 1) // limit)
    offset = 0
    episodes = []
    for row in rows:
        episodes.append(tuple((mask, count * stride) for i, (mask, count) in enumerate(row.items())
                              if (offset + i) % stride == 0))
        offset += len(row)
    return TrgWindow(meta.workload_id, win.frame, lines, tuple(episodes), {})


def _bases(
    ref: lref.ReferenceState, meta: compact.CompactTraceMeta, pin_gated: bool,
) -> list[tuple[str | int, int] | None]:
    """Index movable byte offsets and fixed block-physical addresses by compact selector ID."""
    result = []
    for selector in meta.selectors:
        key = ref.key_by_selector.get(selector)
        if is_itcm(selector):
            result.append(None)
        elif key is not None and not (pin_gated and key in ref.gated):
            result.append((selector, 0))
        else:
            address = ref.reference_placement[selector][0]
            if region_for_address(address) != "FLASH":
                result.append(None)
            else:
                block = 0 if address < ref.start else 1 if address < ref.ref_cold_end else 2
                result.append((block, address))
    return result


def _self_check(
    ref: lref.ReferenceState, meta: compact.CompactTraceMeta, win: compact.CompactWindowMeta,
    window: TrgWindow, seed: Mapping[str, int], bases: Sequence[tuple[str | int, int] | None],
) -> None:
    """Compare unpruned reuse counts to physical cold LRU on disjoint pages at the seed colors."""
    if window.unmodeled_reuses:
        window = extract_window(meta, win, bases, 1 << 63)
    runs = compact.load_compact_window_runs(meta, win)
    addresses = []
    cursor = REGION_BOUNDS["FLASH"][1]
    for selector, base in zip(meta.selectors, bases):
        if base is None:
            addresses.append(None)
        elif isinstance(base[0], int):
            addresses.append(base[1])
        else:
            address = cursor + seed.get(selector, 0) * hl.CACHE_LINE_BYTES
            addresses.append(address)
            cursor = hl.align_up(address + ref.reference_placement[selector][1], hl.CACHE_WAY_BYTES)

    lines: list[int] = []
    for sid, offset, length, repeat in lm.RUN.iter_unpack(runs):
        if addresses[sid] is None:
            continue
        touched = hl.lines_of(addresses[sid] + offset, length)
        # Repeats of a run that fits in the cache are hits.
        lines.extend(touched if len(touched) <= hl.CACHE_SETS else list(touched) * repeat)
    replay = lm.full_replay_two_way(lines, policy="lru", initial_state="cold")
    predicted = window.lru_refills(seed)
    if predicted != replay.refills:
        raise hl.LayoutError(f"{meta.workload_id} frame {win.frame}: TRG {predicted} != LRU {replay.refills}")


def _save_windows(path: Path, windows: Sequence[TrgWindow]) -> None:
    """Stream per-frame records with hexadecimal masks to the TRG cache."""
    with path.open("w", encoding="utf-8") as out:
        for window in windows:
            record = [
                window.workload_id, window.frame, window.lines,
                [[[hex(mask), n] for mask, n in row] for row in window.episodes],
                {hex(mask): freq for mask, freq in window.clusters.items()},
                window.unmodeled_reuses,
            ]
            out.write(json.dumps(record, separators=(",", ":")) + "\n")


def _load_windows(path: Path) -> list[TrgWindow]:
    """Restore dense episode rows, integer masks and cycle counts."""
    windows = []
    with path.open(encoding="utf-8") as source:
        for line in source:
            wid, frame, lines, rows, clusters, dropped = json.loads(line)
            windows.append(TrgWindow(
                wid, frame, tuple((f, k) for f, k in lines),
                tuple(tuple((int(mask, 16), n) for mask, n in row) for row in rows),
                {int(mask, 16): freq for mask, freq in clusters.items()}, dropped,
            ))
    return windows


def build_trg(
    ref_state: lref.ReferenceState,
    compact_traces: Mapping[str, compact.CompactTraceMeta],
    *,
    workers: int,
    max_episodes_per_window: int = SearchDefaults.max_episodes_per_window,
    cache: lc.StageCache | None = None,
    hex_sha256: str = "",
    manifest_sha256: str = "",
    pin_gated: bool = False,
) -> tuple[list[TrgWindow], dict[str, int]]:
    """Build or load reuse graphs and generate a feasible line-aligned seed for active selectors.

    `pin_gated` keeps gated sections at their reference addresses, out of the active selectors.
    """
    if max_episodes_per_window < 1:
        raise ValueError("max_episodes_per_window must be positive")
    traces = sorted(compact_traces.items())
    jobs = [(meta, win, _bases(ref_state, meta, pin_gated), max_episodes_per_window)
            for _, meta in traces for win in meta.windows]
    windows = None
    if cache is not None:
        key = cache.key("trg", {
            "hex_sha256": hex_sha256, "manifest_sha256": manifest_sha256,
            "parent_layout_sha256": ref_state.parent_layout_sha256,
            "compact_traces_digest": lc.digest([
                (wid, meta.workload_id, meta.selectors, meta.windows, lc.file_digest(meta.runs_bin_path))
                for wid, meta in traces
            ]),
            "max_episodes_per_window": max_episodes_per_window,
            "pin_gated": pin_gated,
            "version": TRG_SCHEMA_VERSION,
            "code": lc.code_digest(TRG_CODE),
        })
        if cache.get("trg", key) is not None:
            windows = _load_windows(cache.entry_dir("trg", key) / "windows.jsonl")

    fresh = windows is None
    if fresh:
        if workers > 1 and len(jobs) > 1:
            with ProcessPoolExecutor(max_workers=min(workers, len(jobs))) as pool:
                tasks = [pool.submit(extract_window, *job) for job in jobs]
                windows = [task.result() for task in tasks]
        else:
            windows = [extract_window(*job) for job in jobs]
    active = set() if pin_gated else {ref_state.selector_by_key[key] for key in ref_state.gated}
    active.update(f for window in windows for f, _ in window.lines if isinstance(f, str))
    seed = seed_colors(ref_state, active)
    if fresh:
        checks = [(job, w) for job, w in zip(jobs, windows) if len({owner for owner, _ in w.lines}) > 1]
        if checks:
            (meta, win, bases, _), window = min(checks, key=lambda item: item[0][1].n_runs)
            _self_check(ref_state, meta, win, window, seed, bases)
        if cache is not None:
            with TemporaryDirectory() as temp:
                path = Path(temp) / "windows.jsonl"
                _save_windows(path, windows)
                cache.put("trg", key, {"windows": len(windows)}, files={path.name: path})
    return windows, seed
