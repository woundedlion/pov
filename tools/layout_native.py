# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Optional single-threaded offline replay for an explicit HS_LAYOUT_NATIVE library."""

from __future__ import annotations

import argparse
from array import array
import ctypes as ct
from dataclasses import dataclass
from functools import lru_cache
import logging
import os
from pathlib import Path
import subprocess
import tempfile

import layout_cache as lc
import layout_model as lm

# Names the compiled library for native replay.
LIBRARY_ENV = "HS_LAYOUT_NATIVE"

_U32 = ct.c_uint32
_U64 = ct.c_uint64
_SIZE = ct.c_size_t
_WORDS = ct.POINTER(_U32)
_EVENTS = ct.POINTER(_U64)

# Mirror of the flag bits in layout_native.cpp.
PROMOTE = 1
ADVERSE = 2
LOCALITY = 4
COMPARE = 8
COUNTS_ONLY = 16


class _Counts(ct.Structure):
    """Per-placement totals produced by layout_batch."""

    _fields_ = [(name, _U64) for name in (
        "accesses", "crossings", "distance", "misses", "sequential", "alt_misses", "alt_sequential",
    )] + [("touches", _U64 * lm.CACHE_SETS)]


@lru_cache(maxsize=4)
def _load(name):
    """Bind the requested ABI once in each offline worker."""
    if name:
        try:
            path = Path(name).resolve(strict=True)
            digest = lc.file_digest(path)
            lib = ct.CDLL(str(path))
            if lib.layout_abi() != 1:
                raise ValueError("unsupported layout ABI")
            lib.layout_batch.argtypes = [
                _WORDS, _SIZE, _WORDS, _SIZE, _SIZE, _U32, _WORDS, _SIZE,
                ct.POINTER(_Counts), ct.POINTER(_EVENTS), ct.POINTER(ct.c_void_p),
            ]
            lib.layout_release.argtypes = [ct.c_void_p]
            lib.layout_release.restype = None
            lib.layout_set.argtypes = [_EVENTS, _SIZE, _U32, _WORDS, _SIZE, _EVENTS]
            lib.layout_belady.argtypes = [
                _WORDS, _SIZE, _SIZE, _SIZE, ct.POINTER(ct.c_uint8),
            ]
            return lib, digest
        except (OSError, AttributeError, ValueError) as exc:
            logging.getLogger(__name__).warning("Using Python replay for %s: %s", name, exc)
    return None, "python"


def library_path() -> str | None:
    """Library that the environment selects, if any."""
    return os.environ.get(LIBRARY_ENV)


def enabled() -> bool:
    """Whether a compatible native backend is explicitly selected."""
    return _load(library_path())[0] is not None


def build_digest() -> str:
    """Identify the loaded binary or the Python fallback for checkpoint keys."""
    return _load(library_path())[1]


def _backend():
    """Require an active library for a direct native call."""
    lib, _ = _load(library_path())
    if lib is None:
        raise RuntimeError(f"{LIBRARY_ENV} must name a compatible shared library")
    return lib


def _words(values):
    """Borrow a contiguous native-endian 32-bit array or copy a sequence."""
    if not isinstance(values, array) or values.typecode != "I":
        values = array("I", values)
    if values.itemsize != 4:
        raise ValueError("expected 32-bit words")
    return (_U32 * len(values)).from_buffer(values)


def _options(policy, initial_state, warm):
    """Encode the hit policy and initial state for the C ABI."""
    lm.require_per_set_policy(policy)
    state = lm.normalize_initial_state(initial_state, warm)
    flags = (PROMOTE if policy in ("lru", "plru") else 0) | (ADVERSE if state == "adversarial" else 0)
    return state, flags, _words(warm if state == "warmup" else ())


def replay_set(events, *, policy, initial_state, set_warmup):
    """Return first touches, misses and ordered miss events for one dirty set."""
    _, flags, warm = _options(policy, initial_state, set_warmup)
    pairs = array("Q", (item for pair in events for item in pair))
    if len(pairs) != 2 * len(events):
        raise ValueError("expected pairs of access key and line")
    data = (_U64 * len(pairs)).from_buffer(pairs)
    counts = (_U64 * 2)()
    if _backend().layout_set(data, len(events), flags, warm, len(warm), counts):
        raise MemoryError("native set replay failed")
    return counts[0], counts[1], tuple(
        (pairs[i], pairs[i + 1]) for i in range(0, counts[1] * 2, 2)
    )


def replay_batch(
    runs_arr, selectors, placements, *, policy="lru", warmup_lines=(), initial_state=None,
    compute_locality=True, adversarial_counts=None, counts_only=False,
):
    """Replay the same compact window on packed placements in input order."""
    lib = _backend()
    runs = _words(runs_arr)
    if len(runs) % 4:
        raise ValueError("incomplete compact run")
    full_warm = tuple(map(int, warmup_lines))
    state, flags, warm = _options(policy, initial_state, full_warm)
    flags |= LOCALITY if compute_locality else 0
    flags |= COMPARE if adversarial_counts is not None else 0
    flags |= COUNTS_ONLY if counts_only else 0
    placements = tuple(placements)
    bases = _words(
        0xFFFFFFFF if base is None else base
        for placement in placements for base in lm.flash_bases(selectors, placement)
    )
    stats = (_Counts * len(placements))()
    events = _EVENTS()
    owner = ct.c_void_p()
    status = lib.layout_batch(
        runs, len(runs) // 4, bases, len(selectors), len(placements), flags,
        warm, len(warm), stats, ct.byref(events), ct.byref(owner),
    )
    if status < 0:
        raise MemoryError("native replay failed")
    if status:
        raise ValueError("invalid compact run or access key overflow")
    try:
        if adversarial_counts is not None:
            adversarial_counts.extend(
                (c.alt_sequential, c.alt_misses - c.alt_sequential) for c in stats
            )
        if counts_only:
            return [(c.sequential, c.misses - c.sequential) for c in stats]
        results = []
        offset = 0
        for counts, placement in zip(stats, placements):
            buckets = [[] for _ in range(lm.CACHE_SETS)]
            for i in range(offset, offset + counts.misses * 2, 2):
                line = events[i + 1]
                buckets[line % lm.CACHE_SETS].append((events[i], line))
            offset += counts.misses * 2
            result = lm.TwoWayReplayState(
                policy=policy, initial_state=state, accesses=counts.accesses,
                first_touches=sum(counts.touches), refills=counts.misses,
                sequential_refills=counts.sequential,
                nonsequential_refills=counts.misses - counts.sequential,
                first_touches_by_set=tuple(counts.touches),
                refills_by_set=tuple(map(len, buckets)),
                refill_events_by_set=tuple(map(tuple, buckets)),
                replayed_sets=frozenset(range(lm.CACHE_SETS)),
                placement=dict(placement), warmup_lines=full_warm,
            )
            results.append((result, counts.crossings, counts.distance))
        return results
    finally:
        lib.layout_release(owner)


def replay(runs_arr, selectors, placement, **options):
    """Replay a single compact window."""
    return replay_batch(runs_arr, selectors, [placement], **options)[0]


def _optimal(lines, warmup_lines, capacity):
    """Return one byte per measured access after the shared warm prefix."""
    if capacity < 0:
        raise ValueError("capacity must be nonnegative")
    if warmup_lines:
        stream = array("I", warmup_lines)
        stream.extend(lines)
    else:
        stream = lines
    words = _words(stream)
    hits = (ct.c_uint8 * (len(words) - len(warmup_lines)))()
    if _backend().layout_belady(words, len(words), len(warmup_lines), capacity, hits):
        raise MemoryError("native Belady replay failed")
    return bytes(hits)


def belady_hits(lines, warmup_lines=(), capacity=lm.FULL_CACHE_LINES):
    """Return the measured optimal hit vector for per-access comparisons."""
    return list(map(bool, _optimal(lines, warmup_lines, capacity)))


def belady(lines, warmup_lines=(), capacity=lm.FULL_CACHE_LINES):
    """Return the measured fully associative optimal refill count."""
    return _optimal(lines, warmup_lines, capacity).count(0)


@dataclass(frozen=True)
class Predictor:
    """Experimental PC indexing, associativity and branch class mask.

    The default approximates the short taken conditional chains on a Teensy
    4.0. Fully associative LRU and two-bit counters are hypotheses. Mask bits
    are conditional, jump, call and indirect in increasing order. Reach is the
    exclusive distance between aligned 8-byte fetch groups, zero for unlimited.
    """

    sets: int = 1
    ways: int = 16
    shift: int = 1
    fold: int = 0
    kinds: int = 1
    reach: int = 4096


@dataclass(frozen=True)
class BranchStats:
    """Counts for a cold frame. Evictions are included in misses."""

    branches: int
    taken: int
    misses: int
    evictions: int
    direction_errors: int
    target_errors: int
    long_taken: int

    @property
    def errors(self):
        """Count failed dynamic predictions including out-of-range transfers."""
        return self.misses + self.direction_errors + self.target_errors + self.long_taken


def _check_words(data, columns=None):
    """Reject anything but a contiguous uint32 vector, or matrix of `columns` columns."""
    import numpy as np

    shape = () if columns is None else (columns,)
    if (not isinstance(data, np.ndarray) or data.dtype != np.uint32 or data.ndim != 1 + len(shape)
            or data.shape[1:] != shape or not data.flags.c_contiguous or not data.flags.aligned):
        raise ValueError(f"expected contiguous uint32 {f'rows of {columns}' if shape else 'values'}")


def _predictor_args(config, *others):
    """Return a predictor's parameters, then `others`, checked to fit an unsigned word each."""
    args = (config.sets, config.ways, config.shift, config.fold, config.kinds, config.reach, *others)
    if any(type(v) is not int or not 0 <= v < 2**32 for v in args):
        raise ValueError("invalid predictor or fetch parameter")
    return args


def predict_branches(events, config=Predictor()):
    """Run a cold predictor over (source, taken destination or zero, kind) rows."""
    _check_words(events, 3)
    args = _predictor_args(config)
    try:
        fn = _backend().layout_predict_v1
    except AttributeError as exc:
        raise RuntimeError(f"rebuild {LIBRARY_ENV} with branch support") from exc
    fn.argtypes = [ct.c_void_p, ct.c_size_t, *([_U32] * 6), ct.POINTER(_U64)]
    counts = (_U64 * 7)()
    status = fn(events.ctypes.data, len(events), *args, counts)
    if status < 0:
        raise MemoryError("predictor allocation failed")
    if status:
        raise ValueError("invalid branch stream or geometry")
    return BranchStats(*counts)


@dataclass(frozen=True)
class FetchConfig:
    """Cold replay hypotheses. Costs are in core cycles, issue_bytes is per cycle.

    prefetch_bytes includes the requested 32-byte line. Zero disables read-ahead.
    dynamic enables tagged prediction over the static backward-taken heuristic.
    tag_bits retains low PC bits, allowing experimental false hits below 32.
    """

    prefetch_bytes: int = 1024
    dynamic: bool = True
    predictor: Predictor = Predictor(kinds=15)
    startup_cycles: int = 100
    line_cycles: int = 192
    abort_cycles: int = 20
    branch_cycles: int = 4
    issue_bytes: int = 4
    tag_bits: int = 32


@dataclass(frozen=True)
class FetchStats:
    """Exposed line waits and branch recovery, overlapping flash activity and request counts.

    Misses are attributed to the request initiating a fill. Buffer hits include
    joins to a transfer in progress. Busy cycles stop at the final execution cycle.
    """

    stall_cycles: int
    busy_cycles: int
    demand_misses: int
    speculative_misses: int
    buffer_hits: int
    aborts: int
    branches: int
    wrong_predictions: int
    elapsed_cycles: int


def fetch_replay(runs, bases, sites, config=FetchConfig()):
    """Replay flash runs (selector, offset, length, repeat) and relocated branches.

    Sites are sorted (selector, offset, width, kind, target) rows. Addresses
    are byte PCs with zero for an unknown target. All arrays are native uint32.
    """
    _check_words(runs, 4)
    _check_words(bases)
    _check_words(sites, 5)
    if type(config.dynamic) is not bool:
        raise ValueError("dynamic must be boolean")
    args = _predictor_args(
        config.predictor, config.prefetch_bytes, int(config.dynamic), config.startup_cycles, config.line_cycles,
        config.abort_cycles, config.branch_cycles, config.issue_bytes, config.tag_bits)
    try:
        fn = _backend().layout_fetch_v1
    except AttributeError as exc:
        raise RuntimeError(f"rebuild {LIBRARY_ENV} with ordered fetch support") from exc
    fn.argtypes = [ct.c_void_p, _SIZE] * 3 + [_WORDS, _EVENTS]
    counts = (_U64 * 9)()
    status = fn(runs.ctypes.data, len(runs), bases.ctypes.data, len(bases), sites.ctypes.data, len(sites),
                (_U32 * len(args))(*args), counts)
    if status < 0:
        raise MemoryError("fetch replay allocation failed")
    if status:
        raise ValueError("invalid fetch geometry, branch sites or compact runs")
    return FetchStats(*counts)



def build(output: Path) -> None:
    """Compile the host backend with CXX or the platform's C++ compiler."""
    compiler = os.environ.get("CXX", "cl" if os.name == "nt" else "c++")
    source = str(Path(__file__).resolve().with_suffix(".cpp"))
    target = str(output.resolve())
    output.parent.mkdir(parents=True, exist_ok=True)
    if Path(compiler).stem.lower() in ("cl", "clang-cl"):
        command = [compiler, "/nologo", "/LD", "/EHsc", "/O2", "/std:c++17",
                   source, "/link", "/OUT:" + target, "/IMPLIB:layout_native.lib"]
    else:
        pic = [] if os.name == "nt" else ["-fPIC"]
        command = [compiler, "-shared", *pic, "-std=c++17", "-O3", source, "-o", target]
    with tempfile.TemporaryDirectory() as tmp:
        subprocess.run(command, cwd=tmp, check=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path, required=True, metavar="LIBRARY")
    build(parser.parse_args().build)
