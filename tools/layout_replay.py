# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Flash cache replay and optional branch reconstruction from compact trace windows."""

from __future__ import annotations

from array import array
from collections.abc import Callable, Iterable, Mapping, Sequence
from dataclasses import asdict, dataclass
import hashlib
import re
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    import numpy as np

import hot_layout as hl
import layout_model as lm
import layout_native
import layout_records as lr
from teensy_memory import is_flash_code_span


def replay(runs_arr, selectors, placement, **options):
    """Dispatch one compact window to the configured offline backend."""
    implementation = layout_native.replay if layout_native.enabled() else replay_python
    return implementation(runs_arr, selectors, placement, **options)


def replay_batch(runs_arr, selectors, placements, **options):
    """Replay multiple placements against a shared compact window."""
    if layout_native.enabled():
        return layout_native.replay_batch(runs_arr, selectors, placements, **options)
    return [replay_python(runs_arr, selectors, placement, **options) for placement in placements]


def refill_counts_batch(runs_arr, selectors, placements, **options) -> list[tuple[int, int]]:
    """Return sequential and other refill counts for each placement."""
    if layout_native.enabled():
        return layout_native.replay_batch(runs_arr, selectors, placements, counts_only=True, **options)
    return [state.refill_counts for state, _, _ in replay_batch(runs_arr, selectors, placements, **options)]


def selector_resolver(placement: Mapping[str, tuple[int, int]]) -> Callable[[str], str]:
    """Map selector names from another link to the names `placement` uses.

    A linker island label is dropped only when `placement` has a unique stub for
    the symbol. The returned callable raises `ValueError` for any other name.
    """
    stubs: dict[str, list[str]] | None = None

    def resolve(name: str) -> str:
        nonlocal stubs
        if name in placement:
            return name
        if not name.startswith(lr.VENEER_PREFIX):
            raise ValueError(f"missing trace selector {name!r}")
        target = lr.veneer_symbol(name)
        if stubs is None:
            stubs = {}
            for key in placement:
                if key.startswith(lr.VENEER_PREFIX):
                    stubs.setdefault(lr.veneer_symbol(key), []).append(key)
        matches = stubs.get(target, [])
        if not target or len(matches) != 1:
            raise ValueError(f"expected a unique relinked veneer for {name!r}")
        return matches[0]

    return resolve


def trace_placement(
    selectors: Sequence[str], placement: Mapping[str, tuple[int, int]],
) -> lm.Placement:
    """Resolve the flash selectors of a trace to their spans in `placement`."""
    resolve = selector_resolver(placement)
    return {name: placement[resolve(name)] for name in selectors if not lr.is_itcm(name)}


def fetch_footprint_counts(
    runs_arr: array,
    selectors: Sequence[str],
    placements: Sequence[Mapping[str, tuple[int, int]]],
    *,
    policy: str = "round_robin",
    extra_bytes: int = lm.CACHE_LINE_BYTES,
) -> list[tuple[int, int]]:
    """Stress each flash run with trailing fetches, returning sequential and other misses.

    The replay starts with a cold cache. The extension may cross a section boundary. Apply the same extension to
    both images. Zero bytes reproduces demand replay at the supplied addresses.
    """
    if not isinstance(extra_bytes, int) or isinstance(extra_bytes, bool) or extra_bytes < 0:
        raise ValueError("extra_bytes must be a non-negative integer")
    if len(runs_arr) % 4:
        raise ValueError("incomplete compact run")
    resolved = [trace_placement(selectors, p) for p in placements]
    for candidate in resolved[1:]:
        for name, (_, size) in candidate.items():
            if size != resolved[0][name][1]:
                raise ValueError(f"trace selector {name!r} changed size")
    runs = runs_arr
    if extra_bytes:
        runs = array("I", runs_arr)
        try:
            import numpy as np
        except ImportError:
            lengths = runs[2::4]
            if lengths and (not min(lengths) or max(lengths) + extra_bytes > lm.MAX_RUN_WORD):
                raise ValueError("invalid compact run length")
            runs[2::4] = array("I", (size + extra_bytes for size in lengths))
        else:
            lengths = np.frombuffer(runs, dtype=np.uint32)[2::4]
            if lengths.size:
                if not lengths.min() or int(lengths.max()) + extra_bytes > lm.MAX_RUN_WORD:
                    raise ValueError("invalid compact run length")
                lengths += extra_bytes
    return refill_counts_batch(runs, selectors, resolved, policy=policy, compute_locality=False)


def replay_python(
    runs_arr: array,
    selectors: Sequence[str],
    placement: Mapping[str, tuple[int, int]],
    *,
    policy: str = "lru",
    warmup_lines: Sequence[int] = (),
    initial_state: str | None = None,
    compute_locality: bool = True,
    adversarial_counts: list[tuple[int, int]] | None = None,
) -> tuple[lm.TwoWayReplayState, int, int]:
    """Replay one window and optionally append adversarial sequential and nonsequential counts."""
    lm.require_per_set_policy(policy)
    warm = tuple(int(line) for line in warmup_lines)
    state = lm.normalize_initial_state(initial_state, warm)
    promote = policy in lm.PROMOTING_POLICIES
    adversarial = state == "adversarial"
    n_sets, set_mask, line_shift = hl.CACHE_SETS, hl.CACHE_SET_MASK, hl.CACHE_LINE_SHIFT
    older: list[int | None] = [None] * n_sets
    newer: list[int | None] = [None] * n_sets
    if state == "warmup":
        for line in warm:
            index = line & set_mask
            if newer[index] != line and (promote or older[index] != line):
                older[index], newer[index] = newer[index], line

    bases = lm.flash_bases(selectors, placement)
    events: list[list[tuple[int, int]]] = [[] for _ in range(n_sets)]
    seen: set[int] = set()
    accesses = step = sequential = crossings = distance = 0
    alt_old = [None] * n_sets
    alt_new = [None] * n_sets
    alt_total = alt_seq = 0
    alt_prev = -2
    prev_last = None
    prev_miss = -2
    shift = lm.STEP_KEY_SHIFT
    for sid, offset, length, repeat in lm.RUN.iter_unpack(runs_arr):
        if length == 0 or repeat == 0:
            raise ValueError("compact run length and repeat must be positive")
        start = bases[sid]
        if start is None:
            step += repeat
            continue
        addr = start + offset
        first = addr >> line_shift
        last = (addr + length - 1) >> line_shift
        span = last - first
        accesses += (span + 1) * repeat
        if compute_locality:
            crossings += span * repeat
            if prev_last is not None:
                distance += abs(first - prev_last)
            if repeat > 1:
                distance += span * (repeat - 1)
            prev_last = last

        # Up to one line per set leaves the next repetition entirely resident.
        end_step = step + repeat
        line = first
        while True:
            index = line & set_mask
            seen.add(line)
            if newer[index] != line:
                if older[index] == line:
                    if promote:
                        older[index], newer[index] = newer[index], line
                elif adversarial and newer[index] is None:
                    # The first measured touch hits the oldest slot next to a foreign line.
                    older[index], newer[index] = (-1, line) if promote else (line, -1)
                else:
                    older[index], newer[index] = newer[index], line
                    events[index].append(((step << shift) + (line - first), line))
                    if line == prev_miss + 1:
                        sequential += 1
                    prev_miss = line
            if adversarial_counts is not None and alt_new[index] != line:
                if alt_old[index] == line:
                    if promote:
                        alt_old[index], alt_new[index] = alt_new[index], line
                elif alt_new[index] is None:
                    alt_old[index], alt_new[index] = (-1, line) if promote else (line, -1)
                else:
                    alt_old[index], alt_new[index] = alt_new[index], line
                    alt_total += 1
                    if line == alt_prev + 1:
                        alt_seq += 1
                    alt_prev = line
            if line == last:
                if span < n_sets or step + 1 == end_step:
                    break
                step += 1
                line = first
            else:
                line += 1
        step = end_step

    if adversarial_counts is not None:
        adversarial_counts.append((alt_seq, alt_total - alt_seq))
    touches = [0] * n_sets
    for line in seen:
        touches[line & set_mask] += 1
    misses = tuple(map(len, events))
    refills = sum(misses)
    result = lm.TwoWayReplayState(
        policy=policy,
        initial_state=state,
        accesses=accesses,
        refills=refills,
        sequential_refills=sequential,
        nonsequential_refills=refills - sequential,
        first_touches_by_set=tuple(touches),
        refills_by_set=misses,
        refill_events_by_set=tuple(map(tuple, events)),
        replayed_sets=frozenset(range(lm.CACHE_SETS)),
        placement=dict(placement),
        warmup_lines=warm,
    )
    return result, crossings, distance


def bucket_compact_runs(
    runs_arr: array,
    selectors: Sequence[str],
    placement: Mapping[str, tuple[int, int]],
    *,
    target_sets: frozenset[int],
    compute_locality: bool = False,
) -> tuple[int, dict[int, list[tuple[int, int]]], int, int]:
    """Fast tight-loop bucketing of a compact `array('I')` run stream into `target_sets`."""
    line_shift, set_mask = hl.CACHE_LINE_SHIFT, hl.CACHE_SET_MASK
    sel_base = lm.flash_bases(selectors, placement)
    sel_dirty = [False] * len(selectors)
    for idx, addr in enumerate(sel_base):
        if addr is None:
            continue
        first_l = addr >> line_shift
        last_l = (addr + placement[selectors[idx]][1] - 1) >> line_shift
        if last_l - first_l + 1 >= lm.CACHE_SETS:
            sel_dirty[idx] = True
        else:
            for line in range(first_l, last_l + 1):
                if (line & set_mask) in target_sets:
                    sel_dirty[idx] = True
                    break

    buckets: dict[int, list[tuple[int, int]]] = {s: [] for s in target_sets}
    total_accesses = 0
    base_rep = 0
    line_crossings = 0
    jump_distance = 0
    prev_last_line: int | None = None
    n_ints = len(runs_arr)
    shift = lm.STEP_KEY_SHIFT

    for i in range(0, n_ints, 4):
        sid = runs_arr[i]
        base = sel_base[sid]
        rep = runs_arr[i + 3]
        if base is None:
            base_rep += rep
            continue
        start_addr = base + runs_arr[i + 1]
        first_line = start_addr >> line_shift
        last_line = (start_addr + runs_arr[i + 2] - 1) >> line_shift
        line_count = last_line - first_line + 1
        total_accesses += line_count * rep

        if compute_locality:
            if line_count > 1:
                line_crossings += (line_count - 1) * rep
            if prev_last_line is not None:
                jump_distance += abs(first_line - prev_last_line)
            if rep > 1:
                jump_distance += abs(first_line - last_line) * (rep - 1)
            prev_last_line = last_line

        if sel_dirty[sid]:
            if line_count == 1:
                cs = first_line & set_mask
                if cs in target_sets:
                    buckets[cs].append((base_rep << shift, first_line))
            else:
                filtered = [
                    (sub_idx, first_line + sub_idx, (first_line + sub_idx) & set_mask)
                    for sub_idx in range(line_count)
                    if ((first_line + sub_idx) & set_mask) in target_sets
                ]
                if filtered:
                    # With at most one line per set, later passes only hit the same line.
                    for r in range(1 if line_count <= lm.CACHE_SETS else rep):
                        rep_prefix = (base_rep + r) << shift
                        for sub_idx, line, cs in filtered:
                            buckets[cs].append((rep_prefix + sub_idx, line))
        base_rep += rep

    return total_accesses, buckets, line_crossings, jump_distance


def incremental_replay_compact_two_way(
    previous_state: lm.TwoWayReplayState,
    runs_arr: array,
    selectors: Sequence[str],
    new_placement: Mapping[str, tuple[int, int]],
    *,
    changed_selectors: Iterable[str],
    compute_locality: bool = True,
) -> tuple[lm.TwoWayReplayState, int, int]:
    """Incremental dirty-set two-way replay directly over a compact `array('I')` run stream."""
    old_placement = previous_state.placement
    if old_placement is None:
        raise ValueError("incremental replay requires placement-backed previous_state")

    sel_set = set(selectors)
    dirty_sels = sel_set & set(changed_selectors)
    dirty_sets_mut: set[int] = set()
    for sel in dirty_sels:
        dirty_sets_mut.update(lm.selector_sets(sel, old_placement))
        dirty_sets_mut.update(lm.selector_sets(sel, new_placement))
    dirty_sets = frozenset(dirty_sets_mut)

    if not dirty_sets and not compute_locality:
        return previous_state, 0, 0

    if len(dirty_sets) == lm.CACHE_SETS:
        return replay(
            runs_arr, selectors, new_placement, policy=previous_state.policy,
            warmup_lines=previous_state.warmup_lines, initial_state=previous_state.initial_state,
            compute_locality=compute_locality,
        )

    total_accesses, dirty_buckets, line_crossings, jump_distance = bucket_compact_runs(
        runs_arr,
        selectors,
        new_placement,
        target_sets=dirty_sets,
        compute_locality=compute_locality,
    )

    state = lm.replay_dirty_sets(previous_state, dirty_buckets, total_accesses, new_placement)
    return state, line_crossings, jump_distance


CONDITIONAL, JUMP, CALL, INDIRECT = range(4)
_MAX_BRANCH_EVENTS = 10_000_000
_INSTRUCTION = re.compile(r"^\s*([0-9a-f]+):\s+([0-9a-f]{4})( [0-9a-f]{4})?\s+([\w.]+)\s+(.*)$")
_COND = r"(?:eq|ne|cs|cc|hs|lo|mi|pl|vs|vc|hi|ls|ge|lt|gt|le)"
_CONDITIONAL = re.compile(rf"b{_COND}|cbn?z")
_INDIRECT = re.compile(rf"(bx|blx|tbh|tbb|pop|ldm(?:ia|db)?|ldr|mov){_COND}?")


def _branch_sites(text):
    """Decode the supported Thumb control transfers in GNU objdump output."""
    for line in text.splitlines():
        match = _INSTRUCTION.match(line)
        if not match:
            continue
        address, _, wide, opcode, operands = match.groups()
        op = opcode.split(".")[0]
        if _CONDITIONAL.fullmatch(op):
            kind = CONDITIONAL
        elif op == "b":
            kind = JUMP
        elif op == "bl":
            kind = CALL
        else:
            indirect = _INDIRECT.fullmatch(op)
            if not indirect:
                continue
            base_op = indirect[1]
            if base_op in ("pop", "ldm", "ldmia", "ldmdb") and not re.search(r"\bpc\b", operands):
                continue
            if base_op in ("ldr", "mov") and not operands.startswith("pc,"):
                continue
            kind = INDIRECT
        target = 0
        if kind != INDIRECT:
            target = int(operands.split("<")[0].split(",")[-1].split()[0], 16)
        yield int(address, 16), 4 if wide else 2, kind, target


def checked_runs(runs, sizes) -> np.ndarray:
    """Return compact runs as rows of 32-bit words. Reject a run outside its selector's size."""
    import numpy as np

    raw = np.asarray(runs)
    if raw.dtype.kind not in "iu" or not raw.size or raw.size % 4 or raw.min() < 0 or raw.max() > lm.MAX_RUN_WORD:
        raise ValueError("invalid compact runs")
    rows = np.ascontiguousarray(raw, dtype=np.uint32).reshape(-1, 4)
    sid, offset, length, repeat = rows.T
    if (sid.max() >= len(sizes) or not length.all() or not repeat.all()
            or ((offset | length) & 1).any()
            or (offset.astype(np.uint64) + length > np.asarray(sizes)[sid]).any()):
        raise ValueError("invalid compact span")
    return rows


def relocated_bases(selectors, sizes, placement) -> tuple[int, ...]:
    """Return each selector's address. Reject a changed size or a span outside flash code."""
    bases = []
    for name, expected in zip(selectors, sizes, strict=True):
        address, size = placement[name]
        if size != expected or not is_flash_code_span(address, size):
            raise ValueError(f"invalid relocated flash span {name!r}")
        bases.append(address)
    return tuple(bases)


@dataclass
class BranchWindow:
    """Selector-relative executed edges and counts of excluded transfers."""

    selectors: tuple[str, ...]
    sizes: np.ndarray
    source: np.ndarray
    offset: np.ndarray
    dest: np.ndarray
    dest_offset: np.ndarray
    taken: np.ndarray
    kind: np.ndarray
    excluded: int

    def events(self, placement):
        """Remap both endpoints without changing branch order or outcomes."""
        import numpy as np

        bases = np.asarray(relocated_bases(self.selectors, self.sizes, placement), dtype=np.uint32)
        rows = np.empty((len(self.kind), 3), dtype=np.uint32)
        rows[:, 0] = bases[self.source] + self.offset
        rows[:, 1] = np.where(self.taken, bases[self.dest] + self.dest_offset, 0)
        rows[:, 2] = self.kind
        return rows


class BranchProgram:
    """Index statically decoded branch sites by shipping PC."""

    def __init__(self, placement, sites):
        import numpy as np

        self.placement = placement
        table = np.asarray(list(sites), dtype=np.uint32)
        if not table.size:
            raise ValueError("no branch sites decoded")
        self.pc, self.width, self.kind, self.target = table.T.copy()
        if np.any(self.pc[1:] <= self.pc[:-1]):
            raise ValueError("branch sites must be in increasing PC order")

    @classmethod
    def load(cls, elf, manifest, tools):
        """Require the original ELF bytes for all flash spans in the manifest."""
        import armv7m_trace as at

        (base, data), = [(a, data) for name, a, data in at.read_alloc_progbits(elf.read_bytes())
                         if name == hl.FLASH_OUTPUT]
        placement = {}
        for span in at.SelectorAddressMap.from_manifest(manifest).ranges:
            if lr.is_itcm(span.selector):
                continue
            blob = data[span.start - base:span.end - base]
            if span.start < base or span.end > base + len(data) or hashlib.sha256(blob).hexdigest() != span.sha256:
                raise ValueError(f"ELF mismatch for {span.selector}")
            placement[span.selector] = span.start, span.end - span.start
        text = tools.run([tools.objdump, "-d", "-j", hl.FLASH_OUTPUT, str(elf)])
        return cls(placement, _branch_sites(text))

    def window(self, selectors, runs):
        """Recover outcomes inside merged runs and at repeated block boundaries."""
        import numpy as np

        if any(s not in self.placement for s in selectors):
            raise ValueError("expected flash-only selectors from the source image")
        spans = [self.placement[s] for s in selectors]
        if not spans:
            raise ValueError("missing trace selectors")
        bases, sizes = np.asarray(spans, dtype=np.uint32).T
        raw = checked_runs(runs, sizes)
        sid, off, length, repeat = raw.T
        start = bases[sid] + off
        end = start + length
        first = np.searchsorted(self.pc, start)
        count = np.searchsorted(self.pc, end) - first
        # A repeat's successor is the same run until its last iteration.
        total = count * repeat
        if np.any(total > _MAX_BRANCH_EVENTS) or total.sum() > _MAX_BRANCH_EVENTS:
            raise ValueError("branch window exceeds the event limit")
        run = np.repeat(np.arange(len(raw)), total)
        pos = np.arange(len(run)) - (np.cumsum(total) - total)[run]
        site = first[run] + pos % count[run]
        successor = run + (pos == total[run] - 1)
        end_pc = self.pc[site] + self.width[site]
        if np.any(end_pc > end[run]):
            raise ValueError("trace cuts a branch instruction")
        boundary = end_pc == end[run]
        valid = successor < len(raw)
        successor = np.minimum(successor, len(raw) - 1)
        kind = self.kind[site]
        target = self.target[site]
        taken = boundary & valid & (start[successor] != end_pc)
        # Direct targets can be checked against the ELF. Indirect targets
        # are inferred from the next flash block and can omit ITCM detours.
        known = np.where(taken, (kind == INDIRECT) | (target == start[successor]),
                         (kind == CONDITIONAL) & (target != end_pc) & (~boundary | valid))
        src = sid[run[known]]
        dst = successor[known]
        return BranchWindow(tuple(selectors), sizes, src, self.pc[site[known]] - bases[src],
                            sid[dst], off[dst], taken[known], kind[known], int((~known).sum()))


def compare_branches(window, placements, configs):
    """Evaluate independent placements against the first placement in each model."""
    results = []
    for index, placement in enumerate(placements):
        events = window.events(trace_placement(window.selectors, placement))
        stats = [layout_native.predict_branches(events, config) for config in configs]
        if not index:
            baseline = stats
        results.append([dict(**asdict(stat), errors=stat.errors, delta_errors=stat.errors - ref.errors)
                        for stat, ref in zip(stats, baseline, strict=True)])
    return results
