# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Flash cache replay and optional branch reconstruction from compact trace windows."""

from __future__ import annotations

from array import array
from collections.abc import Callable, Mapping, Sequence
from dataclasses import asdict, dataclass
import hashlib
import re
import struct
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    import numpy as np

import layout_model as lm
import layout_native
from teensy_memory import region_for_address


def replay(runs_arr, selectors, placement, **options):
    """Dispatch one compact window to the configured offline backend."""
    implementation = layout_native.replay if layout_native.enabled() else replay_python
    return implementation(runs_arr, selectors, placement, **options)


def replay_batch(runs_arr, selectors, placements, **options):
    """Replay multiple placements against a shared compact window."""
    if layout_native.enabled():
        return layout_native.replay_batch(runs_arr, selectors, placements, **options)
    return [replay_python(runs_arr, selectors, placement, **options) for placement in placements]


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
        if not name.startswith("veneer:"):
            raise ValueError(f"missing trace selector {name!r}")
        target = name.removeprefix("veneer:").rsplit("|", 1)[-1]
        if stubs is None:
            stubs = {}
            for key in placement:
                if key.startswith("veneer:"):
                    symbol = key.removeprefix("veneer:").rsplit("|", 1)[-1]
                    stubs.setdefault(symbol, []).append(key)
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
    return {name: placement[resolve(name)] for name in selectors if not name.startswith("itcm:")}


def fetch_footprint_counts(
    runs_arr: array,
    selectors: Sequence[str],
    placements: Sequence[Mapping[str, tuple[int, int]]],
    *,
    policy: str = "round_robin",
    extra_bytes: int = lm.CACHE_LINE_BYTES,
    warmup_lines: Sequence[int] = (),
    initial_state: str | None = None,
) -> list[tuple[int, int]]:
    """Stress each flash run with trailing fetches, returning sequential and other misses.

    The extension may cross a section boundary. Apply the same extension to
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
            if lengths and (not min(lengths) or max(lengths) + extra_bytes > 0xFFFFFFFF):
                raise ValueError("invalid compact run length")
            runs[2::4] = array("I", (size + extra_bytes for size in lengths))
        else:
            lengths = np.frombuffer(runs, dtype=np.uint32)[2::4]
            if lengths.size:
                if not lengths.min() or int(lengths.max()) + extra_bytes > 0xFFFFFFFF:
                    raise ValueError("invalid compact run length")
                lengths += extra_bytes
    options = dict(policy=policy, initial_state=initial_state, warmup_lines=warmup_lines, compute_locality=False)
    if layout_native.enabled():
        return layout_native.replay_batch(runs, selectors, resolved, counts_only=True, **options)
    return [
        (state.sequential_refills, state.nonsequential_refills)
        for state, _, _ in replay_batch(runs, selectors, resolved, **options)
    ]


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
    if policy not in lm.PER_SET_POLICIES:
        raise ValueError(f"unsupported per-set cache policy {policy!r}")
    warm = tuple(int(line) for line in warmup_lines)
    state = lm.normalize_initial_state(initial_state, warm)
    # Two-way tree PLRU and LRU have the same victim bit.
    promote = policy in ("lru", "plru")
    adversarial = state == "adversarial"
    older: list[int | None] = [None] * lm.CACHE_SETS
    newer: list[int | None] = [None] * lm.CACHE_SETS
    if state == "warmup":
        for line in warm:
            index = line & 511
            if newer[index] != line and (promote or older[index] != line):
                older[index], newer[index] = newer[index], line

    bases = lm.flash_bases(selectors, placement)
    events: list[list[tuple[int, int]]] = [[] for _ in range(lm.CACHE_SETS)]
    seen: set[int] = set()
    accesses = step = sequential = crossings = distance = 0
    alt_old = [None] * lm.CACHE_SETS
    alt_new = [None] * lm.CACHE_SETS
    alt_total = alt_seq = 0
    alt_prev = -2
    prev_last = None
    prev_miss = -2
    shift = lm.STEP_KEY_SHIFT
    for sid, offset, length, repeat in struct.iter_unpack("4I", runs_arr):
        if length == 0 or repeat == 0:
            raise ValueError("compact run length and repeat must be positive")
        start = bases[sid]
        if start is None:
            step += repeat
            continue
        addr = start + offset
        first = addr >> 5
        last = (addr + length - 1) >> 5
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
            index = line & 511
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
                if span < 512 or step + 1 == end_step:
                    break
                step += 1
                line = first
            else:
                line += 1
        step = end_step

    if adversarial_counts is not None:
        adversarial_counts.append((alt_seq, alt_total - alt_seq))
    touches = [0] * lm.CACHE_SETS
    for line in seen:
        touches[line & 511] += 1
    misses = tuple(map(len, events))
    refills = sum(misses)
    result = lm.TwoWayReplayState(
        policy=policy,
        initial_state=state,
        accesses=accesses,
        first_touches=len(seen),
        refills=refills,
        sequential_refills=sequential,
        nonsequential_refills=refills - sequential,
        first_touches_by_set=tuple(touches),
        refills_by_set=misses,
        refill_events_by_set=tuple(map(tuple, events)),
        replayed_sets=frozenset(range(lm.CACHE_SETS)),
        reused_set_count=0,
        placement=dict(placement),
        warmup_lines=warm,
    )
    return result, crossings, distance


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

        spans = [placement[s] for s in self.selectors]
        if any(size != expected or addr % 2 or region_for_address(addr) != "FLASH"
               or region_for_address(addr + size - 1) != "FLASH"
               for (addr, size), expected in zip(spans, self.sizes, strict=True)):
            raise ValueError("invalid relocated span")
        bases = np.asarray([a for a, _ in spans], dtype=np.uint32)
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
        import hot_layout as hl

        (base, data), = [(a, data) for name, a, data in at.read_alloc_progbits(elf.read_bytes())
                         if name == hl.FLASH_OUTPUT]
        placement = {}
        for span in at.SelectorAddressMap.from_manifest(manifest).ranges:
            if span.selector.startswith("itcm:"):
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

        if not len(runs) or len(runs) % 4:
            raise ValueError("invalid compact runs")
        raw = np.asarray(runs, dtype=np.uint32).reshape(-1, 4)
        sid, off, length, repeat = raw.T
        if any(s not in self.placement for s in selectors):
            raise ValueError("expected flash-only selectors from the source image")
        spans = [self.placement[s] for s in selectors]
        if not spans:
            raise ValueError("missing trace selectors")
        bases, sizes = np.asarray(spans, dtype=np.uint32).T
        if (sid.max() >= len(bases) or not length.all() or not repeat.all()
                or ((off | length) & 1).any() or np.any(off.astype(np.uint64) + length > sizes[sid])):
            raise ValueError("invalid compact span")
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
