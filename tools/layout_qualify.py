# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Enforce three-control interval allowances and fresh acceptance checks."""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
import copy
from dataclasses import dataclass, replace
import hashlib
import json
import math
from pathlib import Path
import re
from types import MappingProxyType
from typing import Any

from hot_layout import FLASH_OUTPUT
from layout_model import OBJECTIVES, compute_headroom_value
from parse_phantasm_profile import DISPLAY_WINDOW_US, FRAME, PROVENANCE, SELECTION, require_continuous_capture
import qualify_phantasm

PEAK_LIMIT_EXCLUSIVE_US = qualify_phantasm.LIMIT_US
SPILL_WINDOW_US = DISPLAY_WINDOW_US
REQUIRED_CONTROLS = ("reference", "last_qualified", "fixed_baseline")
OVERRUN = re.compile(r"^overrun (\d+)$")


def freeze_json_value(value: Any) -> Any:
    """Wrap nested dicts and lists into read-only mappings and tuples."""
    if isinstance(value, Mapping):
        return MappingProxyType({str(k): freeze_json_value(v) for k, v in value.items()})
    if isinstance(value, (list, tuple)):
        return tuple(freeze_json_value(item) for item in value)
    return value


def thaw_json_value(value: Any) -> Any:
    """Convert frozen mappings and tuples back to plain JSON-serializable containers."""
    if isinstance(value, Mapping):
        return {k: thaw_json_value(v) for k, v in value.items()}
    if isinstance(value, tuple):
        return [thaw_json_value(item) for item in value]
    return value


def raw_payload_digest(body: str) -> str:
    """Return SHA-256 over normalized serial output prior to provenance lines."""
    normalized = body.replace("\r", "")
    payload = normalized.partition("profile provenance:")[0]
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


@dataclass(frozen=True)
class ProtectedWorkload:
    """One predeclared slot or frame-interval workload with required context."""

    workload_id: str
    effect: str
    slot_index: int
    required_predecessor: str
    segment: int = 0
    rpm: int = 480
    mode: str = "standalone"
    seed: int | None = None
    frame_range: tuple[int, int | None] = (2, None)

    def __post_init__(self) -> None:
        qualify_phantasm.require(bool(self.workload_id and self.workload_id.strip()), "empty workload_id")
        qualify_phantasm.require(bool(self.effect and self.effect.strip()), "empty effect")
        qualify_phantasm.require(self.slot_index >= 0, "negative slot_index")
        qualify_phantasm.require(
            bool(self.required_predecessor and self.required_predecessor.strip()),
            "empty required_predecessor",
        )
        qualify_phantasm.require(self.segment >= 0, "negative segment")
        qualify_phantasm.require(self.rpm > 0, "non-positive rpm")
        qualify_phantasm.require(bool(self.mode and self.mode.strip()), "empty mode")
        start_frame, end_frame = self.frame_range
        qualify_phantasm.require(start_frame >= 2, "live frame_range must start at frame >= 2")
        if end_frame is not None:
            qualify_phantasm.require(end_frame >= start_frame, "frame_range end precedes start")

    def matches_predecessor(self, observed_predecessor: str) -> bool:
        """Whether `observed_predecessor` satisfies the configured predecessor rule."""
        if self.required_predecessor == "any":
            return bool(observed_predecessor)
        return observed_predecessor == self.required_predecessor

    @property
    def is_subgroup(self) -> bool:
        """Whether this workload narrows frame range, segment, or seed within a slot."""
        return self.frame_range != (2, None) or self.segment != 0 or self.seed is not None


@dataclass(frozen=True)
class SlotCapture:
    """Raw live frame timings and setup metrics for one observed slot."""

    effect: str
    slot_index: int
    observed_predecessor: str
    segment: int
    rpm: int
    mode: str
    setup_us: int
    margin_us: int
    frames_by_number: Mapping[int, int]
    spills: int
    dma_overruns: int = 0
    window_us: int = 0
    budget_us: int = 0
    complete: bool = True

    def __post_init__(self) -> None:
        ordered = dict(sorted((int(frame), int(render)) for frame, render in self.frames_by_number.items()))
        object.__setattr__(self, "frames_by_number", MappingProxyType(ordered))

    def has_contiguous_live_frames(self) -> bool:
        """Whether live frames form `[2, 3, ..., N + 1]` with positive durations."""
        if not self.complete or not self.frames_by_number:
            return False
        numbers = list(self.frames_by_number.keys())
        if numbers != list(range(2, len(numbers) + 2)):
            return False
        return all(duration > 0 for duration in self.frames_by_number.values())


@dataclass(frozen=True)
class HardwareRun:
    """Parsed hardware capture with provenance, upload receipt hashes, and slots."""

    source_sha: str
    hex_sha256: str
    slots: tuple[SlotCapture, ...]
    port: str | None = None
    board_serial: str | None = None
    dma_overruns: int = 0
    log_sha256: str = ""
    raw_payload_sha256: str = ""
    receipt_sha256: str | None = None
    seed: int | None = None
    run_order: int = 0
    log_path: Path | None = None
    complete: bool = True
    scoped_workload_ids: frozenset[str] | None = None

    def __post_init__(self) -> None:
        object.__setattr__(self, "slots", tuple(self.slots))


@dataclass(frozen=True)
class IntervalObservation:
    """Sliced metrics over a contiguous frame range `[start_frame, end_frame]`."""

    effect: str
    slot_index: int
    observed_predecessor: str
    segment: int
    rpm: int
    mode: str
    resolved_range: tuple[int, int]
    frame_count: int
    peak_us: int
    peak_frame: int
    p99_us: int
    spills: int
    setup_us: int
    margin_us: int
    dma_overruns: int
    frames_by_number: Mapping[int, int]
    complete: bool = True

    def __post_init__(self) -> None:
        object.__setattr__(self, "frames_by_number", MappingProxyType(dict(self.frames_by_number)))


def parse_hardware_capture(
    log_path: Path,
    roster: Sequence[str],
    *,
    seed: int | None = None,
    run_order: int = 0,
) -> HardwareRun:
    """Parse completed slots, observed predecessors, and receipt digests from one capture."""
    qualify_phantasm.require(len(roster) > 0, "empty roster")
    body = log_path.read_text(encoding="utf-8")
    require_continuous_capture(body, log_path)
    payload_sha = raw_payload_digest(body)
    log_sha = qualify_phantasm.digest(log_path)

    provenance_rows = PROVENANCE.findall(body)
    fields = dict(provenance_rows)
    qualify_phantasm.require(len(fields) == len(provenance_rows), f"{log_path}: repeated provenance")
    source_sha = fields.get("source_sha", "")
    hex_sha256 = fields.get("phantasm_hex_sha256", "")
    qualify_phantasm.require(
        bool(re.fullmatch(r"[0-9a-f]{40}", source_sha)) and bool(re.fullmatch(r"[0-9a-f]{64}", hex_sha256)),
        f"{log_path}: missing exact firmware provenance",
    )

    port = fields.get("port")
    board_serial = fields.get("board_serial") or fields.get("serial")
    receipt_sha: str | None = None
    payload = body.replace("\r", "").partition("profile provenance:")[0]

    receipt_path = log_path.with_suffix(".run.log")
    if receipt_path.is_file():
        receipt = receipt_path.read_text(encoding="utf-8").replace("\r", "")
        receipt_sha = qualify_phantasm.digest(receipt_path)
        devices = re.findall(r"^device: (\S+) serial=(\S+) ", receipt, re.M)
        qualify_phantasm.require(len(devices) == 1, f"{log_path}: missing unique device receipt")
        receipt_port, receipt_serial = devices[0]
        if port is not None:
            qualify_phantasm.require(receipt_port == port, f"{log_path}: port mismatch against receipt")
        if board_serial is not None:
            qualify_phantasm.require(receipt_serial == board_serial, f"{log_path}: serial mismatch against receipt")
        port = receipt_port
        board_serial = receipt_serial
        qualify_phantasm.require(
            re.findall(r"^firmware: .* sha256=([a-f0-9]+)$", receipt, re.M) == [hex_sha256]
            and f"Phantasm firmware {hex_sha256} from {source_sha}" in receipt,
            f"{log_path}: wrong upload receipt",
        )
        qualify_phantasm.require(
            payload in receipt and f"{log_path.name} ({len(payload.splitlines())} lines)" in receipt,
            f"{log_path}: incomplete serial transcript",
        )

    expected_index: int | None = None
    segment = 0
    mode = "standalone"
    rpm = 480
    builds: list[tuple[int, int, int, int, int]] = []
    active_build: tuple[int, int, int, int, int] | None = None
    active_predecessor = "boot"
    active_frames: dict[int, int] = {}
    last_frame = 1
    active_overrun_start = 0
    cumulative_overruns = 0
    total_draws = 0
    completed: list[SlotCapture] = []

    for line in payload.splitlines():
        if not line:
            continue
        if selected := SELECTION.fullmatch(line):
            qualify_phantasm.require(expected_index is None, f"{log_path}: duplicate profile selection")
            sel_idx, sel_seg, sel_role, sel_rows, sel_rpm = selected.groups()
            qualify_phantasm.require(int(sel_rows) == len(roster), f"{log_path}: roster length mismatch")
            expected_index = int(sel_idx)
            qualify_phantasm.require(0 <= expected_index < len(roster), f"{log_path}: out-of-range index")
            segment = int(sel_seg)
            mode = sel_role
            rpm = int(sel_rpm)
            active_predecessor = "boot"
        elif line.startswith("build idx="):
            matched_build = qualify_phantasm.BUILD.fullmatch(line)
            qualify_phantasm.require(matched_build is not None, f"{log_path}: malformed build")
            idx, build_us, window_us, budget_us, margin_us = map(int, matched_build.groups())
            qualify_phantasm.require(
                expected_index is not None and idx == expected_index,
                f"{log_path}: unexpected playlist build at row {idx}",
            )
            qualify_phantasm.require(
                window_us >= build_us > 0 and budget_us - window_us == margin_us,
                f"{log_path}: invalid build window accounting at row {idx}",
            )
            builds.append((idx, build_us, window_us, budget_us, margin_us))
            if active_build is not None:
                prev_idx, prev_build, prev_window, prev_budget, prev_margin = active_build
                prev_effect = roster[prev_idx]
                qualify_phantasm.require(bool(active_frames), f"{log_path}: {prev_effect} has no live draws")
                expected_frames = list(range(2, len(active_frames) + 2))
                qualify_phantasm.require(
                     list(active_frames.keys()) == expected_frames,
                    f"{prev_effect}: missing live frame",
                )
                qualify_phantasm.require(
                    all(duration > 0 for duration in active_frames.values()),
                    f"{prev_effect}: invalid draw duration",
                )
                spills = sum(duration > SPILL_WINDOW_US for duration in active_frames.values())
                slot_overruns = cumulative_overruns - active_overrun_start
                completed.append(
                    SlotCapture(
                        effect=prev_effect,
                        slot_index=prev_idx,
                        observed_predecessor=active_predecessor,
                        segment=segment,
                        rpm=rpm,
                        mode=mode,
                        setup_us=prev_build,
                        margin_us=prev_margin,
                        frames_by_number=active_frames,
                        spills=spills,
                        dma_overruns=slot_overruns,
                        window_us=prev_window,
                        budget_us=prev_budget,
                        complete=True,
                    )
                )
                active_predecessor = prev_effect
            active_build = (idx, build_us, window_us, budget_us, margin_us)
            active_frames = {}
            last_frame = 1
            active_overrun_start = cumulative_overruns
            expected_index = (idx + 1) % len(roster)
        elif line.startswith("ft "):
            matched_frame = FRAME.fullmatch(line)
            qualify_phantasm.require(matched_frame is not None, f"{log_path}: malformed draw")
            qualify_phantasm.require(active_build is not None, f"{log_path}: frame before effect construction")
            render_us, frame_num = map(int, matched_frame.groups())
            qualify_phantasm.require(frame_num > last_frame, f"{log_path}: frame repeated or went backwards")
            active_frames[frame_num] = render_us
            last_frame = frame_num
            total_draws += 1
        elif line.startswith("overrun"):
            matched_overrun = OVERRUN.fullmatch(line)
            qualify_phantasm.require(matched_overrun is not None, f"{log_path}: malformed DMA counter")
            count = int(matched_overrun.group(1))
            qualify_phantasm.require(count >= cumulative_overruns, f"{log_path}: regressed DMA counter")
            cumulative_overruns = count

    qualify_phantasm.require(bool(completed), f"{log_path}: no completed show slots")
    qualify_phantasm.require(
        len(builds) == len(completed) + 1
        and not active_frames
        and total_draws == sum(len(slot.frames_by_number) for slot in completed),
        f"{log_path}: incomplete closing row",
    )

    return HardwareRun(
        source_sha=source_sha,
        hex_sha256=hex_sha256,
        slots=tuple(completed),
        port=port,
        board_serial=board_serial,
        dma_overruns=cumulative_overruns,
        log_sha256=log_sha,
        raw_payload_sha256=payload_sha,
        receipt_sha256=receipt_sha,
        seed=seed,
        run_order=run_order,
        log_path=log_path,
        complete=True,
    )


def verified_sweep(
    directory: Path, roster: Sequence[str], expected_hex: str,
) -> tuple[dict[str, Any], dict[str, SlotCapture]]:
    """Read a complete historical sweep, including live failures, with verified image and receipts."""
    require = qualify_phantasm.require
    logs = sorted(p for p in directory.glob("full-sweep-*.log") if not p.name.endswith(".run.log"))
    require(len(logs) == 2, "expected two board sweeps")
    runs = [parse_hardware_capture(log, roster) for log in logs]
    image = logs[0].with_name(logs[0].stem + "_image")
    build = dict(commit=runs[0].source_sha, hex_sha256=expected_hex,
                 elf_sha256=qualify_phantasm.digest(image / "firmware.elf"),
                 map_sha256=qualify_phantasm.digest(image / "firmware.map"))
    certificate = qualify_phantasm.certificate(directory, roster, build, runs[0].source_sha)
    for board, run in zip(certificate["boards"], runs):
        require(board["image"] == certificate["image"] and board["log_sha256"] == run.log_sha256
                and board["receipt_sha256"] == run.receipt_sha256, "sweep changed during verification")
    slots = {s.effect: s for run in runs for s in run.slots}
    require(len(slots) == len(roster), "duplicate effect in sweep")
    return certificate, slots


def slice_interval(
    slot_capture: SlotCapture,
    frame_range: tuple[int, int | None],
    *,
    strict: bool = True,
) -> IntervalObservation:
    """Slice `slot_capture` to inclusive `[start_frame, end_frame]` and compute peak and p99."""
    start_frame, end_frame = frame_range
    qualify_phantasm.require(start_frame >= 2, "start_frame must be >= 2")
    if end_frame is not None:
        qualify_phantasm.require(end_frame >= start_frame, "end_frame precedes start_frame")

    def incomplete(message: str) -> IntervalObservation:
        if strict:
            raise ValueError(message)
        fallback_end = end_frame if end_frame is not None else max(slot_capture.frames_by_number, default=start_frame)
        return IntervalObservation(
            effect=slot_capture.effect,
            slot_index=slot_capture.slot_index,
            observed_predecessor=slot_capture.observed_predecessor,
            segment=slot_capture.segment,
            rpm=slot_capture.rpm,
            mode=slot_capture.mode,
            resolved_range=(start_frame, max(start_frame, fallback_end)),
            frame_count=0,
            peak_us=0,
            peak_frame=start_frame,
            p99_us=0,
            spills=slot_capture.spills,
            setup_us=slot_capture.setup_us,
            margin_us=slot_capture.margin_us,
            dma_overruns=slot_capture.dma_overruns,
            frames_by_number={},
            complete=False,
        )

    if not slot_capture.has_contiguous_live_frames():
        return incomplete(f"{slot_capture.effect}: incomplete or non-contiguous slot frames")

    max_frame = max(slot_capture.frames_by_number)
    resolved_end = max_frame if end_frame is None else end_frame
    if resolved_end < start_frame or max_frame < resolved_end:
        return incomplete(
            f"{slot_capture.effect}: slot ended at frame {max_frame} before interval [{start_frame}, {resolved_end}]"
        )

    sliced: dict[int, int] = {}
    for frame_num in range(start_frame, resolved_end + 1):
        if frame_num not in slot_capture.frames_by_number:
            return incomplete(f"{slot_capture.effect}: missing frame {frame_num} in interval")
        sliced[frame_num] = slot_capture.frames_by_number[frame_num]

    peak_us, peak_frame = max((duration, frame_num) for frame_num, duration in sliced.items())
    sorted_times = sorted(sliced.values())
    p99_us = sorted_times[(99 * len(sorted_times) - 1) // 100]
    spills = sum(duration > SPILL_WINDOW_US for duration in sliced.values())
    return IntervalObservation(
        effect=slot_capture.effect,
        slot_index=slot_capture.slot_index,
        observed_predecessor=slot_capture.observed_predecessor,
        segment=slot_capture.segment,
        rpm=slot_capture.rpm,
        mode=slot_capture.mode,
        resolved_range=(start_frame, resolved_end),
        frame_count=len(sliced),
        peak_us=peak_us,
        peak_frame=peak_frame,
        p99_us=p99_us,
        spills=spills,
        setup_us=slot_capture.setup_us,
        margin_us=slot_capture.margin_us,
        dma_overruns=slot_capture.dma_overruns,
        frames_by_number=sliced,
        complete=True,
    )


@dataclass(frozen=True)
class EvaluationPolicy:
    """Frozen predeclared workloads, per-control allowances, and target minimum gains."""

    policy_id: str
    workloads: tuple[ProtectedWorkload, ...]
    allowances_us: Mapping[tuple[str, str], int]
    target_min_gains_us: Mapping[str, int]
    repeat_count: int = 1
    require_placement_reference: bool = True

    def __post_init__(self) -> None:
        qualify_phantasm.require(bool(self.policy_id and self.policy_id.strip()), "empty policy_id")
        qualify_phantasm.require(self.repeat_count >= 1, "repeat_count must be >= 1")
        workloads = tuple(self.workloads)
        ids = [workload.workload_id for workload in workloads]
        qualify_phantasm.require(len(ids) == len(set(ids)), "duplicate workload_id in policy")
        object.__setattr__(self, "workloads", workloads)

        valid_controls = set(REQUIRED_CONTROLS) | {"*"}
        copied_allowances: dict[tuple[str, str], int] = {}
        for key, value in self.allowances_us.items():
            qualify_phantasm.require(
                isinstance(key, tuple) and len(key) == 2 and all(isinstance(part, str) for part in key),
                "allowance key must be (workload_id, control_name)",
            )
            qualify_phantasm.require(key[1] in valid_controls, f"unknown control {key[1]!r}")
            qualify_phantasm.require(
                isinstance(value, int) and not isinstance(value, bool) and value >= 0,
                "allowance must be a non-negative integer",
            )
            copied_allowances[key] = value
        object.__setattr__(self, "allowances_us", MappingProxyType(copied_allowances))

        copied_targets: dict[str, int] = {}
        for target_id, gain in self.target_min_gains_us.items():
            qualify_phantasm.require(
                isinstance(gain, int) and not isinstance(gain, bool),
                "target min_gain_us must be an integer",
            )
            copied_targets[str(target_id)] = gain
        object.__setattr__(self, "target_min_gains_us", MappingProxyType(copied_targets))

    @property
    def required_controls(self) -> tuple[str, ...]:
        """Controls required for every protected workload under this policy."""
        if self.require_placement_reference:
            return REQUIRED_CONTROLS
        return ("last_qualified", "fixed_baseline")

    def allowance_for(self, workload_id: str, control_name: str) -> int | None:
        """Return predeclared microsecond allowance for `(workload_id, control_name)`."""
        if (workload_id, control_name) in self.allowances_us:
            return self.allowances_us[(workload_id, control_name)]
        return self.allowances_us.get((workload_id, "*"))

    def policy_issues(self) -> tuple[str, ...]:
        """Return predeclared policy omissions that block an automatic recommendation."""
        issues: list[str] = []
        if not self.workloads:
            issues.append("no protected workloads declared")
        declared_ids = {workload.workload_id for workload in self.workloads}
        for workload in self.workloads:
            for control in self.required_controls:
                if self.allowance_for(workload.workload_id, control) is None:
                    issues.append(f"missing allowance for ({workload.workload_id}, {control})")
        if not self.target_min_gains_us:
            issues.append("missing predeclared target_min_gains_us")
        for target_id, min_gain in sorted(self.target_min_gains_us.items()):
            if target_id not in declared_ids:
                issues.append(f"target {target_id} is not a declared workload")
            if min_gain <= 0:
                issues.append(f"target {target_id} min_gain_us ({min_gain}) must exceed 0")
        return tuple(issues)

    def policy_digest(self) -> str:
        """Return deterministic SHA-256 digest of the entire policy specification."""
        canonical = {
            "policy_id": self.policy_id,
            "repeat_count": self.repeat_count,
            "require_placement_reference": self.require_placement_reference,
            "workloads": [
                {
                    "workload_id": w.workload_id,
                    "effect": w.effect,
                    "slot_index": w.slot_index,
                    "required_predecessor": w.required_predecessor,
                    "segment": w.segment,
                    "rpm": w.rpm,
                    "mode": w.mode,
                    "seed": w.seed,
                    "frame_range": list(w.frame_range),
                }
                for w in self.workloads
            ],
            "allowances_us": [
                [workload_id, control, allowance]
                for (workload_id, control), allowance in sorted(self.allowances_us.items())
            ],
            "target_min_gains_us": sorted(self.target_min_gains_us.items()),
        }
        encoded = json.dumps(canonical, sort_keys=True, separators=(",", ":")).encode("utf-8")
        return hashlib.sha256(encoded).hexdigest()


@dataclass(frozen=True)
class BaselineEntry:
    """Immutable baseline runs for one protected workload."""

    workload_id: str
    effect: str
    slot_index: int
    hex_sha256: str
    source_commit: str
    runs: tuple[HardwareRun, ...]
    initial_acceptance: bool = True

    def __post_init__(self) -> None:
        qualify_phantasm.require(bool(self.workload_id), "empty workload_id")
        qualify_phantasm.require(bool(self.effect), "empty effect")
        qualify_phantasm.require(self.slot_index >= 0, "negative slot_index")
        runs = tuple(self.runs)
        qualify_phantasm.require(bool(runs), f"{self.workload_id}: baseline entry requires at least one run")
        for run in runs:
            qualify_phantasm.require(
                run.hex_sha256 == self.hex_sha256 and run.source_sha == self.source_commit,
                f"{self.workload_id}: baseline run provenance mismatch",
            )
            matching = [
                slot
                for slot in run.slots
                if slot.slot_index == self.slot_index and slot.effect == self.effect
            ]
            qualify_phantasm.require(
                bool(matching),
                f"{self.workload_id}: cannot inherit baseline without matching slot ({self.slot_index}, {self.effect})",
            )
        object.__setattr__(self, "runs", runs)

    @classmethod
    def from_runs(
        cls,
        workload: ProtectedWorkload,
        runs: Sequence[HardwareRun],
        *,
        initial_acceptance: bool = True,
    ) -> BaselineEntry:
        """Build an immutable `BaselineEntry` scoped to `workload` from `runs`."""
        matched_runs: list[HardwareRun] = []
        for run in runs:
            slots = [
                slot
                for slot in run.slots
                if slot.slot_index == workload.slot_index
                and slot.effect == workload.effect
                and slot.segment == workload.segment
                and slot.mode == workload.mode
                and slot.rpm == workload.rpm
                and workload.matches_predecessor(slot.observed_predecessor)
            ]
            if slots and (workload.seed is None or run.seed == workload.seed):
                matched_runs.append(
                    replace(
                        run,
                        slots=tuple(slots),
                        run_order=0,
                        scoped_workload_ids=frozenset({workload.workload_id}),
                    )
                )
        qualify_phantasm.require(
            bool(matched_runs),
            f"{workload.workload_id}: no matching runs for ({workload.slot_index}, {workload.effect})",
        )
        hexes = {run.hex_sha256 for run in matched_runs}
        sources = {run.source_sha for run in matched_runs}
        qualify_phantasm.require(
            len(hexes) == 1 and len(sources) == 1,
            f"{workload.workload_id}: mixed firmware or source commits in baseline runs",
        )
        return cls(
            workload_id=workload.workload_id,
            effect=workload.effect,
            slot_index=workload.slot_index,
            hex_sha256=matched_runs[0].hex_sha256,
            source_commit=matched_runs[0].source_sha,
            runs=tuple(matched_runs),
            initial_acceptance=initial_acceptance,
        )

    def scoped_runs(self) -> tuple[HardwareRun, ...]:
        """Return runs tagged exclusively for `self.workload_id`."""
        scoped_id = frozenset({self.workload_id})
        result: list[HardwareRun] = []
        for run in self.runs:
            slots = tuple(
                slot
                for slot in run.slots
                if slot.slot_index == self.slot_index and slot.effect == self.effect
            )
            result.append(replace(run, slots=slots, run_order=0, scoped_workload_ids=scoped_id))
        return tuple(result)


@dataclass(frozen=True)
class ArchivedBaseline:
    """Preserved prior baseline entry replaced due to an explicit semantic change."""

    workload_id: str
    previous_entry: BaselineEntry
    replacement_entry: BaselineEntry
    semantic_change_reason: str


class BaselineLedger:
    """Ledger separating advancing `last_qualified` entries from immutable `fixed_baseline` entries."""

    def __init__(self) -> None:
        self._fixed_baseline: dict[str, BaselineEntry] = {}
        self._last_qualified: dict[str, BaselineEntry] = {}
        self.archived_baselines: list[ArchivedBaseline] = []

    @property
    def fixed_baseline(self) -> Mapping[str, BaselineEntry]:
        """Read-only view of approved fixed per-workload baselines."""
        return MappingProxyType(self._fixed_baseline)

    @property
    def last_qualified(self) -> Mapping[str, BaselineEntry]:
        """Read-only view of last qualified per-workload observations."""
        return MappingProxyType(self._last_qualified)

    def record_initial_acceptance(self, entry: BaselineEntry) -> None:
        """Register an explicit initial acceptance baseline for a new workload."""
        qualify_phantasm.require(entry.initial_acceptance, f"{entry.workload_id}: requires initial_acceptance=True")
        qualify_phantasm.require(
            entry.workload_id not in self._fixed_baseline,
            f"{entry.workload_id}: fixed baseline already exists; use replace_workload_baseline",
        )
        self._fixed_baseline[entry.workload_id] = entry
        self._last_qualified[entry.workload_id] = entry

    @classmethod
    def from_initial_runs(
        cls,
        workloads: Sequence[ProtectedWorkload],
        runs: Sequence[HardwareRun],
    ) -> BaselineLedger:
        """Initialize both `fixed_baseline` and `last_qualified` from approved initial runs."""
        ledger = cls()
        for workload in workloads:
            ledger.record_initial_acceptance(BaselineEntry.from_runs(workload, runs, initial_acceptance=True))
        return ledger

    def promote_candidate(
        self,
        policy: EvaluationPolicy,
        candidate_runs: Sequence[HardwareRun],
        report: RegressionReport | None = None,
    ) -> None:
        """Advance `last_qualified` to the promoted candidate without altering `fixed_baseline`."""
        if report is not None:
            qualify_phantasm.require(report.recommend, "cannot promote candidate without recommendation")
        for workload in policy.workloads:
            qualify_phantasm.require(
                workload.workload_id in self._fixed_baseline,
                f"{workload.workload_id}: missing fixed_baseline entry",
            )
        updated: dict[str, BaselineEntry] = {}
        for workload in policy.workloads:
            updated[workload.workload_id] = BaselineEntry.from_runs(
                workload,
                candidate_runs,
                initial_acceptance=False,
            )
        self._last_qualified.update(updated)

    def replace_workload_baseline(
        self,
        workload_id: str,
        new_entry: BaselineEntry,
        *,
        semantic_change_reason: str,
    ) -> None:
        """Archive and replace one workload's fixed baseline after a deliberate semantic change."""
        reason = semantic_change_reason.strip()
        qualify_phantasm.require(bool(reason), "semantic_change_reason must be non-empty")
        qualify_phantasm.require(new_entry.workload_id == workload_id, "new_entry workload_id mismatch")
        qualify_phantasm.require(workload_id in self._fixed_baseline, f"{workload_id}: unknown workload baseline")
        previous = self._fixed_baseline[workload_id]
        self.archived_baselines.append(
            ArchivedBaseline(
                workload_id=workload_id,
                previous_entry=previous,
                replacement_entry=new_entry,
                semantic_change_reason=reason,
            )
        )
        self._fixed_baseline[workload_id] = new_entry
        self._last_qualified[workload_id] = new_entry

    def fixed_baseline_runs(self) -> tuple[HardwareRun, ...]:
        """Return scoped `HardwareRun` records across all fixed baselines."""
        return tuple(run for entry in self._fixed_baseline.values() for run in entry.scoped_runs())

    def last_qualified_runs(self) -> tuple[HardwareRun, ...]:
        """Return scoped `HardwareRun` records across all last-qualified baselines."""
        return tuple(run for entry in self._last_qualified.values() for run in entry.scoped_runs())

    def as_control_runs(
        self,
        reference_runs: Sequence[HardwareRun] = (),
    ) -> dict[str, tuple[HardwareRun, ...]]:
        """Assemble the three-control run dictionary for `evaluate_candidate_against_controls`."""
        return {
            "reference": tuple(reference_runs),
            "last_qualified": self.last_qualified_runs(),
            "fixed_baseline": self.fixed_baseline_runs(),
        }


def require_initial_acceptance_for_new_effects(
    playlist_diff_added: Sequence[ProtectedWorkload | tuple[int, str] | str],
    ledger: BaselineLedger,
) -> None:
    """Verify every newly added effect or playlist occurrence has its own initial acceptance entry."""
    entries = list(ledger.fixed_baseline.values())
    for added in playlist_diff_added:
        if isinstance(added, ProtectedWorkload):
            entry = ledger.fixed_baseline.get(added.workload_id)
            qualify_phantasm.require(
                entry is not None
                and entry.initial_acceptance
                and entry.effect == added.effect
                and entry.slot_index == added.slot_index,
                f"{added.workload_id}: new effect requires explicit initial acceptance",
            )
        elif isinstance(added, tuple) and len(added) == 2:
            slot_index, effect = added
            matched = [
                entry
                for entry in entries
                if entry.slot_index == slot_index and entry.effect == effect and entry.initial_acceptance
            ]
            qualify_phantasm.require(
                bool(matched),
                f"slot {slot_index} ({effect}): new playlist occurrence requires initial acceptance",
            )
        elif isinstance(added, str):
            matched = [
                entry
                for entry in entries
                if (entry.workload_id == added or entry.effect == added) and entry.initial_acceptance
            ]
            qualify_phantasm.require(
                bool(matched),
                f"{added}: new effect requires explicit initial acceptance",
            )
        else:
            raise ValueError(f"unsupported playlist addition descriptor {added!r}")


@dataclass(frozen=True)
class MatchedFrameDeltas:
    """Per-frame `candidate - control` diagnostic extrema across shared frame numbers."""

    min_us: int
    max_us: int
    frame_count: int

    def __getitem__(self, key: str) -> int:
        if key in ("min", "min_us"):
            return self.min_us
        if key in ("max", "max_us"):
            return self.max_us
        if key in ("count", "frame_count"):
            return self.frame_count
        raise KeyError(key)


@dataclass(frozen=True)
class PairDelta:
    """One paired candidate-versus-control comparison on matched hardware context."""

    repeat_index: int
    board_serial: str
    candidate_run_order: int
    control_run_order: int
    candidate_peak_us: int
    candidate_peak_frame: int
    control_peak_us: int
    control_peak_frame: int
    delta_us: int
    p99_delta_us: int
    matched_frame_deltas: MatchedFrameDeltas


@dataclass(frozen=True)
class WorkloadComparison:
    """Aggregated repeat comparison for one `(workload_id, control_name)` pair."""

    workload_id: str
    control_name: str
    allowance_us: int | None
    pairs: tuple[PairDelta, ...]
    repeat_deltas_us: tuple[int, ...]
    max_delta_us: int | None
    order_alternated: bool | None
    within_allowance: bool


@dataclass(frozen=True)
class ControlComparison:
    """Per-workload comparison table for one control image."""

    control_name: str
    required: bool
    workloads: Mapping[str, WorkloadComparison]

    def __post_init__(self) -> None:
        object.__setattr__(self, "workloads", MappingProxyType(dict(self.workloads)))

    def __getitem__(self, workload_id: str) -> WorkloadComparison:
        return self.workloads[workload_id]

    def __contains__(self, workload_id: object) -> bool:
        return workload_id in self.workloads


@dataclass(frozen=True)
class MissingContext:
    """Unverified protected workload context requiring a targeted measurement run."""

    workload_id: str
    effect: str
    slot_index: int
    required_predecessor: str
    observed_predecessors: tuple[str, ...]
    segment: int
    frame_range: tuple[int, int | None]
    reason: str


@dataclass(frozen=True)
class LimitViolation:
    """Observed absolute slot or interval limit failure in a candidate run."""

    run_order: int
    board_serial: str | None
    slot_index: int | None
    effect: str | None
    reason: str


@dataclass(frozen=True)
class AllowanceViolation:
    """Observed control delta exceeding the predeclared microsecond allowance."""

    workload_id: str
    control_name: str
    max_delta_us: int
    allowance_us: int


@dataclass(frozen=True)
class ScheduledMeasurement:
    """One board measurement repeat with alternating candidate/control image order."""

    workload_id: str
    effect: str
    slot_index: int
    entry_slot_index: int
    reason: str
    repeat_index: int
    image_order: tuple[str, str]
    control_name: str
    board_serial: str
    segment: int
    required_predecessor: str
    frame_range: tuple[int, int | None]
    seed: int | None
    mode: str
    rpm: int


@dataclass(frozen=True)
class RegressionReport:
    """Full three-control evaluation report with diagnostics and promotion gate verdict."""

    policy_id: str
    policy_sha256: str
    candidate_hex_sha256: str | None
    passed: bool
    recommend: bool
    absolute_limits_passed: bool
    target_gains_met: bool
    controls: Mapping[str, ControlComparison]
    limit_violations: tuple[LimitViolation, ...]
    allowance_violations: tuple[AllowanceViolation, ...]
    unverified_workloads: tuple[str, ...]
    missing_contexts: tuple[MissingContext, ...]
    pending_subgroups: tuple[str, ...]
    incomplete_pairs: tuple[tuple[str, str], ...]
    order_violations: tuple[tuple[str, str], ...]
    unmet_target_gains: tuple[tuple[str, str], ...]
    policy_issues: tuple[str, ...]
    same_image_noise_us: Mapping[str, int]
    scheduled_followups: tuple[ScheduledMeasurement, ...] = ()
    paired_evidence_sha256: str | None = None

    def __post_init__(self) -> None:
        object.__setattr__(self, "controls", MappingProxyType(dict(self.controls)))
        object.__setattr__(self, "same_image_noise_us", MappingProxyType(dict(self.same_image_noise_us)))


def entry_slot_for_workload(workload: ProtectedWorkload, roster: Sequence[str] | None) -> int:
    """Return the selection slot index needed to enter `workload` with `required_predecessor`."""
    if workload.required_predecessor in ("boot", "any") or not roster:
        return workload.slot_index
    if len(roster) > 1:
        prev_idx = (workload.slot_index - 1) % len(roster)
        if roster[prev_idx] == workload.required_predecessor:
            return prev_idx
    if workload.required_predecessor in roster:
        return list(roster).index(workload.required_predecessor)
    return workload.slot_index


def audit_requires_full_roster(audit_diff: Mapping[str, Any]) -> bool:
    """Whether `layout_audit.compare` output requires widening coverage to the entire roster."""
    if audit_diff.get("unknown_owners") or audit_diff.get("playlist_changed"):
        return True
    for group in ("inputs", "veneers"):
        for pair in audit_diff.get(group, {}).values():
            if isinstance(pair, Sequence) and len(pair) == 2:
                old, new = pair
                if (old is not None and not old.get("owners")) or (new is not None and not new.get("owners")):
                    return True
    regions = audit_diff.get("regions", {})
    if regions and not (audit_diff.get("inputs") or audit_diff.get("veneers")):
        return True
    if any(region_name != FLASH_OUTPUT for region_name in regions):
        return True
    return False


def plan_measurements(
    policy: EvaluationPolicy,
    *,
    roster: Sequence[str],
    boards: Sequence[str],
    high_risk_workloads: Sequence[str] = (),
    audit_diff: Mapping[str, Any] | None = None,
    displaced_effects: Sequence[str] = (),
    unknown_static_workloads: Sequence[str] = (),
    missing_contexts: Sequence[MissingContext | ProtectedWorkload | str] = (),
    stable_controls: Sequence[str] = (),
    control_name: str = "reference",
) -> list[ScheduledMeasurement]:
    """Schedule prioritized candidate/control measurements with alternating AB/BA repeat order."""
    qualify_phantasm.require(len(boards) > 0 and all(boards), "at least one board_serial is required")
    by_id = {workload.workload_id: workload for workload in policy.workloads}
    by_effect: dict[str, list[ProtectedWorkload]] = {}
    for workload in policy.workloads:
        by_effect.setdefault(workload.effect, []).append(workload)

    def resolve_names(items: Sequence[str]) -> list[ProtectedWorkload]:
        found: list[ProtectedWorkload] = []
        for item in items:
            if item in by_id:
                found.append(by_id[item])
            elif item in by_effect:
                found.extend(by_effect[item])
            elif item in roster:
                idx = list(roster).index(item)
                pred = "boot" if idx == 0 else roster[idx - 1]
                found.append(ProtectedWorkload(f"slot-{idx}-{item}", item, idx, pred))
        return found

    displaced_names = list(displaced_effects)
    if audit_diff is not None:
        if audit_requires_full_roster(audit_diff):
            for idx, effect in enumerate(roster):
                if effect in by_effect:
                    displaced_names.append(effect)
                else:
                    pred = "boot" if idx == 0 else roster[idx - 1]
                    synthetic_id = f"slot-{idx}-{effect}"
                    if synthetic_id not in by_id:
                        synthetic = ProtectedWorkload(synthetic_id, effect, idx, pred)
                        by_id[synthetic_id] = synthetic
                        by_effect.setdefault(effect, []).append(synthetic)
                    displaced_names.append(synthetic_id)
            for workload in policy.workloads:
                displaced_names.append(workload.workload_id)
        else:
            displaced_names.extend(audit_diff.get("affected", ()))

    resolved_missing: list[ProtectedWorkload] = []
    for item in missing_contexts:
        if isinstance(item, ProtectedWorkload):
            resolved_missing.append(item)
        elif isinstance(item, MissingContext):
            if item.workload_id in by_id:
                resolved_missing.append(by_id[item.workload_id])
            else:
                resolved_missing.append(
                    ProtectedWorkload(
                        workload_id=item.workload_id,
                        effect=item.effect,
                        slot_index=item.slot_index,
                        required_predecessor=item.required_predecessor,
                        segment=item.segment,
                        frame_range=item.frame_range,
                    )
                )
        elif isinstance(item, str):
            resolved_missing.extend(resolve_names((item,)))

    segment_workloads = [workload for workload in policy.workloads if workload.segment != 0]

    tiers: tuple[tuple[str, Sequence[ProtectedWorkload]], ...] = (
        ("high_risk", resolve_names(high_risk_workloads)),
        ("displaced_consumer", resolve_names(displaced_names)),
        ("stable_control", resolve_names(stable_controls)),
        ("missing_predecessor", resolved_missing),
        ("unknown_static", resolve_names(unknown_static_workloads)),
        ("segment_dependent", segment_workloads),
    )

    seen_keys: set[tuple[str, int, str, tuple[int, int | None], int | None, str, int]] = set()
    ordered_workloads: list[tuple[str, ProtectedWorkload]] = []
    for reason, group in tiers:
        for workload in group:
            dedup_key = (
                workload.workload_id,
                workload.segment,
                workload.required_predecessor,
                workload.frame_range,
                workload.seed,
                workload.mode,
                workload.rpm,
            )
            if dedup_key not in seen_keys:
                seen_keys.add(dedup_key)
                ordered_workloads.append((reason, workload))

    schedule: list[ScheduledMeasurement] = []
    for group_idx, (reason, workload) in enumerate(ordered_workloads):
        board_serial = boards[group_idx % len(boards)]
        entry_idx = entry_slot_for_workload(workload, roster)
        for repeat_idx in range(policy.repeat_count):
            image_order = (
                ("candidate", control_name)
                if repeat_idx % 2 == 0
                else (control_name, "candidate")
            )
            schedule.append(
                ScheduledMeasurement(
                    workload_id=workload.workload_id,
                    effect=workload.effect,
                    slot_index=workload.slot_index,
                    entry_slot_index=entry_idx,
                    reason=reason,
                    repeat_index=repeat_idx,
                    image_order=image_order,
                    control_name=control_name,
                    board_serial=board_serial,
                    segment=workload.segment,
                    required_predecessor=workload.required_predecessor,
                    frame_range=workload.frame_range,
                    seed=workload.seed,
                    mode=workload.mode,
                    rpm=workload.rpm,
                )
            )
    return schedule


def _paired_evidence_digest(
    candidate_runs: Sequence[HardwareRun], control_runs: Mapping[str, Sequence[HardwareRun]],
) -> str:
    """Identify the ordered fresh regression inputs independently of file names."""
    evidence = [
        (role, run.log_sha256, run.receipt_sha256, run.run_order, run.seed)
        for role, runs in (("winner", candidate_runs), ("reference", control_runs.get("reference", ())),
                           ("last_qualified", control_runs.get("last_qualified", ())))
        for run in runs
    ]
    return hashlib.sha256(json.dumps(evidence).encode("utf-8")).hexdigest()


def evaluate_candidate_against_controls(
    policy: EvaluationPolicy,
    candidate_runs: Sequence[HardwareRun],
    control_runs: Mapping[str, Sequence[HardwareRun]],
    *,
    same_image_noise_us: Mapping[str, int] | None = None,
    roster: Sequence[str] | None = None,
) -> RegressionReport:
    """Compare `candidate_runs` against all three controls using predeclared interval allowances."""
    issues = list(policy.policy_issues())
    noise_copy: dict[str, int] = {}
    if same_image_noise_us is not None:
        for key, value in same_image_noise_us.items():
            qualify_phantasm.require(
                isinstance(value, int) and not isinstance(value, bool) and value >= 0,
                "same_image_noise_us values must be non-negative integers",
            )
            noise_copy[str(key)] = value

    candidate_hexes = {run.hex_sha256 for run in candidate_runs}
    if len(candidate_hexes) > 1:
        issues.append("mixed candidate hex_sha256 digests across candidate_runs")
    candidate_hex = next(iter(candidate_hexes)) if len(candidate_hexes) == 1 else None

    limit_violations: list[LimitViolation] = []
    if not candidate_runs:
        limit_violations.append(LimitViolation(0, None, None, None, "no candidate runs supplied"))

    for run in candidate_runs:
        if not run.complete or not run.slots:
            limit_violations.append(
                LimitViolation(run.run_order, run.board_serial, None, None, "incomplete candidate capture")
            )
        if run.dma_overruns > 0:
            limit_violations.append(
                LimitViolation(
                    run.run_order,
                    run.board_serial,
                    None,
                    None,
                    f"reported DMA overruns ({run.dma_overruns})",
                )
            )
        for slot in run.slots:
            if not slot.has_contiguous_live_frames():
                limit_violations.append(
                    LimitViolation(
                        run.run_order,
                        run.board_serial,
                        slot.slot_index,
                        slot.effect,
                        "incomplete or non-contiguous slot frames",
                    )
                )
                continue
            if slot.setup_us <= 0 or slot.margin_us <= 0:
                limit_violations.append(
                    LimitViolation(
                        run.run_order,
                        run.board_serial,
                        slot.slot_index,
                        slot.effect,
                        f"non-positive setup margin ({slot.margin_us} us)",
                    )
                )
            if slot.dma_overruns > 0:
                limit_violations.append(
                    LimitViolation(
                        run.run_order,
                        run.board_serial,
                        slot.slot_index,
                        slot.effect,
                        f"slot DMA overruns ({slot.dma_overruns})",
                    )
                )
            if slot.spills > 0 or any(d > SPILL_WINDOW_US for d in slot.frames_by_number.values()):
                limit_violations.append(
                    LimitViolation(
                        run.run_order,
                        run.board_serial,
                        slot.slot_index,
                        slot.effect,
                        f"frame spill over {SPILL_WINDOW_US} us",
                    )
                )
            peak_us = max(slot.frames_by_number.values())
            if peak_us >= PEAK_LIMIT_EXCLUSIVE_US:
                limit_violations.append(
                    LimitViolation(
                        run.run_order,
                        run.board_serial,
                        slot.slot_index,
                        slot.effect,
                        f"peak {peak_us} us fails strict < {PEAK_LIMIT_EXCLUSIVE_US} us limit",
                    )
                )

    slot_workloads_by_key: dict[tuple[int, str], list[ProtectedWorkload]] = {}
    for workload in policy.workloads:
        slot_workloads_by_key.setdefault((workload.slot_index, workload.effect), []).append(workload)

    def collect_observations(
        runs: Sequence[HardwareRun],
        workload: ProtectedWorkload,
        *,
        record_candidate_limits: bool,
    ) -> tuple[list[tuple[HardwareRun, IntervalObservation]], set[str]]:
        matched: list[tuple[HardwareRun, IntervalObservation]] = []
        wrong_predecessors: set[str] = set()
        for run in runs:
            if run.scoped_workload_ids is not None and workload.workload_id not in run.scoped_workload_ids:
                continue
            if workload.seed is not None and run.seed != workload.seed:
                continue
            if not run.complete:
                continue
            for slot in run.slots:
                if (
                    slot.slot_index != workload.slot_index
                    or slot.effect != workload.effect
                    or slot.segment != workload.segment
                    or slot.mode != workload.mode
                    or slot.rpm != workload.rpm
                ):
                    continue
                if not workload.matches_predecessor(slot.observed_predecessor):
                    wrong_predecessors.add(slot.observed_predecessor)
                    continue
                obs = slice_interval(slot, workload.frame_range, strict=False)
                if not obs.complete:
                    if record_candidate_limits:
                        limit_violations.append(
                            LimitViolation(
                                run.run_order,
                                run.board_serial,
                                slot.slot_index,
                                slot.effect,
                                f"incomplete interval {workload.frame_range} for {workload.workload_id}",
                            )
                        )
                    continue
                matched.append((run, obs))
        matched.sort(key=lambda item: item[0].run_order)
        return matched, wrong_predecessors

    required_set = set(policy.required_controls)
    all_control_names = REQUIRED_CONTROLS
    controls_table: dict[str, ControlComparison] = {}
    allowance_violations: list[AllowanceViolation] = []
    unverified_set: set[str] = set()
    pending_subgroup_set: set[str] = set()
    missing_contexts_map: dict[str, MissingContext] = {}
    incomplete_pairs: list[tuple[str, str]] = []
    order_violations: list[tuple[str, str]] = []
    unmet_target_gains: list[tuple[str, str]] = []

    candidate_obs_cache: dict[str, tuple[list[tuple[HardwareRun, IntervalObservation]], set[str]]] = {}
    for workload in policy.workloads:
        candidate_obs_cache[workload.workload_id] = collect_observations(
            candidate_runs,
            workload,
            record_candidate_limits=True,
        )

    for control_name in all_control_names:
        is_required = control_name in required_set
        ctrl_runs = tuple(control_runs.get(control_name, ()))
        workload_comparisons: dict[str, WorkloadComparison] = {}

        for workload in policy.workloads:
            allowance = policy.allowance_for(workload.workload_id, control_name)
            cand_matches, cand_wrong_preds = candidate_obs_cache[workload.workload_id]
            ctrl_matches, ctrl_wrong_preds = collect_observations(
                ctrl_runs,
                workload,
                record_candidate_limits=False,
            )

            has_sibling_workload = len(slot_workloads_by_key[(workload.slot_index, workload.effect)]) > 1
            is_subgroup = workload.is_subgroup or has_sibling_workload

            cand_by_ctx: dict[tuple[Any, ...], list[tuple[HardwareRun, IntervalObservation]]] = {}
            cand_missing_board = False
            for run, obs in cand_matches:
                if not run.board_serial:
                    cand_missing_board = True
                    continue
                ctx = (
                    run.board_serial,
                    obs.segment,
                    obs.observed_predecessor,
                    obs.resolved_range,
                    obs.frame_count,
                    run.seed,
                    obs.mode,
                    obs.rpm,
                )
                cand_by_ctx.setdefault(ctx, []).append((run, obs))

            ctrl_by_ctx: dict[tuple[Any, ...], list[tuple[HardwareRun, IntervalObservation]]] = {}
            ctrl_missing_board = False
            for run, obs in ctrl_matches:
                if not run.board_serial:
                    ctrl_missing_board = True
                    continue
                ctx = (
                    run.board_serial,
                    obs.segment,
                    obs.observed_predecessor,
                    obs.resolved_range,
                    obs.frame_count,
                    run.seed,
                    obs.mode,
                    obs.rpm,
                )
                ctrl_by_ctx.setdefault(ctx, []).append((run, obs))

            if is_required and cand_matches and ctrl_matches:
                cand_ranges = {obs.resolved_range for _, obs in cand_matches}
                ctrl_ranges = {obs.resolved_range for _, obs in ctrl_matches}
                if not (cand_ranges & ctrl_ranges) and min(r[1] for r in cand_ranges) < min(
                    r[1] for r in ctrl_ranges
                ):
                    first_run, first_obs = cand_matches[0]
                    violation = LimitViolation(
                        first_run.run_order,
                        first_run.board_serial,
                        first_obs.slot_index,
                        first_obs.effect,
                        f"candidate slot truncated at frame {first_obs.resolved_range[1]}",
                    )
                    if violation not in limit_violations:
                        limit_violations.append(violation)

            raw_pairs: list[tuple[HardwareRun, IntervalObservation, HardwareRun, IntervalObservation]] = []
            has_unpaired_context_runs = cand_missing_board or ctrl_missing_board
            all_contexts = sorted(cand_by_ctx.keys() | ctrl_by_ctx.keys(), key=repr)
            for ctx in all_contexts:
                c_list = cand_by_ctx.get(ctx, [])
                r_list = ctrl_by_ctx.get(ctx, [])
                if len(c_list) != len(r_list):
                    has_unpaired_context_runs = True
                for idx in range(min(len(c_list), len(r_list))):
                    raw_pairs.append((c_list[idx][0], c_list[idx][1], r_list[idx][0], r_list[idx][1]))

            raw_pairs.sort(key=lambda item: (item[0].run_order, item[2].run_order))
            pairs: list[PairDelta] = []
            for repeat_idx, (cand_run, cand_obs, ctrl_run, ctrl_obs) in enumerate(raw_pairs):
                shared_frames = sorted(
                    cand_obs.frames_by_number.keys() & ctrl_obs.frames_by_number.keys()
                )
                frame_diffs = [
                    cand_obs.frames_by_number[frame_num] - ctrl_obs.frames_by_number[frame_num]
                    for frame_num in shared_frames
                ]
                frame_summary = MatchedFrameDeltas(
                    min_us=min(frame_diffs),
                    max_us=max(frame_diffs),
                    frame_count=len(frame_diffs),
                )
                pairs.append(
                    PairDelta(
                        repeat_index=repeat_idx,
                        board_serial=str(cand_run.board_serial),
                        candidate_run_order=cand_run.run_order,
                        control_run_order=ctrl_run.run_order,
                        candidate_peak_us=cand_obs.peak_us,
                        candidate_peak_frame=cand_obs.peak_frame,
                        control_peak_us=ctrl_obs.peak_us,
                        control_peak_frame=ctrl_obs.peak_frame,
                        delta_us=cand_obs.peak_us - ctrl_obs.peak_us,
                        p99_delta_us=cand_obs.p99_us - ctrl_obs.p99_us,
                        matched_frame_deltas=frame_summary,
                    )
                )

            order_alternated: bool | None = None
            if len(pairs) >= 2:
                distinct_orders = {p.candidate_run_order for p in pairs} | {
                    p.control_run_order for p in pairs
                }
                shares_trial_sequence = len(distinct_orders) == 2 * len(pairs) or all(
                    p.candidate_run_order > 0
                    and p.control_run_order > 0
                    and p.candidate_run_order != p.control_run_order
                    for p in pairs
                )
                if shares_trial_sequence:
                    cand_first = [p.candidate_run_order < p.control_run_order for p in pairs]
                    order_alternated = all(
                        cand_first[idx] != cand_first[idx - 1] for idx in range(1, len(cand_first))
                    )
                    if is_required and policy.repeat_count >= 2 and not order_alternated:
                        order_violations.append((workload.workload_id, control_name))
            elif len(pairs) == 1:
                if pairs[0].candidate_run_order != pairs[0].control_run_order:
                    order_alternated = True

            repeat_deltas = tuple(pair.delta_us for pair in pairs)
            max_delta = max(repeat_deltas) if repeat_deltas else None
            enough_pairs = len(pairs) >= policy.repeat_count and not has_unpaired_context_runs
            within_allowance = (
                enough_pairs
                and allowance is not None
                and max_delta is not None
                and max_delta <= allowance
            )

            if is_required:
                if not cand_matches or not ctrl_matches or len(pairs) < policy.repeat_count:
                    unverified_set.add(workload.workload_id)
                    if is_subgroup:
                        pending_subgroup_set.add(workload.workload_id)
                    wrong_preds = tuple(sorted(cand_wrong_preds | ctrl_wrong_preds))
                    if wrong_preds and workload.workload_id not in missing_contexts_map:
                        missing_contexts_map[workload.workload_id] = MissingContext(
                            workload_id=workload.workload_id,
                            effect=workload.effect,
                            slot_index=workload.slot_index,
                            required_predecessor=workload.required_predecessor,
                            observed_predecessors=wrong_preds,
                            segment=workload.segment,
                            frame_range=workload.frame_range,
                            reason=(
                                f"observed predecessor {wrong_preds[0]!r} instead of "
                                f"required {workload.required_predecessor!r}"
                            ),
                        )
                    elif not pairs and workload.workload_id not in missing_contexts_map:
                        missing_contexts_map[workload.workload_id] = MissingContext(
                            workload_id=workload.workload_id,
                            effect=workload.effect,
                            slot_index=workload.slot_index,
                            required_predecessor=workload.required_predecessor,
                            observed_predecessors=(),
                            segment=workload.segment,
                            frame_range=workload.frame_range,
                            reason=f"missing matched runs for control {control_name!r}",
                        )
                if not enough_pairs:
                    incomplete_pairs.append((workload.workload_id, control_name))
                if allowance is not None and max_delta is not None and max_delta > allowance:
                    allowance_violations.append(
                        AllowanceViolation(
                            workload_id=workload.workload_id,
                            control_name=control_name,
                            max_delta_us=max_delta,
                            allowance_us=allowance,
                        )
                    )

            target_controls = (
                ("last_qualified", "reference")
                if policy.require_placement_reference
                else ("last_qualified",)
            )
            if workload.workload_id in policy.target_min_gains_us and control_name in target_controls:
                min_gain = policy.target_min_gains_us[workload.workload_id]
                if (
                    min_gain <= 0
                    or not enough_pairs
                    or not repeat_deltas
                    or any(delta > -min_gain for delta in repeat_deltas)
                ):
                    unmet_target_gains.append((workload.workload_id, control_name))

            workload_comparisons[workload.workload_id] = WorkloadComparison(
                workload_id=workload.workload_id,
                control_name=control_name,
                allowance_us=allowance,
                pairs=tuple(pairs),
                repeat_deltas_us=repeat_deltas,
                max_delta_us=max_delta,
                order_alternated=order_alternated,
                within_allowance=within_allowance,
            )

        controls_table[control_name] = ControlComparison(
            control_name=control_name,
            required=is_required,
            workloads=workload_comparisons,
        )

    available_boards = sorted(
        {
            run.board_serial
            for run in candidate_runs
            if run.board_serial
        }
        | {
            run.board_serial
            for runs in control_runs.values()
            for run in runs
            if run.board_serial
        }
    )
    inferred_roster = (
        list(roster)
        if roster is not None
        else [
            effect
            for _, effect in sorted(
                {(w.slot_index, w.effect) for w in policy.workloads}
            )
        ]
    )
    followups: list[ScheduledMeasurement] = []
    if missing_contexts_map and available_boards and inferred_roster:
        followups = plan_measurements(
            policy,
            roster=inferred_roster,
            boards=available_boards,
            missing_contexts=tuple(missing_contexts_map.values()),
            control_name="reference" if policy.require_placement_reference else "last_qualified",
        )

    absolute_limits_passed = not limit_violations
    target_gains_met = bool(policy.target_min_gains_us) and not unmet_target_gains and all(
        gain > 0 for gain in policy.target_min_gains_us.values()
    )
    passed = (
        absolute_limits_passed
        and bool(policy.workloads)
        and not unverified_set
        and not missing_contexts_map
        and not pending_subgroup_set
        and not incomplete_pairs
        and not allowance_violations
    )
    recommend = (
        passed
        and not issues
        and not order_violations
        and target_gains_met
    )

    return RegressionReport(
        policy_id=policy.policy_id,
        policy_sha256=policy.policy_digest(),
        candidate_hex_sha256=candidate_hex,
        passed=passed,
        recommend=recommend,
        absolute_limits_passed=absolute_limits_passed,
        target_gains_met=target_gains_met,
        controls=controls_table,
        limit_violations=tuple(limit_violations),
        allowance_violations=tuple(allowance_violations),
        unverified_workloads=tuple(sorted(unverified_set)),
        missing_contexts=tuple(missing_contexts_map[key] for key in sorted(missing_contexts_map)),
        pending_subgroups=tuple(sorted(pending_subgroup_set)),
        incomplete_pairs=tuple(incomplete_pairs),
        order_violations=tuple(order_violations),
        unmet_target_gains=tuple(unmet_target_gains),
        policy_issues=tuple(issues),
        same_image_noise_us=noise_copy,
        scheduled_followups=tuple(followups),
        paired_evidence_sha256=_paired_evidence_digest(candidate_runs, control_runs),
    )


@dataclass(frozen=True)
class FrozenChallenge:
    """Winner identity and predeclared policy frozen prior to acceptance capture."""

    winner_hex_sha256: str
    winner_recipe: Mapping[str, Any]
    source_tree: str
    source_commit: str
    baseline_hex_sha256: str
    policy_sha256: str
    required_segments: tuple[int, ...] = (0,)

    def __post_init__(self) -> None:
        for field_name in (
            "winner_hex_sha256",
            "source_tree",
            "source_commit",
            "baseline_hex_sha256",
            "policy_sha256",
        ):
            value = getattr(self, field_name)
            qualify_phantasm.require(bool(value and str(value).strip()), f"empty {field_name}")
        segments = tuple(dict.fromkeys(int(seg) for seg in self.required_segments))
        qualify_phantasm.require(bool(segments) and all(seg >= 0 for seg in segments), "invalid required_segments")
        object.__setattr__(self, "required_segments", segments)
        object.__setattr__(self, "winner_recipe", freeze_json_value(self.winner_recipe))


class ReusedCaptureError(ValueError):
    """A capture, payload or receipt already informed an earlier decision."""


class CaptureLedger:
    """Anti-reuse ledger of tuning, selection, and search-informing prior captures."""

    def __init__(self) -> None:
        self.capture_names: set[str] = set()
        self.log_sha256s: set[str] = set()
        self.raw_payload_sha256s: set[str] = set()
        self.receipt_sha256s: set[str] = set()

    def register_capture(self, log_path: Path) -> None:
        """Record capture path/identity, raw serial payload digest, log hash, and upload receipt hash."""
        resolved = log_path.resolve().as_posix()
        body = log_path.read_text(encoding="utf-8")
        self.capture_names.add(resolved)
        provenance = dict(PROVENANCE.findall(body))
        if capture_id := provenance.get("capture_id"):
            self.capture_names.add(capture_id)
        self.log_sha256s.add(qualify_phantasm.digest(log_path))
        self.raw_payload_sha256s.add(raw_payload_digest(body))
        receipt_path = log_path.with_suffix(".run.log")
        if receipt_path.is_file():
            self.receipt_sha256s.add(qualify_phantasm.digest(receipt_path))

    def register_evidence_dir(self, evidence_dir: Path) -> None:
        """Register every `full-sweep-*.log` capture in `evidence_dir`."""
        for path in sorted(evidence_dir.glob("full-sweep-*.log")):
            if not path.name.endswith(".run.log"):
                self.register_capture(path)

    def register_run(self, run: HardwareRun) -> None:
        """Register a selection or tuning `HardwareRun` so it can never serve as acceptance evidence."""
        if run.log_path is not None:
            if run.log_path.is_file():
                self.register_capture(run.log_path)
            else:
                self.capture_names.add(run.log_path.resolve().as_posix())
        if run.log_sha256:
            self.log_sha256s.add(run.log_sha256)
        if run.raw_payload_sha256:
            self.raw_payload_sha256s.add(run.raw_payload_sha256)
        if run.receipt_sha256:
            self.receipt_sha256s.add(run.receipt_sha256)

    def check_fresh_acceptance_logs(
        self, logs: Sequence[Path], *, calibration_digests: frozenset[str] = frozenset(),
    ) -> None:
        """Reject any acceptance log matching a recorded or duplicated capture, payload, or receipt."""
        seen_names: set[str] = set()
        seen_logs: set[str] = set()
        seen_payloads: set[str] = set()
        seen_receipts: set[str] = set()

        for path in logs:
            resolved = path.resolve().as_posix()
            body = path.read_text(encoding="utf-8")
            provenance = dict(PROVENANCE.findall(body))
            capture_id = provenance.get("capture_id")
            log_sha = qualify_phantasm.digest(path)
            payload_sha = raw_payload_digest(body)
            receipt_path = path.with_suffix(".run.log")
            receipt_sha = qualify_phantasm.digest(receipt_path) if receipt_path.is_file() else None

            if calibration_digests.intersection((log_sha, payload_sha, receipt_sha)):
                raise ReusedCaptureError("reused calibration capture or receipt")
            reused = (
                resolved in self.capture_names
                or resolved in seen_names
                or (capture_id is not None and (capture_id in self.capture_names or capture_id in seen_names))
                or log_sha in self.log_sha256s
                or log_sha in seen_logs
                or payload_sha in self.raw_payload_sha256s
                or payload_sha in seen_payloads
                or (
                    receipt_sha is not None
                    and (receipt_sha in self.receipt_sha256s or receipt_sha in seen_receipts)
                )
            )
            if reused:
                raise ReusedCaptureError("reused or copied tuning/prior capture")

            seen_names.add(resolved)
            if capture_id is not None:
                seen_names.add(capture_id)
            seen_logs.add(log_sha)
            seen_payloads.add(payload_sha)
            if receipt_sha is not None:
                seen_receipts.add(receipt_sha)


@dataclass(frozen=True)
class AcceptanceDecision:
    """Non-mutating promotion recommendation or incumbent-retention verdict."""

    status: str
    recommend: bool
    preserve_baseline: bool
    reason: str
    winner_hex_sha256: str | None
    qualification_source: str | None
    build_source: str | None
    capture_source: str | None
    policy_sha256: str | None
    winner_recipe: Mapping[str, Any] | None = None
    certificate: Mapping[str, Any] | None = None
    regression_report: RegressionReport | None = None
    rejected_reuse: bool = False
    verified_segments: tuple[int, ...] = ()

    def __post_init__(self) -> None:
        if self.winner_recipe is not None:
            object.__setattr__(self, "winner_recipe", freeze_json_value(self.winner_recipe))
        if self.certificate is not None:
            object.__setattr__(self, "certificate", freeze_json_value(self.certificate))


def _validate_fresh_pair(
    candidate_runs: Sequence[HardwareRun],
    fresh_controls: Mapping[str, Sequence[HardwareRun]],
    logs: Sequence[Path],
    roster: Sequence[str],
    challenge: FrozenChallenge,
) -> list[Path]:
    """Bind the paired regression inputs to the two archived board sweeps."""
    require = qualify_phantasm.require
    require(len(candidate_runs) == len(logs) == 2, "missing candidate board sweep")
    candidate_paths = {path.resolve() for path in logs}
    control_paths: set[Path] = set()
    schedules = {}
    for role, runs in (
        ("winner", candidate_runs),
        ("reference", fresh_controls.get("reference", ())),
        ("last_qualified", fresh_controls.get("last_qualified", ())),
    ):
        require(len(runs) == 2, f"missing {role} board sweep")
        expected_hex = challenge.winner_hex_sha256 if role == "winner" else challenge.baseline_hex_sha256
        for run in runs:
            if run.log_path is None or not run.receipt_sha256 or not run.board_serial:
                raise ValueError(f"missing {role} receipt or serial")
            path = run.log_path.resolve()
            parsed = parse_hardware_capture(path, roster, seed=run.seed, run_order=run.run_order)
            require(parsed == replace(run, log_path=path) and run.hex_sha256 == expected_hex,
                    f"{role} regression evidence differs from captured sweep")
            schedule = tuple((s.slot_index, s.observed_predecessor) for s in run.slots)
            if role == "winner":
                require(path in candidate_paths, "winner regression evidence differs from certified sweep")
                candidate_paths.remove(path)
                schedules[run.board_serial] = schedule
            else:
                require(schedules.get(run.board_serial) == schedule, "control board or schedule mismatch")
                control_paths.add(path)
        require(len({r.board_serial for r in runs}) == 2, f"expected distinct {role} boards")
    return sorted(control_paths)


def verify_acceptance_challenge(
    challenge: FrozenChallenge | None,
    *,
    build_meta: Mapping[str, Any],
    evidence_dir: Path,
    roster: Sequence[str],
    capture_ledger: CaptureLedger,
    regression_report: RegressionReport | None,
    current_source_tree: str,
    current_source_commit: str,
    current_baseline_hex_sha256: str,
    segment_captures: Mapping[int, Sequence[HardwareRun]] | None = None,
    job_interrupted: bool = False,
    job_reconciled: bool = True,
    candidate_runs: Sequence[HardwareRun] | None = None,
    fresh_controls: Mapping[str, Sequence[HardwareRun]] | None = None,
    calibration_digests: frozenset[str] = frozenset(),
    eligible_boards: frozenset[str] = frozenset(),
    minimum_margin_us: float | None = None,
) -> AcceptanceDecision:
    """Verify fresh acceptance evidence, extra segments, and three-control regression gates."""
    build_source = build_meta.get("commit")
    if job_interrupted and not job_reconciled:
        return AcceptanceDecision(
            status="pending",
            recommend=False,
            preserve_baseline=True,
            reason="interrupted job pending artifact reconciliation",
            winner_hex_sha256=challenge.winner_hex_sha256 if challenge else None,
            qualification_source=current_source_commit,
            build_source=build_source,
            capture_source=None,
            policy_sha256=challenge.policy_sha256 if challenge else None,
            winner_recipe=challenge.winner_recipe if challenge else None,
            regression_report=regression_report,
        )

    if challenge is None:
        return AcceptanceDecision(
            status="retain_incumbent",
            recommend=False,
            preserve_baseline=True,
            reason="solver timed out without a checked candidate",
            winner_hex_sha256=None,
            qualification_source=current_source_commit,
            build_source=build_source,
            capture_source=None,
            policy_sha256=None,
            regression_report=regression_report,
        )

    if (
        current_source_tree != challenge.source_tree
        or current_source_commit != challenge.source_commit
        or current_baseline_hex_sha256 != challenge.baseline_hex_sha256
    ):
        return AcceptanceDecision(
            status="superseded",
            recommend=False,
            preserve_baseline=True,
            reason="newer source or baseline supersedes winner",
            winner_hex_sha256=challenge.winner_hex_sha256,
            qualification_source=current_source_commit,
            build_source=build_source,
            capture_source=None,
            policy_sha256=challenge.policy_sha256,
            winner_recipe=challenge.winner_recipe,
            regression_report=regression_report,
        )

    if build_meta.get("hex_sha256") != challenge.winner_hex_sha256:
        return AcceptanceDecision(
            status="retain_incumbent",
            recommend=False,
            preserve_baseline=True,
            reason="changed HEX invalidates timing reuse",
            winner_hex_sha256=challenge.winner_hex_sha256,
            qualification_source=current_source_commit,
            build_source=build_source,
            capture_source=None,
            policy_sha256=challenge.policy_sha256,
            winner_recipe=challenge.winner_recipe,
            regression_report=regression_report,
        )

    if not evidence_dir.is_dir():
        return AcceptanceDecision(
            status="retain_incumbent",
            recommend=False,
            preserve_baseline=True,
            reason="missing acceptance evidence directory",
            winner_hex_sha256=challenge.winner_hex_sha256,
            qualification_source=current_source_commit,
            build_source=build_source,
            capture_source=None,
            policy_sha256=challenge.policy_sha256,
            winner_recipe=challenge.winner_recipe,
            regression_report=regression_report,
        )

    files = sorted(evidence_dir.glob("full-sweep-*.log"))
    logs = [path for path in files if not path.name.endswith(".run.log")]
    if not logs:
        return AcceptanceDecision(
            status="retain_incumbent",
            recommend=False,
            preserve_baseline=True,
            reason="missing acceptance sweep logs",
            winner_hex_sha256=challenge.winner_hex_sha256,
            qualification_source=current_source_commit,
            build_source=build_source,
            capture_source=None,
            policy_sha256=challenge.policy_sha256,
            winner_recipe=challenge.winner_recipe,
            regression_report=regression_report,
        )

    extra_logs: list[Path] = []
    if segment_captures is not None:
        for seg in challenge.required_segments:
            if seg != 0:
                for run in segment_captures.get(seg, ()):
                    if run.log_path is not None:
                        extra_logs.append(run.log_path)

    try:
        bound_pair = candidate_runs is not None or fresh_controls is not None
        if bound_pair:
            extra_logs.extend(_validate_fresh_pair(
                candidate_runs or (), fresh_controls or {}, logs, roster, challenge,
            ))
            qualify_phantasm.require(
                regression_report is not None and regression_report.paired_evidence_sha256
                == _paired_evidence_digest(candidate_runs or (), fresh_controls or {}),
                "regression report differs from fresh evidence",
            )
        capture_ledger.check_fresh_acceptance_logs(
            [*logs, *extra_logs], calibration_digests=calibration_digests,
        )
    except (OSError, ValueError, KeyError, StopIteration) as exc:
        return AcceptanceDecision(
            status="retain_incumbent",
            recommend=False,
            preserve_baseline=True,
            reason=str(exc),
            winner_hex_sha256=challenge.winner_hex_sha256,
            qualification_source=current_source_commit,
            build_source=build_source,
            capture_source=None,
            policy_sha256=challenge.policy_sha256,
            winner_recipe=challenge.winner_recipe,
            regression_report=regression_report,
            rejected_reuse=isinstance(exc, ReusedCaptureError),
        )

    try:
        cert = qualify_phantasm.certificate(
            evidence_dir,
            list(roster),
            dict(build_meta),
            current_source_commit,
            fresh=bound_pair,
        )
        if eligible_boards:
            qualify_phantasm.require(
                all(board["serial"] in eligible_boards for board in cert["boards"]),
                "acceptance board outside calibration set",
            )
        if minimum_margin_us is not None:
            qualify_phantasm.require(
                0 <= minimum_margin_us <= PEAK_LIMIT_EXCLUSIVE_US - cert["peak_us"],
                "fresh sweep below frozen minimum margin",
            )
    except (OSError, ValueError, KeyError, StopIteration) as exc:
        return AcceptanceDecision(
            status="retain_incumbent",
            recommend=False,
            preserve_baseline=True,
            reason=f"acceptance certificate failed: {exc}",
            winner_hex_sha256=challenge.winner_hex_sha256,
            qualification_source=current_source_commit,
            build_source=build_source,
            capture_source=None,
            policy_sha256=challenge.policy_sha256,
            winner_recipe=challenge.winner_recipe,
            regression_report=regression_report,
        )

    if cert["image"]["hex"] != challenge.winner_hex_sha256 or cert["passed"] is not True:
        return AcceptanceDecision(
            status="retain_incumbent",
            recommend=False,
            preserve_baseline=True,
            reason="acceptance sweep failed whole-image absolute limits",
            winner_hex_sha256=challenge.winner_hex_sha256,
            qualification_source=cert["qualification_source"],
            build_source=cert["build_source"],
            capture_source=cert["capture_source"],
            policy_sha256=challenge.policy_sha256,
            winner_recipe=challenge.winner_recipe,
            certificate=cert,
            regression_report=regression_report,
        )

    verified_segments = [0]
    for seg in challenge.required_segments:
        if seg == 0:
            continue
        runs = () if segment_captures is None else tuple(segment_captures.get(seg, ()))
        if not runs:
            return AcceptanceDecision(
                status="retain_incumbent",
                recommend=False,
                preserve_baseline=True,
                reason=f"missing acceptance evidence for segment {seg}",
                winner_hex_sha256=challenge.winner_hex_sha256,
                qualification_source=cert["qualification_source"],
                build_source=cert["build_source"],
                capture_source=cert["capture_source"],
                policy_sha256=challenge.policy_sha256,
                winner_recipe=challenge.winner_recipe,
                certificate=cert,
                regression_report=regression_report,
                verified_segments=tuple(verified_segments),
            )
        for run in runs:
            seg_ok = (
                run.complete
                and run.hex_sha256 == challenge.winner_hex_sha256
                and run.dma_overruns == 0
                and bool(run.slots)
                and (not bound_pair or (run.log_path is not None and bool(run.receipt_sha256)))
                and (not eligible_boards or run.board_serial in eligible_boards)
            )
            if seg_ok:
                for slot in run.slots:
                    if (
                        slot.segment != seg
                        or not slot.has_contiguous_live_frames()
                        or slot.margin_us <= 0
                        or slot.spills != 0
                        or slot.dma_overruns != 0
                        or max(slot.frames_by_number.values()) >= PEAK_LIMIT_EXCLUSIVE_US
                        or (minimum_margin_us is not None and
                            max(slot.frames_by_number.values()) > PEAK_LIMIT_EXCLUSIVE_US - minimum_margin_us)
                    ):
                        seg_ok = False
                        break
            if not seg_ok:
                return AcceptanceDecision(
                    status="retain_incumbent",
                    recommend=False,
                    preserve_baseline=True,
                    reason=f"segment {seg} acceptance evidence failed limits or identity",
                    winner_hex_sha256=challenge.winner_hex_sha256,
                    qualification_source=cert["qualification_source"],
                    build_source=cert["build_source"],
                    capture_source=cert["capture_source"],
                    policy_sha256=challenge.policy_sha256,
                    winner_recipe=challenge.winner_recipe,
                    certificate=cert,
                    regression_report=regression_report,
                    verified_segments=tuple(verified_segments),
                )
        verified_segments.append(seg)

    if regression_report is None:
        return AcceptanceDecision(
            status="retain_incumbent",
            recommend=False,
            preserve_baseline=True,
            reason="missing three-control regression report",
            winner_hex_sha256=challenge.winner_hex_sha256,
            qualification_source=cert["qualification_source"],
            build_source=cert["build_source"],
            capture_source=cert["capture_source"],
            policy_sha256=challenge.policy_sha256,
            winner_recipe=challenge.winner_recipe,
            certificate=cert,
            verified_segments=tuple(verified_segments),
        )

    if regression_report.policy_sha256 != challenge.policy_sha256:
        return AcceptanceDecision(
            status="retain_incumbent",
            recommend=False,
            preserve_baseline=True,
            reason="regression report policy digest differs from frozen challenge",
            winner_hex_sha256=challenge.winner_hex_sha256,
            qualification_source=cert["qualification_source"],
            build_source=cert["build_source"],
            capture_source=cert["capture_source"],
            policy_sha256=challenge.policy_sha256,
            winner_recipe=challenge.winner_recipe,
            certificate=cert,
            regression_report=regression_report,
            verified_segments=tuple(verified_segments),
        )

    if regression_report.candidate_hex_sha256 != challenge.winner_hex_sha256 or not regression_report.recommend:
        return AcceptanceDecision(
            status="retain_incumbent",
            recommend=False,
            preserve_baseline=True,
            reason="three-control regression or target-gain comparison failed",
            winner_hex_sha256=challenge.winner_hex_sha256,
            qualification_source=cert["qualification_source"],
            build_source=cert["build_source"],
            capture_source=cert["capture_source"],
            policy_sha256=challenge.policy_sha256,
            winner_recipe=challenge.winner_recipe,
            certificate=cert,
            regression_report=regression_report,
            verified_segments=tuple(verified_segments),
        )

    return AcceptanceDecision(
        status="recommend",
        recommend=True,
        preserve_baseline=False,
        reason="fresh acceptance and three-control qualification passed",
        winner_hex_sha256=challenge.winner_hex_sha256,
        qualification_source=cert["qualification_source"],
        build_source=cert["build_source"],
        capture_source=cert["capture_source"],
        policy_sha256=challenge.policy_sha256,
        winner_recipe=challenge.winner_recipe,
        certificate=cert,
        regression_report=regression_report,
        verified_segments=tuple(verified_segments),
    )


def estimate_board_minutes(draw_count: int, *, rpm: int = 480) -> float:
    """Return board time in minutes for `draw_count` draws at two draws per revolution."""
    qualify_phantasm.require(
        isinstance(draw_count, int) and not isinstance(draw_count, bool) and draw_count >= 0,
        "draw_count must be a non-negative integer",
    )
    qualify_phantasm.require(
        isinstance(rpm, int) and not isinstance(rpm, bool) and rpm > 0,
        "rpm must be a positive integer",
    )
    return draw_count / (2.0 * rpm)


@dataclass(frozen=True)
class ShortlistFinalist:
    """One relinked shortlist candidate with affected workloads and predicted headrooms."""

    candidate_id: str
    hex_sha256: str
    affected_workloads: tuple[str, ...]
    predicted_headroom_us: Mapping[str, float | int | None] = MappingProxyType({})
    required_unknown_workloads: tuple[str, ...] = ()
    recipe: Mapping[str, Any] | None = None

    def __post_init__(self) -> None:
        qualify_phantasm.require(bool(self.candidate_id and self.candidate_id.strip()), "empty candidate_id")
        qualify_phantasm.require(bool(self.hex_sha256 and self.hex_sha256.strip()), "empty hex_sha256")
        affected = tuple(dict.fromkeys(str(item) for item in self.affected_workloads))
        unknowns = tuple(dict.fromkeys(str(item) for item in self.required_unknown_workloads))
        copied_headroom: dict[str, float | None] = {}
        for key, value in self.predicted_headroom_us.items():
            if value is None:
                copied_headroom[str(key)] = None
            else:
                qualify_phantasm.require(
                    isinstance(value, (int, float)) and not isinstance(value, bool) and not math.isnan(float(value)),
                    f"invalid predicted headroom for {key!r}",
                )
                copied_headroom[str(key)] = float(value)
        object.__setattr__(self, "affected_workloads", affected)
        object.__setattr__(self, "required_unknown_workloads", unknowns)
        object.__setattr__(self, "predicted_headroom_us", MappingProxyType(copied_headroom))
        if self.recipe is not None:
            object.__setattr__(self, "recipe", freeze_json_value(self.recipe))

    def ordered_workloads(self, extra_required: Sequence[str] = ()) -> tuple[str, ...]:
        """Order affected workloads with unmodeled unknowns first, then least predicted headroom first."""
        combined = tuple(
            dict.fromkeys(
                (*self.affected_workloads, *self.required_unknown_workloads, *(str(w) for w in extra_required))
            )
        )
        unknown_set = set(self.required_unknown_workloads)

        def sort_key(indexed_item: tuple[int, str]) -> tuple[int, float, int, str]:
            idx, workload_id = indexed_item
            headroom = self.predicted_headroom_us.get(workload_id)
            if workload_id in unknown_set or headroom is None or headroom == float("-inf"):
                return (0, 0.0, idx, workload_id)
            return (1, float(headroom), idx, workload_id)

        return tuple(workload_id for _, workload_id in sorted(enumerate(combined), key=sort_key))


@dataclass(frozen=True)
class FinalistDeviceTrial:
    """Step-by-step hardware shortlist outcome for one finalist."""

    candidate_id: str
    hex_sha256: str
    status: str
    evaluation_order: tuple[str, ...]
    measured_workloads: tuple[str, ...]
    skipped_workloads: tuple[str, ...]
    missing_workloads: tuple[str, ...]
    dropped_at_workload: str | None
    drop_reason: str | None
    board_minutes_spent: float
    measured_headroom_us: Mapping[str, int]
    effective_headroom_us: Mapping[str, int]
    min_headroom_us: int | None
    workload_reports: Mapping[str, RegressionReport]

    def __post_init__(self) -> None:
        object.__setattr__(self, "measured_headroom_us", MappingProxyType(dict(self.measured_headroom_us)))
        object.__setattr__(self, "effective_headroom_us", MappingProxyType(dict(self.effective_headroom_us)))
        object.__setattr__(self, "workload_reports", MappingProxyType(dict(self.workload_reports)))


@dataclass(frozen=True)
class DeviceSelectionReport:
    """Shortlist selection verdict across affected-workload device trials."""

    policy_id: str
    policy_sha256: str
    winner_id: str | None
    winner_hex_sha256: str | None
    winner_min_headroom_us: int | None
    retain_incumbent: bool
    board_minutes_spent: float
    device_budget_minutes: float | None
    budget_exhausted: bool
    trials: tuple[FinalistDeviceTrial, ...]
    trials_by_id: Mapping[str, FinalistDeviceTrial]
    policy_issues: tuple[str, ...]
    quarantined_workloads: tuple[str, ...] = ()

    def __post_init__(self) -> None:
        object.__setattr__(self, "trials", tuple(self.trials))
        object.__setattr__(self, "trials_by_id", MappingProxyType(dict(self.trials_by_id)))


DeviceSelectionResult = DeviceSelectionReport


def evaluate_device_shortlist(
    policy: EvaluationPolicy,
    finalists: Sequence[ShortlistFinalist],
    *,
    control_runs: Mapping[str, Sequence[HardwareRun]],
    capture_ledger: CaptureLedger,
    candidate_runs_by_workload: Mapping[tuple[str, str], Sequence[HardwareRun]] | None = None,
    measurement_provider: Callable[
        [ShortlistFinalist, ProtectedWorkload],
        Sequence[HardwareRun] | tuple[Sequence[HardwareRun], Mapping[str, Sequence[HardwareRun]]] | None,
    ]
    | None = None,
    device_budget_minutes: float | None = None,
    anchor_peaks_us: Mapping[str, int] | None = None,
    objective: str = "max_min",
    calibration_digests: frozenset[str] = frozenset(),
    eligible_boards: frozenset[str] = frozenset(),
    repeatability_us: float = 0.0,
    minimum_margin_us: float | None = None,
) -> DeviceSelectionReport:
    """Measure shortlist finalists least-headroom-first, dropping on first violation and registering captures."""
    qualify_phantasm.require(objective in OBJECTIVES, f"unsupported objective {objective!r}")
    qualify_phantasm.require(math.isfinite(repeatability_us) and repeatability_us >= 0,
                             "invalid repeatability bound")
    if minimum_margin_us is not None:
        qualify_phantasm.require(math.isfinite(minimum_margin_us) and minimum_margin_us >= 0,
                                 "invalid minimum margin")
    if device_budget_minutes is not None:
        qualify_phantasm.require(device_budget_minutes >= 0.0, "device_budget_minutes must be non-negative")
    candidate_ids = [finalist.candidate_id for finalist in finalists]
    qualify_phantasm.require(len(candidate_ids) == len(set(candidate_ids)), "duplicate finalist candidate_id")

    for runs in control_runs.values():
        for ctrl_run in runs:
            capture_ledger.register_run(ctrl_run)

    workloads_by_id = {workload.workload_id: workload for workload in policy.workloads}
    anchored_headroom: dict[str, int] = {}
    if anchor_peaks_us is not None:
        for workload_id, peak_us in anchor_peaks_us.items():
            anchored_headroom[str(workload_id)] = PEAK_LIMIT_EXCLUSIVE_US - int(peak_us)

    for workload in policy.workloads:
        if workload.workload_id in anchored_headroom:
            continue
        for anchor_ctrl in ("reference", "last_qualified", "fixed_baseline"):
            peaks: list[int] = []
            for ctrl_run in control_runs.get(anchor_ctrl, ()):
                if ctrl_run.scoped_workload_ids is not None and workload.workload_id not in ctrl_run.scoped_workload_ids:
                    continue
                if workload.seed is not None and ctrl_run.seed != workload.seed:
                    continue
                if not ctrl_run.complete:
                    continue
                for slot in ctrl_run.slots:
                    if (
                        slot.slot_index == workload.slot_index
                        and slot.effect == workload.effect
                        and slot.segment == workload.segment
                        and slot.mode == workload.mode
                        and slot.rpm == workload.rpm
                        and workload.matches_predecessor(slot.observed_predecessor)
                    ):
                        obs = slice_interval(slot, workload.frame_range, strict=False)
                        if obs.complete:
                            peaks.append(obs.peak_us)
            if peaks:
                anchored_headroom[workload.workload_id] = PEAK_LIMIT_EXCLUSIVE_US - max(peaks)
                break

    def runs_minutes(runs: Sequence[HardwareRun], default_rpm: int) -> float:
        total = 0.0
        for run in runs:
            for slot in run.slots:
                total += estimate_board_minutes(len(slot.frames_by_number), rpm=slot.rpm or default_rpm)
        return total

    def projected_workload_minutes(workload: ProtectedWorkload) -> float:
        if workload.frame_range[1] is not None:
            draws = workload.frame_range[1] - workload.frame_range[0] + 1
            return estimate_board_minutes(draws * policy.repeat_count, rpm=workload.rpm)
        for ctrl_name in ("reference", "last_qualified", "fixed_baseline"):
            for ctrl_run in control_runs.get(ctrl_name, ()):
                for slot in ctrl_run.slots:
                    if slot.slot_index == workload.slot_index and slot.effect == workload.effect:
                        return estimate_board_minutes(
                            len(slot.frames_by_number) * policy.repeat_count,
                            rpm=workload.rpm,
                        )
        return 0.0

    policy_issues = policy.policy_issues()
    total_board_minutes = 0.0
    budget_exhausted = False
    trials: list[FinalistDeviceTrial] = []
    quarantined: set[str] = set()

    for finalist in finalists:
        ordered_ids = finalist.ordered_workloads((*policy.target_min_gains_us, *sorted(quarantined)))
        finalist_minutes = 0.0
        measured_ids: list[str] = []
        skipped_ids: list[str] = []
        missing_ids: list[str] = []
        dropped_at: str | None = None
        drop_reason: str | None = None
        status = "qualified"
        measured_headroom: dict[str, int] = {}
        workload_reports: dict[str, RegressionReport] = {}

        if not ordered_ids:
            status = "held_pending_measurement"

        for idx, workload_id in enumerate(ordered_ids):
            workload = workloads_by_id.get(workload_id)
            if workload is None:
                status = "held_pending_measurement"
                missing_ids.append(workload_id)
                skipped_ids.extend(ordered_ids[idx + 1 :])
                break

            pre_runs: Sequence[HardwareRun] | None = None
            if candidate_runs_by_workload is not None and (finalist.candidate_id, workload_id) in candidate_runs_by_workload:
                pre_runs = candidate_runs_by_workload[(finalist.candidate_id, workload_id)]

            if pre_runs is not None and len(pre_runs) > 0:
                projected = runs_minutes(pre_runs, workload.rpm)
                if device_budget_minutes is not None and total_board_minutes + projected > device_budget_minutes + 1e-9:
                    budget_exhausted = True
                    status = "budget_exhausted"
                    missing_ids.append(workload_id)
                    skipped_ids.extend(ordered_ids[idx + 1 :])
                    break
            elif pre_runs is None and measurement_provider is not None:
                projected = projected_workload_minutes(workload)
                if device_budget_minutes is not None and (
                    total_board_minutes >= device_budget_minutes - 1e-9
                    or (projected > 0.0 and total_board_minutes + projected > device_budget_minutes + 1e-9)
                ):
                    budget_exhausted = True
                    status = "budget_exhausted"
                    missing_ids.append(workload_id)
                    skipped_ids.extend(ordered_ids[idx + 1 :])
                    break

            step_controls: dict[str, list[HardwareRun]] = {
                ctrl_name: list(runs) for ctrl_name, runs in control_runs.items()
            }
            live_extra_ctrl: list[HardwareRun] = []
            if pre_runs is not None:
                cand_runs = tuple(pre_runs)
            elif measurement_provider is not None:
                provided = measurement_provider(finalist, workload)
                if provided is None:
                    cand_runs = ()
                elif isinstance(provided, tuple) and len(provided) == 2 and isinstance(provided[1], Mapping):
                    cand_runs = tuple(provided[0])
                    for ctrl_key, extra_runs in provided[1].items():
                        step_controls.setdefault(ctrl_key, []).extend(extra_runs)
                        live_extra_ctrl.extend(extra_runs)
                else:
                    cand_runs = tuple(provided)
            else:
                cand_runs = ()

            if not cand_runs:
                status = "held_pending_measurement"
                missing_ids.append(workload_id)
                skipped_ids.extend(ordered_ids[idx + 1 :])
                break

            for run in cand_runs:
                capture_ledger.register_run(run)
            for run in live_extra_ctrl:
                capture_ledger.register_run(run)

            step_minutes = runs_minutes(cand_runs, workload.rpm) + runs_minutes(live_extra_ctrl, workload.rpm)
            total_board_minutes += step_minutes
            finalist_minutes += step_minutes
            if device_budget_minutes is not None and total_board_minutes > device_budget_minutes + 1e-9:
                budget_exhausted = True
                status = "budget_exhausted"
                missing_ids.append(workload_id)
                skipped_ids.extend(ordered_ids[idx + 1 :])
                break

            screening_runs = [*cand_runs, *(r for runs in step_controls.values() for r in runs)]
            if any(calibration_digests.intersection(
                (run.receipt_sha256, run.log_sha256, run.raw_payload_sha256)
            ) for run in screening_runs):
                status = "dropped"
                dropped_at = workload_id
                drop_reason = f"{workload_id}: reused calibration capture or receipt"
                skipped_ids.extend(ordered_ids[idx + 1 :])
                break
            if eligible_boards and any(run.board_serial not in eligible_boards for run in cand_runs):
                status = "dropped"
                dropped_at = workload_id
                drop_reason = f"{workload_id}: board outside calibration set"
                skipped_ids.extend(ordered_ids[idx + 1 :])
                break
            if any(run.hex_sha256 != finalist.hex_sha256 for run in cand_runs):
                status = "dropped"
                dropped_at = workload_id
                drop_reason = f"{workload_id}: candidate run hex_sha256 differs from finalist"
                skipped_ids.extend(ordered_ids[idx + 1 :])
                break

            sub_allowances = {
                (k_w, k_c): allowance
                for (k_w, k_c), allowance in policy.allowances_us.items()
                if k_w == workload_id
            }
            sub_targets = (
                {workload_id: policy.target_min_gains_us[workload_id]}
                if workload_id in policy.target_min_gains_us
                else {}
            )
            sub_policy = EvaluationPolicy(
                policy_id=f"{policy.policy_id}:{workload_id}",
                workloads=(workload,),
                allowances_us=sub_allowances,
                target_min_gains_us=sub_targets,
                repeat_count=policy.repeat_count,
                require_placement_reference=policy.require_placement_reference,
            )
            sub_report = evaluate_candidate_against_controls(sub_policy, cand_runs, step_controls)
            workload_reports[workload_id] = sub_report
            predicted = finalist.predicted_headroom_us.get(workload_id)
            anchor = anchored_headroom.get(workload_id)
            reference = sub_report.controls.get("reference")
            if (predicted is not None and anchor is not None and predicted > anchor
                    and reference is not None and workload_id in reference
                    and any(pair.delta_us > repeatability_us for pair in reference[workload_id].pairs)):
                quarantined.add(workload_id)

            if not sub_report.absolute_limits_passed:
                measured_ids.append(workload_id)
                status = "dropped"
                dropped_at = workload_id
                drop_reason = sub_report.limit_violations[0].reason
                skipped_ids.extend(ordered_ids[idx + 1 :])
                break
            if sub_report.allowance_violations:
                measured_ids.append(workload_id)
                violation = sub_report.allowance_violations[0]
                status = "dropped"
                dropped_at = workload_id
                drop_reason = (
                    f"{workload_id} exceeded {violation.control_name} allowance "
                    f"({violation.max_delta_us} > {violation.allowance_us} us)"
                )
                skipped_ids.extend(ordered_ids[idx + 1 :])
                break
            if sub_report.order_violations:
                measured_ids.append(workload_id)
                status = "dropped"
                dropped_at = workload_id
                drop_reason = f"{workload_id} failed alternating AB/BA repeat order"
                skipped_ids.extend(ordered_ids[idx + 1 :])
                break
            if workload_id in policy.target_min_gains_us and sub_report.unmet_target_gains:
                measured_ids.append(workload_id)
                status = "dropped"
                dropped_at = workload_id
                drop_reason = (
                    f"target {workload_id} failed minimum gain "
                    f"({policy.target_min_gains_us[workload_id]} us)"
                )
                skipped_ids.extend(ordered_ids[idx + 1 :])
                break
            missing_policy_allowance = [
                issue for issue in sub_report.policy_issues if issue.startswith("missing allowance")
            ]
            if missing_policy_allowance:
                measured_ids.append(workload_id)
                status = "dropped"
                dropped_at = workload_id
                drop_reason = missing_policy_allowance[0]
                skipped_ids.extend(ordered_ids[idx + 1 :])
                break
            if sub_report.unverified_workloads or sub_report.missing_contexts or sub_report.incomplete_pairs:
                status = "held_pending_measurement"
                missing_ids.append(workload_id)
                skipped_ids.extend(ordered_ids[idx + 1 :])
                break

            measured_ids.append(workload_id)
            worst_peak = max(
                pair.candidate_peak_us
                for ctrl_name in policy.required_controls
                for pair in sub_report.controls[ctrl_name][workload_id].pairs
            )
            measured_headroom[workload_id] = PEAK_LIMIT_EXCLUSIVE_US - worst_peak

        effective_headroom = dict(anchored_headroom)
        effective_headroom.update(measured_headroom)
        if status == "qualified":
            min_headroom = min(effective_headroom.values()) if effective_headroom else None
            if minimum_margin_us is not None and (min_headroom is None or min_headroom < minimum_margin_us):
                status = "dropped"
                drop_reason = "measured headroom below frozen minimum margin"
        else:
            min_headroom = min(measured_headroom.values()) if measured_headroom else None

        trials.append(
            FinalistDeviceTrial(
                candidate_id=finalist.candidate_id,
                hex_sha256=finalist.hex_sha256,
                status=status,
                evaluation_order=ordered_ids,
                measured_workloads=tuple(measured_ids),
                skipped_workloads=tuple(skipped_ids),
                missing_workloads=tuple(missing_ids),
                dropped_at_workload=dropped_at,
                drop_reason=drop_reason,
                board_minutes_spent=finalist_minutes,
                measured_headroom_us=measured_headroom,
                effective_headroom_us=effective_headroom,
                min_headroom_us=min_headroom,
                workload_reports=workload_reports,
            )
        )

    for index, trial in enumerate(trials):
        missing = quarantined.difference(trial.measured_workloads)
        if trial.status == "qualified" and missing:
            trials[index] = replace(
                trial, status="held_pending_measurement", missing_workloads=tuple(sorted(missing)),
                drop_reason="falsified prediction requires a direct measurement",
            )
    winner: FinalistDeviceTrial | None = None
    if not policy_issues:
        survivors = [
            (idx, trial)
            for idx, trial in enumerate(trials)
            if trial.status == "qualified" and trial.min_headroom_us is not None
        ]
        if survivors:
            def survivor_key(item: tuple[int, FinalistDeviceTrial]) -> tuple[float, float, int]:
                idx, trial = item
                headrooms = sorted(trial.effective_headroom_us.values())
                if objective == "headroom_value":
                    return (compute_headroom_value(headrooms), headrooms[0], -idx)
                worst_three = headrooms[:3]
                return (headrooms[0], sum(worst_three) / len(worst_three), -idx)

            _, winner = max(survivors, key=survivor_key)

    trials_by_id = {trial.candidate_id: trial for trial in trials}
    return DeviceSelectionReport(
        policy_id=policy.policy_id,
        policy_sha256=policy.policy_digest(),
        winner_id=winner.candidate_id if winner else None,
        winner_hex_sha256=winner.hex_sha256 if winner else None,
        winner_min_headroom_us=winner.min_headroom_us if winner else None,
        retain_incumbent=winner is None,
        board_minutes_spent=total_board_minutes,
        device_budget_minutes=device_budget_minutes,
        budget_exhausted=budget_exhausted,
        trials=tuple(trials),
        trials_by_id=trials_by_id,
        policy_issues=policy_issues,
        quarantined_workloads=tuple(sorted(quarantined)),
    )


def select_rollback(promotions: Sequence[Mapping[str, Any]]) -> dict[str, Any]:
    """Select the prior verified `(firmware_meta, layout_record, recipe)` promotion bundle."""
    qualify_phantasm.require(len(promotions) >= 2, "no prior promotion available for rollback")
    for candidate in reversed(promotions[:-1]):
        if not candidate.get("verified", True):
            continue
        for required_key in ("firmware_meta", "layout_record", "recipe"):
            qualify_phantasm.require(
                required_key in candidate and isinstance(candidate[required_key], Mapping),
                f"rollback bundle missing {required_key}",
            )
        firmware_meta = candidate["firmware_meta"]
        layout_record = candidate["layout_record"]
        hex_sha = firmware_meta.get("hex_sha256")
        qualify_phantasm.require(bool(hex_sha), "rollback firmware_meta missing hex_sha256")
        record_hex = layout_record.get("hex_sha256") or layout_record.get("image", {}).get("hex")
        if record_hex is not None:
            qualify_phantasm.require(
                record_hex == hex_sha,
                "rollback layout_record hex_sha256 differs from firmware_meta",
            )
        return copy.deepcopy(thaw_json_value(dict(candidate)))
    raise ValueError("no prior verified promotion available for rollback")
