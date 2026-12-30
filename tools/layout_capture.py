# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Parse and verify Phantasm hardware captures and slice their live frame intervals."""

from __future__ import annotations

from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
import hashlib
from pathlib import Path
from types import MappingProxyType
from typing import Any

from layout_records import FIRST_LIVE_FRAME, SHIPPING_RPM, is_commit, is_sha256
from parse_phantasm_profile import (
    DISPLAY_WINDOW_US, FRAME, PROVENANCE, SELECTION, raw_payload, receipt_path, require_continuous_capture,
    sweep_logs,
)
import qualify_phantasm


def are_contiguous_live(frames: Iterable[int]) -> bool:
    """Whether `frames` counts up from `FIRST_LIVE_FRAME` without a gap."""
    return all(frame == expected for expected, frame in enumerate(frames, FIRST_LIVE_FRAME))


def check_frame_range(frame_range: Sequence[int | None]) -> tuple[int, int | None]:
    """Return the first and last frame of a live interval. A last frame of None is unbounded."""
    first, last = frame_range
    qualify_phantasm.require(
        type(first) is int and first >= FIRST_LIVE_FRAME, f"live frame range must start at frame >= {FIRST_LIVE_FRAME}")
    qualify_phantasm.require(
        last is None or type(last) is int and last >= first, "live frame range must not end before its start")
    return first, last


def raw_payload_digest(body: str) -> str:
    """Return SHA-256 over `raw_payload`."""
    return hashlib.sha256(raw_payload(body).encode("utf-8")).hexdigest()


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

    def __post_init__(self) -> None:
        ordered = dict(sorted((int(frame), int(render)) for frame, render in self.frames_by_number.items()))
        object.__setattr__(self, "frames_by_number", MappingProxyType(ordered))

    @property
    def conditions(self) -> tuple[int, int, str]:
        """Segment, rpm and playback mode, which matching measurements share."""
        return self.segment, self.rpm, self.mode

    def has_contiguous_live_frames(self) -> bool:
        """Whether live frames form `[2, 3, ..., N + 1]` with positive durations."""
        if not self.frames_by_number:
            return False
        return are_contiguous_live(self.frames_by_number) and all(
            duration > 0 for duration in self.frames_by_number.values())

    def to_dict(self) -> dict[str, Any]:
        return {
            "effect": self.effect,
            "slot_index": self.slot_index,
            "observed_predecessor": self.observed_predecessor,
            "segment": self.segment,
            "rpm": self.rpm,
            "mode": self.mode,
            "setup_us": self.setup_us,
            "margin_us": self.margin_us,
            "frames_by_number": {str(k): int(v) for k, v in self.frames_by_number.items()},
            "spills": self.spills,
            "dma_overruns": self.dma_overruns,
            "window_us": self.window_us,
            "budget_us": self.budget_us,
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> SlotCapture:
        return cls(
            effect=str(data["effect"]),
            slot_index=int(data["slot_index"]),
            observed_predecessor=str(data["observed_predecessor"]),
            segment=int(data["segment"]),
            rpm=int(data["rpm"]),
            mode=str(data["mode"]),
            setup_us=int(data["setup_us"]),
            margin_us=int(data["margin_us"]),
            frames_by_number={int(k): int(v) for k, v in dict(data["frames_by_number"]).items()},
            spills=int(data["spills"]),
            dma_overruns=int(data["dma_overruns"]),
            window_us=int(data.get("window_us", 0)),
            budget_us=int(data.get("budget_us", 0)),
        )


def ran_clean(margin_us: int, spills: int, dma_overruns: int) -> bool:
    """Whether a slot kept a setup margin without a spill or a DMA overrun.

    A frame time past the qualification limit does not make a slot unclean.
    """
    return margin_us > 0 and spills == 0 and dma_overruns == 0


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
    scoped_workload_ids: frozenset[str] | None = None

    def __post_init__(self) -> None:
        object.__setattr__(self, "slots", tuple(self.slots))

    def to_dict(self) -> dict[str, Any]:
        return {
            "source_sha": self.source_sha,
            "hex_sha256": self.hex_sha256,
            "port": self.port,
            "board_serial": self.board_serial,
            "dma_overruns": self.dma_overruns,
            "log_sha256": self.log_sha256,
            "raw_payload_sha256": self.raw_payload_sha256,
            "receipt_sha256": self.receipt_sha256,
            "seed": self.seed,
            "run_order": self.run_order,
            "log_path": str(self.log_path) if self.log_path is not None else None,
            "scoped_workload_ids": (
                sorted(self.scoped_workload_ids) if self.scoped_workload_ids is not None else None
            ),
            "slots": [slot.to_dict() for slot in self.slots],
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> HardwareRun:
        scoped = data.get("scoped_workload_ids")
        return cls(
            source_sha=str(data["source_sha"]),
            hex_sha256=str(data["hex_sha256"]),
            slots=tuple(SlotCapture.from_dict(slot) for slot in data.get("slots", ())),
            port=str(data["port"]) if data.get("port") is not None else None,
            board_serial=str(data["board_serial"]) if data.get("board_serial") is not None else None,
            dma_overruns=int(data["dma_overruns"]),
            log_sha256=str(data.get("log_sha256", "")),
            raw_payload_sha256=str(data.get("raw_payload_sha256", "")),
            receipt_sha256=str(data["receipt_sha256"]) if data.get("receipt_sha256") is not None else None,
            seed=int(data["seed"]) if data.get("seed") is not None else None,
            run_order=int(data.get("run_order", 0)),
            log_path=Path(data["log_path"]) if data.get("log_path") else None,
            scoped_workload_ids=frozenset(str(x) for x in scoped) if scoped is not None else None,
        )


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
    peak_us: int
    frames_by_number: Mapping[int, int]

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
        is_commit(source_sha) and is_sha256(hex_sha256),
        f"{log_path}: missing exact firmware provenance",
    )

    port = fields.get("port")
    board_serial = fields.get("board_serial") or fields.get("serial")
    receipt_sha: str | None = None
    payload = raw_payload(body)

    if receipt_path(log_path).is_file():
        receipt_port, receipt_serial, receipt_sha = qualify_phantasm.verify_receipt(
            log_path, payload, source_sha, hex_sha256
        )
        if port is not None:
            qualify_phantasm.require(receipt_port == port, f"{log_path}: port mismatch against receipt")
        if board_serial is not None:
            qualify_phantasm.require(receipt_serial == board_serial, f"{log_path}: serial mismatch against receipt")
        port = receipt_port
        board_serial = receipt_serial

    expected_index: int | None = None
    segment = 0
    mode = "standalone"
    rpm = SHIPPING_RPM
    active_build: tuple[int, int, int, int, int] | None = None
    active_predecessor = "boot"
    active_frames: dict[int, int] = {}
    last_frame = 1
    active_overrun_start = 0
    cumulative_overruns = 0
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
            if active_build is not None:
                prev_idx, prev_build, prev_window, prev_budget, prev_margin = active_build
                prev_effect = roster[prev_idx]
                qualify_phantasm.require(bool(active_frames), f"{log_path}: {prev_effect} has no live draws")
                qualify_phantasm.require(
                    are_contiguous_live(active_frames),
                    f"{log_path}: {prev_effect}: missing live frame",
                )
                qualify_phantasm.require(
                    all(duration > 0 for duration in active_frames.values()),
                    f"{log_path}: {prev_effect}: invalid draw duration",
                )
                spills = sum(duration > DISPLAY_WINDOW_US for duration in active_frames.values())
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
        elif line.startswith("overrun"):
            matched_overrun = qualify_phantasm.OVERRUN.fullmatch(line)
            qualify_phantasm.require(matched_overrun is not None, f"{log_path}: malformed DMA counter")
            count = int(matched_overrun.group(1))
            qualify_phantasm.require(count >= cumulative_overruns, f"{log_path}: regressed DMA counter")
            cumulative_overruns = count

    qualify_phantasm.require(bool(completed), f"{log_path}: no completed show slots")
    qualify_phantasm.require(not active_frames, f"{log_path}: incomplete closing row")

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
    )


def verified_sweep(
    directory: Path, roster: Sequence[str], expected_hex: str,
) -> tuple[dict[str, Any], dict[str, SlotCapture]]:
    """Read a complete historical sweep, including live failures, with verified image and receipts."""
    require = qualify_phantasm.require
    logs = sweep_logs(directory)
    require(len(logs) == 2, "expected two board sweeps")
    runs = [parse_hardware_capture(log, roster) for log in logs]
    build = dict(qualify_phantasm.image_digests(qualify_phantasm.archive_dir(logs[0])),
                 commit=runs[0].source_sha, hex_sha256=expected_hex)
    certificate = qualify_phantasm.certificate(directory, roster, build, runs[0].source_sha)
    for board, run in zip(certificate["boards"], runs):
        require(board["image"] == certificate["image"] and board["log_sha256"] == run.log_sha256
                and board["receipt_sha256"] == run.receipt_sha256, "sweep changed during verification")
    slots = {s.effect: s for run in runs for s in run.slots}
    require(len(slots) == len(roster), "duplicate effect in sweep")
    return certificate, slots


def read_focused(
    log: Path, roster: Sequence[str], expected_hex: str | None = None,
) -> tuple[HardwareRun, dict[str, Any]]:
    """Read a one-slot capture and its board record, which must describe the same log and receipt."""
    run = parse_hardware_capture(log, roster)
    board = qualify_phantasm.inspect_log(log, roster, expected_hex or run.hex_sha256)
    qualify_phantasm.require(
        len(run.slots) == len(board["slots"]) == 1
        and run.log_sha256 == board["log_sha256"] and run.receipt_sha256 == board["receipt_sha256"],
        f"{log}: inconsistent focused capture",
    )
    return run, board


def slice_interval(
    slot_capture: SlotCapture,
    frame_range: tuple[int, int | None],
) -> IntervalObservation:
    """Slice `slot_capture` to inclusive `[start_frame, end_frame]` and compute the peak."""
    start_frame, end_frame = check_frame_range(frame_range)

    if not slot_capture.has_contiguous_live_frames():
        raise ValueError(f"{slot_capture.effect}: incomplete or non-contiguous slot frames")

    max_frame = max(slot_capture.frames_by_number)
    resolved_end = max_frame if end_frame is None else end_frame
    if resolved_end < start_frame or max_frame < resolved_end:
        raise ValueError(
            f"{slot_capture.effect}: slot ended at frame {max_frame} before interval [{start_frame}, {resolved_end}]"
        )

    sliced = {frame: slot_capture.frames_by_number[frame] for frame in range(start_frame, resolved_end + 1)}
    return IntervalObservation(
        effect=slot_capture.effect,
        slot_index=slot_capture.slot_index,
        observed_predecessor=slot_capture.observed_predecessor,
        segment=slot_capture.segment,
        rpm=slot_capture.rpm,
        mode=slot_capture.mode,
        resolved_range=(start_frame, resolved_end),
        peak_us=max(sliced.values()),
        frames_by_number=sliced,
    )
