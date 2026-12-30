# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Builders and base cases shared by the flash layout tests."""

from __future__ import annotations

from array import array
from collections.abc import Iterable, Sequence
import json
from pathlib import Path
import struct
import sys
import tempfile
from types import SimpleNamespace
from typing import Any
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import hot_layout as hl
import layout_calibration
import layout_capture as lcap
import layout_compact as compact
import layout_records as lr
import layout_reference as lref
import layout_search as ls
from parse_phantasm_profile import DISPLAY_WINDOW_US
import qualify_phantasm as qp


class TempDirCase(unittest.TestCase):
    """Test case that owns a temporary directory, `root`."""

    def setUp(self) -> None:
        super().setUp()
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)


def make_trace(
    workload_id: str,
    runs: tuple[lr.ByteRun, ...],
    *,
    anchor_us: float | None,
    trace_source: str = "armv7em_emulator",
    evidence_level: str = "ordered",
) -> lr.TraceRecord:
    """Build a single-window device-validated trace."""
    spans = tuple(
        lr.InstructionSpan(
            selector=r.selector,
            offset=r.offset,
            size=r.length,
            diagnostic_address=r.diagnostic_address or 0x60010000,
        )
        for r in runs
    )
    return lr.TraceRecord(
        diagnostic_image_sha256="d" * 64,
        workload_id=workload_id,
        evidence_level=evidence_level,
        sampling_method=trace_source,
        rate_hz=None,
        lost_events=lr.LostEvents(),
        symbols=(workload_id,),
        spans=spans,
        device_validated=True,
        has_device_observation=True,
        windows=(lr.FrameTraceWindow(frame=2, runs=runs, anchor_us=anchor_us),),
        trace_source=trace_source,
    )


def write_compact_trace(
    path: Path, workload_id: str, selectors: Sequence[str], frames: dict[int, tuple[float | None, array]],
) -> compact.CompactTraceMeta:
    """Write the runs of each frame, given with its anchor, as a certified compact trace at `path`."""
    windows = []
    with path.open("wb") as out:
        for frame, (anchor_us, runs) in frames.items():
            windows.append(compact.CompactWindowMeta(frame, anchor_us, out.tell(), len(runs) // 4))
            runs.tofile(out)
    return compact.CompactTraceMeta(
        workload_id, "ordered", lr.EMULATOR_TRACE_SOURCE, True, True, True, True, False, (),
        tuple(selectors), tuple(windows), (), path,
    )


def ring_reference(
    sizes: dict[str, int], gates: Sequence[Iterable[str]] = (), *, alignment: int = 32,
) -> SimpleNamespace:
    """Build an all-hot synthetic ring with explicit per-effect gates."""
    ref = lref.build_reference_zones({"hot": list(sizes)}, sizes, dict.fromkeys(sizes, alignment))
    fields = vars(ref).copy()
    fields["gated_by_effect"] = {
        str(i): frozenset(ref.key_by_selector[n] for n in group)
        for i, group in enumerate(gates)
    }
    return SimpleNamespace(**fields)


def conflict_zones() -> dict[str, Any]:
    """Arguments of `build_reference_zones` that put `s1`, `g1` and `g2` in one cache set."""
    names = ("s1", "s2", "g1", "g2")
    way = hl.CACHE_WAY_BYTES
    return {
        "zones": {"hot": ["s1", "s2", way - 64, "g1", way - 32, "g2"], "warm": [], "cold": []},
        "sizes": dict.fromkeys(names, 32),
        "alignments": dict.fromkeys(names, 32),
        "gated": ["g1", "g2"],
    }


def conflict_trace(*helpers: lr.ByteRun) -> lr.TraceRecord:
    """Trace `s1`, `helpers`, `g1` and `g2` in turn 30 times at their `conflict_zones` addresses."""
    placement = lref.build_reference_zones(**conflict_zones()).reference_placement
    s1, g1, g2 = (lr.ByteRun(name, 0, 32, 1, placement[name][0]) for name in ("s1", "g1", "g2"))
    return make_trace("w_fork", (s1, *helpers, g1, g2) * 30, anchor_us=58_000.0)


def ring_conflict(**options: Any) -> tuple[lref.ReferenceState, tuple[lr.ByteRun, ...]]:
    """Reference where `a`, `b` and `c` share one cache set, and runs that cycle through them."""
    names = ("a", "pad", "b", "c")
    way = hl.CACHE_WAY_BYTES
    ref = lref.build_reference_zones(
        {"hot": ["a", "pad", way - 64, "b", way - 32, "c"]},
        dict.fromkeys(names, 32), dict.fromkeys(names, 32), **options,
    )
    return ref, tuple(lr.ByteRun(name, 0, 32, 1, ref.reference_placement[name][0]) for name in "abc" * 20)


def search_session(*args: Any, **options: Any) -> tuple[ls.SearchResult, ls._SearchSession]:
    """Run a seeded search and return its result with the session that scored its candidates."""
    sessions = []
    build = ls._SearchSession

    def keep(*session_args: Any, **session_options: Any) -> ls._SearchSession:
        sessions.append(build(*session_args, **session_options))
        return sessions[-1]

    with patch.object(ls, "_SearchSession", keep):
        result = ls.run_layout_search(*args, **options)
    session, = sessions
    return result, session


def two_effect_policy(policy_id: str, allowances_us: Any) -> dict[str, Any]:
    """Policy that gates ForkFest from boot, then AshCloud, with a gain target on ForkFest."""
    return {
        "policy_id": policy_id,
        "workloads": [
            {"workload_id": "w_fork", "effect": "ForkFest", "slot_index": 0, "required_predecessor": "boot"},
            {"workload_id": "w_ash", "effect": "AshCloud", "slot_index": 1, "required_predecessor": "ForkFest"},
        ],
        "allowances_us": allowances_us,
        "target_min_gains_us": {"w_fork": 500},
    }


def make_frames(end_frame: int, default_us: int, overrides: dict[int, int] | None = None) -> dict[int, int]:
    """Build contiguous live frame durations `[2..end_frame]`."""
    frames = {frame: default_us for frame in range(2, end_frame + 1)}
    if overrides:
        frames.update(overrides)
    return frames


def make_slot(
    effect: str = "ForkFest",
    slot_index: int = 0,
    observed_predecessor: str = "boot",
    *,
    end_frame: int = 10,
    default_us: int = 48_000,
    overrides: dict[int, int] | None = None,
    segment: int = 0,
    rpm: int = 480,
    mode: str = "standalone",
    setup_us: int = 4_000,
    margin_us: int = 50_000,
    dma_overruns: int = 0,
) -> lcap.SlotCapture:
    """Build a synthetic `SlotCapture`."""
    frames = make_frames(end_frame, default_us, overrides)
    spills = sum(duration > DISPLAY_WINDOW_US for duration in frames.values())
    return lcap.SlotCapture(
        effect=effect,
        slot_index=slot_index,
        observed_predecessor=observed_predecessor,
        segment=segment,
        rpm=rpm,
        mode=mode,
        setup_us=setup_us,
        margin_us=margin_us,
        frames_by_number=frames,
        spills=spills,
        dma_overruns=dma_overruns,
        window_us=setup_us + 500,
        budget_us=setup_us + 500 + margin_us,
    )


def make_run(
    slots: list[lcap.SlotCapture],
    *,
    hex_char: str = "b",
    board_serial: str = "BOARD-1",
    dma_overruns: int = 0,
    seed: int | None = None,
    run_order: int = 0,
) -> lcap.HardwareRun:
    """Build a synthetic `HardwareRun`."""
    return lcap.HardwareRun(
        source_sha="a" * 40,
        hex_sha256=hex_char * 64,
        slots=tuple(slots),
        port="COM3",
        board_serial=board_serial,
        dma_overruns=dma_overruns,
        seed=seed,
        run_order=run_order,
    )


def write_capture(
    path: Path,
    payload: str,
    *,
    source_sha: str = "a" * 40,
    hex_sha256: str = "b" * 64,
    port: str = "COM3",
    serial: str = "SER-3",
    with_receipt: bool = True,
    crlf: bool = False,
    extra_provenance: str = "",
) -> Path:
    """Write a serial capture with provenance and an optional upload receipt."""
    full_text = (
        payload
        + f"profile provenance: source_sha={source_sha}\n"
        + f"profile provenance: phantasm_hex_sha256={hex_sha256}\n"
        + f"profile provenance: port={port}\n"
        + extra_provenance
    )
    if crlf:
        full_text = full_text.replace("\n", "\r\n")
    path.write_bytes(full_text.encode("utf-8"))
    if with_receipt:
        receipt = (
            f"Phantasm firmware {hex_sha256} from {source_sha}\n"
            f"device: {port} serial={serial} location=usb\n"
            f"firmware: firmware.hex sha256={hex_sha256}\n"
            f"{payload}"
            f"profile_capture: wrote {path.name} ({len(payload.splitlines())} lines)\n"
        )
        path.with_suffix(".run.log").write_text(receipt, encoding="utf-8", newline="\n")
    return path


def write_sweep_dir(
    directory: Path,
    build_meta: dict[str, str],
    draws: tuple[int, int],
    artifacts: dict[str, bytes],
    *,
    source_sha: str | None = None,
    later_draws_a: tuple[int, ...] = (),
    tag: str | None = None,
    serial_prefix: str = "SER-",
    first_build_us: int = 50,
    next_build_us: int = 30,
) -> list[Path]:
    """Write paired serial logs, receipts and firmware images, and add the image digests to `build_meta`."""
    directory.mkdir(parents=True, exist_ok=True)
    code = source_sha or build_meta["commit"]
    logs = []
    for index, draw in enumerate(draws):
        port = f"COM{index + 3}"
        log_path = directory / f"full-sweep-{port}.log"
        image_dir = directory / f"{log_path.stem}_image"
        image_dir.mkdir(exist_ok=True)
        for ext, data in artifacts.items():
            target = image_dir / f"firmware.{ext}"
            target.write_bytes(data)
            build_meta[f"{ext}_sha256"] = qp.digest(target)
        hex_sha = build_meta["hex_sha256"]
        later = "".join(f"ft {us} {f}\n" for f, us in enumerate(later_draws_a, 3)) if index == 0 else ""
        next_window_us = next_build_us + 10
        payload = (
            f"profile selected index={index} segment=0 role=standalone rows=2 rpm=480\n"
            f"build idx={index} build={first_build_us} window={first_build_us} "
            f"budget=100 margin={100 - first_build_us} us\n"
            f"ft {draw} 2\n{later}"
            f"build idx={1 - index} build={next_build_us} window={next_window_us} "
            f"budget=100 margin={100 - next_window_us} us\n"
        )
        capture_id = "" if tag is None else f"profile provenance: capture_id={tag}-{port}\n"
        write_capture(
            log_path, payload, source_sha=code, hex_sha256=hex_sha, port=port,
            serial=f"{serial_prefix}{index + 1}", extra_provenance=capture_id,
        )
        logs.append(log_path)
    return logs


def pack_thumb16(*halfwords: int) -> bytes:
    """Encode little-endian 16-bit Thumb instructions."""
    return b"".join(struct.pack("<H", hw & 0xFFFF) for hw in halfwords)


def build_minimal_elf32(
    sections: list[tuple[str, int, bytes]], *, non_allocated: tuple[str, ...] = ()
) -> bytes:
    """Build a valid little-endian ELF32 image with `SHT_PROGBITS` sections."""
    shstr = bytearray(b"\x00")
    name_offsets: list[int] = []
    for name, _, _ in sections:
        name_offsets.append(len(shstr))
        shstr.extend(name.encode("utf-8") + b"\x00")
    shstr_name_off = len(shstr)
    shstr.extend(b".shstrtab\x00")

    ehdr_size = 52
    body = bytearray()
    sec_records: list[tuple[int, int, int, int, int]] = []
    for idx, (_, vma, payload) in enumerate(sections):
        off = ehdr_size + len(body)
        body.extend(payload)
        while len(body) % 4:
            body.append(0)
        sec_records.append((name_offsets[idx], 1, vma, off, len(payload)))

    shstr_off = ehdr_size + len(body)
    body.extend(shstr)
    while len(body) % 4:
        body.append(0)

    shoff = ehdr_size + len(body)
    shentsize = 40
    shnum = 1 + len(sections) + 1
    shstrndx = shnum - 1

    shdrs = bytearray()
    shdrs.extend(struct.pack("<IIIIIIIIII", 0, 0, 0, 0, 0, 0, 0, 0, 0, 0))
    for (name, _, _), (n_off, kind, addr, off, size) in zip(sections, sec_records, strict=True):
        flags = 0 if name in non_allocated else 0x6
        shdrs.extend(struct.pack("<IIIIIIIIII", n_off, kind, flags, addr, off, size, 0, 0, 4, 0))
    shdrs.extend(
        struct.pack("<IIIIIIIIII", shstr_name_off, 3, 0, 0, shstr_off, len(shstr), 0, 0, 1, 0)
    )

    e_ident = b"\x7fELF" + bytes([1, 1, 1]) + b"\x00" * 9
    ehdr = e_ident + struct.pack(
        "<HHIIIIIHHHHHH",
        2,
        40,
        1,
        sections[0][1] | 1,
        0,
        shoff,
        0x05000000,
        ehdr_size,
        0,
        0,
        shentsize,
        shnum,
        shstrndx,
    )
    return bytes(ehdr + body + shdrs)


def shipping_model() -> lr.ModelRecord:
    """Load the shipping instruction cache model."""
    return lr.ModelRecord.from_dict(json.loads(layout_calibration.DEFAULT_MODEL.read_bytes()))


def cost_model(**changes: Any) -> lr.ModelRecord:
    """Build a measured round-robin model whose refill classes cost different amounts."""
    return lr.ModelRecord(**(dict(
        replacement_policy="round_robin", policy_measured=True, sequential_refill_cost_us=(0.5, 0.5),
        nonsequential_refill_cost_us=(0.8, 0.8), refill_cost_measured=True,
    ) | changes))


def scout_runs(count: int) -> array:
    """Compact stream of `count` single-instruction runs at increasing offsets of selector 0."""
    return array("I", (x for i in range(count) for x in (0, i, 2, 1)))


def _campaign_placement(at):
    return {"A": (at, 32), "B": (0x60008000, 32)}


def campaign_slot(digest, frames, moved=False, **changes):
    """Build a complete profile row; `moved` shifts section `A` by one cache line."""
    row = dict(hex=digest, log_sha256=digest, placement=_campaign_placement(0x60000020 if moved else 0x60000000),
               effect="E", compatibility="source", frames=frames, serial="a", predecessor="boot",
               kind="full", segment=0, slot_index=0, mode="standalone", rpm=480, spills=0,
               board_dma_overruns=0, dma_overruns=0, margin_us=100)
    return row | changes


def ranking_row(name, actual, features, **changes):
    """Build a measured target row of image and placement `name` for the ranking models."""
    row = dict(hex=name, effect="E", campaign="full/A/boot", serial="A", frame=10, placement=name,
               actual_gain_us=actual, replay_gain_us=features["replay_gain_us"], target=True,
               eligible=True, allowance_failure=False, features=features)
    return row | changes


def campaign_pair():
    """Rows of a control and of a trial that shortens its peak, and trace data that covers the peak."""
    return (campaign_slot("base", {100: 58000, 101: 57500}),
            campaign_slot("alt", {100: 48000, 101: 57500}, moved=True),
            SimpleNamespace(selectors=["A", "B"], windows=[SimpleNamespace(frame=100)]))
