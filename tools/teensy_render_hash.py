#!/usr/bin/env python3
# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Capture real Teensy 4.0 framebuffer SHA-256 digests for ordered layout-trace validation."""

from __future__ import annotations

import argparse
from collections.abc import Iterator, Mapping, Sequence
from contextlib import contextmanager, nullcontext
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import time
from typing import Any

from layout_records import DEVICE_OBSERVATION_SOURCE, FIRST_LIVE_FRAME, workload_id

_RHASH_RE = re.compile(r"^RHASH\s+(\d+)\s+(\d+)\s+([0-9a-f]{64})$")
_RDONE_RE = re.compile(r"^RDONE\s+(\d+)$")
TREE_LOCK_UNAVAILABLE = 75  # `device_lock.sh tree` could not claim the checkout build lock.
_MAX_COMMAND_BYTES = 255
_MAX_COMMAND_FRAMES = 32


@contextmanager
def _flashed_probe(probe_dir: Path, restore_dir: Path, port: str, repo_root: Path) -> Iterator[None]:
    env = os.environ.copy()
    env["HS_TEENSY_PORT"] = port
    with subprocess.Popen(
        [
            "bash",
            "-c",
            """
set -euo pipefail
source tools/device_lock.sh
source tools/teensy_flash.sh
hs_exit_traps hs_device_release
hs_device_acquire render_hash phantasm 300 >&2
printf 'ready\n'
IFS= read -r _ || exit 0
status=0
hs_teensy_flash "$1" </dev/null >&2 || status=$?
(printf '%d\n' "$status") || :
IFS= read -r _ || :
HS_DEVICE_WAIT="${HS_DEVICE_WAIT:-$HS_DEVICE_ABSENT_GRACE}" hs_teensy_flash "$2" </dev/null >&2
""",
            "render_hash",
            probe_dir.resolve().as_posix(),
            restore_dir.resolve().as_posix(),
        ],
        cwd=str(repo_root),
        env=env,
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
        start_new_session=os.name != "nt",
        creationflags=subprocess.CREATE_NEW_PROCESS_GROUP if os.name == "nt" else 0,
    ) as flash:
        assert flash.stdin is not None and flash.stdout is not None
        if flash.stdout.readline().strip() != b"ready":
            raise RuntimeError(f"Could not claim Teensy on {port} (exit {flash.wait()})")
        try:
            flash.stdin.write(b"flash\n")
            flash.stdin.flush()
            status = flash.stdout.readline().strip()
            if status != b"0":
                raise RuntimeError(f"Could not flash render-hash probe on {port} (exit {status.decode('ascii')})")
            yield
        finally:
            # EOF starts the restore while the shell still holds its claim.
            flash.stdin.close()
            if status := flash.wait():
                raise RuntimeError(f"Could not restore {restore_dir} on {port} (exit {status})")


def run_phantasm_build(
    repo_root: Path, env: Mapping[str, str], log: Path | None = None,
) -> subprocess.CompletedProcess[bytes]:
    """Run the `phantasm` build under the checkout build lock, sending its output to `log` when given.

    Raises RuntimeError when the lock cannot be claimed. The caller checks any other exit status.
    """
    with log.open("wb") if log is not None else nullcontext() as stream:
        proc = subprocess.run(
            ["bash", "tools/device_lock.sh", "tree", "pio", "run", "-e", "phantasm"],
            cwd=str(repo_root),
            env=env,
            stdout=stream,
            stderr=subprocess.STDOUT if log is not None else None,
        )
    if proc.returncode == TREE_LOCK_UNAVAILABLE:
        raise RuntimeError(f"could not claim the checkout build lock{f'. See {log}' if log is not None else ''}")
    return proc


def build_render_hash_probe(
    repo_root: Path,
    probe_build_dir: Path,
) -> Path:
    """Build the diagnostic `-D HS_RENDER_HASH_PROBE` image in an isolated build dir."""
    probe_build_dir = probe_build_dir.resolve()
    probe_build_dir.mkdir(parents=True, exist_ok=True)

    libdeps_dst = repo_root / ".pio" / "libdeps" / "phantasm" / "FastLED"
    if not libdeps_dst.is_dir():
        git_dir = subprocess.check_output(
            ["git", "-C", str(repo_root), "rev-parse", "--path-format=absolute", "--git-common-dir"],
            text=True,
        ).strip()
        candidate = Path(git_dir).parent / libdeps_dst.relative_to(repo_root)
        if candidate.is_dir():
            libdeps_dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copytree(candidate, libdeps_dst)

    env = os.environ.copy()
    env["PLATFORMIO_BUILD_DIR"] = str(probe_build_dir)
    existing_flags = env.get("PLATFORMIO_BUILD_FLAGS", "").strip()
    env["PLATFORMIO_BUILD_FLAGS"] = (
        f"{existing_flags} -D HS_RENDER_HASH_PROBE".strip()
    )
    run_phantasm_build(repo_root, env).check_returncode()
    out_dir = probe_build_dir / "phantasm"
    if not (out_dir / "firmware.hex").is_file():
        raise RuntimeError(f"render_hash probe build did not produce firmware.hex under {out_dir}")
    return out_dir


def _require_pyserial() -> type:
    try:
        from serial import Serial
    except ImportError as exc:
        raise RuntimeError("Render-hash capture requires pyserial") from exc
    return Serial


def _open_serial(port: str, serial_class: type, timeout_s: float = 20.0) -> Any:
    deadline = time.monotonic() + timeout_s
    last_err: Exception | None = None
    while time.monotonic() < deadline:
        try:
            return serial_class(port, baudrate=115200, timeout=1.0)
        except Exception as exc:
            last_err = exc
            time.sleep(0.4)
    raise RuntimeError(f"failed to open Teensy serial port {port}: {last_err}")


def _frame_commands(slot_idx: int, frames: Sequence[int]) -> Iterator[bytes]:
    prefix = f"H {slot_idx} "
    frame_tokens: list[str] = []
    line_size = len(prefix)
    for frame in frames:
        token = str(frame)
        if len(prefix) + len(token) > _MAX_COMMAND_BYTES:
            raise ValueError(f"Render-hash frame {frame} cannot fit in a probe command")
        if len(frame_tokens) == _MAX_COMMAND_FRAMES or line_size + len(token) + bool(frame_tokens) > _MAX_COMMAND_BYTES:
            yield (prefix + ",".join(frame_tokens) + "\n").encode("ascii")
            frame_tokens = []
            line_size = len(prefix)
        line_size += len(token) + bool(frame_tokens)
        frame_tokens.append(token)
    if frame_tokens:
        yield (prefix + ",".join(frame_tokens) + "\n").encode("ascii")


def _capture_frame_command(
    ser: Any, command: bytes, slot_idx: int, effect_name: str, timeout_s: float
) -> dict[str, dict[str, str]]:
    ser.write(command)
    ser.flush()
    frame_obs: dict[str, dict[str, str]] = {}
    deadline = time.monotonic() + timeout_s
    while time.monotonic() < deadline:
        line = ser.readline().decode("utf-8", errors="replace").strip()
        m_hash = _RHASH_RE.match(line)
        if m_hash and int(m_hash.group(1)) == slot_idx:
            frame_obs[str(int(m_hash.group(2)))] = {"render_hash": m_hash.group(3)}
            continue
        m_done = _RDONE_RE.match(line)
        if m_done and int(m_done.group(1)) == slot_idx:
            return frame_obs
        if line.startswith("RERR "):
            raise RuntimeError(f"Teensy render_hash probe error for {effect_name}: {line}")
    raise RuntimeError(
        f"Timed out waiting for RDONE on {effect_name} (slot {slot_idx}) after {timeout_s}s"
    )


def capture_device_render_hashes(
    repo_root: Path,
    *,
    port: str,
    restore_image_dir: Path,
    probe_build_dir: Path,
    requests: Sequence[tuple[int, str, Sequence[int]]],
    per_command_timeout_s: float = 300.0,
    stream: Any = None,
) -> dict[str, dict[str, Any]]:
    """Flash the render-hash probe on `port`, collect real Teensy SHA-256 digests,
    and attempt to restore `restore_image_dir` under the same claim.
    A failed restore raises RuntimeError.
    """
    restore_image = restore_image_dir / "firmware.hex"
    if not restore_image.is_file():
        raise FileNotFoundError(f"restore image does not exist: {restore_image}")
    if not requests:
        raise ValueError("request at least one effect with live frames")
    validated = []
    seen = set()
    for slot, effect, frames in requests:
        if effect in seen:
            raise ValueError(f"{effect}: duplicate request, combine frames in a single comma-separated list")
        seen.add(effect)
        live_frames = sorted({int(f) for f in frames})
        if not live_frames or live_frames[0] < FIRST_LIVE_FRAME:
            raise ValueError(f"{effect}: expected one or more live frames >= {FIRST_LIVE_FRAME}")
        validated.append((slot, effect, live_frames))

    out = stream if stream is not None else sys.stdout
    serial_class = _require_pyserial()
    probe_dir = build_render_hash_probe(repo_root, probe_build_dir)
    observations: dict[str, dict[str, Any]] = {}

    with _flashed_probe(probe_dir, restore_image_dir, port, repo_root):
        ser = _open_serial(port, serial_class)
        try:
            # Wait for RHASH_READY banner (probing with Q\n).
            ready = False
            deadline = time.monotonic() + 15.0
            while time.monotonic() < deadline:
                ser.write(b"Q\n")
                ser.flush()
                raw = ser.readline().decode("utf-8", errors="replace").strip()
                if "RHASH_READY" in raw:
                    ready = True
                    break
            if not ready:
                raise RuntimeError(f"Teensy on {port} did not answer RHASH_READY")

            for pos, (slot_idx, effect_name, live_frames) in enumerate(validated, start=1):
                frame_obs: dict[str, dict[str, str]] = {}
                t0 = time.perf_counter()
                for command in _frame_commands(slot_idx, live_frames):
                    frame_obs.update(_capture_frame_command(ser, command, slot_idx, effect_name, per_command_timeout_s))
                missing = [f for f in live_frames if str(f) not in frame_obs]
                if missing:
                    raise RuntimeError(f"Teensy render_hash probe returned no digests for {effect_name} frames {missing}")
                entry = {
                    "source": DEVICE_OBSERVATION_SOURCE,
                    "frames": frame_obs,
                }
                observations[workload_id(effect_name)] = entry
                observations[effect_name] = entry
                print(
                    f"[rhash {pos}/{len(validated)}] {effect_name} frames={live_frames} "
                    f"wall={time.perf_counter() - t0:.2f}s hashes={len(frame_obs)}",
                    file=out,
                )
        finally:
            ser.close()

    return observations


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--port", default=os.environ.get("HS_TEENSY_PORT") or "COM3")
    parser.add_argument("--restore-image", type=Path, required=True)
    parser.add_argument("--probe-build-dir", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--repo-root", type=Path, default=Path(__file__).resolve().parents[1])
    request_format = "<slot>:<effect>:<f1,f2,...>"
    parser.add_argument(
        "--request",
        action="append",
        required=True,
        help=f"Format: {request_format} with one or more live frames >= {FIRST_LIVE_FRAME}",
    )
    args = parser.parse_args(argv)

    reqs: list[tuple[int, str, list[int]]] = []
    for item in args.request:
        try:
            slot_s, eff, frames_s = item.split(":", 2)
            if not eff.strip():
                raise ValueError
            reqs.append((int(slot_s), eff, [int(x) for x in frames_s.split(",")]))
        except ValueError:
            parser.error(f"--request {item!r}: expected {request_format}")

    try:
        obs = capture_device_render_hashes(
            args.repo_root.resolve(),
            port=args.port,
            restore_image_dir=args.restore_image.resolve(),
            probe_build_dir=args.probe_build_dir.resolve(),
            requests=reqs,
        )
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(obs, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    except (OSError, RuntimeError, ValueError, subprocess.CalledProcessError) as error:
        print(f"render hash: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
