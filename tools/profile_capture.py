"""Capture the profile image's USB-serial readout from an attached Teensy.

After a `profile` env flash, opens the Teensy's serial port (retrying through
re-enumeration), tees every non-empty serial line (counter dumps, frame rows,
preset markers) to stdout and --out, and exits after --seconds. The port is
drained in bulk: the Teensy discards output the host leaves unread past its
transmit timeout.
Needs pyserial (`python -m pip install pyserial`).
"""

import argparse
from collections import deque
import contextlib
import math
import os
from pathlib import Path
import sys
import tempfile
import time

import serial
from serial.tools import list_ports

TEENSY_VID = 0x16C0
# Host receive queue requested where the driver supports it (Windows).
RX_BUFFER_BYTES = 1 << 20


def find_port(want=None):
    """Return the device name of the Teensy serial port to capture from.

    Enumeration order is unstable across several Teensys; `want` (--port /
    HS_TEENSY_PORT) pins the device name.
    """
    for p in list_ports.comports():
        if p.vid == TEENSY_VID and (want is None or p.device == want):
            return p.device
    return None


def open_port(timeout_s, want=None):
    """Open the Teensy port, retrying through USB re-enumeration after upload."""
    deadline = time.monotonic() + timeout_s
    last_err = None
    while time.monotonic() < deadline:
        port = find_port(want)
        if port:
            try:
                return serial.Serial(port, baudrate=115200, timeout=1)
            except serial.SerialException as e:  # enumerating; not ready yet
                last_err = e
        time.sleep(0.5)
    which = want or "any"
    if last_err is None:
        raise SystemExit(f"profile_capture: no Teensy with VID 0x{TEENSY_VID:04X} "
                         f"enumerated [{which}] within {timeout_s:g} s")
    raise SystemExit(f"profile_capture: no Teensy serial port [{which}] "
                     f"({last_err})")


class LineReader:
    """Splits bulk reads from a serial port into lines."""

    def __init__(self, ser):
        self.ser = ser
        self.pending = b""

    def read(self):
        """Returns the lines one bulk read completes; [] on a read timeout."""
        chunk = self.ser.read(max(1, self.ser.in_waiting))
        if not chunk:
            return []
        lines = (self.pending + chunk).split(b"\n")
        self.pending = lines.pop()
        return lines

    def rest(self):
        """Returns the unterminated tail left when the capture ends."""
        tail, self.pending = self.pending, b""
        return [tail] if tail else []


def record(line, out, tail):
    """Tees one line to stdout and `out`; returns 1 if it was not blank."""
    text = line.decode("utf-8", errors="replace").rstrip("\r\n")
    if not text:
        return 0
    tail.append(text)
    print(text, flush=True)
    out.write(text + "\n")
    return 1


def main():
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(errors="replace")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--seconds", type=float, default=150.0,
                    help="capture duration in seconds (default 150)")
    ap.add_argument("--out", default="build/profile_capture.log",
                    help="file the captured lines are written to")
    ap.add_argument("--connect-timeout", type=float, default=30.0,
                    help="seconds to wait for the port to enumerate")
    ap.add_argument("--port", default=os.environ.get("HS_TEENSY_PORT") or None,
                    help="capture from this device name (e.g. COM3); defaults "
                         "to $HS_TEENSY_PORT. Unpinned, the first enumerated "
                         "Teensy is used; that order is unstable when several "
                         "are attached")
    args = ap.parse_args()

    for flag, duration in (("--seconds", args.seconds),
                           ("--connect-timeout", args.connect_timeout)):
        if not math.isfinite(duration) or duration <= 0:
            ap.error(f"{flag} must be finite and greater than zero")

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    ser = open_port(args.connect_timeout, args.port)
    port = ser.port
    captured = 0
    tail = deque(maxlen=20)
    pending = None
    try:
        with contextlib.closing(ser):
            if hasattr(ser, "set_buffer_size"):
                ser.set_buffer_size(rx_size=RX_BUFFER_BYTES)
            reader = LineReader(ser)
            print(f"profile_capture: reading {port} for {args.seconds:.0f} s",
                  flush=True)
            end = time.monotonic() + args.seconds
            with tempfile.NamedTemporaryFile(
                    mode="w", encoding="utf-8", newline="\n", dir=out.parent,
                    prefix=f".{out.name}.", suffix=".tmp", delete=False) as handle:
                pending = Path(handle.name)
                while time.monotonic() < end:
                    for line in reader.read():
                        captured += record(line, handle, tail)
                for line in reader.rest():
                    captured += record(line, handle, tail)
        if not captured:
            raise SystemExit(
                f"profile_capture: {port} streamed nothing in "
                f"{args.seconds:.0f} s; no log written")
        pending.replace(out)
    except serial.SerialException as exc:
        for line in tail:
            print(line, file=sys.stderr)
        raise SystemExit(
            f"profile_capture: {port} dropped after {captured} lines: {exc}") from None
    finally:
        if pending is not None:
            pending.unlink(missing_ok=True)
    print(f"profile_capture: wrote {args.out} ({captured} lines)", flush=True)


if __name__ == "__main__":
    sys.exit(main())
