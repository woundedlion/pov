"""Capture a Teensy's USB-serial profile output to stdout and --out.

For a standalone profile image, --seconds sets the capture duration.
For the full Phantasm image, --profile-start selects the first playlist row.
The board has 15 seconds to acknowledge a selection.
Capture ends when the row after the requested slots starts building, or at
the live frame selected by --screen-through. In this mode, reaching the
--seconds timeout before completion fails the capture.

The port is drained in bulk because the Teensy discards output the host
leaves unread past its transmit timeout.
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

from layout_records import FIRST_LIVE_FRAME, SHIPPING_RPM
from parse_phantasm_profile import BUILD, FRAME, SCREEN_MARKER, SELECTION

TEENSY_VID = 0x16C0
# Host receive queue requested where the driver supports it (Windows).
RX_BUFFER_BYTES = 1 << 20
SELECTION_TIMEOUT_S = 15


class PlaylistSelection:
    """Check the selected row and count completed slots in show order."""

    def __init__(self, effect, segment, slots, screen_through=None):
        self.effect = effect
        self.segment = segment
        self.slots = slots
        self.roster = None
        self.builds = 0
        self.screen_through = screen_through
        self.next_frame = FIRST_LIVE_FRAME

    def request(self):
        segment = str(self.segment) if self.segment is not None else "m"
        return f"P{self.effect:02d}{segment}\n".encode("ascii")

    def observe(self, line):
        text = line.decode("utf-8", errors="replace").rstrip("\r\n")
        if match := SELECTION.fullmatch(text):
            effect, segment, role, roster, rpm = match.groups()
            expected_segment = self.segment if self.segment is not None else 0
            expected_role = "standalone" if self.segment is not None else "synchronized"
            if (self.roster is not None or int(effect) != self.effect
                    or int(segment) != expected_segment or role != expected_role
                    or int(rpm) != SHIPPING_RPM or int(roster) not in range(self.effect + 1, 65)):
                raise SystemExit(f"Unexpected profile selection: {line!r}")
            self.roster = int(roster)
        elif match := BUILD.match(text):
            if self.roster is None:
                raise SystemExit("Phantasm started without accepting the profile selection")
            expected = (self.effect + self.builds) % self.roster
            if int(match[1]) != expected:
                raise SystemExit(f"Expected playlist row {expected}, got {line!r}")
            self.builds += 1
            if self.screen_through is not None and self.builds > 1:
                raise SystemExit(f"Slot ended before screen frame {self.screen_through}")
        elif self.screen_through is not None and text.startswith("ft "):
            frame = FRAME.fullmatch(text)
            if (self.builds != 1 or not frame or int(frame[1]) <= 0
                    or int(frame[2]) != self.next_frame):
                raise SystemExit(f"Expected live screen frame {self.next_frame}, got {line!r}")
            self.next_frame += 1
            return self.next_frame > self.screen_through
        return self.builds > self.slots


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
        try:
            waiting = self.ser.in_waiting
        except OSError as exc:
            raise serial.SerialException(str(exc)) from exc
        chunk = self.ser.read(max(1, waiting))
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
                    help="capture duration or Phantasm timeout in seconds (default 150)")
    ap.add_argument("--out", default="build/profile_capture.log",
                    help="file the captured lines are written to")
    ap.add_argument("--connect-timeout", type=float, default=30.0,
                    help="seconds to wait for the port to enumerate")
    ap.add_argument("--port", default=os.environ.get("HS_TEENSY_PORT") or None,
                    help="capture from this device name (e.g. COM3); defaults "
                         "to $HS_TEENSY_PORT. Unpinned, the first enumerated "
                         "Teensy is used; that order is unstable when several "
                         "are attached")
    ap.add_argument("--profile-start", type=int, help="First row of the full Phantasm playlist")
    ap.add_argument("--profile-segment", type=int, help="Standalone segment. Omit for synchronized segment 0")
    ap.add_argument("--profile-slots", type=int, help="Number of complete show slots to capture (default 1)")
    ap.add_argument("--screen-through", type=int, help="Stop after this live frame for layout screening only")
    args = ap.parse_args()

    for flag, duration in (("--seconds", args.seconds),
                           ("--connect-timeout", args.connect_timeout)):
        if not math.isfinite(duration) or duration <= 0:
            ap.error(f"{flag} must be finite and greater than zero")

    if args.profile_start is None:
        for flag, value in (("--profile-segment", args.profile_segment), ("--profile-slots", args.profile_slots)):
            if value is not None:
                ap.error(f"{flag} requires --profile-start")
    if args.profile_slots is None:
        args.profile_slots = 1
    if args.profile_start is not None and (
            args.profile_start not in range(64) or args.profile_slots < 1
            or (args.profile_segment is not None and args.profile_segment not in range(8))):
        ap.error("invalid Phantasm profile selection")
    if args.screen_through is not None and (
            args.profile_start is None or args.profile_segment != 0
            or args.profile_slots != 1 or args.screen_through < FIRST_LIVE_FRAME):
        ap.error(f"screening requires one standalone segment 0 slot and a live frame >= {FIRST_LIVE_FRAME}")
    selection = (PlaylistSelection(args.profile_start, args.profile_segment, args.profile_slots, args.screen_through)
                 if args.profile_start is not None else None)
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
            if selection:
                ser.write(selection.request())
            start = time.monotonic()
            print(f"profile_capture: reading {port} for {args.seconds:.0f} s",
                  flush=True)
            end = start + args.seconds
            with tempfile.NamedTemporaryFile(
                    mode="w", encoding="utf-8", newline="\n", dir=out.parent,
                    prefix=f".{out.name}.", suffix=".tmp", delete=False) as handle:
                pending = Path(handle.name)
                if args.screen_through is not None:
                    marker = f"{SCREEN_MARKER}through={args.screen_through}".encode("ascii")
                    captured += record(marker, handle, tail)
                complete = False
                while not complete and time.monotonic() < end:
                    for line in reader.read():
                        captured += record(line, handle, tail)
                        if selection and selection.observe(line):
                            complete = True
                            break
                    if selection and selection.roster is None and time.monotonic() - start >= SELECTION_TIMEOUT_S:
                        break
                if selection and selection.roster is None:
                    raise SystemExit("Phantasm profile selection was not accepted")
                if selection and not complete:
                    if selection.screen_through is not None:
                        progress = ("no live frame" if selection.next_frame == FIRST_LIVE_FRAME
                                    else f"last frame {selection.next_frame - 1}")
                        raise SystemExit(f"Phantasm did not reach live frame {selection.screen_through} ({progress})")
                    raise SystemExit(f"Phantasm did not complete {selection.slots} selected slots")
                if not selection:
                    for line in reader.rest():
                        captured += record(line, handle, tail)
        if not captured:
            raise SystemExit(
                f"profile_capture: {port} streamed nothing in "
                f"{args.seconds:.0f} s; no log written")
        saved, pending = pending, None
        try:
            saved.replace(out)
        except OSError as exc:
            raise SystemExit(
                f"profile_capture: cannot replace {out}: {exc}; capture kept at {saved}") from None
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
