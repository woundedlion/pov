#!/usr/bin/env python3
"""Host tests for the Teensy serial capture (tools/profile_capture.py).

The pyserial transport is stubbed before the module under test imports it.

Run:  python -m unittest discover -s tools/profile_tests
"""

import contextlib
import io
import os
import sys
import tempfile
import types
import unittest
from pathlib import Path
from unittest import mock

TOOLS = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(TOOLS))


class _SerialException(Exception):
    pass


def _install_serial_stub():
    """Put a minimal pyserial surface on sys.modules, even over a real one."""
    serial = types.ModuleType("serial")
    serial.SerialException = _SerialException
    serial.Serial = None  # TestOpenPort patches this
    tools = types.ModuleType("serial.tools")
    ports = types.ModuleType("serial.tools.list_ports")
    ports.comports = lambda: []
    tools.list_ports = ports
    serial.tools = tools
    sys.modules["serial"] = serial
    sys.modules["serial.tools"] = tools
    sys.modules["serial.tools.list_ports"] = ports


_install_serial_stub()

import profile_capture as pc   # noqa: E402

TEENSY = pc.TEENSY_VID
OTHER_VID = 0x0403  # an FTDI adapter — present on a bench, never the target


def build_row(index):
    return f"build idx={index} build=100 window=110 budget=150 margin=40 us".encode("ascii")


class PlaylistSelectionTests(unittest.TestCase):
    def test_incomplete_build_does_not_advance_the_playlist(self):
        selection = pc.PlaylistSelection(0, 0, 1)
        selection.observe(b"profile selected index=0 segment=0 role=standalone rows=46 rpm=480")
        self.assertFalse(selection.observe(b"build idx=0 build=100"))
        self.assertFalse(selection.observe(build_row(0)))
        self.assertTrue(selection.observe(build_row(1)))

    def test_screen_requires_every_live_frame_before_handoff(self):
        for line in (b"ft 12000 3", b"ft 0 2", b"ft bad", build_row(1)):
            selection = pc.PlaylistSelection(0, 0, 1, 3)
            selection.observe(b"profile selected index=0 segment=0 role=standalone rows=46 rpm=480")
            selection.observe(build_row(0))
            with self.subTest(line=line), self.assertRaises(SystemExit):
                selection.observe(line)

    def test_wraps_the_full_roster_and_ends_on_the_next_handoff(self):
        selection = pc.PlaylistSelection(45, 3, 2)
        self.assertEqual(selection.request(), b"P453\n")
        self.assertFalse(selection.observe(
            b"profile selected index=45 segment=3 role=standalone rows=46 rpm=480"))
        self.assertFalse(selection.observe(build_row(45)))
        self.assertFalse(selection.observe(b"ft 14000 2"))
        self.assertFalse(selection.observe(build_row(0)))
        self.assertTrue(selection.observe(build_row(1)))

    def test_rejects_stale_or_wrong_segment_capture(self):
        selection = pc.PlaylistSelection(8, None, 1)
        self.assertEqual(selection.request(), b"P08m\n")
        with self.assertRaises(SystemExit):
            selection.observe(build_row(0))
        with self.assertRaises(SystemExit):
            selection.observe(b"profile selected index=8 segment=1 role=standalone rows=46 rpm=480")


class FakePort:
    """A `list_ports.comports()` row."""

    def __init__(self, device, vid=TEENSY):
        self.device = device
        self.vid = vid


class FakeClock:
    """Stands in for the `time` module; time passes only where the code blocks."""

    def __init__(self):
        self.now = 0.0
        self.sleeps = []

    def monotonic(self):
        return self.now

    def sleep(self, seconds):
        self.sleeps.append(seconds)
        self.now += seconds


class FakeSerial:
    """An opened port that replays a fixed sequence of arriving chunks.

    An empty read costs the port's 1 s timeout on `clock`; a chunk costs 10 ms.
    """

    def __init__(self, port, chunks=(), clock=None):
        self.port = port
        self.chunks = list(chunks)
        self.clock = clock
        self.closed = False
        self.reads = []
        self.buffer_sizes = []

    @property
    def in_waiting(self):
        return len(self.chunks[0]) if self.chunks else 0

    def read(self, size):
        chunk = self.chunks.pop(0) if self.chunks else b""
        if size < len(chunk):
            self.chunks.insert(0, chunk[size:])
            chunk = chunk[:size]
        self.reads.append(len(chunk))
        self.clock.now += 0.01 if chunk else 1.0
        return chunk

    def set_buffer_size(self, rx_size):
        self.buffer_sizes.append(rx_size)

    def close(self):
        self.closed = True


def ports(*rows):
    """Patch the bus to list `rows`; a runaway poll fails at 100 enumerations."""
    polls = []

    def comports():
        polls.append(None)
        if len(polls) > 100:
            raise AssertionError("port enumeration polled without backing off")
        return list(rows)

    return mock.patch.object(pc.list_ports, "comports", comports)


class TestFindPort(unittest.TestCase):
    """Which board the capture picks off the bus."""

    def test_single_teensy_is_found_without_a_pin(self):
        with ports(FakePort("COM3")):
            self.assertEqual(pc.find_port(), "COM3")

    def test_non_teensy_devices_are_ignored(self):
        with ports(FakePort("COM1", OTHER_VID), FakePort("COM7")):
            self.assertEqual(pc.find_port(), "COM7")

    def test_no_teensy_attached_reports_nothing(self):
        with ports(FakePort("COM1", OTHER_VID)):
            self.assertIsNone(pc.find_port())
        with ports():
            self.assertIsNone(pc.find_port())

    def test_two_teensys_the_pin_selects_the_named_board(self):
        # Enumeration order is not stable across sessions, so the pinned name
        # has to win from either position in the list.
        rows = (FakePort("COM3"), FakePort("COM9"))
        with ports(*rows):
            self.assertEqual(pc.find_port("COM9"), "COM9")
            self.assertEqual(pc.find_port("COM3"), "COM3")
        with ports(*reversed(rows)):
            self.assertEqual(pc.find_port("COM9"), "COM9")
            self.assertEqual(pc.find_port("COM3"), "COM3")

    def test_two_teensys_without_a_pin_takes_the_first_enumerated(self):
        # Unpinned, whichever board enumerated first wins.
        with ports(FakePort("COM3"), FakePort("COM9")):
            self.assertEqual(pc.find_port(), "COM3")
        with ports(FakePort("COM9"), FakePort("COM3")):
            self.assertEqual(pc.find_port(), "COM9")

    def test_a_pin_naming_an_absent_board_matches_nothing(self):
        # It must not silently fall back to the other attached Teensy.
        with ports(FakePort("COM3"), FakePort("COM9")):
            self.assertIsNone(pc.find_port("COM5"))

    def test_a_pin_naming_a_non_teensy_port_matches_nothing(self):
        with ports(FakePort("COM1", OTHER_VID)):
            self.assertIsNone(pc.find_port("COM1"))


class TestOpenPort(unittest.TestCase):
    """The connect window: re-enumeration, contention, and giving up."""

    def setUp(self):
        self.clock = FakeClock()
        self.enter = mock.patch.object(pc, "time", self.clock)
        self.enter.start()
        self.addCleanup(self.enter.stop)

    def _serial(self, *results):
        """Patch serial.Serial with one result (value or exception) per call.

        The last result repeats; a runaway retry loop fails at 100 calls.
        """
        calls = []

        def factory(port, **kwargs):
            calls.append((port, kwargs))
            if len(calls) > 100:
                raise AssertionError("open_port retried without backing off")
            result = results[min(len(calls), len(results)) - 1]
            if isinstance(result, Exception):
                raise result
            return result

        return calls, mock.patch.object(pc.serial, "Serial", factory)

    def test_open_returns_the_port_at_the_configured_baud(self):
        opened = FakeSerial("COM3")
        calls, patched = self._serial(opened)
        with ports(FakePort("COM3")), patched:
            self.assertIs(pc.open_port(3.0), opened)
        self.assertEqual(len(calls), 1)
        self.assertEqual(calls[0][0], "COM3")
        self.assertEqual(calls[0][1]["baudrate"], 115200)
        self.assertEqual(calls[0][1]["timeout"], 1)

    def test_open_honours_the_board_pin_with_two_attached(self):
        opened = FakeSerial("COM9")
        calls, patched = self._serial(opened)
        with ports(FakePort("COM3"), FakePort("COM9")), patched:
            self.assertIs(pc.open_port(3.0, "COM9"), opened)
        self.assertEqual(calls[0][0], "COM9")

    def test_open_retries_through_re_enumeration(self):
        opened = FakeSerial("COM3")
        calls, patched = self._serial(_SerialException("not ready"), opened)
        with ports(FakePort("COM3")), patched:
            self.assertIs(pc.open_port(3.0), opened)
        self.assertEqual(len(calls), 2)
        self.assertEqual(self.clock.sleeps, [0.5])

    def test_a_held_port_exhausts_the_window_and_names_the_cause(self):
        # A peer session still holding the port: every attempt raises, so the
        # deadline has to end the retry loop rather than spin forever.
        busy = _SerialException("could not open port COM3: Access is denied.")
        calls, patched = self._serial(busy)
        with ports(FakePort("COM3")), patched:
            with self.assertRaises(SystemExit) as caught:
                pc.open_port(3.0, "COM3")
        message = str(caught.exception)
        self.assertIn("COM3", message)
        self.assertIn("Access is denied.", message)
        self.assertGreaterEqual(len(calls), 2)
        self.assertGreaterEqual(sum(self.clock.sleeps), 3.0 - 0.5)
        self.assertLessEqual(sum(self.clock.sleeps), 3.0)

    def test_no_board_at_all_exits_naming_any(self):
        with ports(), mock.patch.object(pc.serial, "Serial", None):
            with self.assertRaises(SystemExit) as caught:
                pc.open_port(3.0)
        self.assertIn("[any]", str(caught.exception))
        self.assertIn("VID 0x16C0 enumerated", str(caught.exception))
        self.assertIn("within 3 s", str(caught.exception))
        self.assertNotIn("None", str(caught.exception))

    def test_an_absent_pinned_board_exits_naming_the_pin(self):
        # The other Teensy is attached and openable; the pin must still fail.
        with ports(FakePort("COM3")), mock.patch.object(
                pc.serial, "Serial", None):
            with self.assertRaises(SystemExit) as caught:
                pc.open_port(3.0, "COM9")
        self.assertIn("[COM9]", str(caught.exception))

    def test_a_zero_window_never_touches_the_bus(self):
        with mock.patch.object(pc.list_ports, "comports",
                               return_value=[FakePort("COM3")]) as comports, \
                mock.patch.object(pc.serial, "Serial", None):
            with self.assertRaises(SystemExit):
                pc.open_port(0.0)
        comports.assert_not_called()
        self.assertEqual(self.clock.sleeps, [])


class TestMain(unittest.TestCase):
    """The capture loop: what lands on disk, and what is refused."""

    def setUp(self):
        self.dir = tempfile.TemporaryDirectory()
        self.addCleanup(self.dir.cleanup)
        self.out = os.path.join(self.dir.name, "nested", "capture.log")
        self.clock = FakeClock()
        patched = mock.patch.object(pc, "time", self.clock)
        patched.start()
        self.addCleanup(patched.stop)

    def _run(self, serial_port, *extra, console=None):
        """Drive main() over a fake port and capture its console output."""
        argv = ["profile_capture.py", "--out", self.out, "--seconds", "5.0"]
        stdout = console if console is not None else io.StringIO()
        with mock.patch.object(sys, "argv", argv + list(extra)), \
                mock.patch.object(pc, "open_port", lambda *a: serial_port), \
                contextlib.redirect_stdout(stdout):
            pc.main()
        stdout.flush()
        return (stdout.getvalue() if hasattr(stdout, "getvalue")
                else stdout.buffer.getvalue().decode(stdout.encoding))

    def test_capture_writes_the_streamed_lines_and_creates_the_directory(self):
        opened = FakeSerial("COM3", [b"phase 1\r\n", b"", b"phase 2\n"], self.clock)
        printed = self._run(opened)
        self.assertTrue(opened.closed)
        with open(self.out, encoding="utf-8", newline="") as handle:
            self.assertEqual(handle.read(), "phase 1\nphase 2\n")
        # The capture is a tee: the same lines reach the console live.
        self.assertIn("phase 1", printed)
        self.assertIn("phase 2", printed)
        self.assertIn("2 lines", printed)

    def test_failed_replace_preserves_both_logs_and_reports_the_capture_path(self):
        path = Path(self.out)
        path.parent.mkdir()
        path.write_bytes(b"previous run\n")
        opened = FakeSerial("COM3", [b"new run\r\n"], self.clock)
        with mock.patch.object(Path, "replace", side_effect=PermissionError("locked")), \
                self.assertRaises(SystemExit) as error:
            self._run(opened)
        self.assertEqual(path.read_bytes(), b"previous run\n")
        saved, = set(path.parent.iterdir()) - {path}
        self.assertEqual(saved.read_bytes(), b"new run\n")
        self.assertIn(f"cannot replace {path}: locked", str(error.exception))
        self.assertIn(f"capture kept at {saved}", str(error.exception))

    def test_screen_stops_inside_usb_burst_and_marks_the_transcript(self):
        start = (b"profile selected index=0 segment=0 role=standalone rows=46 rpm=480\r\n"
                 + build_row(0) + b"\r\nft 8000 2\r\nft 9000 3\r\n")
        opened = FakeSerial("COM4", [start + b"ft 8000 4\r\n" + build_row(1) + b"\r\n"], self.clock)
        with mock.patch.object(opened, "write", create=True) as write:
            printed = self._run(opened, "--profile-start", "0", "--profile-segment", "0",
                                "--screen-through", "3")
        write.assert_called_once_with(b"P000\n")
        body = Path(self.out).read_text(encoding="utf-8")
        self.assertEqual(body, "profile screening through=3\n" + start.decode().replace("\r", ""))
        self.assertIn(body, printed)
        self.assertIn("5 lines", printed)
        self.assertTrue(opened.closed)

    def test_unacknowledged_selection_expires_before_the_slot_timeout(self):
        opened = FakeSerial("COM3", clock=self.clock)
        with mock.patch.object(opened, "write", create=True) as write, \
                self.assertRaisesRegex(SystemExit, "selection was not accepted"):
            self._run(opened, "--profile-start", "0", "--seconds", "3600")
        write.assert_called_once_with(b"P00m\n")
        self.assertEqual(self.clock.now, 15)
        self.assertFalse(Path(self.out).exists())
        self.assertTrue(opened.closed)

    def test_a_stalled_slot_fails_and_preserves_the_prior_log(self):
        path = Path(self.out)
        path.parent.mkdir()
        path.write_text("previous run\n", encoding="utf-8")
        opened = FakeSerial("COM3", [
            b"profile selected index=0 segment=0 role=synchronized rows=46 rpm=480\n"
            + build_row(0) + b"\nft 14000 2\n"], self.clock)
        with mock.patch.object(opened, "write", create=True), \
                self.assertRaisesRegex(SystemExit, "did not complete 1 selected slots"):
            self._run(opened, "--profile-start", "0")
        self.assertEqual(path.read_text(encoding="utf-8"), "previous run\n")
        self.assertEqual(list(path.parent.iterdir()), [path])
        self.assertTrue(opened.closed)

    def test_stalled_screen_reports_target_and_last_live_frame(self):
        start = (b"profile selected index=0 segment=0 role=standalone rows=46 rpm=480\n"
                 + build_row(0) + b"\n")
        for frames, progress in ((b"", "no live frame"), (b"ft 8000 2\nft 9000 3\n", "last frame 3")):
            opened = FakeSerial("COM3", [start + frames], self.clock)
            with mock.patch.object(opened, "write", create=True), self.assertRaises(SystemExit) as error:
                self._run(opened, "--profile-start", "0", "--profile-segment", "0",
                          "--screen-through", "5")
            self.assertEqual(str(error.exception), f"Phantasm did not reach live frame 5 ({progress})")
            self.assertFalse(Path(self.out).exists())

    def test_acknowledged_selection_can_outlast_the_selection_timeout(self):
        chunks = [b"profile selected index=0 segment=0 role=synchronized rows=46 rpm=480\n"
                  + build_row(0) + b"\n", *([b""] * 20), build_row(1) + b"\n"]
        opened = FakeSerial("COM3", chunks, self.clock)
        with mock.patch.object(opened, "write", create=True):
            self._run(opened, "--profile-start", "0", "--seconds", "60")
        self.assertIn("build idx=1", Path(self.out).read_text(encoding="utf-8"))

    def test_selection_options_require_profile_start_before_serial_open(self):
        for flag, value in (("--profile-segment", "0"), ("--profile-slots", "1")):
            with self.subTest(flag=flag), mock.patch.object(pc, "open_port") as opened, \
                    contextlib.redirect_stderr(io.StringIO()) as stderr, \
                    mock.patch.object(sys, "argv", ["capture", flag, value]), self.assertRaises(SystemExit) as error:
                pc.main()
            self.assertEqual(error.exception.code, 2)
            self.assertIn(f"{flag} requires --profile-start", stderr.getvalue())
            opened.assert_not_called()

    def test_invalid_screen_selection_rejected_before_serial_open(self):
        for extra in ([], ["--profile-start", "0"], ["--profile-start", "0", "--profile-segment", "1"],
                      ["--profile-start", "0", "--profile-segment", "0", "--profile-slots", "2"]):
            with self.subTest(extra=extra), mock.patch.object(pc, "open_port") as opened, \
                    contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit), \
                    mock.patch.object(sys, "argv", ["capture", "--screen-through", "2", *extra]):
                pc.main()
            opened.assert_not_called()

    def test_lines_split_across_reads_are_reassembled(self):
        opened = FakeSerial("COM3", [b"pha", b"se 1\r\nphase", b" 2\nfi", b"nal"], self.clock)
        printed = self._run(opened)
        with open(self.out, encoding="utf-8", newline="") as handle:
            self.assertEqual(handle.read(), "phase 1\nphase 2\nfinal\n")
        self.assertIn("3 lines", printed)

    def test_one_read_drains_everything_waiting(self):
        burst = b"".join(b"pc %d 1\n" % n for n in range(500))
        opened = FakeSerial("COM3", [burst], self.clock)
        self._run(opened)
        self.assertEqual(opened.reads[0], len(burst))
        with open(self.out, encoding="utf-8") as handle:
            self.assertEqual(len(handle.read().splitlines()), 500)

    def test_the_receive_queue_is_enlarged_where_supported(self):
        opened = FakeSerial("COM3", [b"line\n"], self.clock)
        self._run(opened)
        self.assertEqual(opened.buffer_sizes, [pc.RX_BUFFER_BYTES])

    def test_undecodable_bytes_do_not_abort_the_capture(self):
        opened = FakeSerial("COM3", [b"\xff\xfe ok\n"], self.clock)
        console = io.TextIOWrapper(io.BytesIO(), encoding="cp1252")
        self._run(opened, console=console)
        with open(self.out, encoding="utf-8") as handle:
            self.assertIn("ok", handle.read())

    def test_a_serial_drop_removes_the_partial_capture(self):
        line = b"HS_CHECK failed: breadcrumb\n"
        for operation, failure in (
            ("read", mock.patch.object(FakeSerial, "read", side_effect=[line, _SerialException("USB disconnected")])),
            ("in_waiting", mock.patch.object(FakeSerial, "in_waiting", new_callable=mock.PropertyMock,
                                             side_effect=[len(line), OSError("USB disconnected")])),
        ):
            with self.subTest(operation=operation), failure, contextlib.redirect_stderr(io.StringIO()) as stderr:
                opened = FakeSerial("COM3", [line], self.clock)
                with self.assertRaises(SystemExit) as caught:
                    self._run(opened)
                self.assertIn("HS_CHECK failed: breadcrumb", stderr.getvalue())
                self.assertIn("COM3 dropped after 1 lines: USB disconnected", str(caught.exception))
                self.assertFalse(os.path.exists(self.out))
                self.assertTrue(opened.closed)

    def test_a_silent_board_leaves_no_log_behind(self):
        # A wrong or hung image enumerates and streams nothing; an empty log
        # reads downstream as a real capture.
        opened = FakeSerial("COM3", clock=self.clock)
        with self.assertRaises(SystemExit) as caught:
            self._run(opened)
        self.assertIn("streamed nothing", str(caught.exception))
        self.assertFalse(os.path.exists(self.out))
        self.assertTrue(opened.closed)

    def test_blank_lines_are_neither_written_nor_counted(self):
        opened = FakeSerial("COM3", [b"\r\n", b"phase 1\r\n", b"\n"], self.clock)
        printed = self._run(opened)
        with open(self.out, encoding="utf-8", newline="") as handle:
            self.assertEqual(handle.read(), "phase 1\n")
        self.assertIn("1 lines", printed)

    def test_a_blank_only_stream_leaves_no_log_behind(self):
        opened = FakeSerial("COM3", [b"\r\n", b"\n"], self.clock)
        with self.assertRaises(SystemExit) as caught:
            self._run(opened)
        self.assertIn("streamed nothing", str(caught.exception))
        self.assertFalse(os.path.exists(self.out))

    def test_a_failed_capture_preserves_the_prior_log(self):
        path = Path(self.out)
        path.parent.mkdir()
        path.write_text("previous run\n", encoding="utf-8")
        opened = FakeSerial("COM3", clock=self.clock)
        with self.assertRaisesRegex(SystemExit, "streamed nothing"):
            self._run(opened)
        self.assertEqual(path.read_text(encoding="utf-8"), "previous run\n")
        self.assertEqual(list(path.parent.iterdir()), [path])

        opened = FakeSerial("COM3", clock=self.clock)
        with mock.patch.object(opened, "read", side_effect=[
                b"partial\n", _SerialException("USB disconnected")]), \
                contextlib.redirect_stderr(io.StringIO()), \
                self.assertRaisesRegex(SystemExit, "dropped after 1 lines"):
            self._run(opened)
        self.assertEqual(path.read_text(encoding="utf-8"), "previous run\n")
        self.assertEqual(list(path.parent.iterdir()), [path])

        self._run(FakeSerial("COM3", [b"new run\n"], self.clock))
        self.assertEqual(path.read_text(encoding="utf-8"), "new run\n")
        self.assertEqual(list(path.parent.iterdir()), [path])

    def test_invalid_durations_are_rejected_before_opening_the_port(self):
        for flag in ("--seconds", "--connect-timeout"):
            for duration in ("0", "-5", "nan", "inf", "-inf"):
                with self.subTest(flag=flag, duration=duration):
                    with mock.patch.object(pc, "open_port") as open_port, \
                            mock.patch.object(sys, "stderr", mock.MagicMock()), \
                            mock.patch.object(sys, "argv", [
                                "profile_capture.py", "--out", self.out, f"{flag}={duration}"]):
                        with self.assertRaises(SystemExit) as caught:
                            pc.main()
                    self.assertEqual(caught.exception.code, 2)
                    open_port.assert_not_called()
                    self.assertFalse(Path(self.out).parent.exists())


class TestBoardPinForwarding(unittest.TestCase):
    """main() hands the board pin to the connect step, from flag or bench env."""

    def setUp(self):
        self.dir = tempfile.TemporaryDirectory()
        self.addCleanup(self.dir.cleanup)
        self.out = os.path.join(self.dir.name, "capture.log")
        self.clock = FakeClock()
        patched = mock.patch.object(pc, "time", self.clock)
        patched.start()
        self.addCleanup(patched.stop)

    def _captured_pin(self, environ, *extra):
        seen = {}

        def fake_open_port(timeout_s, want=None):
            seen["timeout"] = timeout_s
            seen["want"] = want
            return FakeSerial("COM9", [b"line\n"], self.clock)

        argv = ["profile_capture.py", "--out", self.out, "--seconds", "1.0"]
        with mock.patch.dict(os.environ, {}, clear=False), \
                mock.patch.object(sys, "argv", argv + list(extra)), \
                mock.patch.object(pc, "open_port", fake_open_port), \
                contextlib.redirect_stdout(io.StringIO()):
            os.environ.pop("HS_TEENSY_PORT", None)
            os.environ.update(environ)
            pc.main()
        return seen

    def test_the_bench_environment_variable_is_the_default_pin(self):
        seen = self._captured_pin({"HS_TEENSY_PORT": "COM9"})
        self.assertEqual(seen["want"], "COM9")

    def test_empty_environment_pin_leaves_the_board_unpinned(self):
        seen = self._captured_pin({"HS_TEENSY_PORT": ""})
        self.assertIsNone(seen["want"])

    def test_the_flag_overrides_the_environment_pin(self):
        seen = self._captured_pin({"HS_TEENSY_PORT": "COM9"},
                                  "--port", "COM3")
        self.assertEqual(seen["want"], "COM3")

    def test_no_pin_anywhere_leaves_the_board_unpinned(self):
        seen = self._captured_pin({})
        self.assertIsNone(seen["want"])

    def test_the_connect_window_is_forwarded(self):
        seen = self._captured_pin({}, "--connect-timeout", "7.5")
        self.assertEqual(seen["timeout"], 7.5)


if __name__ == "__main__":
    unittest.main()
