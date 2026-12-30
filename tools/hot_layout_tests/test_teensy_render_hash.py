# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Host behavior for the Teensy render-hash capture."""

from collections import deque
from contextlib import nullcontext
import io
from pathlib import Path
import shutil
import sys
from types import SimpleNamespace
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from fixtures import TempDirCase
import teensy_render_hash as trh


class FakeSerial:
    def __init__(self, dropped_frame=None, error_reply=None):
        self.error_reply = error_reply
        self.dropped_frame = dropped_frame
        self.commands = []
        self.replies = deque()
        self.closed = False

    def write(self, command):
        if command == b"Q\n":
            self.replies.append(b"RHASH_READY\n")
            return
        self.commands.append(command)
        if self.error_reply is not None:
            self.replies.append(self.error_reply)
            return
        _, slot, frames = command.rstrip(b"\n")[:255].decode("ascii").split()
        for token in frames.split(",")[:32]:
            if token and int(token) != self.dropped_frame:
                self.replies.append(f"RHASH {slot} {token} {'a' * 64}\n".encode("ascii"))
        self.replies.append(f"RDONE {slot}\n".encode("ascii"))

    def readline(self):
        return self.replies.popleft()

    def flush(self):
        pass

    def close(self):
        self.closed = True


class ProbeBuildTests(TempDirCase):
    def test_rejects_firmware_outside_phantasm_build(self):
        (self.root / ".pio/libdeps/phantasm/FastLED").mkdir(parents=True)
        build = self.root / "build"
        build.mkdir()
        (build / "firmware.hex").touch()
        with patch.object(trh.subprocess, "run"):
            with self.assertRaisesRegex(RuntimeError, "did not produce firmware.hex"):
                trh.build_render_hash_probe(self.root, build)

    def test_names_a_checkout_lock_held_by_another_session(self):
        locked = trh.subprocess.CompletedProcess([], trh.TREE_LOCK_UNAVAILABLE)
        (self.root / ".pio/libdeps/phantasm/FastLED").mkdir(parents=True)
        with patch.object(trh.subprocess, "run", return_value=locked):
            with self.assertRaisesRegex(RuntimeError, "checkout build lock"):
                trh.build_render_hash_probe(self.root, self.root / "build")

    def test_worktree_copies_cached_fastled_from_its_own_primary_checkout(self):
        primary = self.root / "primary checkout"
        worktree = self.root / "linked checkout"
        libdeps = Path(".pio/libdeps/phantasm/FastLED")
        source = primary / libdeps / "FastLED.h"
        source.parent.mkdir(parents=True)
        source.write_bytes(b"cached-lib")
        build = self.root / "probe build"
        output = build / "phantasm"
        output.mkdir(parents=True)
        (output / "firmware.hex").touch()

        with (
            patch.dict("os.environ", PLATFORMIO_BUILD_FLAGS="-D EXISTING"),
            patch.object(trh.subprocess, "check_output", return_value=f"{primary / '.git'}\n") as git,
            patch.object(trh.subprocess, "run") as pio,
        ):
            self.assertEqual(trh.build_render_hash_probe(worktree, build), output)
        self.assertEqual((worktree / libdeps / source.name).read_bytes(), b"cached-lib")
        git.assert_called_once_with(
            ["git", "-C", str(worktree), "rev-parse", "--path-format=absolute", "--git-common-dir"],
            text=True,
        )
        self.assertEqual(pio.call_args.args[0],
                         ["bash", "tools/device_lock.sh", "tree", "pio", "run", "-e", "phantasm"])
        env = pio.call_args.kwargs["env"]
        self.assertEqual(env["PLATFORMIO_BUILD_DIR"], str(build.resolve()))
        self.assertEqual(env["PLATFORMIO_BUILD_FLAGS"].split(), ["-D", "EXISTING", "-D", "HS_RENDER_HASH_PROBE"])


class RenderHashCaptureTests(TempDirCase):
    def setUp(self):
        super().setUp()
        self.probe = self.root / "image $probe"
        self.restore = self.root / "image restore"
        self.restore.mkdir()
        (self.restore / "firmware.hex").touch()
        self.build = self.enterContext(patch.object(trh, "build_render_hash_probe", return_value=self.probe))
        self.enterContext(patch.dict(sys.modules, serial=SimpleNamespace(Serial=FakeSerial)))

    def capture(self, requests=((0, "Test", (2,)),)):
        return trh.capture_device_render_hashes(
            self.root,
            port="COM3",
            restore_image_dir=self.restore,
            probe_build_dir=self.probe,
            requests=requests,
            stream=io.StringIO(),
        )

    def test_missing_restore_image_prevents_probe_build(self):
        (self.restore / "firmware.hex").unlink()
        with self.assertRaisesRegex(FileNotFoundError, r"restore image does not exist: .*firmware\.hex"):
            self.capture()
        self.build.assert_not_called()

    def test_missing_pyserial_prevents_probe_build(self):
        self.build.side_effect = AssertionError("unexpected probe build")
        with patch.dict(sys.modules, serial=None), self.assertRaisesRegex(RuntimeError, "pyserial"):
            self.capture()
        self.build.assert_not_called()

    def cli_args(self, request="0:Test:2"):
        return [
            "--restore-image", str(self.restore), "--probe-build-dir", str(self.probe),
            "--output", str(self.root / "out.json"), "--request", request,
        ]

    def test_cli_port_precedence(self):
        for env, extra, expected in (("COM4", [], "COM4"), ("COM4", ["--port", "COM5"], "COM5"), ("", [], "COM3")):
            with self.subTest(env=env, extra=extra), patch.dict("os.environ", HS_TEENSY_PORT=env):
                with patch.object(trh, "capture_device_render_hashes", return_value={}) as capture:
                    self.assertEqual(trh.main(self.cli_args() + extra), 0)
                self.assertEqual(capture.call_args.kwargs["port"], expected)

    def test_cli_names_malformed_requests_before_capture(self):
        for item in ("3:Comets", "x:Test:2", "0::2", "0:Test:", "0:Test:2,,4", "0:Test:2,x"):
            with (
                self.subTest(item=item),
                patch.object(trh, "capture_device_render_hashes") as capture,
                patch("sys.stderr", new_callable=io.StringIO) as stderr,
            ):
                with self.assertRaises(SystemExit) as stop:
                    trh.main(self.cli_args() + ["--request", item])
                self.assertEqual(stop.exception.code, 2)
                self.assertIn(f"--request {item!r}: expected <slot>:<effect>:<f1,f2,...>", stderr.getvalue())
                capture.assert_not_called()

    def test_cli_reports_capture_failures(self):
        for error in (RuntimeError("serial failed"), ValueError("invalid frames"),
                      FileNotFoundError("firmware.hex"), trh.subprocess.CalledProcessError(1, "pio")):
            with (
                self.subTest(error=error),
                patch.object(trh, "capture_device_render_hashes", side_effect=error),
                patch("sys.stderr", new_callable=io.StringIO) as stderr,
            ):
                self.assertEqual(trh.main(self.cli_args()), 1)
                self.assertEqual(stderr.getvalue(), f"render hash: {error}\n")

    def test_cli_reports_output_failures(self):
        with (
            patch.object(trh, "capture_device_render_hashes", return_value={}),
            patch.object(Path, "write_text", side_effect=OSError("disk full")),
            patch("sys.stderr", new_callable=io.StringIO) as stderr,
        ):
            self.assertEqual(trh.main(self.cli_args()), 1)
            self.assertEqual(stderr.getvalue(), "render hash: disk full\n")

    def test_invalid_frames_prevent_probe_build(self):
        self.build.side_effect = AssertionError("unexpected probe build")
        for requests in ([], [(0, "Test", [])], [(0, "Test", [1])], [(0, "Test", [2]), (1, "Other", [1, 16])]):
            with self.subTest(requests=requests), self.assertRaisesRegex(ValueError, "live frames"):
                self.capture(requests)
        self.build.assert_not_called()

    def test_repeated_effect_prevents_probe_build(self):
        self.build.side_effect = AssertionError("unexpected probe build")
        for slot in (0, 1):
            with self.subTest(slot=slot), self.assertRaisesRegex(ValueError, "Test: duplicate request"):
                self.capture([(0, "Test", [10]), (slot, "Test", [20])])
        self.build.assert_not_called()

    def test_sends_sorted_unique_frames(self):
        serial = FakeSerial()
        with patch.object(trh, "_open_serial", return_value=serial), patch.object(
            trh, "_flashed_probe", return_value=nullcontext()
        ):
            self.capture([(0, "Test", [16, 2, 16])])
        self.assertEqual(serial.commands, [b"H 0 2,16\n"])

    def test_batches_commands_at_firmware_target_and_line_limits(self):
        for frames in (range(2, 35), range(10_000_000, 10_000_032)):
            with self.subTest(frames=frames):
                serial = FakeSerial()
                with patch.object(trh, "_open_serial", return_value=serial), patch.object(
                    trh, "_flashed_probe", return_value=nullcontext()
                ):
                    observations = self.capture([(0, "Test", frames)])
                self.assertEqual(set(observations["Test"]["frames"]), {str(f) for f in frames})
                self.assertEqual(observations["Test:s0"], observations["Test"])
                self.assertEqual(len(serial.commands), 2)
                self.assertTrue(all(len(cmd) <= 256 for cmd in serial.commands))
                self.assertTrue(serial.closed)

    def test_probe_error_aborts_capture_and_closes_port(self):
        serial = FakeSerial(error_reply=b"RERR bad_slot 999\n")
        with patch.object(trh, "_open_serial", return_value=serial), patch.object(
            trh, "_flashed_probe", return_value=nullcontext()
        ):
            with self.assertRaisesRegex(RuntimeError, "RERR bad_slot 999"):
                self.capture([(999, "Test", [2])])
        self.assertTrue(serial.closed)

    def test_rejects_capture_when_probe_omits_requested_digest(self):
        serial = FakeSerial(dropped_frame=34)
        with patch.object(trh, "_open_serial", return_value=serial), patch.object(
            trh, "_flashed_probe", return_value=nullcontext()
        ):
            with self.assertRaisesRegex(RuntimeError, r"no digests for Test frames \[34\]"):
                self.capture([(0, "Test", range(2, 35))])
        self.assertTrue(serial.closed)

    def assert_claimed_flash_and_restore(self):
        """Check that the probe and then the restore image were flashed under one claim."""
        wait = self.flash_env["HS_DEVICE_WAIT"]
        restore_wait = wait or self.flash_env["HS_DEVICE_ABSENT_GRACE"]
        self.assertEqual(
            (self.root / "flash.log").read_text(encoding="utf-8").splitlines(),
            ["claim", f"{self.probe.name}:{wait}:COM3", f"{self.restore.name}:{restore_wait}:COM3", "release"],
        )

    def write_flash_stubs(self, wait=""):
        self.flash_env = self.enterContext(
            patch.dict("os.environ", HS_TEENSY_PORT="COM4", HS_DEVICE_WAIT=wait, HS_DEVICE_ABSENT_GRACE="35")
        )
        tools = self.root / "tools"
        tools.mkdir()
        (tools / "device_lock.sh").write_text(
            """
hs_exit_traps() { trap "$1" EXIT; }
hs_device_acquire() { touch claimed; echo claim >> flash.log; }
hs_device_release() { rm claimed; echo release >> flash.log; }
""",
            encoding="utf-8",
            newline="\n",
        )
        (tools / "teensy_flash.sh").write_text(
            """
hs_teensy_flash() {
    [ -f claimed ] || return 2
    printf '%s:%s:%s\n' "${1##*/}" "${HS_DEVICE_WAIT:-}" "${HS_TEENSY_PORT:-}" >> flash.log
    [ ! -f fail-probe ] || [ "${1##*/}" != 'image $probe' ] || return 1
    [ ! -f fail-restore ] || [ "${1##*/}" != 'image restore' ]
}
""",
            encoding="utf-8",
            newline="\n",
        )

    @unittest.skipUnless(shutil.which("bash"), "requires Bash")
    def test_holds_claim_through_capture_and_restore(self):
        self.write_flash_stubs()

        def open_serial(_port, _serial_class):
            self.assertTrue((self.root / "claimed").exists())
            raise RuntimeError("serial port failed")

        with patch.object(trh, "_open_serial", side_effect=open_serial):
            with self.assertRaisesRegex(RuntimeError, "serial port failed"):
                self.capture()
        self.assert_claimed_flash_and_restore()

    @unittest.skipUnless(shutil.which("bash"), "requires Bash")
    def test_failed_probe_flash_restores_before_releasing_claim(self):
        self.write_flash_stubs(wait="15")
        (self.root / "fail-probe").touch()
        with patch.object(trh, "_open_serial") as open_serial:
            with self.assertRaisesRegex(RuntimeError, "Could not flash render-hash probe"):
                self.capture()
        open_serial.assert_not_called()
        self.assert_claimed_flash_and_restore()

    @unittest.skipUnless(shutil.which("bash"), "requires Bash")
    def test_failed_restore_after_successful_capture_releases_claim_and_raises(self):
        self.write_flash_stubs()
        (self.root / "fail-restore").touch()
        serial = FakeSerial()
        with patch.object(trh, "_open_serial", return_value=serial):
            with self.assertRaisesRegex(RuntimeError, "Could not restore"):
                self.capture()
        self.assertEqual(serial.commands, [b"H 0 2\n"])
        self.assertTrue(serial.closed)
        self.assert_claimed_flash_and_restore()


if __name__ == "__main__":
    unittest.main()
