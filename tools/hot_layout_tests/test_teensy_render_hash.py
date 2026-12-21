# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Host behavior for the Teensy render-hash capture."""

import io
from pathlib import Path
import shutil
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import teensy_render_hash as trh


class RenderHashCaptureTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.probe = self.root / "image $probe"
        self.restore = self.root / "image restore"
        self.restore.mkdir()
        (self.restore / "firmware.hex").touch()
        self.build = self.enterContext(patch.object(trh, "build_render_hash_probe", return_value=self.probe))

    def capture(self, requests=()):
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
        with self.assertRaisesRegex(FileNotFoundError, "firmware.hex"):
            self.capture()
        self.build.assert_not_called()

    def write_flash_stubs(self):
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
    printf '%s\n' "${1##*/}" >> flash.log
    [ ! -f fail-probe ] || [ "${1##*/}" != 'image $probe' ]
}
""",
            encoding="utf-8",
            newline="\n",
        )

    @unittest.skipUnless(shutil.which("bash"), "requires Bash")
    def test_holds_claim_through_capture_and_restore(self):
        self.write_flash_stubs()

        def open_serial(_port):
            self.assertTrue((self.root / "claimed").exists())
            raise RuntimeError("serial port failed")

        with patch.object(trh, "_open_serial", side_effect=open_serial):
            with self.assertRaisesRegex(RuntimeError, "serial port failed"):
                self.capture()
        self.assertEqual(
            (self.root / "flash.log").read_text(encoding="utf-8").splitlines(),
            ["claim", self.probe.name, self.restore.name, "release"],
        )

    @unittest.skipUnless(shutil.which("bash"), "requires Bash")
    def test_failed_probe_flash_restores_before_releasing_claim(self):
        self.write_flash_stubs()
        (self.root / "fail-probe").touch()
        with patch.object(trh, "_open_serial") as open_serial:
            with self.assertRaisesRegex(RuntimeError, "Could not flash render-hash probe"):
                self.capture()
        open_serial.assert_not_called()
        self.assertEqual(
            (self.root / "flash.log").read_text(encoding="utf-8").splitlines(),
            ["claim", self.probe.name, self.restore.name, "release"],
        )
