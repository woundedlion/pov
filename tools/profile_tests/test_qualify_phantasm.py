"""Whole-image qualification rejects incomplete, mixed and stale evidence."""

from pathlib import Path
import sys
import tempfile
import unittest
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import qualify_phantasm as qualify


class Qualification(unittest.TestCase):
    def setUp(self):
        fixture = tempfile.TemporaryDirectory()
        self.addCleanup(fixture.cleanup)
        self.root = Path(fixture.name)
        self.build = dict(commit="a" * 40, key="test")
        self.revision = "b" * 40
        self.write(0)
        self.write(1)

    def write(self, index, draw=59999, segment=0, frame=2, source="c", serial=None, row=None, extra=""):
        row = index if row is None else row
        port = f"COM{index + 3}"
        path = self.root / f"full-sweep-{port}.log"
        image = self.root / (path.stem + "_image")
        image.mkdir(exist_ok=True)
        for ext in qualify.ARTIFACTS:
            target = image / ("firmware." + ext)
            target.write_bytes(ext.encode())
            self.build[ext + "_sha256"] = qualify.digest(target)
        hex_hash = self.build["hex_sha256"]
        code = source * 40
        payload = (f"profile selected index={row} segment={segment} role=standalone rows=2 rpm=480\n"
                   f"build idx={row} build=50 window=50 budget=100 margin=50 us\n"
                   f"ft {draw} {frame}\n{extra}"
                   f"build idx={1-row} build=30 window=40 budget=100 margin=60 us\n")
        path.write_text(payload + f"profile provenance: source_sha={code}\n"
                        f"profile provenance: phantasm_hex_sha256={hex_hash}\n"
                        f"profile provenance: port={port}\n", encoding="utf-8")
        path.with_suffix(".run.log").write_text(
            f"Phantasm firmware {hex_hash} from {code}\n"
            f"device: {port} serial={serial or index+1} location=usb\n"
            f"firmware: firmware.hex sha256={hex_hash}\n{payload}"
            f"profile_capture: wrote {path.name} ({len(payload.splitlines())} lines)\n", encoding="utf-8")

    def verify(self, fresh=False):
        return qualify.certificate(self.root, ["A", "B"], self.build, self.revision, fresh)

    def test_reuse_preserves_provenance(self):
        result = self.verify()
        self.assertTrue(result["passed"])
        self.assertEqual(result["capture_source"], "c" * 40)
        self.assertEqual(result["qualification_source"], self.revision)
        self.assertEqual(result["build_source"], self.build["commit"])
        with self.assertRaisesRegex(ValueError, "fresh sweep"):
            self.verify(fresh=True)

    def test_strict_peak_and_spill(self):
        self.write(0, draw=60000)
        self.assertFalse(self.verify()["passed"])
        self.write(0, draw=62501)
        self.assertEqual(self.verify()["spills"], 1)

    def test_reports_cumulative_dma_overruns_and_rejects_counter_errors(self):
        self.assertEqual(self.verify()["dma_overruns"], 0)
        self.write(0, extra="overrun 1\noverrun 2\n")
        self.write(1, extra="overrun 4\n")
        result = self.verify()
        self.assertFalse(result["passed"])
        self.assertEqual(result["dma_overruns"], 6)
        self.assertEqual(result["boards"][0]["dma_overruns"], 2)
        self.write(0, extra="overrun bad\n")
        with self.assertRaisesRegex(ValueError, "DMA counter"):
            self.verify()

    def test_missing_or_mixed_evidence(self):
        for options in (dict(frame=3), dict(segment=1), dict(source="d"), dict(serial=2), dict(row=1)):
            with self.subTest(options=options), self.assertRaises(ValueError):
                self.write(0, **options)
                self.verify()

    def test_mismatched_hex(self):
        self.build["hex_sha256"] = "0" * 64
        with self.assertRaisesRegex(ValueError, "new sweep required"):
            self.verify()

    def test_tampered_artifact(self):
        (self.root / "full-sweep-COM3_image/firmware.hex").write_bytes(b"other")
        with self.assertRaisesRegex(ValueError, "captured firmware differs"):
            self.verify()

    def test_incomplete_receipt(self):
        (self.root / "full-sweep-COM3.run.log").write_text("", encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "receipt"):
            self.verify()

    def test_dry_run_stages_both_pinned_sweeps(self):
        directory = self.root / "new"
        with mock.patch.object(qualify.subprocess, "run") as run:
            qualify.run_pair(directory, ["COM3", "COM4"], self.root, self.build, self.revision, True)
        self.assertFalse(directory.exists())
        calls = sorted(run.call_args_list, key=lambda call: call.args[0][-1])
        self.assertEqual(len(calls), 2)
        for i, call in enumerate(calls):
            self.assertEqual(call.args[0], ["bash", "tools/profile_sweep.sh", f"full-{i+1}"])
            env = call.kwargs["env"]
            self.assertEqual(env["HS_PROFILE_VALIDATE_ONLY"], "1")
            self.assertEqual(env["HS_TEENSY_PORT"], f"COM{i+3}")
            for ext in qualify.ARTIFACTS:
                self.assertEqual(env[f"HS_PROFILE_EXPECTED_{ext.upper()}"], self.build[f"{ext}_sha256"])
