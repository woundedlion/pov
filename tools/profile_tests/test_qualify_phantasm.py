"""Whole-image qualification rejects incomplete, mixed and stale evidence."""

import csv
import io
import json
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import parse_phantasm_profile as profile
import qualify_phantasm as qualify
import phantasm_report as report


class BuildRecordTests(unittest.TestCase):
    def test_rejects_short_window_and_inconsistent_margin(self):
        for window, margin in ((49, 51), (60, 39)):
            line = f"build idx=2 build=50 window={window} budget=100 margin={margin} us"
            with self.subTest(line=line), self.assertRaisesRegex(ValueError, "invalid build window accounting at row 2"):
                qualify.parse_build(line, "capture")

    def test_preserves_negative_margin(self):
        line = "build idx=2 build=50 window=101 budget=100 margin=-1 us"
        self.assertEqual(qualify.parse_build(line, "capture"), (2, 50, 101, 100, -1))


class Qualification(unittest.TestCase):
    def setUp(self):
        fixture = tempfile.TemporaryDirectory()
        self.addCleanup(fixture.cleanup)
        self.root = Path(fixture.name)
        self.build = dict(commit="a" * 40, key="test")
        self.revision = "b" * 40
        self.write(0)
        self.write(1)

    def write(self, index, draw=59999, segment=0, frame=2, source="c", serial=None, row=None,
              extra="", window=50):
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
                   f"build idx={row} build=50 window={window} budget=100 margin={100 - window} us\n"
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

    def test_csv_and_certificate_report_the_first_peak_frame(self):
        self.write(0, draw=50000, extra="ft 60000 3\nft 60000 4\n")
        result = self.verify()
        row = result["boards"][0]["slots"][0]
        self.assertEqual(row["frame"], 3)
        paths = SimpleNamespace(playlist=self.root / "playlist.def", previous=self.root / "previous.csv",
                                csv=self.root / "sweep.csv", markdown=self.root / "sweep.md",
                                logs=profile.sweep_logs(self.root))
        paths.playlist.write_text("show(A, 1)\nshow(B, 1)\n", encoding="utf-8")
        paths.previous.write_text("Effect,Peak ms,Spills,Draws\nA,50,0,1\nB,50,0,1\n", encoding="utf-8")
        profile.write_report(paths)
        with paths.csv.open(encoding="utf-8", newline="") as stream:
            frames = {r["Effect"]: int(r["Peak frame"]) for r in csv.DictReader(stream)}
        self.assertEqual(frames["A"], row["frame"])
        report.load_sweep(self.root, result)
        row["frame"] = 4
        report.load_sweep(self.root, result)
        row["frame"] = 2
        with self.assertRaisesRegex(ValueError, "inconsistent slot"):
            report.load_sweep(self.root, result)

    def test_requires_positive_setup_margin(self):
        for window in (100, 101):
            with self.subTest(window=window):
                self.write(0, window=window)
                with self.assertRaisesRegex(ValueError, "setup margin invalid"):
                    self.verify()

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

    def test_missing_port_provenance(self):
        path = self.root / "full-sweep-COM3.log"
        log = path.read_text(encoding="utf-8").replace("profile provenance: port=COM3\n", "")
        path.write_text(log, encoding="utf-8")
        with self.assertRaises(ValueError) as raised:
            self.verify()
        self.assertEqual(str(raised.exception), f"{path}: missing port provenance")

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

    def test_fresh_run_exports_sweep_without_changing_verdict(self):
        output = self.root / "result.json"
        command = ["qualify_phantasm.py", "run", "--image", str(self.root), "--ports", "COM3", "COM4",
                   "--evidence", str(self.root), "--output", str(output), "--profiles", str(self.root)]
        self.write(0, draw=60001)
        result = self.verify()
        with (mock.patch.object(sys, "argv", command),
              mock.patch.object(qualify, "cached_image", return_value=self.build),
              mock.patch.object(qualify, "phantasm_playlist", return_value=["A", "B"]),
              mock.patch.object(qualify, "run_pair"),
              mock.patch.object(qualify, "certificate", return_value=result),
              mock.patch.object(qualify.subprocess, "check_output", return_value=self.revision),
              mock.patch.object(report, "schedules", return_value={})):
            self.assertEqual(qualify.main(), 1)
        self.assertEqual(json.loads(output.read_text(encoding="utf-8")), result)
        self.assertTrue((self.root / "report.json").is_file())

    def test_unreadable_playlist_exits_as_a_tooling_error(self):
        output = self.root / "result.json"
        command = ["qualify", "verify", "--image", str(self.root),
                   "--evidence", str(self.root), "--output", str(output)]
        with (mock.patch.object(sys, "argv", command),
              mock.patch.object(qualify, "cached_image", return_value=self.build),
              mock.patch.object(qualify, "phantasm_playlist",
                                side_effect=qualify.LayoutError("no show rows")),
              mock.patch.object(qualify.subprocess, "check_output", return_value=self.revision),
              mock.patch.object(sys, "stderr", new_callable=io.StringIO) as errors):
            self.assertEqual(qualify.main(), 2)
        self.assertIn("qualification failed: no show rows", errors.getvalue())
        self.assertFalse(output.exists())

    def test_report_cli_identifies_missing_qualification_key(self):
        (self.root / "qualification.json").write_text("{}", encoding="utf-8")
        with (mock.patch.object(sys, "argv", ["phantasm_report.py", str(self.root)]),
              mock.patch.object(sys, "stderr", new_callable=io.StringIO) as errors,
              self.assertRaises(SystemExit) as caught):
            report.main()
        self.assertEqual(caught.exception.code, 2)
        self.assertIn("missing key 'boards'", errors.getvalue())

    def test_report_reads_raw_frames_and_rejects_stale_logs(self):
        result = self.verify()
        (self.root / "qualification.json").write_text(json.dumps(result), encoding="utf-8")
        output = self.root / "report.json"
        with mock.patch.object(report, "schedules", return_value={}):
            report.write_report(self.root, output, profiles=self.root)
        data = json.loads(output.read_text(encoding="utf-8"))
        row = data["effects"][0]
        self.assertEqual(row["trace"], [59999])
        self.assertIsNone(row["profile"])
        self.assertIsNone(row["prior"])
        self.assertNotIn("serial", row)
        self.assertNotIn("boards", data["current"])
        self.assertEqual(data["current"]["build_source"], self.build["commit"])
        self.assertEqual(data["current"]["capture_source"], "c" * 40)
        with self.assertRaisesRegex(ValueError, "separate"):
            report.write_report(self.root, self.root / "qualification.json")
        self.write(0, draw=42000)
        with self.assertRaisesRegex(ValueError, "changed log"):
            report.load_sweep(self.root)

    def write_hotspot(self, provenance="", marker="Preset: 2/3"):
        log = self.root / "a_ship.log"
        log.write_text(
            "profile harness: effect=A config=ship segments=4 rpm=480 f_cpu=600000000\n"
            f"f 1 w=90 r=86\n{marker}\nf 2 w=110 r=104\n"
            "=== profile A [288x144] frames 1-2 window=200 us ===\n"
            "frame 200 us (100%) 2 calls 120000 cyc\n"
            "  draw 50 us (25%) 1 calls 30000 cyc DUPLICATE-NAME\n"
            "  draw 70 us (35%) 1 calls 42000 cyc DUPLICATE-NAME\n"
            "    paint 20 us (10%) 1 calls 12000 cyc\n"
            "  canvas_buffer_wait 10 us (5%) 2 calls 6000 cyc\n"
            "ISR window=200 us\n" + provenance, encoding="utf-8")
        return log

    def test_report_reads_sidecar_only_hotspot(self):
        log = self.write_hotspot()
        log.with_suffix(".provenance").write_text(
            f"profile provenance: source_sha={self.revision}\n", encoding="utf-8")
        profiles = report.hotspots(self.root, ["A"], self.revision)
        self.assertEqual(profiles["A"]["source"], self.revision)

    def test_report_ignores_longer_hotspot_from_another_segment(self):
        provenance = f"profile provenance: source_sha={self.revision}\n"
        master = self.write_hotspot(provenance + "profile role: segment=0 timing=standalone\n")
        other = self.root / "other_ship.log"
        other.write_text(master.read_text(encoding="utf-8").replace("segment=0", "segment=2")
                         + "f 3 w=90 r=86\nf 4 w=110 r=104\n"
                         "=== profile A [288x144] frames 3-4 window=200 us ===\n"
                         "frame 200 us (100%) 2 calls 120000 cyc\n"
                         "ISR window=200 us\n", encoding="utf-8")
        profiles = report.hotspots(self.root, ["A"], self.revision)
        self.assertEqual(profiles["A"]["file"], master.name)
        self.assertIsNone(report.instrumented(other))

    def test_report_never_matches_an_uncommitted_source(self):
        dirty = (f"profile provenance: source_sha={self.revision}\n"
                 "profile provenance: source_dirty=1\n")
        for sidecar in (False, True):
            with self.subTest(sidecar=sidecar):
                log = self.write_hotspot("" if sidecar else dirty)
                if sidecar:
                    log.with_suffix(".provenance").write_text(dirty, encoding="utf-8")
                source = report.hotspots(self.root, ["A"], self.revision)["A"]["source"]
                self.assertEqual(source, self.revision + "-dirty")

    def test_report_warns_about_unattributed_hotspot(self):
        log = self.write_hotspot()
        with mock.patch.object(sys, "stderr", new_callable=io.StringIO) as errors:
            self.assertEqual(report.hotspots(self.root, ["A"], self.revision), {})
        self.assertIn(f"Skipping {log}:", errors.getvalue())
        self.assertIn("source_sha", errors.getvalue())

    def test_report_keeps_repeated_scopes_and_marks_switch_frames(self):
        log = self.write_hotspot("profile provenance: source_sha=" + "d" * 40 + "\n")
        profile = report.instrumented(log)
        self.assertEqual(profile["switches"], [[2, "2"]])
        window = profile["windows"][0]
        self.assertEqual(window["times"], [86, 104])
        self.assertEqual([row[2] for row in window["rows"] if row[1] == "draw"], [30000, 42000])
        self.assertEqual(window["rows"][3][:2], [4, "paint"])

    def test_report_labels_zero_based_presets_like_choreographed_ones(self):
        log = self.write_hotspot("profile provenance: source_sha=" + "d" * 40 + "\n",
                                 marker="Profile preset: 1/3")
        self.assertEqual(report.instrumented(log)["switches"], [[2, "2"]])

    def test_preset_holds_consume_timed_arrivals_but_not_cuts(self):
        bank = {"choreography": {"generated_order": ["a", "b", "c", "d", "e"],
                                 "dwell": dict(a=240, b=240, c=20, d=10, e=10)},
                "edges": [{"from": "a", "to": "b", "duration": 12},
                          {"from": "b", "to": "c", "duration": 80},
                          {"from": "c", "to": "d", "duration": 0},
                          {"from": "d", "to": "e", "duration": 4}]}
        self.assertEqual(report.preset_starts(bank),
                         [[1, "a"], [252, "b"], [571, "c"], [590, "d"], [604, "e"]])

    def test_offline_export_rejects_a_page_that_cannot_run_without_a_server(self):
        tools = self.root / "tools"
        tools.mkdir()
        entry = '<script type="module" src="profiler.js"></script>'
        csp = '<meta http-equiv="Content-Security-Policy" content="default-src \'self\'">'
        script = "const sweep = document.getElementById('embedded-sweep');\n"
        (tools / "profiler.css").write_text("body {}\n", encoding="utf-8")

        def export(head, js):
            (tools / "profiler.html").write_text(
                f"<head>\n{head}\n</head>\n<body>\n{entry}\n</body>\n", encoding="utf-8")
            (tools / "profiler.js").write_text(js, encoding="utf-8")
            return report.standalone(self.root, "{}")

        page = export(f'  {csp}\n  <link rel="stylesheet" href="profiler.css">', script)
        self.assertNotIn("http-equiv", page)
        self.assertIn(script, page)
        for label, head, js in (
                ("wrapped CSP", csp.replace(" http-equiv", "\nhttp-equiv"), script),
                ("wrapped stylesheet", '<link\n rel="stylesheet" href="a.css">', script),
                ("imported module", csp, "import { a } from './a.js';\n" + script)):
            with self.subTest(label), self.assertRaisesRegex(ValueError, "incompatible"):
                export(head, js)

    @mock.patch.object(qualify.subprocess, "run")
    def test_non_com_port_refused_before_staging(self, run):
        directory = self.root / "new"
        for dry_run in (True, False):
            with self.subTest(dry_run=dry_run):
                with self.assertRaisesRegex(ValueError, "invalid port"):
                    qualify.run_pair(directory, ["COM3", "/dev/ttyACM1"], self.root,
                                     self.build, self.revision, dry_run)
                self.assertFalse(directory.exists())
        run.assert_not_called()

    @mock.patch.dict("os.environ", HS_UPLOAD_BACKEND="vendor")
    def test_dry_run_stages_both_pinned_sweeps(self):
        directory = self.root / "new"
        with mock.patch.object(qualify.subprocess, "run") as run:
            qualify.run_pair(directory, ["com3", "CoM4"], self.root, self.build, self.revision, True)
        self.assertFalse(directory.exists())
        calls = sorted(run.call_args_list, key=lambda call: call.args[0][-1])
        self.assertEqual(len(calls), 2)
        for i, call in enumerate(calls):
            self.assertEqual(call.args[0], ["bash", "tools/profile_sweep.sh", f"full-{i+1}"])
            env = call.kwargs["env"]
            self.assertEqual(env["HS_PROFILE_VALIDATE_ONLY"], "1")
            self.assertEqual(env["HS_UPLOAD_BACKEND"], "headless")
            self.assertEqual(env["HS_TEENSY_PORT"], f"COM{i+3}")
            for ext in qualify.ARTIFACTS:
                self.assertEqual(env[f"HS_PROFILE_EXPECTED_{ext.upper()}"], self.build[f"{ext}_sha256"])


if __name__ == "__main__":
    unittest.main()
