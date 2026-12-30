# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Incremental trace generation, certification and reuse."""

import contextlib
from dataclasses import replace
import gzip
import io
from pathlib import Path
import struct
import sys
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from fixtures import TempDirCase
from layout_cache import file_digest
import layout_compact as compact
import layout_reference as lref
import layout_search as ls
import layout_trace_expand as expand


def _slot(times):
    return expand.lcap.SlotCapture("Test", 0, "Test", 0, 480, "live", 100, 100, times, 0)


class PlanningTests(unittest.TestCase):
    def setUp(self):
        self.row = dict(effect="Test", certified_frames=[3], live_frames={"2": 15, "3": 30, "4": 10})

    def test_ties_multi_image_queue_and_band(self):
        sweeps = [("a", {"Test": _slot({2: 51, 3: 51, 4: 50})}),
                  ("b", {"Test": _slot({2: 40, 3: 50, 4: 49})})]
        report = expand.plan([self.row], sweeps, {"Test": [2, 3]})
        self.assertEqual(report["missing"], {"Test": [2]})
        self.assertEqual(report["targets"]["a"], {"Test": [2, 3]})
        self.assertEqual(report["requests"], ["0:Test:2"])
        self.assertEqual(report["observed_us"]["b"]["Test"], {"3": 50})
        self.assertEqual(expand.plan([self.row], sweeps, {}, 1)["missing"], {"Test": [2, 4]})
        self.assertEqual(expand.plan([self.row], [], {"Test": [3]})["windows"], 0)

    def test_repeated_sweeps_of_one_image_merge(self):
        sweeps = [("a", {"Test": _slot({2: 40, 3: 51, 4: 50})}),
                  ("a", {"Test": _slot({2: 52, 3: 51, 4: 40})}),
                  ("a", {"Test": _slot({2: 50, 3: 40, 4: 30})})]
        report = expand.plan([self.row], sweeps, {})
        self.assertEqual(report["targets"], {"a": {"Test": [2, 3]}})
        self.assertEqual(report["observed_us"], {"a": {"Test": {"2": 52, "3": 51}}})
        self.assertEqual(report["missing"], {"Test": [2]})
        sweeps = [("a", {"Test": _slot({2: 40, 3: 51})}), ("a", {"Test": _slot({2: 60, 3: 55})})]
        for order in (sweeps, sweeps[::-1]):
            report = expand.plan([self.row], order, {})
            self.assertEqual(report["targets"], {"a": {"Test": [2, 3]}})
            self.assertEqual(report["observed_us"], {"a": {"Test": {"2": 60, "3": 55}}})

    def test_rejects_bad_anchors_frames_and_segments(self):
        for queue in ({"Test": [1]}, {"Test": [5]}, {"Unknown": [2]}):
            with self.assertRaises(ValueError):
                expand.plan([self.row], [], queue)
        for slot in (_slot({2: 1, 4: 1}), replace(_slot({2: 1}), segment=1)):
            with self.assertRaises(ValueError):
                expand.plan([self.row], [("a", {"Test": slot})], {})

    def test_reused_build_receipts_must_match(self):
        stored = dict(boards=[{"log": "A"}], capture_source="src", image={"hex": "a", "elf": "x"},
                      frames=2, passed=False, segment=0, rpm=480)
        capture = dict(stored, image={"hex": "a", "elf": "y"})
        with patch.object(expand.lc, "read_json", return_value=stored), patch.object(
                expand.lcap, "verified_sweep", return_value=(capture, {})):
            self.assertEqual(expand._sweep(Path("."), []), ("a", {}))
            capture["boards"] = [{"log": "B"}]
            with self.assertRaisesRegex(ValueError, "different certificate"):
                expand._sweep(Path("."), [])


class CommandTests(TempDirCase):
    def test_generate_reports_trace_capture_errors(self):
        message = "install unicorn>=2.1"
        with (patch.object(expand, "_run", side_effect=expand.at.TraceCaptureError(message)),
              contextlib.redirect_stderr(io.StringIO()) as errors, self.assertRaises(SystemExit) as exit_code):
            expand.main(["generate", "--library", "lib", "--out", "out", "--queue", "queue.json"])
        self.assertEqual(exit_code.exception.code, 2)
        self.assertIn(message, errors.getvalue())

    def test_verify_reports_a_missing_library(self):
        with contextlib.redirect_stderr(io.StringIO()) as errors, self.assertRaises(SystemExit) as exit_code:
            expand.main(["verify", "--library", str(self.root / "missing")])
        self.assertEqual(exit_code.exception.code, 2)
        self.assertIn(expand.AUDIT_STAMP, errors.getvalue())

    def test_publish_rejects_malformed_inputs_before_copying_firmware(self):
        library, out = self.root / "library", self.root / "out"
        queue, observations = self.root / "queue.json", self.root / "observations.json"
        expand._write(library / expand.MANIFEST, {"playlist": ["Test"]})
        row = dict(effect="Test", live_frames={"2": 15}, certified_frames=[])
        for frames, hashes, message in (
            (["Test"], {}, "queue.json: expected top-level JSON object"),
            ({"Test": 5}, {}, "queued frames must be lists"),
            ({"Test": [[]]}, {}, "queued frames must be integers"),
            ({"Test": [2]}, [], "observations.json: expected top-level JSON object"),
        ):
            expand._write(queue, frames)
            expand._write(observations, hashes)
            with (self.subTest(message=message), patch.object(expand, "_library", return_value=([row], "elf")),
                  contextlib.redirect_stderr(io.StringIO()) as errors):
                with self.assertRaises(SystemExit) as exit_code:
                    expand.main(["publish", "--library", str(library), "--out", str(out),
                                 "--queue", str(queue), "--observations", str(observations)])
                self.assertEqual(exit_code.exception.code, 2)
                self.assertIn(message, errors.getvalue())
                self.assertFalse(out.exists())

    def test_options_an_action_does_not_use_are_refused(self):
        plan = ["--library", "lib", "--out", "out", "--queue", "queue.json"]
        for argv, message in (
            (["verify", "--library", "lib", "--out", "out"], "unrecognized arguments: --out"),
            (["plan", *plan, "--jobs", "2"], "unrecognized arguments: --jobs"),
            (["generate", *plan, "--observations", "hashes.json"], "unrecognized arguments: --observations"),
            (["generate", *plan, "--wait-seconds", "1"], "unrecognized arguments: --wait-seconds"),
            (["publish", *plan, "--jobs", "2"], "unrecognized arguments: --jobs"),
            (["plan", *plan, "--band-us", "5"], "--band-us needs --sweep"),
            (["plan", *plan[:4]], "at least one --sweep or --queue"),
        ):
            error = io.StringIO()
            with (self.subTest(argv=argv), contextlib.redirect_stderr(error),
                  patch.object(expand, "_library", side_effect=AssertionError("ran"))):
                with self.assertRaises(SystemExit):
                    expand.main(argv)
                self.assertIn(message, error.getvalue())


class PublicationTests(TempDirCase):
    def setUp(self):
        super().setUp()
        self.out = self.root / "child"
        self.root = self.root / "parent"
        self.effect = "Test"
        expand._write(self.root / "inputs/firmware.elf", {})
        expand._write(self.root / "inputs/manifest.json", {"playlist": ["Test"]})
        self.elf = file_digest(self.root / "inputs/firmware.elf")
        self.device = "a" * 64
        self.obs = {"Test": dict(source="teensy40_hardware", frames={"3": {"render_hash": self.device}})}
        expand._write(self.root / "Test.device.json", {"2": "b" * 64, "4": "c" * 64})
        self.trace = self.root / "traces/Test.json.gz"
        self.trace.parent.mkdir()
        original = expand.lr.TraceRecord(
            diagnostic_image_sha256=self.elf, workload_id="Test:s0", evidence_level="ordered",
            sampling_method="unicorn_cortex_m7_block", rate_hz=600_000_000,
            lost_events=expand.lr.LostEvents(), symbols=("a", "b"), spans=(), device_validated=True,
            has_device_observation=True, windows=tuple(expand.lr.FrameTraceWindow(
                f, (expand.lr.ByteRun("a", 0, 4), expand.lr.ByteRun("b", 2, 2)),
                anchor_us=t, phase="live") for f, t in [(2, 10), (4, 30)]))
        with gzip.open(self.trace, "wb") as stream:
            stream.write(expand._encode(original.to_dict()))
        compact.ensure_compact_trace(self.trace, self.root / "compact")
        self.row = dict(effect="Test", workload_id="Test:s0", trace_path=str(self.trace),
                        live_frames={"2": 10, "3": 20, "4": 30, "5": 13},
                        certified_frames=[2, 4], untraced_anchor_peak_us=20)
        self.report = expand.plan([self.row], [], {"Test": [3]})
        self.audit_parent()
        folder = self.out / "raw/Test"
        folder.mkdir(parents=True)
        self.blob = folder / "3.bin.gz"
        with gzip.open(self.blob, "wb") as stream:
            stream.write(struct.pack("<16I", 0, 2, 4, 1, 1, 0, 8, 1, 2, 0, 4, 1, 3, 6, 2, 3))
        expand._write(folder / "3.json", dict(workload="Test", elf=self.elf, frame=3, hash=self.device,
                                             tracer=expand._tracer_digest(self.root),
                                             blob=file_digest(self.blob), runs=4,
                                             selectors=["b", "veneer:x", "itcm:y", "c"]))

    def audit_parent(self):
        names = [path.relative_to(self.root).as_posix() for path in (self.root / "compact").glob("*.meta.json")]
        expand._write(self.root / "audit-stamp.json", {"inputs": dict.fromkeys(names, "")})

    def publish(self):
        return expand.publish(self.root, self.out, [self.row], self.elf, self.report, self.obs)

    def test_stream_round_trip_and_followup(self):
        original = file_digest(self.trace)
        self.assertEqual(self.publish()["windows"], 3)
        rows, elf = expand._library(self.out, full=True)
        self.assertEqual(elf, self.elf)
        self.assertEqual(rows[0]["certified_frames"], [2, 3, 4])
        self.assertEqual(rows[0]["untraced_anchor_peak_us"], 13)
        self.assertEqual(file_digest(self.trace), original)
        self.assertFalse(expand.plan(rows, [], {"Test": [3]})["missing"])
        path = Path(rows[0]["trace_path"])
        loaded = expand.lr.TraceRecord.from_dict(expand.at.read_trace_json(path))
        self.assertTrue(loaded.device_validated)
        self.assertEqual([w.anchor_us for w in loaded.windows], [10, 20, 30])
        self.assertEqual([run.selector for run in loaded.windows[1].runs], ["b", "veneer:x", "itcm:y", "c"])
        meta = compact.ensure_compact_trace(path, self.out / "compact")
        rebuilt = compact.ensure_compact_trace(path, self.out / "fresh")
        self.assertEqual(meta.selectors, rebuilt.selectors)
        self.assertEqual(meta.windows, rebuilt.windows)
        self.assertCountEqual(meta.edges, rebuilt.edges)
        self.assertEqual(dict(((a, b), n) for a, b, n in meta.edges), {("a", "b"): 2, ("b", "c"): 1})
        ref = lref.build_reference_zones(
            {"hot": ["a", "b", "c"], "warm": [], "cold": []},
            dict.fromkeys("abc", 32), dict.fromkeys("abc", 32),
        )
        inline = ls._extract_trace_edges(ref, [ls.SearchWorkload("Test:s0", "Test", trace=loaded)])
        self.assertEqual(inline, {
            (ref.key_by_selector[a], ref.key_by_selector[b]): n for a, b, n in meta.edges
        })
        self.assertEqual(meta.runs_bin_path.read_bytes(), rebuilt.runs_bin_path.read_bytes())
        meta.runs_bin_path.write_bytes(b"changed")
        with self.assertRaisesRegex(ValueError, "changed audit input"):
            expand._library(self.out, full=True)

    def test_parent_requires_current_compact_schema(self):
        meta, _ = expand._audited_compact(self.root, "Test")
        expand._write(meta, dict(expand.lc.read_json(meta), schema=compact.COMPACT_TRACE_SCHEMA - 1))
        with self.assertRaisesRegex(ValueError, "uncertified parent"):
            self.publish()

    def test_audited_parent_is_reused_without_rebuilding(self):
        meta, binary = expand._audited_compact(self.root, "Test")
        folder = meta.parent
        meta.rename(folder / "Test_0123456789abcdef.meta.json")
        binary.rename(folder / "Test_0123456789abcdef.runs.bin")
        self.audit_parent()
        meta.write_bytes(b"")
        with patch.object(expand.at, "read_trace_json", side_effect=AssertionError("rebuilt compact trace")):
            self.assertEqual(self.publish()["windows"], 3)
        self.assertEqual(expand._library(self.out, full=True)[0][0]["certified_frames"], [2, 3, 4])

    def test_missing_inputs_leave_index_unpublished(self):
        (self.out / "raw/Test/3.json").unlink()
        with self.assertRaisesRegex(ValueError, "missing generated windows"):
            self.publish()
        self.assertFalse((self.out / "traces_index.json").exists())

    def test_frames_finished_during_publication_beat_the_deadline(self):
        rows = [dict(effect="Late"), dict(effect="Ready")]
        window = self.out / "raw/Late/3.json"
        with patch.object(expand, "time") as clock:
            clock.monotonic.return_value = 0
            ready = expand._ready_effects(rows, {"Late": [3]}, self.out, 10)
            self.assertEqual(next(ready), (rows[1], []))
            expand._write(window, {})
            clock.monotonic.return_value = 11
            self.assertEqual(list(ready), [(rows[0], [3])])
            clock.sleep.assert_not_called()

            window.unlink()
            expired = expand._ready_effects(rows, {"Late": [3]}, self.out, 0)
            next(expired)
            with self.assertRaisesRegex(ValueError, "missing generated windows: Late"):
                next(expired)

    def test_second_expansion_reuses_parent_without_mutation(self):
        self.publish()
        rows, elf = expand._library(self.out, full=True)
        second = self.out.parent / "second"
        plan = expand.plan(rows, [], {"Test": [3]})
        result = expand.publish(self.out, second, rows, elf, plan, {})
        self.assertEqual(result["added"], 0)
        self.assertEqual(result["ordered_runs"], 8)
        self.assertEqual(expand._library(second, full=True)[0][0]["certified_frames"], [2, 3, 4])
        self.assertEqual(expand._library(self.out, full=True)[0], rows)
        with self.assertRaisesRegex(ValueError, "fresh output"):
            self.publish()

    def test_pending_and_corrupt_do_not_publish(self):
        for case in ("invalid", "missing", "wrong", "drift"):
            with self.subTest(case=case):
                self.obs["Test"] = dict(source="teensy40_hardware", frames={"3": {"render_hash": self.device}})
                if case == "invalid":
                    self.obs["Test"]["source"] = "emulator"
                if case == "missing":
                    self.obs["Test"]["frames"] = {}
                if case == "wrong":
                    self.obs["Test"]["frames"]["3"]["render_hash"] = "b" * 64
                if case == "drift":
                    self.obs["Test"]["frames"]["2"] = {"render_hash": "d" * 64}
                with self.assertRaises(ValueError):
                    self.publish()
                self.assertFalse((self.out / "traces_index.json").exists())

    def test_resume_requires_same_image_and_intact_stream(self):
        with patch.object(expand, "_Spool") as tracer:
            self.assertEqual(expand._generate(self.root, self.out, "Test", [3], self.elf), ("Test", []))
            tracer.assert_not_called()
        with self.assertRaises(ValueError):
            expand._record(self.out, "Test", 3, "different", expand._tracer_digest(self.root))
        self.blob.write_bytes(b"bad")
        with self.assertRaises(ValueError):
            self.publish()
        self.assertFalse((self.out / "traces_index.json").exists())

    def test_command_line_publishes_and_verifies(self):
        self.publish()
        queue, child = self.out.parent / "queue.json", self.out.parent / "child-of-child"
        expand._write(queue, {"Test": [3]})
        shared = ["--library", str(self.out), "--out", str(child), "--queue", str(queue)]
        with contextlib.redirect_stdout(io.StringIO()):
            expand.main(["plan", *shared])
            expand.main(["publish", *shared, "--wait-seconds", "0"])
            expand.main(["verify", "--library", str(child)])
        self.assertEqual(expand.lc.read_json(child / "requests.json")["windows"], 0)
        self.assertTrue((child / "traces_index.json").is_file())

    def test_resume_and_publication_require_one_tracer(self):
        frame = self.out / "raw/Test/3.json"
        current = expand.lc.read_json(frame)
        digest = expand.lc.file_digest
        unmarked = {key: value for key, value in current.items() if key != "tracer"}
        for case in ("unicorn", "armv7m_trace.py", "layout_compact.py", "layout_trace_expand.py",
                     "manifest", "unmarked"):
            with self.subTest(case=case), contextlib.ExitStack() as patches:
                if case == "unicorn":
                    patches.enter_context(patch.object(expand.lp, "unicorn_identity", return_value="unicorn 0"))
                if case.endswith(".py"):
                    patches.enter_context(patch.object(expand.lc, "file_digest", side_effect=lambda path, name=case: (
                        "f" * 64 if path.name == name else digest(path))))
                if case == "manifest":
                    expand._write(self.root / "inputs/manifest.json", {"playlist": ["Test"], "gates": {}})
                if case == "unmarked":
                    expand._write(self.root / "inputs/manifest.json", {"playlist": ["Test"]})
                    expand._write(frame, unmarked)
                with self.assertRaisesRegex(ValueError, "another tracer"):
                    expand._generate(self.root, self.out, "Test", [3], self.elf)
                with self.assertRaisesRegex(ValueError, "another tracer"):
                    self.publish()
        self.assertFalse((self.out / "traces_index.json").exists())


if __name__ == "__main__":
    unittest.main()
