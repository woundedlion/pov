# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Regression tests for paired offline optimizer experiments."""

from __future__ import annotations

from argparse import Namespace
import contextlib
import gzip
import io
import os
from pathlib import Path
import sys
import unittest
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from fixtures import TempDirCase
import layout_benchmark as bench
import layout_search as ls


def arm(variant, scores, target_s=None):
    """Create five independent warmed trials, including explicit failures."""
    return [dict(seed=i, variant=variant, cache="warm", historical=True, target_s=target_s,
                 score=s, failure=None if s is not None else "timeout", elite_supplied=False)
            for i, s in enumerate(scores, 1)]


class PairedBenchmarkTests(TempDirCase):
    """Require equal-time progress and a fixed denominator for comparisons."""

    def test_report_publication(self):
        """Publishing a report preserves unrelated files and rejects nonfinite scores."""
        path = self.root / "report.json"
        other = path.with_suffix(".tmp")
        other.write_bytes(b"other")
        bench.write(path, {"score": 42})
        self.assertEqual(other.read_bytes(), b"other")
        with self.assertRaises(ValueError):
            bench.write(path, {"score": float("nan")})
        self.assertEqual(bench.lc.read_json(path), {"score": 42})

    def test_order_and_failures(self):
        """Alternating paired trials cannot cherry-pick successful runs."""
        order = bench.schedule(("local", "population"))
        self.assertEqual(order[:4], [(1, "local"), (1, "population"),
                                     (2, "population"), (2, "local")])
        control = arm("local", [4] * 5)
        candidate = arm("population", [5, 5, 4, None, 3])
        report = bench.compare(control, candidate)
        self.assertEqual(report["retain"], "fail")
        self.assertEqual((report["wins"], report["ties"], report["losses"], report["failed_pairs"]),
                         (2, 1, 1, 1))
        candidate[-1]["score"] = 5
        self.assertEqual(bench.compare(control, candidate)["retain"], "pass")
        candidate[-1]["fallbacks"] = ["equal_to_seed"]
        self.assertEqual(bench.compare(control, candidate)["retain"], "pass")
        candidate[-1]["fallbacks"].append("absent_library")
        self.assertEqual(bench.compare(control, candidate)["retain"], "unverified")
        self.assertEqual(bench.compare(control, candidate[:-1])["retain"], "unverified")

    def test_time_to_target(self):
        """The speed gate needs every target time and a nonregressing median."""
        control = arm("lahc", [10] * 5, 100)
        trial = arm("global-lahc", [10] * 5, 90)
        self.assertEqual(bench.compare(control, trial)["retain"], "pass")
        slow = arm("global-lahc", [10] * 5, 90.01)
        self.assertEqual(bench.compare(control, slow)["retain"], "fail")
        worse = arm("global-lahc", [9, 10, 9, 10, 9], 80)
        self.assertEqual(bench.compare(control, worse)["retain"], "fail")
        trial[0]["target_s"] = None
        self.assertEqual(bench.compare(control, trial)["retain"], "fail")

    def test_blind_rediscovery(self):
        """Neither pilot arms nor elite descendants can count as rediscovery."""
        blind = arm("population", [417.4211, 418, 418, 417, 415])
        pilot = arm("pilot", [419] * 5)
        variants = ("population", "pilot")
        report = bench.summarize(blind + pilot, variants)
        self.assertEqual(report["rediscovery"]["seeds"], [1, 2, 3])
        self.assertEqual(report["rediscovery"]["status"], "pass")
        blind[1]["elite_supplied"] = True
        self.assertEqual(bench.summarize(blind + pilot, variants)["rediscovery"]["status"], "fail")
        blind[1]["historical"] = False
        self.assertEqual(bench.summarize(blind, variants)["rediscovery"]["status"], "unverified")

    def test_exact_variants_are_compared_with_the_searches_they_refine(self):
        variants = ("population", "population-exact", "population-global", "population-global-exact")
        self.assertLessEqual(set(variants), set(bench.VARIANTS))
        report = bench.summarize([], variants)
        self.assertLessEqual({"population-exact vs population", "population-global-exact vs population-global"},
                             set(report["comparisons"]))

    def test_archive_requires_fixed_selectors_and_distinct_recipes(self):
        """A different selector ordering invalidates the color distance."""
        events = []
        for i in range(16):
            events.append(dict(event="proposal", proposal_id=i, canonical_key=str(i),
                               active_keys_digest="fixed", active_colors=[i, 0, 0, 0],
                               batch=i // 8, start_id=i % 4))
            events.append(dict(event="complete", proposal_id=i, elapsed_s=i + 1,
                               exact=dict(score=i, admissible=i != 7)))
        report = bench.attribution(events, 7)
        self.assertEqual(report["first_pass_score"], 6)
        self.assertEqual(report["target_s"], 9)
        self.assertEqual(report["diversity"]["status"], "pass")
        self.assertEqual(report["diversity"]["median_distance"], 0.25)
        events[0]["active_keys_digest"] = "disjoint"
        self.assertIsNone(bench.diversity(events)["median_distance"])
        events[0]["canonical_key"] = events[2]["canonical_key"]
        self.assertEqual(bench.diversity(events)["status"], "fail")
        events[0]["origin"] = "elite"
        self.assertTrue(bench.attribution(events, None)["elite_supplied"])

    def test_process_tree_sampling(self):
        """Sample aggregate process memory and keep a raw timing series."""
        path = self.root / "run.log"
        process = mock.Mock()
        process.memory_info.return_value.rss = 100
        child = mock.Mock()
        child.memory_info.return_value.rss = 75
        process.children.return_value = [child]
        module = mock.Mock()
        module.Process.return_value = process
        with mock.patch.dict(sys.modules, {"psutil": module}), \
                mock.patch.object(bench.subprocess, "Popen") as launch:
            worker = launch.return_value.__enter__.return_value
            worker.poll.side_effect = [None, 0, 0]
            worker.returncode = 0
            measured = bench.measure(["solver"], path)
        self.assertEqual(measured["returncode"], 0)
        self.assertFalse(measured["timeout"])
        samples = bench.lc.read_json(path.with_suffix(".rss.json"))["time_s_and_rss_bytes"]
        self.assertEqual(samples[0][1], 175)
        self.assertTrue(process.children.call_args.kwargs["recursive"])

    def test_manifest_commits_to_predecessor_and_frames(self):
        """Changing a warmup without changing the frame must invalidate the manifest."""
        args = Namespace(output_dir=self.root, indexed_replay=False, target_score=None, pilot=None)
        trace = {"windows": [{"frame": 44}]}
        workload = {"workload_id": "w", "trace": trace, "warmup_lines": [1]}
        before, _ = bench.freeze({"workloads": [workload]}, args, ("seed",))
        workload["warmup_lines"] = [2]
        after, _ = bench.freeze({"workloads": [workload]}, args, ("seed",))
        self.assertEqual(before["frames"]["w"]["frames"], [44])
        self.assertNotEqual(before["frames"]["w"]["warmup_digest"],
                            after["frames"]["w"]["warmup_digest"])
        with self.assertRaisesRegex(ValueError, "duplicate"):
            bench.freeze({"workloads": [workload, workload]}, args, ("seed",))

    def test_input_cannot_give_a_value_that_the_campaign_sets(self):
        source, out = self.root / "search.json", self.root / "campaign"
        for name, change in (("shortlist_size", {"shortlist_size": 8}), ("seeds", {"seeds": [7]}),
                             ("budgets.time_limit_s", {"budgets": {"time_limit_s": 30}})):
            bench.write(source, {"workloads": [{"workload_id": "w"}], **change})
            with self.subTest(name), contextlib.redirect_stderr(io.StringIO()) as err, \
                    self.assertRaises(SystemExit):
                bench.main(["--input", str(source), "--output-dir", str(out)])
            self.assertIn(f"the campaign sets {name} to", err.getvalue())
            self.assertFalse(out.exists())

    def test_cold_search_refuses_a_step_budget_before_freezing_inputs(self):
        source, out = self.root / "search.json", self.root / "campaign"
        bench.write(source, {"workloads": [{"workload_id": "w"}], "budgets": {"max_steps_per_seed": 3}})
        with contextlib.redirect_stderr(io.StringIO()) as err, self.assertRaises(SystemExit):
            bench.main(["--input", str(source), "--output-dir", str(out)])
        self.assertIn("budgets.max_steps_per_seed", err.getvalue())
        self.assertFalse(out.exists())

    def test_unusable_native_library_is_refused(self):
        source, out = self.root / "search.json", self.root / "campaign"
        bench.write(source, {"workloads": [{"workload_id": "w"}]})
        library = {bench.layout_native.LIBRARY_ENV: str(self.root / "absent.dll")}
        with mock.patch.dict(os.environ, library), contextlib.redirect_stderr(io.StringIO()) as err, \
                self.assertRaises(SystemExit):
            bench.main(["--input", str(source), "--output-dir", str(out)])
        self.assertIn("does not name a compatible library", err.getvalue())
        self.assertFalse(out.exists())

    def test_bad_campaign_files_fail_before_creating_output(self):
        source, out = self.root / "search.json", self.root / "campaign"
        for spec in (None, [], {"workloads": [{"workload_id": "w"}],
                                "manifest": str(self.root / "missing.json")}):
            if spec is not None:
                bench.write(source, spec)
            with self.subTest(spec=spec), contextlib.redirect_stderr(io.StringIO()) as err, \
                    self.assertRaises(SystemExit) as raised:
                bench.main(["--input", str(source), "--output-dir", str(out)])
            self.assertEqual(raised.exception.code, 2)
            self.assertNotIn("Traceback", err.getvalue())
            self.assertFalse(out.exists())

    def test_failed_freeze_allows_retry_in_the_same_directory(self):
        source, out = self.root / "search.json", self.root / "campaign"
        opts = ["--input", str(source), "--output-dir", str(out)]
        workload = {"workload_id": "w"}
        bench.write(source, {"workloads": [workload, workload]})
        with contextlib.redirect_stderr(io.StringIO()) as err, self.assertRaises(SystemExit) as raised:
            bench.main(opts)
        self.assertEqual(raised.exception.code, 2)
        self.assertIn("duplicate workload", err.getvalue())
        self.assertFalse(out.exists())
        bench.write(source, {"workloads": [workload]})
        with mock.patch.object(bench, "run", side_effect=InterruptedError), \
                self.assertRaises(InterruptedError):
            bench.main(opts)
        self.assertTrue((out / "manifest.json").exists())

    def test_campaign_freezes_search_dependencies(self):
        """Editing the flash ceiling during a trial invalidates the frozen search."""
        source = self.root / "search.json"
        bench.write(source, {"workloads": [{"workload_id": "w"}]})
        for name in bench.CAMPAIGN_CODE:
            (self.root / name).touch()
        self.assertTrue(set(ls.SEARCH_CODE).issubset(bench.CAMPAIGN_CODE))
        budget = self.root / "teensy_budgets.json"
        out = self.root / "campaign"

        def edit_budget(*args):
            budget.write_bytes(b"{}")
            return {"variant": "seed", "cache": "cold", "failure": None}

        with mock.patch.object(bench.lc, "TOOLS_DIR", self.root), \
                mock.patch.object(bench, "run", side_effect=edit_budget):
            before = bench.lc.code_digest(bench.CAMPAIGN_CODE)
            with self.assertRaisesRegex(ValueError, "frozen inputs changed"):
                bench.main(["--input", str(source), "--output-dir", str(out), "--variants", "seed"])
            self.assertEqual(bench.lc.read_json(out / "manifest.json")["code"], before)
            self.assertNotEqual(bench.lc.code_digest(bench.CAMPAIGN_CODE), before)

    def test_campaign_freezes_a_manifest_given_as_a_path(self):
        """The frozen input holds the manifest, not a path to it."""
        manifest = {"playlist": ["w"]}
        bench.write(self.root / "image.json", manifest)
        bench.write(self.root / "search.json", {"workloads": [{"workload_id": "w"}],
                                                "manifest": str(self.root / "image.json")})
        with mock.patch.object(bench, "run", side_effect=InterruptedError), \
                self.assertRaises(InterruptedError):
            bench.main(["--input", str(self.root / "search.json"), "--output-dir", str(self.root / "out"),
                        "--variants", "seed"])
        self.assertEqual(bench.lc.read_json(self.root / "out" / "input.json")["manifest"], manifest)

    def test_rebuilding_an_input_object_changes_the_manifest(self):
        args = Namespace(output_dir=self.root, indexed_replay=False, target_score=None, pilot=None)
        (self.root / "firmware.map").write_text(
            "Linker script and memory map\n\n.text.code\n"
            " .text.hot.draw  0x60001000  0x20 src/A.o\n .text  0x60002000  0x10 lib/libm.a(s_sin.o)\n",
            encoding="utf-8")
        objects = [self.root / "src" / "A.o", self.root / "lib" / "libm.a"]
        for path in objects:
            path.parent.mkdir()
            path.write_bytes(b"built")
        spec = {"workloads": [], "map": str(self.root / "firmware.map"), "root": str(self.root)}
        before, _ = bench.freeze(spec, args, ("seed",))
        objects[0].write_bytes(b"rebuilt")
        after, _ = bench.freeze(spec, args, ("seed",))
        changed = {path for path in before["digests"] if before["digests"][path] != after["digests"][path]}
        self.assertEqual(changed, {str(objects[0].resolve())})
        self.assertIn(str(objects[1].resolve()), after["digests"])

    def test_freeze_reads_frames_from_gzip_trace(self):
        args = Namespace(output_dir=self.root, indexed_replay=False, target_score=None, pilot=None)
        trace = self.root / "trace.json.gz"
        trace.write_bytes(gzip.compress(b'{"windows": [{"frame": 44}, {"frame": 81}]}'))
        workload = {"workload_id": "w", "trace": str(trace)}
        manifest, _ = bench.freeze({"workloads": [workload]}, args, ("seed",))
        self.assertEqual(manifest["frames"]["w"]["frames"], [44, 81])

    def test_campaign_detects_a_restored_modification_time(self):
        """A same-size edit with its old timestamp invalidates the campaign; hard links do not."""
        trace, source = self.root / "trace.json", self.root / "search.json"
        bench.write(trace, {"windows": [{"frame": 44}]})
        bench.write(source, {"workloads": [{"workload_id": "w", "trace": str(trace)}]})

        def trial(args, *rest):
            (args.output_dir / "link").hardlink_to(args.output_dir / "compact" / "runs.bin")
            if edit:
                st = trace.stat()
                trace.write_bytes(trace.read_bytes().replace(b"44", b"45"))
                os.utime(trace, ns=(st.st_atime_ns, st.st_mtime_ns))
            return {"variant": "seed", "cache": rest[-1], "failure": None}

        def freeze(spec, args, variants, original=bench.freeze):
            (args.output_dir / "compact").mkdir()
            (args.output_dir / "compact" / "runs.bin").write_bytes(b"runs")
            return original(spec, args, variants)

        for edit in (False, True):
            command = ["--input", str(source), "--output-dir", str(self.root / str(edit)), "--variants", "seed"]
            with self.subTest(edit=edit), mock.patch.object(bench, "schedule", return_value=[]), \
                    mock.patch.object(bench, "run", side_effect=trial), \
                    mock.patch.object(bench, "summarize", return_value={}), \
                    mock.patch.object(bench, "freeze", side_effect=freeze):
                if edit:
                    with self.assertRaisesRegex(ValueError, "frozen inputs changed"):
                        bench.main(command)
                else:
                    self.assertEqual(bench.main(command), 0)

    def test_solver_may_overshoot_its_deadline_within_the_budget(self):
        """Stopping just after the solver limit passes the total CP-SAT budget."""
        args = Namespace(output_dir=self.root, indexed_replay=False, target_score=None, pilot=None)
        workload = {"workload_id": "w", "trace": {"windows": [{"frame": 44}]}}
        manifest, workloads = bench.freeze({"workloads": [workload]}, args, ("global",))
        telemetry = mock.Mock()

        def search(command, log):
            """Expire the solver at the limit it was given."""
            limit = float(command[command.index("--cpsat-time-limit-s") + 1])
            telemetry.read_events.return_value = [
                {"event": "complete", "proposal_id": "reference"},
                {"event": "cp_sat", "duration_s": limit + overshoot},
            ]
            (log.parent / "candidates.jsonl").touch()
            return dict(returncode=0, timeout=False, peak_rss=None, elapsed_s=1)

        with mock.patch.dict(sys.modules, {"layout_telemetry": telemetry}), \
                mock.patch.object(bench, "measure", side_effect=search), \
                mock.patch.object(bench, "result"):
            for seed, (overshoot, expected, failure) in enumerate((
                (1, "pass", None), (manifest["cp_s"], "fail", "CP-SAT budget exceeded"),
            )):
                data = bench.run(args, manifest, workloads, "global", seed, "warm")
                self.assertEqual((data["cp_gate"], data["failure"]), (expected, failure))

    def test_runner_isolates_caches_and_records_evidence(self):
        """Only the graph propagates from the cold seed to fresh search directories."""
        out = self.root / "campaign"
        source = self.root / "search.json"
        bench.write(source, {"workloads": [{"workload_id": "w", "warmup_lines": [8]}]})
        calls = []

        def search(command, log):
            """Emit Stage 4 artifacts in the same directory as the raw log."""
            calls.append(command)
            self.assertTrue((out / "manifest.json").exists())
            directory = log.parent
            graph = directory / "cache" / "trg" / "graph"
            if len(calls) == 1:
                graph.parent.mkdir(parents=True)
                graph.write_bytes(b"cache")
                (directory / "search_checkpoint.json").write_bytes(b"scores")
                (directory / "cache" / "search").mkdir()
            else:
                self.assertEqual(graph.read_bytes(), b"cache")
                self.assertFalse((directory / "cache" / "search").exists())
                self.assertFalse((directory / "search_checkpoint.json").exists())
            seed = int(command[command.index("--seeds") + 1])
            checks = {"trg_hits": int(len(calls) > 1), "frontier": {
                "opportunities": {"id": {"w": {"aggregate_gap_refills": 7}}}}}
            bench.write(directory / "trial_record.json", {
                "static_checks": checks, "model": {}, "parent_layout_sha256": "layout",
                "workload_floors": {}, "seeds": [seed], "solver_version": "version",
            })
            bench.write(directory / "search_report.json", {
                "shortlist_ids": ["id"], "ranking": {"ranked": [
                    {"candidate_id": "id", "admissible": True, "held_for_direct_measurement": False,
                     "workload_u_us": {"w": 59_000}},
                ]},
            })
            return dict(returncode=0, timeout=False, peak_rss=None, elapsed_s=1)

        opts = ["--input", str(source), "--output-dir", str(out), "--variants", "seed"]
        with mock.patch.dict(sys.modules, {"layout_telemetry": mock.Mock()}), \
                mock.patch.object(bench, "measure", side_effect=search):
            self.assertEqual(bench.main(opts), 0)
            with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit) as raised:
                bench.main(opts)
            self.assertEqual(raised.exception.code, 2)
        report = bench.lc.read_json(out / "report.json")
        self.assertEqual(len(calls), 6)
        self.assertEqual(report["summary"]["seed"]["completed"], 5)
        self.assertEqual(report["runs"][1]["memory_gate"], "unverified")
        self.assertEqual(report["runs"][1]["excess_refills"], 7)
        self.assertEqual(report["rediscovery"]["status"], "unverified")
        spec = bench.lc.read_json(out / "input.json")
        manifest = bench.lc.read_json(out / "manifest.json")
        self.assertEqual(spec["shortlist_size"], 4)
        self.assertEqual(manifest["time_s"], bench.TIME_LIMIT)
        self.assertLess(spec["budgets"]["time_limit_s"], manifest["time_s"])
        self.assertEqual(spec["budgets"]["time_limit_s"], manifest["search_time_s"])


if __name__ == "__main__":
    unittest.main()
