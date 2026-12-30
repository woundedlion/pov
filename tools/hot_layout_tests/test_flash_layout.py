# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Tests for the flash layout command line."""

from __future__ import annotations

from argparse import Namespace
from contextlib import contextmanager, redirect_stderr, redirect_stdout
from dataclasses import replace
import hashlib
import io
import json
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
import armv7m_trace as at  # noqa: E402
from fixtures import (  # noqa: E402
    TempDirCase, conflict_trace, conflict_zones, make_trace, pack_thumb16, two_effect_policy,
    write_capture, write_sweep_dir,
)
import flash_layout as fl_cli  # noqa: E402
import hot_layout as hl  # noqa: E402
import layout_cache as lc  # noqa: E402
import layout_measured  # noqa: E402
import layout_model as lm  # noqa: E402
import layout_neighborhood  # noqa: E402
import layout_qualify as lq  # noqa: E402
import layout_records as lr  # noqa: E402
import layout_reference as lref  # noqa: E402
import layout_search as ls  # noqa: E402


def one_input_manifest(base: int, code: bytes) -> dict:
    """Return the manifest of an image whose only flash input holds `code` at `base`."""
    digest = hashlib.sha256(code).hexdigest()
    return {
        "schema": 1, "regions": {hl.FLASH_OUTPUT: [base, 32, digest]}, "veneers": {},
        "inputs": {"a": {"address": base, "size": len(code), "sha256": digest}},
    }


class FlashLayoutCliTests(TempDirCase):
    def _write_log(self, name: str, hex_sha: str, draw0: int, draw1: int, *, segment: int = 0) -> Path:
        payload = (
            f"profile selected index=0 segment={segment} role=standalone rows=2 rpm=480\n"
            "build idx=0 build=50 window=50 budget=100 margin=50 us\n"
            f"ft {draw0} 2\n"
            "build idx=1 build=40 window=50 budget=100 margin=50 us\n"
            f"ft {draw1} 2\n"
            "build idx=0 build=50 window=50 budget=100 margin=50 us\n"
        )
        return write_capture(self.root / name, payload, hex_sha256=hex_sha, serial="SER-1")

    def replay(self, spec: dict) -> dict:
        return self._decision("replay", spec)

    def test_replay_floors_sum_independent_windows(self) -> None:
        placement = {s: [0x60010000 + i * hl.CACHE_WAY_BYTES, 32] for i, s in enumerate("abc")}
        runs = tuple(lr.ByteRun(s, 0, 32, 1, address) for s, (address, _) in placement.items())
        trace = make_trace("ForkFest", runs, anchor_us=55_000.0)
        window = trace.windows[0]
        trace = replace(trace, windows=(window, replace(window, frame=window.frame + 1)))
        report = self.replay({
            "reference": placement,
            "workloads": [{"workload_id": trace.workload_id, "trace": trace.to_dict()}],
        })
        floor = report["floors"][trace.workload_id]
        self.assertEqual(floor["two_way_refills"], 6)
        self.assertEqual(floor["optimal_refills"], 6)
        self.assertEqual(floor["fa_lru_refills"], 6)
        self.assertEqual(floor["refills_above_floor"], 0)
        self.assertEqual(floor["recoverable_us"], 0)

    def test_validate_and_replay_round_trip_compressed_traces(self) -> None:
        trace = make_trace("ForkFest", (lr.ByteRun("a", 0, 32, 1, 0x60010000),), anchor_us=55_000.0)
        path = self.root / "trace.json.gz"
        at.write_trace_json(path, trace.to_dict())
        spec = self.root / "validate.json"
        spec.write_text(json.dumps({
            "mode": "validate",
            "trace": str(path),
            "device_observation": {"frame_step_counts": {"2": 1}},
            "recorded_frame_step_counts": {"2": 1},
        }), encoding="utf-8")
        for name in ("validated.json", "validated.json.gz"):
            with self.subTest(output=name):
                out = self.root / name
                self.assertEqual(fl_cli.main(["trace", "--input", str(spec), "--output", str(out)]), 0)
                self.assertTrue(at.read_trace_json(out)["device_validated"])
                report = self.replay({
                    "reference": {"a": [0x60010000, 32]},
                    "workloads": [{"workload_id": trace.workload_id, "trace": str(out)}],
                })
                self.assertEqual(report["floors"][trace.workload_id]["two_way_refills"], 1)

    def test_validate_reports_discarded_windows_on_partial_success(self) -> None:
        trace = make_trace("ForkFest", (lr.ByteRun("a", 0, 32, 1, 0x60010000),), anchor_us=55_000.0)
        window = trace.windows[0]
        trace = replace(trace, windows=(window, replace(window, frame=3)))
        spec, out = self.root / "validate.json", self.root / "validated.json"
        spec.write_text(json.dumps({
            "mode": "validate", "trace": trace.to_dict(),
            "device_observation": {"frames": {2: {"render_hash": "a" * 64}, 3: {"render_hash": "b" * 64}}},
            "recorded_render_hashes": {2: "a" * 64, 3: "c" * 64},
        }), encoding="utf-8")
        with redirect_stderr(io.StringIO()) as stderr:
            self.assertEqual(fl_cli.main(["trace", "--input", str(spec), "--output", str(out)]), 0)
        result = at.read_trace_json(out)
        self.assertTrue(result["device_validated"])
        self.assertEqual([window["frame"] for window in result["windows"]], [2])
        self.assertIn("frame 3: render_hash diverged from device", stderr.getvalue())

    def test_plain_traces_require_recorded_inputs_for_device_checks(self) -> None:
        trace = make_trace("ForkFest", (lr.ByteRun("a", 0, 32, 1, 0x60010000),), anchor_us=55_000.0)
        for spec in ({"mode": "validate", "trace": trace.to_dict()}, self._debug_monitor_spec()):
            for key, workload, frame in (
                ("recorded_frame_step_counts", {"frame_step_counts": {"2": 0}}, {"step_count": 0}),
                ("recorded_branch_counts", {"branch_counts": {"a": 1}}, {"branch_counts": {"a": 1}}),
                ("recorded_block_counts", {"block_counts": {"a": 1}}, {"block_counts": {"a": 1}}),
                ("recorded_render_hashes", {"render_hash": "a" * 64}, {"render_hash": "a" * 64}),
            ):
                for observation in (workload, {"frames": {"2": frame}}):
                    with self.subTest(mode=spec["mode"], observation=observation):
                        self.assertIn(key, self.run_failing("trace", spec | {"device_observation": observation}))

    def test_validate_compares_frame_step_counts(self) -> None:
        trace = make_trace("ForkFest", (lr.ByteRun("a", 0, 32, 1, 0x60010000),), anchor_us=55_000.0)
        spec, out = self.root / "steps.json", self.root / "steps-out.json"
        observation = {"frame_step_counts": {"2": 9}}
        for recorded, validated in ((9, True), (8, False)):
            with self.subTest(recorded=recorded):
                spec.write_text(json.dumps({
                    "mode": "validate", "trace": trace.to_dict(), "device_observation": observation,
                    "recorded_frame_step_counts": {"2": recorded},
                }), encoding="utf-8")
                with redirect_stderr(io.StringIO()) as stderr:
                    self.assertEqual(fl_cli.main(["trace", "--input", str(spec), "--output", str(out)]), 0)
                self.assertEqual(at.read_trace_json(out)["device_validated"], validated)
                self.assertEqual(
                    stderr.getvalue(),
                    "" if validated else "trace divergent: frame 2: step count diverged from device\n")

    def test_manifest_replay_transfers_only_rankable_traces(self) -> None:
        base = 0x60010000
        trace = make_trace("ForkFest", (lr.ByteRun("a", 0, 32, 1, base),), anchor_us=50_000)
        timing = at.validate_ordered_trace_against_device(trace, {"frames": {"2": {"anchor_us": 50_000}}})
        spec = {
            "reference": one_input_manifest(base, bytes(32)),
            "candidates": {"moved": one_input_manifest(base + 32, b"x" * 32)},
            "workloads": [{"workload_id": trace.workload_id, "trace": timing.trace.to_dict()}],
        }
        report = self.replay(spec)
        self.assertEqual(report["ranking"]["held_candidates"], ["moved"])
        self.assertNotIn(trace.workload_id, report["floors"])

        spec["workloads"][0]["trace"] = trace.to_dict()
        self.assertIn("instruction sha256 changed for 'a'", self.run_failing("replay", spec))

    def test_replay_holds_only_moves_affecting_unknown_workloads(self) -> None:
        base = 0x60010000
        trace = make_trace("ForkFest", (lr.ByteRun("a", 0, 16, 1, base),), anchor_us=50_000)
        unknown = make_trace("AshCloud:s0", (lr.ByteRun("b", 0, 16, 1, base + 64),), anchor_us=45_000)

        def manifest(a: int, b: int) -> dict:
            return {
                "schema": 1, "playlist": ["ForkFest", "AshCloud"],
                "regions": {}, "gates": {}, "veneers": {},
                "inputs": {
                    "a": {"address": a, "size": 16, "sha256": "a" * 64, "owners": ["ForkFest"]},
                    "b": {"address": b, "size": 16, "sha256": "b" * 64, "owners": ["AshCloud"]},
                },
            }

        quarantine = {"quarantined_workloads": [unknown.workload_id]}
        for quarantined in ({}, quarantine, {"model": {"calibration_report": quarantine}}):
            with self.subTest(quarantined=quarantined):
                ranking = self.replay({
                    "reference": manifest(base, base + 64),
                    "candidates": {
                        "private": manifest(base + 32, base + 64),
                        "moved": manifest(base, base + 96),
                        "shared": manifest(base + 80, base + 64),
                    },
                    "workloads": [
                        {"workload_id": trace.workload_id, "trace": trace.to_dict()},
                        {"workload_id": unknown.workload_id, "trace": unknown.to_dict() if quarantined else None},
                    ],
                    **quarantined,
                })["ranking"]
                self.assertCountEqual(ranking["held_candidates"], ["moved", "shared"])
                self.assertEqual(ranking["scheduled_measurements"], [unknown.workload_id])

    def test_full_audit_replay_rejects_a_workload_outside_the_playlist(self) -> None:
        def manifest(b: int) -> dict:
            return {
                "schema": 1, "playlist": ["ForkFest", "AshCloud"],
                "regions": {}, "gates": {}, "veneers": {},
                "inputs": {"b": {"address": b, "size": 16, "sha256": "b" * 64, "owners": ["AshCloud"]}},
            }

        workload = {"workload_id": "slot:0:AshCloud#0:boot"}
        spec = {
            "reference": manifest(0x60010000),
            "candidates": {"moved": manifest(0x60010020)},
            "workloads": [workload],
        }
        self.assertIn(f"{workload['workload_id']}: effect 'slot' is not in the reference playlist",
                      self.run_failing("replay", spec))

        workload["effect"] = "AshCloud"
        self.assertEqual(self.replay(spec)["ranking"]["held_candidates"], ["moved"])

    def test_replay_holds_unknowns_on_moves_without_a_full_audit(self) -> None:
        for reference, moved in (
            ({"a": [0x60010000, 32]}, {"a": [0x60010020, 32]}),
            ({"schema": 1, "inputs": {"a": {"address": 0x60010000, "size": 32}}},
             {"schema": 1, "inputs": {"a": {"address": 0x60010020, "size": 32}}}),
        ):
            with self.subTest(reference=reference):
                ranking = self.replay({
                    "reference": reference,
                    "candidates": {"moved": moved, "same": reference},
                    "workloads": [{"workload_id": "AshCloud"}],
                })["ranking"]
                self.assertEqual(ranking["held_candidates"], ["moved"])
                self.assertEqual(ranking["scheduled_measurements"], ["AshCloud"])

    def test_ranking_report_explains_its_order_and_limit(self) -> None:
        def layout(name: str, x: int, y: int) -> lm.CandidateLayout:
            return lm.CandidateLayout(name, {
                wid: lm.WorkloadEvaluation(
                    "ordered", predicted_peak_u_us=peak, anchor_peak_us=57_000,
                    assumption_peaks_us={"lru/warmup": peak + 100},
                )
                for wid, peak in (("x", x), ("y", y))
            })

        report = fl_cli._serialize_ranking(lm.rank_candidates([
            layout("reference", 57_000, 57_000),
            layout("even", 55_900, 55_000),
            layout("lopsided", 56_000, 50_000),
        ], objective="headroom_value"))
        rows = report["ranked"]
        self.assertEqual([row["candidate_id"] for row in rows], ["lopsided", "even", "reference"])
        self.assertLess(rows[0]["min_headroom_us"], rows[1]["min_headroom_us"])
        values = [row["headroom_value"] for row in rows]
        self.assertEqual(values, sorted(values, reverse=True))
        self.assertEqual((rows[0]["limiting_workload"], rows[0]["limiting_assumption"]),
                         ("x", "lru/warmup"))

    def test_ranking_report_explains_exploratory_candidates(self) -> None:
        def layout(name: str, validated: bool) -> lm.CandidateLayout:
            return lm.CandidateLayout(name, {"x": lm.WorkloadEvaluation(
                "ordered", predicted_peak_u_us=57_000, anchor_peak_us=57_000, validated=validated,
            )})

        report = fl_cli._serialize_ranking(
            lm.rank_candidates([layout("reference", True), layout("gap", False)], objective="max_min"))
        self.assertEqual(report["exploratory"], ["gap"])
        self.assertRegex(report["exploratory_reasons"]["gap"][0], "^x: degraded ordered coverage")

    def test_replay_requires_frame_or_workload_anchor(self) -> None:
        trace = make_trace("ForkFest", (lr.ByteRun("a", 0, 32, 1, 0x60010000),), anchor_us=None)
        workload = {"workload_id": trace.workload_id, "trace": trace.to_dict()}
        spec = {"reference": {"a": [0x60010000, 32]}, "workloads": [workload]}
        self.assertIn("missing frame or slot anchor_us", self.run_failing("replay", spec))

        workload["anchor_peak_us"] = 51_000
        self.assertEqual(self.replay(spec)["ranking"]["ranked"][0]["max_u_us"], 51_000)

    def test_replay_uses_objective_for_control_allowance(self) -> None:
        reference = {"a": [0x60010000, 32], "b": [0x60014000, 32], "c": [0x60018020, 32]}
        conflict = {**reference, "c": [0x60018000, 32]}
        runs = tuple(lr.ByteRun(s, 0, 32, 1, reference[s][0]) for s in "abcabc")
        trace = make_trace("ForkFest", runs, anchor_us=45_000)
        spec = {
            "reference": reference,
            "candidates": {"conflict": conflict},
            "workloads": [{"workload_id": trace.workload_id, "trace": trace.to_dict()}],
            "model": {
                "replacement_policy": "lru",
                "policy_measured": True,
                "sequential_refill_cost_us": [1000, 1000],
                "nonsequential_refill_cost_us": [1000, 1000],
                "refill_cost_measured": True,
            },
        }
        for options, rejected in (({}, []), ({"objective": "headroom_value"}, []),
                                  ({"objective": "max_min"}, ["conflict"])):
            with self.subTest(options=options):
                ranking = self.replay({**spec, **options})["ranking"]
                self.assertEqual(ranking["inadmissible_candidates"], rejected)

    def test_replay_rejects_a_candidate_named_reference(self) -> None:
        self.assertIn("'reference' is reserved", self.run_failing("replay", {
            "reference": {"a": [0x60010000, 32]},
            "candidates": {"reference": {"a": [0x60010020, 32]}},
        }))

    def test_replay_rejects_a_relinked_finalist_without_manifests_to_compare(self) -> None:
        placement = {"a": [0x60010000, 32]}
        image = {"schema": 1, "inputs": {}, "veneers": {}, "regions": {}}
        for reference, candidates in (
            (placement, {"c": placement}), (placement, {"c": image}), (image, {"c": image, "d": placement}),
            (image, {}),
        ):
            with self.subTest(reference=reference, candidates=candidates):
                self.assertIn("relinked_finalist needs manifests", self.run_failing("replay", {
                    "reference": reference, "candidates": candidates, "relinked_finalist": True,
                }))
        self.replay({"reference": image, "candidates": {"c": image}, "relinked_finalist": True})

    def test_replay_applies_the_requested_and_calibrated_margins(self) -> None:
        trace = make_trace("ForkFest", (lr.ByteRun("a", 0, 32, 1, 0x60010000),), anchor_us=59_900)
        spec = {
            "reference": {"a": [0x60010000, 32]},
            "workloads": [{"workload_id": trace.workload_id, "trace": trace.to_dict()}],
            "model": {
                "sequential_refill_cost_us": [1, 1], "nonsequential_refill_cost_us": [1, 1],
                "refill_cost_measured": True,
            },
        }
        for calibrated, requested, admissible in (
            (False, None, True), (False, 101, False), (True, None, False), (True, 1, False),
        ):
            with (
                self.subTest(calibrated=calibrated, requested=requested),
                patch.object(lr.ModelRecord, "calibrated", calibrated),
                patch.object(ls.layout_calibration, "proposed_margin_us", return_value=101.0),
            ):
                row = self.replay({**spec, "minimum_margin_us": requested})["ranking"]["ranked"][0]
                self.assertEqual(row["admissible"], admissible)

    def test_replay_rejects_unsupported_trace_and_warmup_inputs(self) -> None:
        for field, value in (
            ("trace_path", "capture.json.gz"),
            ("warmup_runs", [lr.ByteRun("predecessor", 0, 2).to_dict()]),
            ("warmup_path", "predecessor.json.gz"),
            ("is_transition", True),
        ):
            with self.subTest(field=field):
                self.assertIn("ForkFest: replay does not support", self.run_failing("replay", {
                    "reference": {},
                    "workloads": [{"workload_id": "ForkFest", field: value}],
                }))

    def test_trace_rejects_settings_of_frames_it_does_not_trace(self) -> None:
        image = {"segments": {}, "manifest": {"schema": 1, "inputs": {}, "regions": {}, "veneers": {}}, "frame_numbers": [2]}
        for key, value in (("frame_args", [0]), ("anchor_us_by_frame", 5.0)):
            with self.subTest(key=key):
                self.assertIn(f"unsupported {key} frames: 3", self.run_failing("trace", image | {key: {"3": value}}))

    def test_trace_rejects_a_render_buffer_that_is_not_a_pair(self) -> None:
        image = {"segments": {}, "manifest": {"schema": 1, "inputs": {}, "regions": {}, "veneers": {}}}
        for buffer in ([], [0x20001000], [0x20001000, 4, 8]):
            with self.subTest(buffer=buffer):
                self.assertIn("render_buffer must be [address, size]",
                              self.run_failing("trace", image | {"render_buffer": buffer}))

    def test_trace_rejects_a_string_instead_of_a_symbol_list(self) -> None:
        base = 0x60010000
        code = pack_thumb16(0x4770)
        image = {
            "segments": {hex(base): code.hex()}, "manifest": one_input_manifest(base, code),
            "diagnostic_image_sha256": "1" * 64, "workload_id": "w", "symbols": "draw",
        }
        trace = make_trace("ForkFest", (lr.ByteRun("a", 0, 2, 1, base),), anchor_us=55_000.0)
        for spec in (
            image | {"mode": "emulator", "entry_pc": base},
            image | {"mode": "debug_monitor", "frames": [{"frame": 2, "pcs": [base]}]},
            {"mode": "validate", "trace": trace.to_dict() | {"symbols": "draw"}},
        ):
            with self.subTest(mode=spec["mode"]):
                self.assertIn("symbols must be a sequence of strings", self.run_failing("trace", spec))

    def test_trace_addresses_may_be_integers_or_hex_strings(self) -> None:
        base = 0x60010000
        code = pack_thumb16(0x2005, 0x4770)  # movs r0, #5; bx lr
        for address in (base, hex(base)):
            with self.subTest(address=address):
                spec = self.root / "spec.json"
                out = self.root / "trace.json"
                spec.write_text(json.dumps({
                    "mode": "emulator",
                    "segments": {str(address): code.hex()},
                    "manifest": one_input_manifest(base, code),
                    "diagnostic_image_sha256": "1" * 64,
                    "workload_id": "w",
                    "entry_pc": address,
                    "frame_args": {"2": [address]},
                    "render_buffer": [address, 4],
                    "device_observation": {"frames": {"2": {
                        "render_hash": at.MemoryHarness({base: code}).render_hash(base, 4),
                    }}},
                }), encoding="utf-8")
                self.assertEqual(fl_cli.main(["trace", "--input", str(spec), "--output", str(out)]), 0)
                self.assertTrue(at.read_trace_json(out)["render_output_matched"])

    def test_replay_addresses_may_be_integers_or_hex_strings(self) -> None:
        base, moved = 0x60010000, 0x60010020
        trace = make_trace("ForkFest", (lr.ByteRun("a", 0, 32, 1, base),), anchor_us=55_000.0)
        reports = [self.replay({
            "reference": {"a": [read(base), 32]},
            "candidates": {"moved": {"a": [read(moved), 32]}},
            "workloads": [{"workload_id": trace.workload_id, "trace": trace.to_dict()}],
        }) for read in (int, hex)]
        self.assertEqual(reports[0], reports[1])

    def test_trace_manifests_may_be_paths_or_inline_objects(self) -> None:
        base = 0x60010000
        code = pack_thumb16(0x2005, 0x4770)  # movs r0, #5; bx lr
        manifest = one_input_manifest(base, code)
        path = self.root / "manifest.json"
        path.write_text(json.dumps(manifest), encoding="utf-8")
        common = {"segments": {str(base): code.hex()}, "diagnostic_image_sha256": "1" * 64, "workload_id": "w"}
        for mode in (
            {"mode": "emulator", "entry_pc": base},
            {"mode": "debug_monitor", "frames": [{"frame": 2, "pcs": [base, base + 2]}]},
        ):
            traces = []
            for value in (manifest, str(path)):
                with self.subTest(mode=mode["mode"], manifest=type(value).__name__):
                    spec, out = self.root / "spec.json", self.root / "trace.json"
                    spec.write_text(json.dumps(common | mode | {"manifest": value}), encoding="utf-8")
                    self.assertEqual(fl_cli.main(["trace", "--input", str(spec), "--output", str(out)]), 0)
                    traces.append(at.read_trace_json(out))
            self.assertTrue(traces[0]["windows"][0]["runs"])
            self.assertEqual(*traces)

    def test_search_addresses_may_be_integers_or_hex_strings(self) -> None:
        start, veneer = 0x60020000, 0x60030000
        spec = self.root / "spec.json"
        built = []
        for i, read in enumerate((int, hex)):
            spec.write_text(json.dumps(self._search_spec() | {
                "start": read(start), "extra_placement": {"veneer:v": [read(veneer), 8]},
                "workloads": [],
            }), encoding="utf-8")
            with patch.object(lref, "build_reference_zones", wraps=lref.build_reference_zones) as build:
                self.assertEqual(fl_cli.main([
                    "search", "--input", str(spec), "--output-dir", str(self.root / f"out{i}"),
                ]), 0)
            options = build.call_args_list[0].kwargs
            built.append((options["start"], options["extra_placement"]))
        self.assertEqual(built, [(start, {"veneer:v": (veneer, 8)})] * 2)

    def test_search_manifest_may_be_a_path_or_an_inline_object(self) -> None:
        manifest = {"inputs": {}, "regions": {}, "veneers": {}}
        path, spec = self.root / "manifest.json", self.root / "spec.json"
        path.write_text(json.dumps(manifest), encoding="utf-8")
        for value in (manifest, str(path)):
            spec.write_text(json.dumps(self._search_spec() | {"manifest": value}), encoding="utf-8")
            with (
                self.subTest(manifest=value), redirect_stderr(io.StringIO()),
                patch.object(lm, "incumbent_placement", side_effect=ValueError) as read,
            ):
                self.assertEqual(fl_cli.main([
                    "search", "--input", str(spec), "--output-dir", str(self.root / "out"),
                ]), 2)
                read.assert_called_once_with(manifest)

    def test_search_rejects_unsupported_budgets(self) -> None:
        spec = {"budgets": {"max_relinks": 2}}
        self.assertIn("unsupported search budgets: max_relinks", self.run_failing("search", spec))

    @staticmethod
    def _debug_monitor_spec(**frame) -> dict:
        return {
            "mode": "debug_monitor", "manifest": {"schema": 1},
            "segments": {"0x100": "7047"}, "itcm_ranges": {"helper": [0x100, 2]},
            "diagnostic_image_sha256": "1" * 64, "workload_id": "w",
            "frames": [{"frame": 2, "pcs": [0x100]} | frame],
        }

    def test_commands_reject_keys_their_mode_does_not_read(self) -> None:
        workload = {"workload_id": "w", "effect": "ForkFest", "slot_index": 0}
        search = self._search_spec()
        misnamed = {"policy": {"policy_id": "p"}, "control_logs": {"last_qualifed": []}}
        for command, spec, message in (
            ("trace", {"strict_validaton": True}, "emulator trace keys: strict_validaton"),
            ("trace", {"mode": "emulator", "recorded_branch_counts": {}}, "emulator trace keys: recorded_branch_counts"),
            ("trace", {"mode": "unicorn", "recorded_block_counts": {}, "recorded_render_hashes": {}},
             "unicorn trace keys: recorded_block_counts, recorded_render_hashes"),
            ("trace", {"mode": "debug_monitor", "effect": "A"}, "debug monitor trace keys: effect"),
            ("trace", self._debug_monitor_spec(anchr_us=5), "debug monitor frame keys: anchr_us"),
            *(("trace", {"mode": mode} | image, "exactly one of elf and segments")
              for mode in ("emulator", "debug_monitor") for image in ({}, {"elf": "a.elf", "segments": {}})),
            ("trace", {"mode": "validate", "manifest": {}}, "validate trace keys: manifest"),
            ("replay", {"reference": {}, "quarantined": []}, "replay keys: quarantined"),
            ("replay", {"reference": {}, "workloads": [{"workload_id": "A", "warmup": []}]},
             "workload keys: warmup"),
            *((command, spec | {"quarantined_workloads": ["W"]}, "quarantined_workloads IDs: W")
              for command, spec in (("replay", {"reference": {}, "workloads": [{"workload_id": "w"}]}),
                                    ("search", search))),
            ("search", search | {"min_gain": 1}, "search keys: min_gain"),
            ("search", search | {"elf": "probe.elf"}, "search keys: elf"),
            ("search", {"elf": "probe.elf", "owners": {}, "gated": []}, "search keys: gated, owners"),
            ("search", search | {"stub_group_bytes": 4096}, "stub_group_bytes override"),
            ("search", search | {"zones": search["zones"] | {"wrm": []}}, "reference zones: wrm"),
            *(("search", search | {key: search[key] | {"s9": 32}}, "unknown section identifier 's9'")
              for key in ("sizes", "alignments")),
            ("search", search | {"gated_by_effect": {}}, "gated and gated_by_effect"),
            ("compare", {"policy": {"policy_id": "p", "repeats": 2}, "roster": []}, "policy keys: repeats"),
            ("compare", {"policy": {"policy_id": "p", "workloads": [workload | {"frames": [2, 9]}]}, "roster": []},
             "policy workload keys: frames"),
            ("compare", {"control_log": {}}, "compare keys: control_log"),
            ("compare", {"policy": {"policy_id": "p"}, "roster": [], "candidate_logs": [{"path": "a", "order": 1}]},
             "capture keys: order"),
            *((command, spec | {"roster": []}, "control_logs names: last_qualifed") for command, spec in (
                ("select", misnamed), ("compare", misnamed), ("recommend", {"regression": misnamed}))),
            ("schedule", {"board": []}, "schedule keys: board"),
            ("select", {"min_margin_us": 5}, "select keys: min_margin_us"),
            ("select", {"policy": {"policy_id": "p"}, "roster": [], "finalists": [{"id": "c"}]}, "finalist keys: id"),
            ("select", {"policy": {"policy_id": "p"}, "roster": [], "eligible_boards": []}, "names no board"),
            ("recommend", {"margin": 5}, "recommend keys: margin"),
            ("recommend", {"roster": [], "challenge": {"segments": [0]}}, "challenge keys: segments"),
            ("recommend", {"roster": [], "regression": {"roster": []}}, "regression keys: roster"),
            ("falsify", {"strategy": []}, "falsify keys: strategy"),
            ("falsify", {"cases": [{"heldout": True}]}, "falsify case keys: heldout"),
            ("falsify", {"cases": [{"layouts": [{"peak_us": 1}]}]}, "falsify layout keys: peak_us"),
        ):
            with self.subTest(command=command, message=message):
                self.assertIn(message, self.run_failing(command, spec))

    def test_search_rejects_empty_seeds(self) -> None:
        spec = self._search_spec() | {"seeds": []}
        self.assertIn("seeds must not be empty", self.run_failing("search", spec, "--search-variant", "legacy"))

    def test_search_rejects_seeds_and_steps_its_variant_does_not_use(self) -> None:
        path = self.root / "spec.json"
        for keys, options, message in (
            ({}, ["--seeds", "1", "2"], "single seed"), ({"seeds": [1, 2]}, [], "single seed"),
            ({"budgets": {"max_steps_per_seed": 9}}, [], "no max_steps_per_seed budget"),
        ):
            path.write_text(json.dumps(self._search_spec() | {"workloads": []} | keys), encoding="utf-8")
            for variant, status in (("legacy", 0), ("global-lahc", 2), ("lns-lahc", 2)):
                with self.subTest(keys=keys, variant=variant), redirect_stderr(io.StringIO()) as stderr:
                    self.assertEqual(fl_cli.main([
                        "search", "--input", str(path), "--output-dir", str(self.root / variant),
                        "--search-variant", variant, *options,
                    ]), status)
                    self.assertEqual(message in stderr.getvalue(), status == 2)

    def test_search_accepts_the_incumbents_stub_group_size(self) -> None:
        spec = self.root / "spec.json"
        spec.write_text(json.dumps(self._search_spec() | {
            "stub_group_bytes": hl.STUB_GROUP_BYTES, "workloads": [],
        }), encoding="utf-8")
        self.assertEqual(fl_cli.main([
            "search", "--input", str(spec), "--output-dir", str(self.root / "out"),
        ]), 0)

    def test_search_help_identifies_the_mode_defaults(self) -> None:
        with redirect_stdout(io.StringIO()) as output, self.assertRaises(SystemExit) as stop:
            fl_cli.main(["search", "--help"])
        self.assertEqual(stop.exception.code, 0)
        help_text = " ".join(output.getvalue().split())
        self.assertIn("budgets.max_candidates", help_text)
        self.assertIn("250 us for global search", help_text)
        self.assertIn("0 us for private search", help_text)

    def test_search_gain_prefers_explicit_zero_to_the_input_and_default(self) -> None:
        args = Namespace(min_gain_us=None)
        spec = {"min_gain_us": 40.5}
        for default in (0, 250):
            self.assertEqual(fl_cli._requested_gain(args, {}, default), default)
            self.assertEqual(fl_cli._requested_gain(args, spec, default), 40.5)
            self.assertEqual(fl_cli._requested_gain(Namespace(min_gain_us=0), spec, default), 0)

    def test_search_rejects_invalid_gain_before_loading_the_reference(self) -> None:
        for value, reason in (
            ("250", "a number"), (True, "a number"), (None, "a number"),
            (-1, "finite and non-negative"), (float("nan"), "finite and non-negative"),
        ):
            for options in ((), ("--isolate-effect", "ForkFest")):
                with self.subTest(value=value, options=options), patch.object(fl_cli, "load_reference") as load:
                    errors = self.run_failing("search", self._private_spec() | {"min_gain_us": value}, *options)
                    self.assertIn(f"min_gain_us must be {reason}", errors)
                    load.assert_not_called()

    def test_search_rejects_baseline_options_without_private_mode(self) -> None:
        sweep = ["--baseline-sweep", str(self.root)]
        digest = ["--baseline-hex", "a" * 64]
        for options in (sweep, digest, sweep + digest):
            with self.subTest(options=options), redirect_stderr(io.StringIO()) as stderr:
                self.assertEqual(fl_cli.main([
                    "search", "--input", str(self.root / "spec.json"),
                    "--output-dir", str(self.root / "out"), *options,
                ]), 2)
                self.assertIn("require --isolate-effect or --measured-private", stderr.getvalue())

    def test_private_search_requires_the_baseline_pair_before_reading_inputs(self) -> None:
        sweep = ["--baseline-sweep", str(self.root)]
        digest = ["--baseline-hex", "a" * 64]
        for private, options, message in (
            (["--isolate-effect", "ForkFest"], sweep, "must be given together"),
            (["--isolate-effect", "ForkFest"], digest, "must be given together"),
            (["--measured-private", "trials"], [], "--measured-private and --feedback-private need"),
            (["--measured-private", "trials"], sweep, "--measured-private and --feedback-private need"),
            (["--measured-private", "trials"], digest, "--measured-private and --feedback-private need"),
        ):
            with self.subTest(private=private, options=options), redirect_stderr(io.StringIO()) as stderr:
                self.assertEqual(fl_cli.main([
                    "search", "--input", str(self.root / "absent.json"),
                    "--output-dir", str(self.root / "out"), *private, *options,
                ]), 2)
                self.assertIn(message, stderr.getvalue())

    def test_private_search_rejects_options_it_does_not_use(self) -> None:
        unused = (["--objective", "max_min"], ["--candidate-log", "events.jsonl"],
                  ["--elite-recipe", "pilot.json"], ["--indexed-replay"], ["--solver", "cpsat"],
                  ["--search-variant", "legacy"], ["--max-added-padding-bytes", "4096"],
                  ["--cpsat-time-limit-s", "1"], ["--max-episodes-per-window", "10"])
        measured = (["--workers", "2"], ["--seeds", "1"], ["--max-candidates", "4"])
        for private, rejected in (
            (["--isolate-effect", "ForkFest"], unused),
            (["--measured-private", "report.json"], unused + measured),
        ):
            for options in rejected:
                with self.subTest(private=private, options=options), redirect_stderr(io.StringIO()) as stderr:
                    self.assertEqual(fl_cli.main([
                        "search", "--input", str(self.root / "absent.json"),
                        "--output-dir", str(self.root / "out"), *private, *options,
                    ]), 2)
                    self.assertIn(f"{options[0]} not supported with {private[0]}", stderr.getvalue())

    def test_private_search_rejects_invalid_inputs_before_loading_the_probe(self) -> None:
        isolate = ["--isolate-effect", "ForkFest"]
        measured = ["--measured-private", "trials", "--baseline-sweep", "sweep", "--baseline-hex", "a" * 64]
        for private, spec, options, message in (
            (isolate, {}, ["--seeds", "1", "2"], "single seed"),
            (isolate, {"seeds": [1, 2]}, [], "single seed"),
            (isolate, {"seeds": []}, [], "seeds must not be empty"),
            (isolate, {"shortlist_size": 0}, [], "shortlist_size must be >= 1"),
            (measured, {"seeds": [7]}, [], "private search keys: seeds"),
            (measured, {"shortlist_size": 2}, [], "private search keys: shortlist_size"),
            (measured, {"budgets": {"max_candidates": 5}}, [], "private search budgets: max_candidates"),
            *((mode, change, [], message) for mode in (isolate, measured) for change, message in (
                ({"budgets": {"time_limit_s": 5}}, "private search budgets: time_limit_s"),
                ({"budgets": {"max_steps_per_seed": 5}}, "private search budgets: max_steps_per_seed"),
                ({"objective": "max_min"}, "private search keys: objective"),
                ({"policy_version": "v", "coverage_revision": "r"},
                 "private search keys: coverage_revision, policy_version"),
                ({"quarantined_workloads": ["w_fork"]}, "resolve quarantined workloads"),
                ({"model": {"calibration_report": {"quarantined_workloads": ["w_fork"]}}},
                 "resolve quarantined workloads"),
            )),
        ):
            with (
                self.subTest(private=private[0], spec=spec, options=options),
                redirect_stderr(io.StringIO()) as stderr, patch.object(hl, "load_program") as load,
            ):
                path = self.root / "spec.json"
                path.write_text(json.dumps(self._private_spec() | spec), encoding="utf-8")
                self.assertEqual(fl_cli.main([
                    "search", "--input", str(path), "--output-dir", str(self.root / "out"), *private, *options,
                ]), 2)
                self.assertIn(message, stderr.getvalue())
                load.assert_not_called()

    def test_exploration_needs_measured_feedback(self) -> None:
        with redirect_stderr(io.StringIO()) as stderr:
            self.assertEqual(fl_cli.main([
                "search", "--input", str(self.root / "absent.json"), "--output-dir", str(self.root / "out"),
                "--isolate-effect", "ForkFest", "--exploration", "3",
            ]), 2)
        self.assertIn("--exploration needs --feedback-private", stderr.getvalue())

    def test_private_search_rejects_a_sweep_of_another_image(self) -> None:
        spec = self.root / "spec.json"
        spec.write_text(json.dumps(self._private_spec() | {"hex_sha256": "b" * 64}), encoding="utf-8")
        for private in (["--isolate-effect", "ForkFest"], ["--measured-private", "trials"]):
            with (
                self.subTest(private=private[0]), self._probe_link(), redirect_stderr(io.StringIO()) as stderr,
                patch.object(layout_measured, "select", return_value=(None, {})),
            ):
                self.assertEqual(fl_cli.main([
                    "search", "--input", str(spec), "--output-dir", str(self.root / "out"), *private,
                    "--baseline-sweep", str(self.root / "sweep"), "--baseline-hex", "a" * 64,
                ]), 2)
                self.assertIn("does not match the input's hex_sha256", stderr.getvalue())

    def test_search_rejects_a_transition_without_its_warmup(self) -> None:
        spec = self._search_spec()
        spec["workloads"][0]["is_transition"] = True
        self.assertIn("w_fork: is_transition needs warmup_path or warmup_runs", self.run_failing("search", spec))

    def _search_spec(self) -> dict:
        return {
            **conflict_zones(),
            "model": {
                "replacement_policy": "lru",
                "policy_measured": True,
                "sequential_refill_cost_us": [10.0, 10.0],
                "nonsequential_refill_cost_us": [10.0, 10.0],
                "refill_cost_measured": True,
            },
            "min_gain_us": 100.0,
            "workloads": [{"workload_id": "w_fork", "effect": "ForkFest", "trace": conflict_trace().to_dict()}],
        }

    def test_search_leaves_no_recipe_from_an_earlier_run(self) -> None:
        spec_path = self.root / "spec.json"
        recipe = self.root / "next.json"
        spec = self._search_spec()

        def search(changes: dict) -> dict:
            out = self.root / f"out{len(list(self.root.iterdir()))}"
            spec_path.write_text(json.dumps(spec | changes), encoding="utf-8")
            self.assertEqual(fl_cli.main([
                "search", "--input", str(spec_path), "--output-dir", str(out),
                "--recipe-out", str(recipe), "--cpsat-time-limit-s", "0",
            ]), 0)
            return json.loads((out / "search_report.json").read_text(encoding="utf-8"))

        self.assertTrue(search({})["shortlist_ids"])
        self.assertTrue(recipe.is_file())
        self.assertEqual(search({"budgets": {"max_candidates": 0}})["shortlist_ids"], [])
        self.assertFalse(recipe.exists())

        recipe.write_text("{}", encoding="utf-8")
        args = Namespace(output_dir=self.root, recipe_out=recipe,
                         isolate_effect="ForkFest", baseline_hex=None)
        self.assertEqual(
            fl_cli._write_isolated_trials(args, {"incumbent_recipe": {}, "min_gain_us": 0}, None, None, []), 1)
        self.assertFalse(recipe.exists())

    def test_search_report_says_why_an_incumbent_was_not_scored(self) -> None:
        spec = self._search_spec()
        ref = lref.build_reference_zones(**conflict_zones())
        swapped = (ref.key_by_selector["s2"], ref.key_by_selector["s1"])
        recipe = ls.build_recipe_from_intervals(ref, {("hot", 0, 2): (swapped, "previous_end")})
        recipe["inputs"]["s1"][1] = 64
        spec_path = self.root / "spec.json"
        spec_path.write_text(json.dumps(spec | {
            "incumbent_recipe": recipe, "budgets": {"max_candidates": 0},
        }), encoding="utf-8")
        with redirect_stderr(io.StringIO()):
            self.assertEqual(fl_cli.main([
                "search", "--input", str(spec_path), "--output-dir", str(self.root / "out"), "--solver", "local",
            ]), 0)
        report = json.loads((self.root / "out" / "search_report.json").read_text(encoding="utf-8"))
        self.assertIn("requalify", report["incumbent_status"])

    def _private_spec(self) -> dict:
        return {
            "elf": "probe.elf", "map": "probe.map", "root": ".", "effects": ["ForkFest"],
            "manifest": {"playlist": ["ForkFest"]}, "incumbent_recipe": {"schema": 1},
            "workloads": self._search_spec()["workloads"],
        }

    @contextmanager
    def _probe_link(self):
        """Stand in for the probe link and the compacted private evidence."""
        with (
            patch.object(fl_cli.lm, "incumbent_placement", return_value={"s1": (0, 32)}),
            patch.object(hl.Toolchain, "beside", return_value=None),
            patch.object(hl, "load_program", return_value=(None, None)),
            patch.object(hl, "column_range", return_value=None),
            patch.object(hl, "flash_keys", return_value=()),
            patch.object(hl, "load_alignments", return_value={}),
            patch.object(lref, "build_reference_state", return_value=None),
            patch.object(layout_neighborhood, "private_evidence", return_value=({"w_fork": None}, {})),
        ):
            yield

    def _private_margins(self, spec: dict, *options: str) -> list[float]:
        """Run both private modes and return the margin each measurement and search received."""
        spec_path = self.root / "spec.json"
        spec_path.write_text(json.dumps(self._private_spec() | spec), encoding="utf-8")
        with (
            self._probe_link(),
            patch.object(layout_neighborhood, "private_targets", return_value=()),
            patch.object(layout_neighborhood, "isolated_search", return_value=[]) as isolated,
            patch.object(layout_measured, "verified_controls",
                         return_value={"ForkFest": Namespace(frames_by_number={})}),
            patch.object(layout_measured, "verified_trials", return_value=([], 0)) as trials,
            patch.object(layout_measured, "select", return_value=(None, {})) as select,
        ):
            for private in (["--isolate-effect", "ForkFest", "--feedback-private", str(self.root / "trials")],
                            ["--measured-private", str(self.root / "trials")]):
                self.assertEqual(fl_cli.main([
                    "search", "--input", str(spec_path), "--output-dir", str(self.root / "out"), *private,
                    "--baseline-sweep", str(self.root / "sweep"), "--baseline-hex", "a" * 64, *options,
                ]), 1)
        return [call.call_args.kwargs["margin"] for call in (isolated, trials, select)]

    def test_private_search_applies_the_requested_and_calibrated_margins(self) -> None:
        for calibrated, options, margin in (
            (False, (), 0), (False, ("--minimum-margin-us", "25"), 25),
            (True, (), 101), (True, ("--minimum-margin-us", "25"), 101),
        ):
            with (
                self.subTest(calibrated=calibrated, options=options),
                patch.object(lr.ModelRecord, "calibrated", calibrated),
                patch.object(ls.layout_calibration, "proposed_margin_us", return_value=101.0),
            ):
                self.assertEqual(self._private_margins({}, *options), [margin] * 3)

    def test_search_reads_the_margin_from_its_input_unless_overridden(self) -> None:
        for options, margin in (((), 40), (("--minimum-margin-us", "25"), 25)):
            with self.subTest(options=options):
                self.assertEqual(self._private_margins({"minimum_margin_us": 40}, *options), [margin] * 3)
                spec, out = self.root / "spec.json", self.root / f"out{margin}"
                spec.write_text(json.dumps(self._search_spec() | {"minimum_margin_us": 40}), encoding="utf-8")
                self.assertEqual(fl_cli.main([
                    "search", "--input", str(spec), "--output-dir", str(out),
                    "--cpsat-time-limit-s", "0", *options,
                ]), 0)
                report = json.loads((out / "search_report.json").read_text(encoding="utf-8"))
                self.assertEqual(report["frontier"]["minimum_margin_us"], margin)

    def test_measured_search_leaves_no_recipe_from_an_earlier_run(self) -> None:
        spec_path = self.root / "spec.json"
        spec_path.write_text(json.dumps(self._private_spec()), encoding="utf-8")
        out = self.root / "out"
        for options, recipe in (([], out / "measured.json"),
                                (["--recipe-out", str(self.root / "next.json")], self.root / "next.json")):
            for selected, status in (({"schema": 1}, 0), (None, 1)):
                with (
                    self.subTest(options=options, selected=selected), self._probe_link(),
                    patch.object(layout_measured, "select", return_value=(selected, {})),
                ):
                    self.assertEqual(fl_cli.main([
                        "search", "--input", str(spec_path), "--output-dir", str(out),
                        "--measured-private", str(self.root / "trials"),
                        "--baseline-sweep", str(self.root / "sweep"), "--baseline-hex", "a" * 64,
                        *options,
                    ]), status)
                    self.assertEqual(recipe.is_file(), selected is not None)

    def test_reference_rejects_a_link_with_an_empty_column_range(self) -> None:
        spec = {"elf": "firmware.elf", "map": "firmware.map", "root": ".", "effects": ["ForkFest"]}
        symbols = dict.fromkeys(hl.COLUMN_RANGE_SYMBOLS, hl.FLASH_START)
        with (
            patch.object(hl, "load_program", return_value=(None, symbols)),
            patch.object(hl, "flash_keys", return_value=()),
            patch.object(hl, "load_alignments", return_value={}),
            patch.object(lref, "build_reference_state", return_value=None),
            self.assertRaisesRegex(hl.LayoutError, "empty column range"),
        ):
            fl_cli.load_reference(spec, None, None)

    def test_write_failure_preserves_existing_ledger(self) -> None:
        ledger = self.root / "ledger.json"
        original = b'{"log_sha256s": ["a"]}'
        ledger.write_bytes(original)
        with patch.object(lc.os, "fsync", side_effect=OSError("disk full")):
            with self.assertRaises(OSError):
                fl_cli.write_json(ledger, {"log_sha256s": ["a", "b"]})
        self.assertEqual(ledger.read_bytes(), original)

    def test_compare_reports_missing_policy(self) -> None:
        self.assertIn("missing key 'policy'", self.run_failing("compare", {"roster": ["ForkFest"]}))

    def test_strict_compare_reports_malformed_inputs_as_errors(self) -> None:
        policy = {"policy_id": "p"}
        workload = {"workload_id": "w", "effect": "ForkFest", "slot_index": 0, "frame_range": [2]}
        for spec in (
            {"policy": policy | {"allowances_us": [["w", "reference"]]}},
            {"policy": policy | {"allowances_us": [["w", "reference", 100, 5]]}},
            {"policy": policy | {"workloads": [workload]}},
            {"policy": []},
            {"policy": policy, "control_logs": ["reference"]},
        ):
            with self.subTest(spec=spec):
                error = self.run_failing("compare", spec | {"roster": ["ForkFest"]}, "--strict")
                self.assertIn("flash_layout compare failed", error)

    def test_workloads_reject_inputs_that_exclude_each_other(self) -> None:
        run = lr.ByteRun("predecessor", 0, 2).to_dict()
        for inputs, message in (
            ({"trace": "a.json", "trace_path": "b.json"}, "trace and trace_path"),
            ({"warmup_lines": [1], "warmup_runs": [run]}, "warmup_lines and warmup_runs"),
            ({"warmup_lines": [1], "warmup_path": "a.json", "warmup_frame": 2}, "warmup_lines and warmup_path"),
            ({"warmup_runs": [run], "warmup_frame": 2}, "warmup_frame needs warmup_path"),
        ):
            with self.subTest(inputs=inputs), self.assertRaisesRegex(ValueError, message):
                fl_cli.parse_search_workloads([{"workload_id": "w", **inputs}])

    def test_workloads_reject_a_repeated_id(self) -> None:
        with self.assertRaisesRegex(ValueError, "repeats workload_id 'w'"):
            fl_cli.parse_search_workloads([{"workload_id": name} for name in ("w", "v", "w")])

    def test_policy_rejects_a_repeated_allowance_row(self) -> None:
        with self.assertRaisesRegex(ValueError, "repeats workload 'w' and control 'reference'"):
            fl_cli.parse_policy({
                "policy_id": "p", "allowances_us": [["w", "reference", 0], ["w", "*", 5], ["w", "reference", 500]],
            })

    def test_policy_integers_are_not_converted(self) -> None:
        workload = {"workload_id": "w", "effect": "ForkFest", "slot_index": 0}
        for value in (99.9, True, "99"):
            for change in (
                {"allowances_us": [["w", "*", value]]}, {"allowances_us": {"w": value}},
                {"allowances_us": {"w": {"reference": value}}}, {"target_min_gains_us": {"w": value}},
                {"repeat_count": value}, {"workloads": [workload | {"frame_range": [2, value]}]},
                *({"workloads": [workload | {key: value}]} for key in ("slot_index", "segment", "rpm", "seed")),
            ):
                with self.subTest(change=change), self.assertRaisesRegex(ValueError, "integer"):
                    fl_cli.parse_policy({"policy_id": "p", **change})

    def test_unicorn_rejects_negative_segments_and_nonpositive_rpm(self) -> None:
        spec = {"mode": "unicorn", "elf": "a.elf", "manifest": {}}
        for name, value, minimum in (("segment", -1, 0), ("rpm", 0, 1), ("rpm", -480, 1)):
            with self.subTest(name=name, value=value):
                self.assertIn(f"{name} must be >= {minimum}", self.run_failing("trace", spec | {name: value}))

    def test_command_integers_are_not_converted(self) -> None:
        roster = {"roster": []}
        policy = roster | {"policy": {"policy_id": "p"}}
        challenge = {"winner_hex_sha256": "", "source_tree": "", "source_commit": "", "baseline_hex_sha256": "",
                     "policy_sha256": ""}
        unicorn = {"mode": "unicorn", "elf": "a.elf", "manifest": {}}
        emulator = {"segments": {}, "manifest": {"schema": 1, "inputs": {}, "regions": {}, "veneers": {}}}
        trace = make_trace("ForkFest", (lr.ByteRun("a", 0, 32, 1, 0x60010000),), anchor_us=55_000.0)
        validate = {"mode": "validate", "trace": trace.to_dict()}
        for value in (2.9, True, "2"):
            for command, name, spec in (
                ("compare", "seed", policy | {"candidate_logs": [{"path": "a", "seed": value}]}),
                ("compare", "run_order", policy | {"candidate_logs": [{"path": "a", "run_order": value}]}),
                ("recommend", "required_segments", roster | {
                    "challenge": challenge | {"required_segments": [value]}}),
                ("falsify", "shortlist_size", {"shortlist_size": value}),
                ("trace", "frame_numbers", emulator | {"frame_numbers": [value]}),
                ("trace", "frame", self._debug_monitor_spec(frame=value)),
                ("trace", "pcs", self._debug_monitor_spec(pcs=[value])),
                ("trace", "frame_step_counts", validate | {
                    "device_observation": {"frame_step_counts": {"2": value}}, "recorded_frame_step_counts": {"2": 2}}),
                ("trace", "step_count", validate | {
                    "device_observation": {"frames": {"2": {"step_count": value}}},
                    "recorded_frame_step_counts": {"2": 2}}),
                ("trace", "recorded_frame_step_counts", validate | {
                    "device_observation": {"frame_step_counts": {"2": 2}}, "recorded_frame_step_counts": {"2": value}}),
                *(("trace", name, unicorn | {name: value}) for name in ("segment", "rpm")),
                ("trace", "render_buffer size", emulator | {"render_buffer": [0x20001000, value]}),
                *(("search", name, self._search_spec() | {name: value}) for name in ("shortlist_size", "cold_offset")),
                *(("search", name, self._search_spec() | {name: {"s1": value}}) for name in ("sizes", "alignments")),
                ("search", "seeds", self._search_spec() | {"seeds": [value]}),
                *(("search", name, self._search_spec() | {"budgets": {name: value}})
                  for name in ("max_candidates", "max_steps_per_seed")),
            ):
                with self.subTest(command=command, name=name, value=value):
                    self.assertIn(f"{name} must be an integer", self.run_failing(command, spec))
            with self.subTest(name="warmup_frame", value=value), self.assertRaisesRegex(ValueError, "warmup_frame"):
                fl_cli.parse_search_workloads([{"workload_id": "w", "warmup_path": "a.json", "warmup_frame": value}])

    def test_commands_reject_a_margin_that_is_not_a_number(self) -> None:
        for value in ("250", True):
            margin = {"minimum_margin_us": value}
            for command, spec in (
                ("replay", {"reference": {}}), ("search", self._search_spec()),
                ("select", {"policy": {"policy_id": "p"}, "roster": []}),
                ("recommend", {
                    "roster": [], "build_meta": {}, "evidence_dir": "", "current_source_tree": "",
                    "current_source_commit": "", "current_baseline_hex_sha256": "",
                }),
            ):
                with self.subTest(command=command, value=value):
                    self.assertIn("minimum_margin_us must be a number", self.run_failing(command, spec | margin))

    def test_cli_refuses_overwriting_shipping_phantasm_layout_json(self) -> None:
        shipping = self.root.resolve() / "phantasm_layout.json"
        before = b"shipping recipe"
        shipping.write_bytes(before)
        dummy_in = self.root / "in.json"
        dummy_in.write_text("{}", encoding="utf-8")
        for command, options in (
            ("replay", ["--output", str(shipping)]),
            ("trace", ["--output", str(shipping)]),
            ("search", ["--output-dir", str(self.root / "out"), "--recipe-out", str(shipping)]),
        ):
            with self.subTest(command=command), patch.object(hl, "SHIPPING_RECIPE", shipping), \
                    redirect_stderr(io.StringIO()) as stderr:
                self.assertEqual(fl_cli.main([command, "--input", str(dummy_in), *options]), 2)
                self.assertIn("refusing to overwrite shipping baseline recipe", stderr.getvalue())
                self.assertEqual(shipping.read_bytes(), before)

    def run_failing(self, command: str, spec: dict, *options: str) -> str:
        """Run `command` on a rejected `spec` and return its error output."""
        spec_path = self.root / "rejected.json"
        spec_path.write_text(json.dumps(spec), encoding="utf-8")
        output = "--output-dir" if command == "search" else "--output"
        with redirect_stderr(io.StringIO()) as stderr:
            self.assertEqual(
                fl_cli.main([command, "--input", str(spec_path), output, str(self.root / "out.json"), *options]), 2)
        self.assertFalse((self.root / "out.json").exists())
        return stderr.getvalue()

    SCHEDULE = {
        "policy": {"policy_id": "p", "workloads": [{"workload_id": "w", "effect": "ForkFest", "slot_index": 0}]},
        "roster": ["ForkFest", "AshCloud"],
        "boards": ["SER-1"],
    }

    def test_schedule_rejects_a_lone_manifest(self) -> None:
        for key in ("before_manifest", "after_manifest"):
            with self.subTest(key=key):
                self.assertIn("needs both", self.run_failing("schedule", {**self.SCHEDULE, key: {}}))

    def test_schedule_rejects_manifests_beside_an_audit(self) -> None:
        for keys, message in ((("before_manifest",), "needs both"),
                              (("before_manifest", "after_manifest"), "not both")):
            with self.subTest(keys=keys):
                self.assertIn(message, self.run_failing("schedule", {
                    **self.SCHEDULE, "audit_diff": {"full_roster": False, "affected": []}, **dict.fromkeys(keys, {}),
                }))

    def test_schedule_reads_manifests_from_paths_or_objects(self) -> None:
        manifest = {"inputs": {}, "relocations": {}, "veneers": {}, "regions": {}}
        path = self.root / "manifest.json"
        path.write_text(json.dumps(manifest), encoding="utf-8")
        reports = []
        for value in (manifest, str(path)):
            spec, out = self.root / "spec.json", self.root / "schedule.json"
            spec.write_text(json.dumps({**self.SCHEDULE, "before_manifest": value, "after_manifest": value}),
                            encoding="utf-8")
            audit = {"full_roster": False, "affected": ["AshCloud"]}
            with patch.object(fl_cli.layout_audit, "compare", return_value=audit) as compare:
                self.assertEqual(fl_cli.main(["schedule", "--input", str(spec), "--output", str(out)]), 0)
            compare.assert_called_once_with(manifest, manifest)
            reports.append(json.loads(out.read_bytes()))
        self.assertEqual(*reports)

    def test_schedule_rejects_an_empty_roster(self) -> None:
        self.assertIn("empty roster", self.run_failing("schedule", {**self.SCHEDULE, "roster": []}))

    def test_schedule_rejects_unknown_names(self) -> None:
        for key in ("high_risk_workloads", "displaced_effects", "unknown_static_workloads", "stable_controls"):
            with self.subTest(key=key):
                self.assertIn("'Forkfest'", self.run_failing("schedule", {**self.SCHEDULE, key: ["Forkfest"]}))

    def test_schedule_rejects_an_unknown_control(self) -> None:
        self.assertIn("got 'refrence'", self.run_failing("schedule", {**self.SCHEDULE, "control_name": "refrence"}))

    def test_schedule_rejects_a_string_of_boards(self) -> None:
        self.assertIn("boards must be a list", self.run_failing("schedule", {**self.SCHEDULE, "boards": "S1"}))

    def test_schedule_skips_audited_effects_that_left_the_playlist(self) -> None:
        spec, out = self.root / "spec.json", self.root / "schedule.json"
        spec.write_text(json.dumps({**self.SCHEDULE, "audit_diff": {
            "full_roster": False, "affected": ["Retired", "AshCloud"]}}),
                        encoding="utf-8")
        self.assertEqual(fl_cli.main(["schedule", "--input", str(spec), "--output", str(out)]), 0)
        self.assertEqual([row["effect"] for row in json.loads(out.read_bytes())["schedule"]], ["AshCloud"])

    def test_select_rejects_logs_for_an_unknown_finalist_or_workload(self) -> None:
        for key in ("typo:w", "c::typo"):
            with self.subTest(key=key):
                self.assertIn(repr(key), self.run_failing("select", {
                    "policy": self.SCHEDULE["policy"], "roster": self.SCHEDULE["roster"],
                    "finalists": [{"candidate_id": "c", "hex_sha256": "1" * 64}],
                    "candidate_logs_by_workload": {key: []},
                }))

    def test_select_rejects_two_log_lists_for_one_finalist_and_workload(self) -> None:
        self.assertIn("repeats a finalist and workload", self.run_failing("select", {
            "policy": self.SCHEDULE["policy"], "roster": self.SCHEDULE["roster"],
            "finalists": [{"candidate_id": "c", "hex_sha256": "1" * 64}],
            "candidate_logs_by_workload": {"c:w": [], "c::w": []},
        }))

    def test_commands_reject_a_ledger_path_that_holds_another_report(self) -> None:
        path = self.root / "not_ledger.json"
        select = {"policy": self.SCHEDULE["policy"], "roster": self.SCHEDULE["roster"], "ledger_out": str(path)}
        recommend = {"roster": self.SCHEDULE["roster"], "ledger_file": str(path)}
        for content, error in (
            ({"policy_id": "p", "trials": []}, "unsupported capture ledger keys: policy_id, trials"),
            ({"schema": 2, "log_sha256s": []}, "unsupported capture ledger schema: 2"),
            ({"log_sha256s": []}, "unsupported capture ledger schema: None"),
        ):
            path.write_text(json.dumps(content), encoding="utf-8")
            for command, spec in (("select", select), ("recommend", recommend)):
                with self.subTest(command=command, content=content):
                    self.assertIn(error, self.run_failing(command, spec))
                    self.assertEqual(json.loads(path.read_bytes()), content)

    def test_select_keeps_captures_that_another_run_recorded_meanwhile(self) -> None:
        path, spec, output = (self.root / name for name in ("ledger.json", "select.json", "out.json"))
        spec.write_text(json.dumps({
            "policy": self.SCHEDULE["policy"], "roster": self.SCHEDULE["roster"], "ledger_out": str(path),
        }), encoding="utf-8")
        evaluate = lq.evaluate_device_shortlist

        def record_meanwhile(*args, capture_ledger, **options):
            capture_ledger.log_sha256s.add("own")
            path.write_text(json.dumps({"schema": 1, "log_sha256s": ["other"]}), encoding="utf-8")
            return evaluate(*args, capture_ledger=capture_ledger, **options)

        with patch.object(lq, "evaluate_device_shortlist", side_effect=record_meanwhile):
            self.assertEqual(fl_cli.main(["select", "--input", str(spec), "--output", str(output)]), 0)
        self.assertEqual(lq.CaptureLedger.load(path).log_sha256s, {"other", "own"})

    def test_spec_flags_must_be_booleans(self) -> None:
        recommend = {
            "roster": [], "build_meta": {}, "evidence_dir": ".", "current_source_tree": "",
            "current_source_commit": "", "current_baseline_hex_sha256": "",
        }
        image = {"segments": {}, "manifest": {"schema": 1, "inputs": {}, "regions": {}, "veneers": {}}}
        for command, flag, wrap in (
            ("trace", "strict_validation", dict),
            ("trace", "verify_digests", lambda flags: image | flags),
            ("replay", "relinked_finalist", dict),
            ("replay", "is_transition", lambda flags: {
                "reference": {}, "workloads": [{"workload_id": "w"} | flags]}),
            ("replay", "calibrated", lambda flags: {
                "reference": {}, "workloads": [{"workload_id": "w"} | flags]}),
            ("compare", "require_placement_reference", lambda flags: {"policy": {"policy_id": "p"} | flags}),
            ("recommend", "job_interrupted", lambda flags: recommend | flags),
            ("recommend", "job_reconciled", lambda flags: recommend | flags),
            ("falsify", "held_out", lambda flags: {"cases": [{"case_id": "c", "family": "f"} | flags]}),
            *(("falsify", name, lambda flags: {"cases": [{"layouts": [{"layout_id": "l"} | flags]}]})
              for name in ("safe_gain", "independently_qualified", "allowance_violated")),
        ):
            with self.subTest(command=command, flag=flag):
                self.assertIn(f"{flag} must be a bool", self.run_failing(command, wrap({flag: "false"})))

    def test_falsify_requires_each_case_to_say_whether_it_is_held_out(self) -> None:
        self.assertIn("held_out", self.run_failing("falsify", {"cases": [{"case_id": "c", "family": "fam"}]}))

    def test_falsify_rejects_an_unknown_held_out_family(self) -> None:
        self.assertIn("typo", self.run_failing("falsify", {
            "cases": [{"case_id": "c", "family": "fam", "held_out": True}], "held_out_families": ["fam", "typo"],
        }))

    def test_compare_reports_the_missing_predecessor_and_its_follow_up(self) -> None:
        def capture(name: str, digit: str) -> dict:
            payload = (
                "profile selected index=1 segment=0 role=standalone rows=2 rpm=480\n"
                "build idx=1 build=40 window=50 budget=100 margin=50 us\n"
                "ft 52000 2\n"
                "build idx=0 build=50 window=50 budget=100 margin=50 us\n"
            )
            path = write_capture(self.root / name, payload, hex_sha256=digit * 64, serial="SER-1")
            return {"path": str(path), "run_order": int(digit)}

        spec, out = self.root / "spec.json", self.root / "regression.json"
        spec.write_text(json.dumps({
            "policy": {
                "policy_id": "boot-entry",
                "workloads": [{"workload_id": "w_ash", "effect": "AshCloud", "slot_index": 1,
                               "required_predecessor": "ForkFest"}],
                "allowances_us": [["w_ash", "*", 200]],
            },
            "roster": ["ForkFest", "AshCloud"],
            "candidate_logs": [capture("candidate.log", "1")],
            "control_logs": {name: [capture(f"{name}.log", "2")]
                             for name in ("reference", "last_qualified", "fixed_baseline")},
        }), encoding="utf-8")
        self.assertEqual(fl_cli.main(["compare", "--input", str(spec), "--output", str(out)]), 0)
        report = json.loads(out.read_text(encoding="utf-8"))
        self.assertFalse(report["passed"])
        (missing,) = report["missing_contexts"]
        self.assertEqual(missing["workload_id"], "w_ash")
        self.assertEqual(missing["required_predecessor"], "ForkFest")
        self.assertEqual(missing["observed_predecessors"], ["boot"])
        self.assertTrue(report["scheduled_followups"])
        for item in report["scheduled_followups"]:
            self.assertEqual((item["workload_id"], item["entry_slot_index"]), ("w_ash", 0))

    def test_cli_replay_ranks_candidates_from_emulator_trace(self) -> None:
        code_bytes = pack_thumb16(0x2005, 0x4770)  # movs r0, #5; bx lr
        manifest = {
            "schema": 1,
            "playlist": ["ForkFest", "AshCloud"],
            "regions": {hl.FLASH_OUTPUT: [0x60010000, 32, hashlib.sha256(code_bytes).hexdigest()]},
            "inputs": {
                "a": {
                    "address": 0x60010000,
                    "size": len(code_bytes),
                    "owners": ["ForkFest"],
                    "sha256": hashlib.sha256(code_bytes).hexdigest(),
                }
            },
            "veneers": {},
            "gates": {},
        }
        trace_spec = self.root / "trace_spec.json"
        trace_out = self.root / "trace_out.json.gz"
        trace_spec.write_text(
            json.dumps({
                "mode": "emulator",
                "segments": {"0x60010000": code_bytes.hex()},
                "manifest": manifest,
                "diagnostic_image_sha256": "1" * 64,
                "workload_id": "w_fork",
                "entry_pc": "0x60010000",
                "frame_numbers": [2],
                "anchor_us_by_frame": {"2": 56_000.0},
                "device_observation": {"source": "teensy40_hardware", "frame_step_counts": {"2": 2}},
            }),
            encoding="utf-8",
        )
        self.assertEqual(fl_cli.main(["trace", "--input", str(trace_spec), "--output", str(trace_out)]), 0)
        tr_json = at.read_trace_json(trace_out)
        self.assertTrue(tr_json["device_validated"])

        report = self._decision("replay", {
            "model": {
                "replacement_policy": "lru",
                "policy_measured": True,
                "sequential_refill_cost_us": [5.0, 5.0],
                "nonsequential_refill_cost_us": [5.0, 5.0],
                "refill_cost_measured": True,
            },
            "reference": {"a": [0x60010000, 4]},
            "candidates": {"cand_1": {"a": [0x60010020, 4]}},
            "workloads": [{"workload_id": "w_fork", "effect": "ForkFest", "trace": str(trace_out)}],
        })
        self.assertEqual(report["ranking"]["status"], "ranked")

    def test_cli_search_writes_shortlist_and_trial_intervals(self) -> None:
        search_spec = self.root / "search_spec.json"
        search_dir = self.root / "search_out"
        search_spec.write_text(json.dumps(self._search_spec()), encoding="utf-8")
        self.assertEqual(
            fl_cli.main(["search", "--input", str(search_spec), "--output-dir", str(search_dir),
                         "--cpsat-time-limit-s", "0"]),
            0,
        )
        s_rep = json.loads((search_dir / "search_report.json").read_text(encoding="utf-8"))
        self.assertEqual(s_rep["status"], "shortlisted")
        self.assertIs(s_rep["preserve_baseline"], True)
        best = json.loads((search_dir / s_rep["shortlist_files"][0]).read_text())
        self.assertEqual(best["schema"], 2)
        trial = json.loads((search_dir / "trial_record.json").read_text())
        self.assertEqual(len(trial["proposed_intervals"]), sum(map(len, best["zones"].values())))

    @staticmethod
    def _cli_policy() -> dict:
        return two_effect_policy("pol-cli", [["w_fork", "*", 200], ["w_ash", "*", 200]])

    def test_cli_schedule_assigns_workloads(self) -> None:
        report = self._decision("schedule", {
            "policy": self._cli_policy(),
            "roster": ["ForkFest", "AshCloud"],
            "boards": ["SER-1", "SER-2"],
            "high_risk_workloads": ["w_fork"],
        })
        self.assertGreaterEqual(report["count"], 1)

    WINNER_FILES = {"hex": b"win-hex-bytes", "elf": b"win-elf", "map": b"win-map"}
    WINNER_SHA = hashlib.sha256(WINNER_FILES["hex"]).hexdigest()
    SELECTION_LOG = "sel_cand.log"
    BASE_FILES = {"hex": b"base-hex", "elf": b"base-elf", "map": b"base-map"}
    CONTROLS = ("reference", "last_qualified", "fixed_baseline")

    def _decision(self, command: str, spec: dict, *options: str, expected_exit: int = 0) -> dict:
        source = self.root / f"{command}.json"
        report = self.root / f"{command}_out.json"
        source.write_text(json.dumps(spec), encoding="utf-8")
        report.unlink(missing_ok=True)
        self.assertEqual(fl_cli.main([command, "--input", str(source), "--output", str(report), *options]),
                         expected_exit)
        return json.loads(report.read_bytes())

    def _selection_logs(self) -> tuple[Path, Path]:
        control = self._write_log("ctrl.log", "0" * 64, 56_000, 52_000)
        candidate = self._write_log(self.SELECTION_LOG, self.WINNER_SHA, 54_000, 52_000)
        return control, candidate

    def _selection_spec(self) -> dict:
        control, candidate = self._selection_logs()
        return {
            "policy": self._cli_policy(),
            "roster": ["ForkFest", "AshCloud"],
            "finalists": [{
                "candidate_id": "cand_1",
                "hex_sha256": self.WINNER_SHA,
                "affected_workloads": ["w_fork"],
                "predicted_headroom_us": {"w_fork": 6_000.0},
            }],
            "control_logs": {name: [str(control)] for name in self.CONTROLS},
            "candidate_logs_by_workload": {"cand_1:w_fork": [str(candidate)]},
        }

    def test_cli_select_applies_acceptance_gates(self) -> None:
        spec = self._selection_spec()
        sel_log = self.root / self.SELECTION_LOG
        selected = self._decision("select", spec | {"ledger_out": str(self.root / "ledger.json")})
        self.assertEqual(selected["winner_id"], "cand_1")
        self.assertEqual(self._decision("select", spec | {"minimum_margin_us": 6_000})["winner_id"], "cand_1")
        for gates in (
            {"minimum_margin_us": 6_001},
            {"eligible_boards": ["SER-9"]},
            {"calibration_digests": [hashlib.sha256(sel_log.read_bytes()).hexdigest()]},
        ):
            with self.subTest(gates=gates):
                self.assertIsNone(self._decision("select", spec | gates)["winner_id"])

    def test_cli_select_quarantines_regressions_beyond_repeatability(self) -> None:
        spec = self._selection_spec()
        finalist = spec["finalists"][0]
        finalist["predicted_headroom_us"]["w_ash"] = 8_100.0
        finalist["affected_workloads"] = ["w_ash", "w_fork"]
        slow_log = self._write_log("slow.log", finalist["hex_sha256"], 54_000, 52_100)
        spec["candidate_logs_by_workload"] = {f"cand_1:{w}": [str(slow_log)] for w in ("w_ash", "w_fork")}
        for repeatability, quarantined in ((99, ["w_ash"]), (100, [])):
            with self.subTest(repeatability_us=repeatability):
                report = self._decision("select", spec | {"repeatability_us": repeatability})
                self.assertEqual(report["quarantined_workloads"], quarantined)

    def test_cli_select_refuses_missing_target_gains(self) -> None:
        spec = self._selection_spec()
        del spec["policy"]["target_min_gains_us"]
        refused = self._decision("select", spec | {"ledger_out": str(self.root / "ledger.json")})
        self.assertIsNone(refused["winner_id"])
        self.assertEqual(refused["policy_issues"], ["missing predeclared target_min_gains_us"])
        self.assertEqual(refused["quarantined_workloads"], [])

    def test_cli_compare_accepts_winner_in_strict_mode(self) -> None:
        control, candidate = self._selection_logs()
        self._decision("compare", {
            "policy": self._cli_policy(),
            "roster": ["ForkFest", "AshCloud"],
            "candidate_logs": [{"path": str(candidate), "run_order": 1}],
            "control_logs": {name: [{"path": str(control), "run_order": 2}] for name in self.CONTROLS},
        }, "--strict")

    @staticmethod
    def _sweep_logs(paths: list[Path], order: int) -> list[dict]:
        return [{"path": str(path), "run_order": order} for path in paths]

    def _recommendation_spec(self) -> dict:
        ledger = self.root / "ledger.json"
        selection = self._selection_spec()
        self._decision("select", selection | {"ledger_out": str(ledger)})
        ev_dir = self.root / "fresh_sweep"
        build_meta = {"commit": "a" * 40, "key": "win"}
        winner = write_sweep_dir(ev_dir, build_meta, (53_500, 51_800), self.WINNER_FILES,
                                 serial_prefix="SER-A", first_build_us=55, next_build_us=35)
        base_meta = {"commit": "a" * 40}
        baseline = write_sweep_dir(self.root / "base_sweep", base_meta, (56_000, 52_000), self.BASE_FILES,
                                   serial_prefix="SER-A")
        policy = selection["policy"]
        for workload in policy["workloads"]:
            workload["required_predecessor"] = "boot"
        return {
            "roster": selection["roster"],
            "challenge": {
                "winner_hex_sha256": build_meta["hex_sha256"],
                "winner_recipe": {"schema": 1, "inputs": {}, "intervals": []},
                "source_tree": "e" * 40,
                "source_commit": "a" * 40,
                "baseline_hex_sha256": base_meta["hex_sha256"],
                "policy_sha256": fl_cli.parse_policy(policy).policy_digest(),
            },
            "build_meta": build_meta,
            "evidence_dir": str(ev_dir),
            "ledger_file": str(ledger),
            "current_source_tree": "e" * 40,
            "current_source_commit": "a" * 40,
            "current_baseline_hex_sha256": base_meta["hex_sha256"],
            "regression": {
                "policy": policy,
                "candidate_logs": self._sweep_logs(winner, 1),
                "control_logs": {name: self._sweep_logs(baseline, 2) for name in self.CONTROLS},
            },
        }

    def test_cli_recommend_accepts_fresh_sweep_in_strict_mode(self) -> None:
        self.assertTrue(self._decision("recommend", self._recommendation_spec(), "--strict")["recommend"])

    def test_cli_recommend_applies_acceptance_gates(self) -> None:
        spec = self._recommendation_spec()
        log = Path(spec["regression"]["candidate_logs"][0]["path"])
        eligible = {"minimum_margin_us": 6_500, "eligible_boards": ["SER-A1", "SER-A2"]}
        self.assertTrue(self._decision("recommend", spec | eligible)["recommend"])
        for gates in (
            {"minimum_margin_us": 6_501},
            {"eligible_boards": ["SER-A1"]},
            {"calibration_digests": [hashlib.sha256(log.read_bytes()).hexdigest()]},
        ):
            with self.subTest(gates=gates):
                self.assertFalse(self._decision("recommend", spec | gates)["recommend"])

    def test_cli_recommend_applies_gates_to_regression_captures(self) -> None:
        spec = self._recommendation_spec()
        repeat = write_sweep_dir(self.root / "repeat_sweep", {"commit": "a" * 40}, (53_600, 51_750),
                                 self.WINNER_FILES, serial_prefix="SER-B")
        base_repeat = write_sweep_dir(self.root / "base_repeat", {"commit": "a" * 40}, (56_100, 52_050),
                                      self.BASE_FILES, serial_prefix="SER-B")
        regression = spec["regression"]
        regression["candidate_logs"] += self._sweep_logs(repeat, 1)
        for logs in regression["control_logs"].values():
            logs += self._sweep_logs(base_repeat, 2)
        self.assertTrue(self._decision("recommend", spec)["recommend"])
        for gates, reason in (
            ({"minimum_margin_us": 6_500}, "below the minimum margin"),
            ({"eligible_boards": ["SER-A1", "SER-A2"]}, "outside the calibration boards"),
            ({"calibration_digests": [hashlib.sha256(repeat[0].read_bytes()).hexdigest()]},
             "reuses a calibration capture"),
        ):
            with self.subTest(regression_gates=gates):
                decision = self._decision("recommend", spec | gates)
                self.assertFalse(decision["recommend"])
                self.assertIn(reason, decision["reason"])

    def test_cli_recommend_requires_current_placement_controls(self) -> None:
        spec = self._recommendation_spec()
        old = write_sweep_dir(
            self.root / "old_sweep", {"commit": "a" * 40}, (56_500, 52_500),
            {"hex": b"old-hex", "elf": b"old-elf", "map": b"old-map"}, serial_prefix="SER-A",
        )
        controls = spec["regression"]["control_logs"]
        for name in self.CONTROLS:
            with self.subTest(older_control=name):
                regression = spec["regression"] | {"control_logs": controls | {name: self._sweep_logs(old, 2)}}
                older = spec | {"regression": regression}
                if name == "fixed_baseline":
                    with redirect_stderr(io.StringIO()) as stderr:
                        self._decision("recommend", older, "--strict")
                    self.assertNotIn("not of the challenge baseline HEX", stderr.getvalue())
                else:
                    self.assertIn("not of the challenge baseline HEX", self.run_failing("recommend", older, "--strict"))

    def test_cli_recommend_rejects_unbound_candidate_logs(self) -> None:
        spec = self._recommendation_spec()
        other = write_sweep_dir(self.root / "other_sweep", {"commit": "a" * 40}, (53_000, 51_500),
                                self.WINNER_FILES, serial_prefix="SER-A")
        spec["regression"]["candidate_logs"] = self._sweep_logs(other, 1)
        self.assertIn("missing from regression.candidate_logs", self.run_failing("recommend", spec, "--strict"))

    def _segment_spec(self) -> dict:
        spec = self._recommendation_spec()
        spec["challenge"]["required_segments"] = [0, 1]
        log = self._write_log("segment1.log", spec["challenge"]["winner_hex_sha256"], 53_500, 51_800, segment=1)
        spec["segment_logs"] = {"1": [str(log)]}
        return spec

    def test_cli_recommend_verifies_required_segments(self) -> None:
        report = self._decision("recommend", self._segment_spec(), "--strict")
        self.assertEqual(report["verified_segments"], [0, 1])

    def test_cli_recommend_rejects_unsupported_segment_logs(self) -> None:
        spec = self._segment_spec()
        for segment, required in (("0", [0, 1]), ("1", [0]), ("01", [0, 1])):
            with self.subTest(segment=segment, required=required):
                invalid = spec | {
                    "challenge": spec["challenge"] | {"required_segments": required},
                    "segment_logs": {segment: spec["segment_logs"]["1"]},
                }
                self.assertIn(f"unsupported segment_logs segments: {segment}",
                              self.run_failing("recommend", invalid, "--strict"))

    def test_cli_recommend_interrupted_job_stays_pending(self) -> None:
        spec = self._segment_spec() | {"job_interrupted": True}
        report = self._decision("recommend", spec, "--strict", expected_exit=1)
        self.assertEqual(report["status"], "pending")

    def test_cli_recommend_rejects_selection_capture_reuse(self) -> None:
        spec = self._segment_spec()
        spec["regression"]["candidate_logs"] = [str(self.root / self.SELECTION_LOG)]
        self.assertIn("reused or copied tuning/prior capture", self.run_failing("recommend", spec, "--strict"))

    def test_cli_falsify_advances_the_safer_strategy(self) -> None:
        report = self._decision("falsify", {
            "shortlist_size": 1,
            "strategies": ["temporal", "planner"],
            "cases": [{
                "case_id": "c1",
                "family": "fam_holdout",
                "held_out": True,
                "layouts": [
                    {
                        "layout_id": "l_good",
                        "worst_peak_us": 54_000.0,
                        "predicted_peak_us": 54_200.0,
                        "safe_gain": True,
                        "independently_qualified": True,
                        "device_minutes": 1.0,
                    },
                    {
                        "layout_id": "l_bad",
                        "worst_peak_us": 60_500.0,
                        "predicted_peak_us": 58_000.0,
                        "allowance_violated": True,
                        "device_minutes": 1.0,
                    },
                ],
                "strategy_rankings": {"temporal": ["l_good", "l_bad"], "planner": ["l_bad", "l_good"]},
            }],
        })
        self.assertEqual(report["verdict"], "advance")


if __name__ == "__main__":
    unittest.main()
