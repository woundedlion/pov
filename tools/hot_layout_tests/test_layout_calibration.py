# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Independent paired experiments for the flash layout timing model."""

import copy
import io
import json
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from fixtures import TempDirCase, write_capture, write_sweep_dir
from hot_layout import LayoutError
import layout_calibration as lc
from layout_records import ModelRecord
import qualify_phantasm as qp


class CalibrationTests(TempDirCase):
    """Fit and verify a model using matched upload transcripts."""

    def setUp(self):
        super().setUp()
        self.model = ModelRecord.from_dict(json.loads(
            (Path(lc.__file__).parent / "phantasm_icache_model.json").read_text(encoding="utf-8")
        ))
        self.images = [c*64 for c in "abcdef"]
        self.refills = dict(zip(self.images, ([100, 100], [110, 98], [98, 106], [104, 101],
                                             [80, 100], [105, 110])))
        self.cert = dict(control_flow_sha256="a"*64, output_sha256="b"*64,
                         warmup_sha256="3"*64, warmup_runs=15)
        frame = dict(**self.cert, refills=self.refills)
        effect = dict(slot=1, predecessor="First", segment=0, rpm=480, mode="standalone",
                      last_qualified_us=58000, fixed_baseline_us=58000, frames={"2": frame})
        self.plan = dict(source_sha="a"*40, boards=["B1", "B2"], f_cpu_hz=600000000,
                         reference=self.images[0], training=self.images[1:4], held_out=self.images[4:],
                         pairs=3, roster=["First", "Second"], objective="headroom_value",
                         workloads={"Second": effect})

    def experiment(self, offset=None):
        """Generate held-out observations with optional unmodeled frame-time offsets."""
        manifest = lc.prepare_manifest(self.plan)
        rows = []
        for i, pair in enumerate(manifest["schedule"]):
            board = pair["board"]
            for image in pair["order"]:
                seq, other = self.refills[image]
                duration = 58000 + i % 3 + (seq - 100) + 2*(other - 100)
                if offset:
                    duration += offset(board, image)
                path = self.root / f"record-{len(rows)}.log"
                setup = 10 + len(rows)
                payload = (
                    "profile selected index=0 segment=0 role=standalone rows=2 rpm=480\n"
                    f"build idx=0 build={setup} window=100 budget=500 margin=400 us\n"
                    "ft 100 2\n"
                    "build idx=1 build=50 window=100 budget=500 margin=400 us\n"
                    f"ft {duration} 2\nft 56000 3\n"
                    "build idx=0 build=50 window=100 budget=500 margin=400 us\n"
                )
                write_capture(path, payload, source_sha=self.plan["source_sha"], hex_sha256=image,
                              port="COM1", serial=board)
                cert = self.cert.copy()
                rows.append(dict(log=path.name, f_cpu_hz=600000000, certificates={"Second": {"2": cert}}))
        evidence = dict(manifest_sha256=manifest["manifest_sha256"], captures=rows,
                        abac_refills_per_period={"B1": 2.94, "B2": 3.0})
        return manifest, evidence

    def test_two_board_held_out_and_round_trip(self):
        """A full-rank fit with untouched layouts enables calibrated ranking."""
        manifest, evidence = self.experiment()
        model = lc.fit_model(manifest, evidence, self.model, self.root)
        self.assertTrue(model.calibrated)
        self.assertTrue(ModelRecord.from_dict(json.loads(json.dumps(model.to_dict()))).calibrated)
        self.assertEqual(model.sequential_refill_cost_us, (1, 1))
        self.assertEqual(model.nonsequential_refill_cost_us, (2, 2))
        self.assertEqual(lc.proposed_margin_us(model), 1)
        self.assertEqual(len(lc.evidence_digests(model)), 180)
        report = model.calibration_report
        self.assertEqual(report["pair_count"], 30)
        self.assertEqual(report["training_frames"], 18)
        self.assertEqual(report["held_out_by_workload"]["B1"]["Second"]["samples"], 6)
        report["proposed_margin_us"] = 0
        self.assertFalse(model.calibrated)

    def test_policy_conflict_keeps_alternatives(self):
        """Discriminatory traces must agree with the selected policy."""
        manifest, evidence = self.experiment()
        evidence["abac_refills_per_period"]["B1"] = 2.0
        model = lc.fit_model(manifest, evidence, self.model, self.root)
        self.assertFalse(model.policy_measured)
        self.assertFalse(model.calibrated)
        self.assertEqual(model.nonsequential_refill_cost_us, self.model.nonsequential_refill_cost_us)
        self.assertEqual(model.calibration_report["quarantined_workloads"], ["Second"])

    def test_manifest_binds_provisional_model(self):
        """A baseline cannot be substituted once validation outcomes are known."""
        manifest = lc.prepare_manifest(self.plan)
        alternative = ModelRecord(sequential_refill_cost_us=(.7, .7))
        with self.assertRaisesRegex(ValueError, "manifest drift"):
            lc.fit_model(manifest, {}, alternative, self.root)

    def test_no_calibration_without_both_boards_improving(self):
        """Pooled gains cannot hide one board's worse p95 error."""
        offsets = {self.images[4]: 12, self.images[5]: -11}
        manifest, evidence = self.experiment(
            lambda board, image: offsets.get(image, 0) if board == "B1" else 0
        )
        model = lc.fit_model(manifest, evidence, self.model, self.root)
        self.assertFalse(model.calibrated)
        report = model.calibration_report
        self.assertEqual(report["held_out_by_board"]["B1"]["absolute_p95_us"], 12)
        self.assertTrue(lc.safe(report["held_out_by_board"]["B1"]))
        self.assertEqual(report["quarantined_workloads"], ["Second"])

    def test_live_limit_false_safe_counts_only_within_proposed_margin(self):
        """A peak on the limit invalidates an admitted candidate."""
        case = dict(actual=60000, predicted=59950, provisional=60001, limit=60010, anchor=59910)
        self.assertEqual(lc.metrics([case], 50, 2)["false_safe_live"], 1)
        self.assertEqual(lc.metrics([case], 51, 2)["false_safe_live"], 0)
        self.assertFalse(lc.safe(lc.metrics([case], 51, 2)))

    def test_held_out_layout_false_safe_cannot_hide_behind_fitted_margin(self):
        bad = self.images[4]
        manifest, evidence = self.experiment(lambda board, image: 2100 if image == bad else 0)
        model = lc.fit_model(manifest, evidence, self.model, self.root)
        self.assertFalse(model.calibrated)
        report = model.calibration_report
        self.assertEqual(report["held_out_safety"][bad]["false_safe_before_margin"], 6)
        self.assertEqual(report["held_out_by_board"]["B1"]["false_safe_live"], 0)
        self.assertEqual(report["held_out_by_board"]["B1"]["false_safe_before_margin"], 3)

    def test_held_out_layout_audit_required_and_bound_to_split(self):
        manifest, evidence = self.experiment()
        model = lc.fit_model(manifest, evidence, self.model, self.root)
        self.assertTrue(model.calibrated)
        for change in ("missing", "training", "unsafe", "incomplete"):
            with self.subTest(change=change):
                altered = copy.deepcopy(model)
                report = altered.calibration_report
                layouts = report["held_out_safety"]
                layout = self.images[4]
                if change == "missing":
                    del report["held_out_safety"]
                elif change == "training":
                    layouts[self.images[1]] = layouts.pop(layout)
                elif change == "unsafe":
                    layouts[layout]["false_safe_before_margin"] = 1
                else:
                    layouts[layout]["samples"] -= 1
                del report["report_sha256"]
                report["report_sha256"] = lc.record_digest(report)
                self.assertFalse(altered.calibrated)

    def test_falsification_and_false_safe_are_quarantined(self):
        """Regression on just one board defeats the calibration."""
        manifest, evidence = self.experiment(
            lambda board, image: 200 if board == "B2" and image == self.images[4] else 0
        )
        model = lc.fit_model(manifest, evidence, self.model, self.root)
        self.assertFalse(model.calibrated)
        report = model.calibration_report
        self.assertEqual(report["coefficients_us"], [1, 2])
        self.assertEqual(report["held_out_by_board"]["B1"]["gain_sign_errors"], 0)
        self.assertEqual(report["held_out_by_board"]["B2"]["gain_sign_errors"], 3)
        self.assertEqual(report["held_out_by_board"]["B2"]["false_safe_controls"], 3)
        self.assertEqual(report["proposed_margin_us"], 200)
        self.assertEqual(report["quarantined_workloads"], ["Second"])

    def test_malformed_evidence(self):
        """Reject missing, reused, mismatched and uncertified captures."""
        manifest, evidence = self.experiment()
        wrong_context = "wrong board, order, clock or firmware"
        for case, message in (
            ("reused", "missing or reused receipt or capture"), ("wrong_board", wrong_context),
            ("missing", "missing or extra captures"), ("order", wrong_context), ("wrong_clock", wrong_context),
            ("manifest", "manifest drift"), ("missing_warmup", "missing warm predecessor capture"),
            ("wrong_output", "missing or divergent replay window"),
        ):
            with self.subTest(case=case):
                data = copy.deepcopy(evidence)
                records = data["captures"]
                cert = records[0]["certificates"]["Second"]["2"]
                if case == "reused":
                    records[4] = records[0]
                elif case == "wrong_board":
                    records[0], records[7] = records[7], records[0]
                elif case == "missing":
                    records.pop()
                elif case == "order":
                    records[0], records[1] = records[1], records[0]
                elif case == "wrong_clock":
                    records[0]["f_cpu_hz"] = 300000000
                elif case == "manifest":
                    data["manifest_sha256"] = "0"*64
                elif case == "missing_warmup":
                    del cert["warmup_sha256"]
                elif case == "wrong_output":
                    cert["output_sha256"] = "0"*64
                with self.assertRaisesRegex(ValueError, message):
                    lc.fit_model(manifest, data, self.model, self.root)

    def test_empty_predecessor_warmup_is_rejected_at_planning(self):
        """A warm workload needs a non-empty predecessor stream."""
        for field, value in (("warmup_sha256", lc.EMPTY_DIGEST), ("warmup_runs", 0)):
            plan = copy.deepcopy(self.plan)
            plan["workloads"]["Second"]["frames"]["2"][field] = value
            with self.subTest(field=field), \
                    self.assertRaisesRegex(ValueError, "empty predecessor warmup"):
                lc.prepare_manifest(plan)

    def test_misspelled_plan_keys_are_rejected(self):
        workload = lambda plan: plan["workloads"]["Second"]
        for where, target in (("plan", lambda plan: plan), ("workload", workload),
                              ("frame", lambda plan: workload(plan)["frames"]["2"])):
            plan = copy.deepcopy(self.plan)
            target(plan)["frame_rnge"] = [2, 5]
            with self.subTest(where), \
                    self.assertRaisesRegex(ValueError, f"unsupported calibration {where} keys.*: frame_rnge"):
                lc.prepare_manifest(plan)

    def test_training_split_and_rank(self):
        """Layout leakage and singular designs cannot produce validated costs."""
        self.assertEqual(lc.fit_costs([(1, 0, -3), (1, 1, 1)]), (0, 1))
        with self.assertRaisesRegex(ValueError, "rank-deficient"):
            lc.fit_costs([(10, 10, 10), (-2, -2, 10)])
        with self.assertRaisesRegex(ValueError, "overlapping"):
            lc.prepare_manifest(dict(self.plan, held_out=self.images[2:5]))
        with self.assertRaisesRegex(ValueError, "three"):
            lc.prepare_manifest(dict(self.plan, pairs=2))

    def test_cli(self):
        """Run the capture planning and calibration commands through JSON files."""
        manifest, evidence = self.experiment()
        plan_file = self.root / "plan.json"
        manifest_file = self.root / "manifest.json"
        evidence_file = self.root / "evidence.json"
        model_file = self.root / "fit.json"
        plan_file.write_text(json.dumps(self.plan), encoding="utf-8")
        evidence_file.write_text(json.dumps(evidence), encoding="utf-8")
        self.assertEqual(lc.main(["prepare", str(plan_file), "--out", str(manifest_file)]), 0)
        self.assertEqual(manifest, json.loads(manifest_file.read_text(encoding="utf-8")))
        self.assertEqual(lc.main(["fit", str(manifest_file), str(evidence_file),
                                  "--out", str(model_file)]), 0)
        self.assertTrue(ModelRecord.from_dict(json.loads(model_file.read_text(encoding="utf-8"))).calibrated)


class PredictionAuditTests(TempDirCase):
    """Compare per-frame forecasts with paired sweeps of a control and a trial."""

    def setUp(self):
        super().setUp()
        self.roster = ["ForkFest", "AshCloud"]
        self.build_meta = dict(commit="2"*40)

    def sweep(self, name, *, draws=(53_000, 52_000), hex_content=b"trial", later_draws_a=()):
        """Write a paired sweep and return its directory and HEX digest."""
        directory = self.root / name
        write_sweep_dir(directory, self.build_meta, draws, {"hex": hex_content, "elf": b"elf", "map": b"map"},
                        later_draws_a=later_draws_a)
        return directory, self.build_meta["hex_sha256"]

    def test_audit_empty_playlist_is_a_tooling_error(self):
        with (patch.object(lc, "phantasm_playlist", side_effect=LayoutError("no show rows")),
              patch.object(sys, "stderr", new_callable=io.StringIO) as errors,
              self.assertRaises(SystemExit) as raised):
            lc.main(["audit", "--baseline", "saved", "--baseline-hex", "a" * 64,
                     "--candidate", "trial", "--candidate-hex", "b" * 64,
                     "--predictions", "frames.csv", "--out", str(self.root / "audit.json")])
        self.assertEqual(raised.exception.code, 2)
        self.assertIn("no show rows", errors.getvalue())

    def test_prediction_audit_separates_trace_error_from_coverage(self):
        before, baseline_hex = self.sweep("saved", hex_content=b"control", later_draws_a=(51_000,))
        after, trial_hex = self.sweep("trial", draws=(51_000, 63_000), later_draws_a=(60_000,))
        predictions = self.root / "frames.csv"
        predictions.write_text(
            "effect,frame,incumbent_us,new_us\nForkFest,2,53000,50000\nAshCloud,2,52000,51900\n",
            encoding="utf-8",
        )
        output = self.root / "audit.json"
        with patch.object(lc, "phantasm_playlist", return_value=self.roster):
            status = lc.main(["audit", "--baseline", str(before), "--baseline-hex", baseline_hex,
                              "--candidate", str(after), "--candidate-hex", trial_hex,
                              "--predictions", str(predictions), "--out", str(output)])
        self.assertEqual(status, 1)
        report = json.loads(output.read_text(encoding="utf-8"))
        self.assertEqual(report.pop("report_sha256"), lc.record_digest(report))
        self.assertEqual(report["predictions_sha256"], qp.digest(predictions))
        self.assertFalse(report["passed"])
        self.assertFalse(report["candidate_passed"])
        self.assertEqual(report["false_safe_effects"], self.roster)
        self.assertEqual(report["retrace_frames"]["ForkFest"], [2, 3])
        self.assertEqual(report["correct_target_direction"], 1)
        self.assertEqual(report["candidate"]["spills"], 1)
        effect = report["effects"]["ForkFest"]
        self.assertEqual(effect["target_gain_us"], 2_000)
        self.assertEqual(effect["peak_gain_us"], -7_000)
        self.assertEqual(effect["timing_error_us"], 1_000)
        self.assertEqual(effect["coverage_gap_us"], 9_000)
        self.assertFalse(effect["unsafe_on_trace"])
        self.assertTrue(report["effects"]["AshCloud"]["unsafe_on_trace"])

    def test_prediction_audit_rejects_shorter_slot_without_credit(self):
        before, baseline_hex = self.sweep("saved", hex_content=b"control", later_draws_a=(57_000,))
        after, trial_hex = self.sweep("trial")
        forecasts = self.root / "frames.csv"
        forecasts.write_text("effect,frame,incumbent_us,new_us\nForkFest,3,57000,55500\n"
                             "AshCloud,2,52000,52000\n", encoding="utf-8")
        report = lc.audit_predictions(before, after, baseline_hex, trial_hex,
                                      forecasts, roster=self.roster)
        self.assertFalse(report["passed"])
        self.assertEqual(report["missing_frames"], 1)
        self.assertEqual(report["matched_targets"], 1)
        effect = report["effects"]["ForkFest"]
        self.assertEqual(effect["missing_predictions_on_device"], [3])
        self.assertIsNone(effect["target_gain_us"])
        self.assertIsNone(effect["peak_gain_us"])
        self.assertEqual(effect["matched_peak_gain_us"], 0)
        self.assertIsNone(effect["timing_error_us"])

    def test_prediction_audit_validates_identity_and_anchors(self):
        before, baseline_hex = self.sweep("saved", hex_content=b"control")
        after, trial_hex = self.sweep("trial", draws=(51_000, 51_100))
        forecasts = self.root / "frames.csv"
        header = "effect,frame,incumbent_us,new_us\n"
        fork = "ForkFest,2,53000,51500\n"
        ash = "AshCloud,2,52000,51200\n"

        def run():
            return lc.audit_predictions(before, after, baseline_hex, trial_hex, forecasts, roster=self.roster)

        for rows in (fork, fork + fork + ash, fork.replace("53000", "52999") + ash,
                     fork.replace("51500", "nan") + ash, fork.replace(",2,", ",3,") + ash):
            forecasts.write_text(header + rows, encoding="utf-8")
            with self.assertRaises(ValueError):
                run()
        for column, message in (("baseline_hex", "wrong prediction HEX"), ("baseline-hex", "baseline-hex")):
            forecasts.write_text("".join(f"{line},{field}\n" for line, field in zip(
                (header + fork + ash).splitlines(), (column, trial_hex, trial_hex))), encoding="utf-8")
            with self.subTest(column), self.assertRaisesRegex(ValueError, message):
                run()
        forecasts.write_text(header + fork + ash, encoding="utf-8")
        self.assertTrue(run()["passed"])
        with self.assertRaisesRegex(ValueError, "different HEX"):
            lc.audit_predictions(before, after, baseline_hex, "1"*64, forecasts, roster=self.roster)
        receipt = after / "full-sweep-COM3.run.log"
        text = receipt.read_text(encoding="utf-8")
        receipt.write_text(text.replace("SER-1", "SER-3"), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "schedule mismatch"):
            run()
        receipt.write_text(text.replace("ft 51000", "ft 51001"), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "serial transcript"):
            run()


if __name__ == "__main__":
    unittest.main()
