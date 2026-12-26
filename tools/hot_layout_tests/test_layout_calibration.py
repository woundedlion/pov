# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Independent paired experiments for the flash layout timing model."""

import copy
import json
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from fixtures import TempDirCase, write_capture
import layout_calibration as lc
from layout_records import ModelRecord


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


if __name__ == "__main__":
    unittest.main()
