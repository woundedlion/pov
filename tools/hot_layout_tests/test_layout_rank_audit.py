# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Frozen frame-counter and predeclared surrogate audits."""

import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from fixtures import TempDirCase
import layout_rank_audit as audit


#: Proposals that each seed journals.
PROPOSALS = 20


def observation(score, ok=True):
    return dict(score=score, admissible=ok, peaks={"A": 50000 - score})


class MetricsTests(unittest.TestCase):
    def test_exact_admissibility_determines_rank_cohort(self):
        estimates = {i: observation(value, i != 0) for i, value in enumerate((2, 2, 1, 0, 100))}
        results = {i: observation(value, i != 4) for i, value in enumerate((4, 3, 2, 1, 0))}
        report = audit.metrics(estimates, results)
        self.assertEqual(report["false_accepts"], 1)
        self.assertEqual(report["false_rejects"], 1)
        self.assertAlmostEqual(report["spearman"], 0.948683298)
        self.assertEqual(report["top_four_recall"], 1)
        self.assertEqual(report["absolute_peak_error_us"], dict(p50=1, p95=100, p100=100))

    def test_degenerate_metrics_are_undefined(self):
        values = {i: observation(0) for i in range(3)}
        report = audit.metrics(values, values)
        self.assertIsNone(report["top_four_recall"])
        self.assertIsNone(report["spearman"])

    def test_mismatched_rosters_and_non_finite_scores_are_rejected(self):
        for changed in (dict(peaks={"B": 1}), dict(score=float("nan")), dict(admissible=None)):
            with self.subTest(changed=changed), self.assertRaises(ValueError):
                audit.metrics({"id": observation(2)}, {"id": observation(2) | changed})

    def test_changed_fixture_cannot_certify_history(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / "refinement-audit.csv").write_text("not the pinned run")
            report = audit.historical(root)
            self.assertTrue(all(g["status"] == "unverified" for g in report["gates"].values()))
            self.assertIn("refinement-audit.csv", report["missing_or_changed"])

    def test_frozen_counter_replay_detects_one_refill_drift(self):
        workloads = [f"W{i}:s0" for i in range(46)]
        anchors = [dict(effect=w.split(":")[0], frame=f, baseline_us=50000, untraced_peak_us=0)
                   for w in workloads for f in (1, 2)]
        model = audit.ModelRecord(sequential_refill_cost_us=(1, 1),
                                  nonsequential_refill_cost_us=(1, 1))
        trial = dict(model=model.to_dict(), workload_floors={
            w: dict(optimal_refills=2) for w in workloads})
        ids = ["incumbent", *[f"c{i}" for i in range(16)]]
        scores = {cid: audit.lm.compute_headroom_value([10000] * 46) for cid in ids}
        counters = [f"{cid} {w} {f} 2 1 1" for cid in ids for w in workloads for f in (1, 2)]
        saved = dict(candidates=[dict(
            candidate_id=cid, total_refills_by_workload=dict.fromkeys(workloads, 4),
            workload_evaluations={w: dict(predicted_peak_u_us=50000) for w in workloads},
        ) for cid in ids])
        report = audit._replay(saved, trial, scores, anchors, counters)
        self.assertEqual(report["status"], "pass")
        counters[-1] = "c15 W45:s0 2 3 1 1"
        report = audit._replay(saved, trial, scores, anchors, counters)
        self.assertEqual(report["status"], "fail")
        self.assertFalse(report["observed"]["totals_match"])
        self.assertEqual(report["observed"]["max_peak_error_us"], model.upper_refill_cost_us())


class AuditTests(TempDirCase):
    def setUp(self):
        super().setUp()
        root = self.root
        self.logs = [root / f"{seed}.jsonl" for seed in range(5)]
        self.manifest = root / "manifest"
        self.plan = root / "plan"
        self.lock = root / "lock"
        self.config = dict(coverage_revision="r1", objective="headroom_value")
        self.manifest.write_text(json.dumps(self.config))
        audit.plan(self.plan, self.manifest, self.logs)

    def emit(self, seed, event, **fields):
        row = dict(schema=1, event=event, seed=seed, search_key=f"search-{seed}",
                   **self.config, **fields)
        with self.logs[seed].open("a", encoding="utf-8") as stream:
            stream.write(json.dumps(row) + "\n")

    def predictions(self, *, duplicate=False, random=True):
        for seed in range(5):
            self.emit(seed, "start")
            for i in range(PROPOSALS):
                score = seed * PROPOSALS + i
                sampling = ("near-limit", "rejected", "random" if random else "leader")[i % 3]
                self.emit(seed, "proposal", proposal_id=str(i), start_id=0, sampling=sampling,
                          canonical_key=str(i if duplicate else score),
                          estimated=observation(score, sampling != "rejected"),
                          raw_estimated=observation(-score))

    def test_blind_lock_then_resume(self):
        self.predictions()
        audit.lock(self.lock, self.plan)
        self.assertEqual(audit.score(self.lock)["gates"]["corrected_ranking"]["status"],
                         "unverified")
        for seed in range(5):
            self.emit(seed, "resume")
            for i in range(PROPOSALS):
                self.emit(seed, "complete", proposal_id=str(i), exact=observation(seed * PROPOSALS + i))
            self.emit(seed, "shortlist", proposal_ids=["19"])
        report = audit.score(self.lock)
        self.assertEqual(report["gates"]["corrected_ranking"]["status"], "pass")
        self.assertEqual(report["promotion"]["top_four_recall"], 0.25)
        self.assertTrue(report["promotion"]["exact_winner_retained"])
        self.assertAlmostEqual(report["raw"]["spearman"], -1)
        self.emit(0, "complete", proposal_id="1", exact=observation(1))
        with self.assertRaisesRegex(ValueError, "duplicate"):
            audit.score(self.lock)

    def test_short_journal_must_finish_before_later_rounds_can_be_locked(self):
        self.predictions()
        short = self.logs[-1]
        short.write_text("".join(short.read_text().splitlines(keepends=True)[:-1]))
        self.emit(0, "proposal", proposal_id="20", start_id=0, sampling="random",
                  canonical_key="100", estimated=observation(100))
        with self.assertRaisesRegex(ValueError, "incomplete journal"):
            audit.lock(self.lock, self.plan)
        self.assertFalse(self.lock.exists())
        self.emit(4, "shortlist", proposal_ids=[])
        audit.lock(self.lock, self.plan)
        self.assertIn("100", audit.score(self.lock)["missing_exact"])

    def test_changed_prediction_and_lock_overwrite(self):
        self.predictions()
        audit.lock(self.lock, self.plan)
        with self.assertRaises(FileExistsError):
            audit.lock(self.lock, self.plan)
        log = self.logs[0]
        log.write_text(log.read_text().replace('"score": 0', '"score": 1'))
        with self.assertRaisesRegex(ValueError, "differ"):
            audit.score(self.lock)

    def test_duplicate_packed_layouts_are_not_counted(self):
        self.predictions(duplicate=True)
        with self.assertRaisesRegex(ValueError, "only 20"):
            audit.lock(self.lock, self.plan)

    def test_missing_random_stratum(self):
        self.predictions(random=False)
        with self.assertRaisesRegex(ValueError, "random"):
            audit.lock(self.lock, self.plan)

    def test_refuses_hindsight_and_stale_coverage(self):
        self.config["coverage_revision"] = "other"
        self.predictions()
        with self.assertRaisesRegex(ValueError, "fresh"):
            audit.plan(self.lock, self.manifest, self.logs)
        with self.assertRaisesRegex(ValueError, "identity"):
            audit.lock(self.lock, self.plan)

    def test_plan_refuses_a_misspelled_seed_list(self):
        self.manifest.write_text(json.dumps(self.config | {"seed": [1]}))
        with self.assertRaisesRegex(ValueError, "benchmark manifest keys: seed"):
            audit.plan(self.lock, self.manifest, [self.root / "fresh.jsonl"])

    def test_refuses_post_replay_prediction(self):
        self.emit(0, "start")
        self.emit(0, "complete", proposal_id="x", exact=observation(1))
        with self.assertRaisesRegex(ValueError, "unpaired"):
            audit.lock(self.lock, self.plan)


if __name__ == "__main__":
    unittest.main()
