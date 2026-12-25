# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Search journal recovery, proposal identity and paired improvement attribution."""

from dataclasses import replace
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import layout_model as lm
from layout_telemetry import CandidateLog, read_events


def _scored(cid, peak):
    """One validated ordered workload with the same controls for both layouts."""
    ev = lm.WorkloadEvaluation("ordered", predicted_peak_u_us=peak, anchor_peak_us=59000)
    return SimpleNamespace(candidate_id=cid, layout=lm.CandidateLayout(cid, {"A": ev}),
                           resolved=SimpleNamespace(canonical_key=(2, cid)),
                           total_refills_by_workload={"A": 50})


class JournalTests(unittest.TestCase):
    """Check identity and recovery separately from the optimizer."""

    def setUp(self):
        """Use a fresh search directory for each journal."""
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name) / "search" / "trial.jsonl"

    def _open(self, **kwargs):
        """Open a run and establish the reference for exact admission."""
        journal = CandidateLog(self.path, "config", 1, "coverage", objective="max_min", **kwargs)
        journal.propose("reference", None, "baseline", (2, "reference"))
        journal.complete("reference", _scored("reference", 59000))
        return journal

    def test_prediction_survives_torn_result_and_resume(self):
        """A resumed estimate cannot use future replay evidence."""
        journal = self._open()
        journal.propose("b", "reference", "shift", (2, "b"), estimated={"windows": {"A": {"8": 57500}}})
        prior = self.path.read_bytes()
        with self.path.open("ab") as stream:
            stream.write(b'{"event":"complete"')
        for _ in range(2):
            journal = self._open()
            journal.propose("b", "reference", "shift", (2, "b"), estimated={"score": 0})
            journal.complete("b", _scored("b", 58000), windows={"A": [8]}, limits={"A": 59150},
                             predictions={"A": SimpleNamespace(frame_predictions_us=(58000,),
                                                                predicted_peak_u_us=58900)})
        self.assertTrue(self.path.read_bytes().startswith(prior))
        records = read_events(self.path)
        completed = [r for r in records if r["event"] == "complete"]
        self.assertEqual([r["proposal_id"] for r in completed], ["reference", "b"])
        result = completed[1]
        self.assertEqual(result["exact_gain"], 1000)
        self.assertEqual(result["exact"]["slack"]["A"], 250)
        self.assertEqual(result["exact"]["refills"]["A"], 50)
        self.assertEqual(result["residuals_us"]["A"]["8"], 500)
        self.assertTrue(result["exact"]["admissible"])
        self.assertGreater(result["exact_gain_per_s"], 0)

    def test_unvalidated_candidate_is_journaled_with_its_coverage_gap(self):
        """A candidate excluded from ranking names the workload that excluded it."""
        journal = self._open()
        journal.propose("b", "reference", "shift", (2, "b"))
        scored = _scored("b", 58000)
        scored.layout = lm.CandidateLayout("b", {
            "A": replace(scored.layout.workload_evaluations["A"], validated=False),
        })
        journal.complete("b", scored)
        exact = read_events(self.path)[-1]["exact"]
        self.assertFalse(exact["admissible"])
        self.assertEqual(len(exact["reasons"]), 1)
        self.assertRegex(exact["reasons"][0], "^A: degraded ordered coverage")

    def test_rejection_identity_and_changed_coverage(self):
        """The same proposal is rejected once within each coverage revision."""
        journal = self._open()
        cid = journal.proposal_id({"B": 0, "A": 2}, "reference", "swap", 7)
        for _ in range(2):
            journal.propose(cid, "reference", "swap", None)
            journal.reject(cid, "infeasible")
        self.assertEqual(sum(r["event"] == "rejected" for r in read_events(self.path)), 1)
        with self.assertRaisesRegex(ValueError, "conflicting disposition"):
            journal.reject(cid, "duplicate")
        with self.assertRaisesRegex(ValueError, "changed lineage"):
            journal.propose(cid, "reference", "shift", None)
        with self.assertRaisesRegex(ValueError, "changed packed recipe"):
            journal.propose(cid, "reference", "swap", (2, 5))
        prior = self.path.read_bytes()
        next_run = CandidateLog(self.path, "config", 1, "next", objective="max_min")
        self.assertNotEqual(cid, next_run.proposal_id({"A": 2, "B": 0}, "reference", "swap", 7))
        self.assertEqual(len(read_events(self.path)), 1)
        self.assertTrue(self.path.read_bytes().startswith(prior))

    def test_admission_and_rebuild(self):
        """A control violation remains scored but inadmissible."""
        journal = self._open()
        journal.propose("c", "reference", "recolor", (2, "c"))
        journal.complete("c", _scored("c", 60100))
        result = read_events(self.path)[-1]
        self.assertFalse(result["exact"]["admissible"])
        self.assertTrue(result["exact"]["reasons"])
        self.assertEqual(result["exact_gain"], -1100)
        prior = self.path.read_bytes()
        self._open(rebuild=True)
        self.assertEqual(len(read_events(self.path)), 3)
        self.assertTrue(self.path.read_bytes().startswith(prior))
