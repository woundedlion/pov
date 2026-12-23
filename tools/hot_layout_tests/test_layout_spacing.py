# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Transfer communities, ring distances and held-out ranking."""

from array import array
import json
from pathlib import Path
import sys
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import layout_coactivity as coactivity
import layout_compact as compact
import layout_spacing as spacing


def runs(*ids):
    return array("I", (i for section in ids for i in (section, 0, 4, 1)))


class GeometryTests(unittest.TestCase):
    def test_cliques_connected_by_one_transfer_stay_separate(self):
        edges = np.array([[0, 20, 0, 0], [20, 0, 1, 0], [0, 1, 0, 20], [0, 0, 20, 0]])
        self.assertEqual(spacing.communities(edges).tolist(), [0, 0, 1, 1])
        vectors = spacing.embedding(edges, 2)
        self.assertEqual(vectors.shape, (4, 2))
        np.testing.assert_allclose(np.linalg.norm(vectors, axis=1), 1)

    def test_ring_wrap_and_cluster_overlap(self):
        graph = spacing.Geometry("ABCDEF", runs(*([0, 1] * 20 + [2, 3] * 20 + [4, 5] * 20)))
        layout = {k: (i * 32, 4) for i, k in enumerate(graph.keys)}
        new = {k: (i * spacing.RING, 4) for i, k in enumerate(graph.keys)}
        self.assertEqual(graph.count, 3)
        self.assertEqual(graph.evaluate(layout)["third"], 0)
        after = graph.evaluate(new)
        self.assertAlmostEqual(after["third"], 1 / 3)
        self.assertEqual(after["ring"], 0)
        self.assertGreater(after["distance"], 0)
        self.assertEqual(spacing.ring_distance(16380), 4)
        self.assertEqual(spacing.ring_distance(-16380), 4)

    def test_run_crossings_and_relative_transfer_phase(self):
        graph = spacing.Geometry("AB", array("I", [0, 0, 8, 3, 1, 0, 4, 1]))
        aligned = graph.evaluate({"A": (0, 8), "B": (32, 4)})
        shifted = graph.evaluate({"A": (28, 8), "B": (32, 4)})
        self.assertEqual(aligned["aligned_8"], 1)
        self.assertEqual(aligned["cross_32"], 0)
        self.assertEqual(shifted["aligned_8"], .25)
        self.assertEqual(shifted["cross_8"], .75)
        self.assertEqual(shifted["cross_32"], .75)
        self.assertEqual(shifted["gap_8"], 3)
        self.assertEqual(shifted["gap_32"], 3)
        self.assertEqual(shifted["landing_8"], 1)
        self.assertEqual(shifted["set_alias"], 1)

    def test_modulo_features_repeat_after_a_ring(self):
        graph = spacing.Geometry("AB", runs(0, 1, 0))
        before = graph.evaluate({"A": (0, 4), "B": (32, 4)})
        after = graph.evaluate({"A": (0, 4), "B": (32 + spacing.RING, 4)})
        self.assertNotEqual(before["within"], after["within"])
        for key in ("gap_8", "gap_32", "gap_128", "set_alias", "set_gap", "aligned_16", "cross_32"):
            self.assertEqual(before[key], after[key])

    def test_single_section_has_no_transfer_distance(self):
        graph = spacing.Geometry(["x"], runs(0))
        values = graph.evaluate({"x": (32, 4)})
        self.assertTrue(all(v == 0 for k, v in values.items() if not k.startswith("aligned_")))
        self.assertEqual(values["aligned_32"], 1)
        with self.assertRaises(ValueError):
            spacing.Geometry([], runs())

    def test_cluster_splits_do_not_cancel_across_groups(self):
        graph = spacing.Geometry("ABCD", array("I", [0, 0, 8, 3, 1, 0, 4, 1,
                                                    2, 0, 8, 3, 3, 0, 4, 1]))
        base = dict(A=(0, 8), B=(64, 4), C=(124, 8), D=(192, 4))
        moved = dict(base, A=(28, 8), C=(96, 8))
        self.assertEqual(graph.count, 2)
        self.assertEqual(graph.evaluate(base)["cross_32"], graph.evaluate(moved)["cross_32"])
        delta = spacing.alignment.changes(graph.aligned(base), graph.aligned(moved))
        for k in ("entry_8", "entry_32", "split_8", "split_32"):
            self.assertEqual(delta[k + "_loss"], 3 / 8)
            self.assertEqual(delta[k + "_gain"], 3 / 8)

    def test_distinct_lines_within_a_cluster_include_run_interiors(self):
        ring = spacing.RING
        graph = spacing.Geometry("ABC", array("I", [0, 0, 96, 1, 1, 0, 4, 2, 2, 0, 4, 4]))
        layout = dict(A=(0, 96), B=(ring + 32, 4), C=(2 * ring + 32, 4))
        self.assertEqual(graph.count, 1)
        self.assertAlmostEqual(graph.aligned(layout)["internal_excess"], 1 / 9)
        self.assertEqual(graph.aligned(dict(layout, C=(ring + 40, 4)))["internal_excess"], 0)

    def test_adjacent_communities_merge_shared_lines_before_pressure(self):
        ring = spacing.RING
        graph = spacing.Geometry("ABCD", runs(*([0, 1] * 8 + [2, 3] * 8)))
        layout = dict(A=(0, 4), B=(ring, 4), C=(4, 4), D=(32, 4))
        self.assertEqual(graph.count, 2)
        self.assertEqual(graph.aligned(layout)["joint_excess"], 0)
        pressure = graph.aligned(dict(layout, C=(2 * ring + 4, 4)))
        self.assertEqual(pressure["internal_excess"], 0)
        self.assertAlmostEqual(pressure["joint_excess"], .25)


class CoactivityTests(unittest.TestCase):
    def graph(self, raw, **options):
        data = np.frombuffer(raw, dtype=np.uint32).reshape(-1, 4)
        traffic = np.array([[0, 9, 0], [1, 0, 9], [0, 1, 0]])
        return coactivity.Coactivity(data, data[:, 0].astype(np.int64), np.arange(3), traffic, **options)

    def test_recurring_chain_can_compete_without_an_end_to_end_transfer(self):
        graph = self.graph(runs(0, 1, 2, 1, 0, 1, 2, 1))
        ring = spacing.RING
        v = graph.evaluate(np.array([0, ring, 2 * ring]))
        self.assertEqual(v["co_0_indirect_overlap"], 1)
        self.assertEqual(v["co_0_indirect_excess"], .25)
        self.assertEqual(v["co_0_triple_excess"], .25)
        v = graph.evaluate(np.array([0, ring + 32, 2 * ring]))
        self.assertEqual(v["co_0_indirect_overlap"], .5)
        self.assertEqual(v["co_0_indirect_excess"], 0)
        self.assertEqual(v["co_32_triple_excess"], .125)

    def test_shared_physical_line_and_separate_windows_do_not_make_triples(self):
        ring = spacing.RING
        graph = self.graph(runs(0, 1, 2, 0, 1, 2))
        self.assertTrue(all(v == 0 for v in graph.evaluate(np.array([0, 4, ring])).values()))
        graph = self.graph(runs(0, 1, 0, 1, 1, 2, 1, 2), width=4)
        self.assertTrue(all(v == 0 for v in graph.evaluate(np.array([0, ring, 2 * ring])).values()))

    def test_repetitions_and_half_window_recurrence(self):
        graph = self.graph(array("I", [0, 0, 4, 1, 1, 0, 4, 5, 2, 0, 4, 1]))
        self.assertEqual(graph.owner.tolist(), [1])
        self.assertEqual(graph.weight.tolist(), [5])
        graph = self.graph(runs(0))
        self.assertTrue(all(v == 0 for v in graph.evaluate(np.array([0])).values()))


class SpacingStudy(unittest.TestCase):
    def setUp(self):
        self.controls = {"E": dict(serial="42", frames={5: 10}, placement={"A": (0, 4), "B": (32, 4)})}
        self.metas = {"E": SimpleNamespace(selectors=["A", "B"], windows=[SimpleNamespace(frame=5)])}
        self.rows = [dict(target=True, frame=5, effect="E", campaign="focused/42/boot", serial="42",
                          hex=str(k), placement=str(k), log_sha256=str(k), features=dict(replay_gain_us=k),
                          actual_gain_us=k, eligible=k != 3) for k in range(1, 7)]
        self.slots = [dict(hex=str(k), placement={"A": (0, 4), "B": (32 * k, 4)}) for k in range(1, 7)]
        self.protocol = dict(discovery=["1", "2", "3"], followup=["4", "5", "6"])

    def evaluate(self):
        with patch.object(compact, "load_compact_window_runs", return_value=runs(0, 1, 0)):
            return spacing.study(self.rows, self.slots, self.controls, self.metas, self.protocol)

    def test_sibling_exclusion_and_failure_credit(self):
        result = self.evaluate()
        json.dumps(result, allow_nan=False)
        self.assertEqual(result["unseen"]["effects"], 0)
        self.assertEqual(result["followup"]["summary"]["embedding"]["accuracy"], 0.5)
        self.assertEqual(result["cross_validation"]["summary"]["mixed"]["regret_us"], 2)
        self.assertEqual(result["followup"]["summary"]["mixed"]["regret_us"], 0)

    def test_disallow_leakage_and_capture_mismatches(self):
        self.rows[3]["placement"] = "1"
        with self.assertRaisesRegex(ValueError, "alias"):
            self.evaluate()
        self.rows[3]["placement"] = "4"
        self.rows[3]["serial"] = "99"
        with self.assertRaisesRegex(ValueError, "board"):
            self.evaluate()

    def test_relinked_veneer_preserves_spacing_features(self):
        expected = self.evaluate()["records"]
        self.metas["E"].selectors[0] = "veneer:x|call"
        for slot in [self.controls["E"], *self.slots]:
            placement = slot["placement"]
            placement["veneer:call"] = placement.pop("A")
        self.assertEqual(self.evaluate()["records"], expected)

    def test_missing_label_stays_visible(self):
        self.rows.pop()
        self.assertEqual(self.evaluate()["missing_labels"], ["6"])

    def test_predictions_need_no_outcomes_and_ignore_same_effect_training(self):
        results = self.evaluate()["records"]
        offered = [dict(features=r["features"]) for r in results["followup"]]
        scores = spacing.predict("E", offered, results["discovery"])
        np.testing.assert_array_equal(scores["mixed+alignment"], scores["mixed"])

    def test_forecast_features_reproduce_measured_features(self):
        result = self.evaluate()["records"]
        trials = [dict(effect="E", path=s["hex"], placement=s["hex"], moved={"B": s["placement"]["B"]},
                       target=dict(frames=[5]), predictions=dict(mixed=int(s["hex"]))) for s in self.slots[3:]]
        with patch.object(compact, "load_compact_window_runs", return_value=runs(0, 1, 0)):
            predictions = spacing.forecasts(trials, self.controls, self.metas, result["discovery"])
            self.assertEqual([r["features"] for r in predictions["E"]],
                             [r["features"] for r in result["followup"]])
            training = [dict(r, effect="Other", features=dict(r["features"], entry_8_loss=i / 10))
                        for i, r in enumerate(result["discovery"])]
            trials[-1]["moved"] = {"B": (36, 4)}
            offered = spacing.forecasts(trials, self.controls, self.metas, training)["E"]
            self.assertNotEqual(offered[-1]["alignment_terms"]["entry_8_loss"], 0)
            for row in offered:
                self.assertAlmostEqual(sum(row["alignment_terms"].values()), row["scores"]["mixed+alignment"])
                self.assertEqual(row["alignment_terms"]["mixed"], row["scores"]["mixed"])
            trials[0]["target"]["frames"] = [4]
            with self.assertRaisesRegex(ValueError, "forecast targets"):
                spacing.forecasts(trials, self.controls, self.metas, result["discovery"])
            self.metas["E"].windows.append(SimpleNamespace(frame=5))
            with self.assertRaisesRegex(ValueError, "duplicate target"):
                spacing.forecasts(trials, self.controls, self.metas, result["discovery"])


if __name__ == "__main__":
    unittest.main()
