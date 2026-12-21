# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Ordered speculative flash replay."""

from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import layout_native as native
from layout_replay import CALL, CONDITIONAL, INDIRECT, JUMP

try:
    import numpy as np
except ImportError:
    raise unittest.SkipTest("fetch replay requires NumPy")


def replay(runs, sites=(), bases=(0x1000, 0x2000, 0x3000), **kwargs):
    return native.fetch_replay(
        np.array(runs, np.uint32).reshape(-1, 4), np.array(bases, np.uint32),
        np.array(sites, np.uint32).reshape(-1, 5), native.FetchConfig(**kwargs),
    )


@unittest.skipUnless(native.enabled() and hasattr(native._backend(), "layout_fetch_v1"),
                     "build HS_LAYOUT_NATIVE with ordered fetch support")
class OrderedFetch(unittest.TestCase):
    def test_pending_forward_fill_hides_work(self):
        runs = [[0, 0, 64, 1]]
        off = replay(runs, prefetch_bytes=0)
        on = replay(runs, prefetch_bytes=64)
        self.assertEqual((off.stall_cycles, off.busy_cycles, off.buffer_hits), (584, 584, 0))
        self.assertEqual((on.stall_cycles, on.busy_cycles, on.buffer_hits), (476, 484, 1))
        self.assertEqual(off.elapsed_cycles - on.elapsed_cycles, 100 + 8)

    def test_completed_prefetch_is_free(self):
        result = replay([[0, 0, 32, 30], [0, 32, 4, 1]], prefetch_bytes=64)
        self.assertEqual((result.buffer_hits, result.stall_cycles, result.busy_cycles), (1, 292, 484))
        self.assertEqual(result.elapsed_cycles, 292 + 30 * 8 + 1)

    def test_busy_time_is_clipped_to_draw(self):
        result = replay([[0, 0, 2, 1]])
        self.assertEqual((result.stall_cycles, result.busy_cycles, result.elapsed_cycles), (292, 293, 293))

    def test_distant_request_pays_abort_and_restart(self):
        runs = [[0, 0, 32, 1], [1, 0, 4, 1]]
        result = replay(runs, abort_cycles=25)
        self.assertEqual((result.aborts, result.stall_cycles), (1, 2 * 292 + 25))
        self.assertEqual(replay(runs, prefetch_bytes=0).aborts, 0)

    def test_predicted_call_joins_outstanding_fill(self):
        runs = [[0, 0, 32, 1], [1, 0, 4, 1]]
        call = replay(runs, [[0, 28, 4, CALL, 0x2000]], prefetch_bytes=0)
        self.assertEqual((call.demand_misses, call.speculative_misses, call.wrong_predictions), (1, 1, 0))
        self.assertEqual(call.stall_cycles, 2 * 292 - 1)

    def test_wrong_path_delays_new_flash_read(self):
        runs = [[0, 0, 32, 1], [1, 0, 4, 1]]
        result = replay(runs, [[0, 30, 2, CONDITIONAL, 0x2000]], prefetch_bytes=0)
        self.assertEqual((result.demand_misses, result.speculative_misses, result.wrong_predictions), (2, 1, 1))
        self.assertEqual(result.stall_cycles, 3 * 292 - 1)

    def test_wrong_path_overlaps_resident_execution(self):
        result = replay([[1, 0, 4, 1], [0, 0, 32, 1], [1, 0, 4, 1]],
                        [[0, 30, 2, CONDITIONAL, 0x2000]], prefetch_bytes=0, branch_cycles=5)
        self.assertEqual((result.stall_cycles, result.busy_cycles), (2 * 292 + 5, 2 * 292 + 7))

    def test_repeated_back_edge_predicts_exit_as_taken(self):
        sites = [[0, 30, 2, CONDITIONAL, 0x1000]]
        repeated = replay([[0, 0, 32, 10], [0, 32, 4, 1]], sites)
        expanded = replay([[0, 0, 32, 1]] * 10 + [[0, 32, 4, 1]], sites)
        self.assertEqual((repeated.branches, repeated.wrong_predictions), (10, 1))
        self.assertEqual(repeated, expanded)

    def test_internal_fallthrough_and_unknown_final_outcome(self):
        result = replay([[0, 0, 16, 1]], [[0, 2, 2, CONDITIONAL, 0x1000], [0, 14, 2, INDIRECT, 0]])
        self.assertEqual((result.branches, result.wrong_predictions), (1, 1))
        self.assertEqual(replay([[0, 0, 4, 1], [1, 0, 4, 1]], [[0, 0, 4, CALL, 0x3000]]).branches, 0)

    def test_prediction_learns_recurring_indirect_target(self):
        runs = [[0, 0, 2, 1], [1, 0, 4, 1]] * 12
        sites = [[0, 0, 2, INDIRECT, 0]]
        predictor = native.Predictor(kinds=15, reach=0)
        self.assertEqual(replay(runs, sites, predictor=predictor).wrong_predictions, 1)
        self.assertEqual(replay(runs, sites, dynamic=False).wrong_predictions, 12)
        self.assertEqual(replay(runs, sites, predictor=native.Predictor()).wrong_predictions, 12)

    def test_truncated_tag_can_predict_another_target(self):
        sites = [[0, 0, 2, JUMP, 0x2000], [2, 0, 2, JUMP, 0x1000]]
        runs = [[0, 0, 2, 1], [1, 0, 2, 1], [2, 0, 2, 1], [0, 0, 2, 1]]
        predictor = native.Predictor(kinds=15, reach=0)
        self.assertEqual(replay(runs, sites, predictor=predictor).wrong_predictions, 0)
        self.assertEqual(replay(runs, sites, predictor=predictor, tag_bits=12).wrong_predictions, 1)

    def test_hits_do_not_refresh_round_robin_order(self):
        result = replay([[i, 0, 4, 1] for i in (0, 1, 0, 2, 0)], bases=(0x1000, 0x5000, 0x9000))
        self.assertEqual(result.demand_misses, 4)

    def test_rejects_invalid_sites_and_spans(self):
        for site in ([[0, 0, 2, 4, 0]], [[1, 0, 2, 1, 0], [0, 0, 2, 2, 0]], [[0, 2, 4, 0, 0]],
                     [[0, 0, 4, 0, 0], [0, 2, 2, 0, 0]], [[0, 0, 3, 0, 0]], [[0, 1, 2, 1, 0]]):
            with self.assertRaises(ValueError):
                replay([[0, 0, 4, 1]], site)
        with self.assertRaises(ValueError):
            replay([[0, 2, 4, 1]], [[0, 0, 4, 0, 0]])
        for run in ([0, 0, 4, 0], [3, 0, 2, 1], [0, 1, 2, 1], [0, 0xfffffff0, 4, 1], [0, 0, 32, 2**30]):
            with self.assertRaises(ValueError):
                replay([run])

    def test_rejects_invalid_arguments(self):
        for config in (dict(prefetch_bytes=33), dict(tag_bits=0), dict(issue_bytes=0), dict(dynamic=1),
                       dict(line_cycles=-1), dict(predictor=native.Predictor(sets=3))):
            with self.assertRaises(ValueError):
                replay([], **config)
        for runs in (np.zeros((2, 4), dtype=np.int32), np.zeros((2, 8), np.uint32)[:, ::2], None):
            with self.assertRaises(ValueError):
                native.fetch_replay(runs, np.zeros(1, np.uint32), np.empty((0, 5), np.uint32))
