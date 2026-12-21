# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Relocated flash replay windows."""

from array import array
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import layout_fetch as fetch
import layout_native as native
import layout_replay as replay

try:
    import numpy as np
except ImportError:
    raise unittest.SkipTest("ordered flash replay requires NumPy")


class FlashWindow(unittest.TestCase):
    def setUp(self):
        self.source = {"a": (0x60008000, 32), "b": (0x60004000, 16)}
        self.moved = {"a": (0x60008000, 32), "b": (0x60008020, 16)}
        self.program = replay.BranchProgram(self.source, [
            (0x60004000, 2, replay.INDIRECT, 0),
            (0x60008000, 2, replay.CONDITIONAL, 0x60004010),
            (0x60008002, 4, replay.CALL, 0x60004008),
        ])
        self.runs = array("I", [0, 0, 6, 1, 1, 8, 4, 1])

    def test_relocates_both_ends_and_drops_external_targets(self):
        window = fetch.fetch_window(self.program, ("a", "b"), self.runs)
        with patch.object(native, "fetch_replay") as simulate:
            window.simulate(self.moved)
            runs, bases, sites, config = simulate.call_args.args
            np.testing.assert_array_equal(runs.ravel(), self.runs)
            self.assertEqual(bases.tolist(), [0x60008000, 0x60008020])
            self.assertEqual(sites.tolist(), [[0, 0, 2, 0, 0], [0, 2, 4, 2, 0x60008028],
                                              [1, 0, 2, 3, 0]])
            window.simulate(self.source)
            self.assertEqual(simulate.call_args.args[2][1, 4], 0x60004008)

    def test_invalid_spans(self):
        for runs in ([0, 0, 34, 1], [0, 1, 2, 1], [0, 0, 2, 0], [2, 0, 4, 1], [0, 0, 2, -1]):
            with self.assertRaises(ValueError):
                fetch.fetch_window(self.program, ("a", "b"), runs)
        window = fetch.fetch_window(self.program, ("a", "b"), self.runs)
        for span in ((0x60004001, 16), (0x60004000, 18), (0x20000000, 16)):
            with self.assertRaises(ValueError):
                window.simulate(self.source | {"b": span})

    @unittest.skipUnless(native.enabled() and hasattr(native._backend(), "layout_fetch_v1"),
                         "build HS_LAYOUT_NATIVE with ordered fetch support")
    def test_earlier_prefetch_saves_exposed_cycles(self):
        window = fetch.fetch_window(self.program, ("a", "b"), self.runs)
        on = window.features(self.source, self.moved)
        self.assertGreater(on["flash_stall_us_saved"], 0)
        self.assertEqual(on["flash_buffer_hits_gained"], 1)
        reverse = window.features(self.moved, self.source)
        self.assertEqual(reverse, {k: -v for k, v in on.items()})
        off = window.features(self.moved, self.source, native.FetchConfig(prefetch_bytes=0))
        self.assertEqual(off["flash_buffer_hits_gained"], 0)
        self.assertEqual(off["flash_stall_us_saved"], 0)
