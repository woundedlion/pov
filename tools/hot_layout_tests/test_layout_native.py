# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Parity checks for the optional offline replay backend."""

from array import array
import contextlib
import io
import os
from pathlib import Path
import random
import runpy
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import layout_model as lm
import layout_native as native
import layout_replay as replay


class BackendSelection(unittest.TestCase):
    """Fallback keeps Python replay available independently of the compiler."""

    def test_no_library(self):
        with patch.dict(os.environ, HS_LAYOUT_NATIVE=""):
            self.assertFalse(native.enabled())
            self.assertEqual(native.build_digest(), "python")
            self.assertEqual(replay.replay_batch(array("I"), [], [{}]), [
                replay.replay_python(array("I"), [], {})
            ])

    def test_missing_library(self):
        with patch.dict(os.environ, HS_LAYOUT_NATIVE=str(Path(__file__).with_suffix(".absent"))):
            native._load.cache_clear()
            with self.assertLogs(native.__name__, level="WARNING"):
                self.assertFalse(native.enabled())
            self.assertEqual(native.build_digest(), "python")


class Build(unittest.TestCase):
    """A GNU-style CXX compiles for the host platform."""

    def test_compiler_failures_use_the_cli_diagnostic(self):
        with tempfile.TemporaryDirectory() as directory:
            argv = [native.__file__, "--build", str(Path(directory) / "native")]
            for failure in (FileNotFoundError("missing compiler"), subprocess.CalledProcessError(1, "c++")):
                with (
                    self.subTest(failure=failure),
                    patch.object(sys, "argv", argv),
                    patch.object(subprocess, "run", side_effect=failure),
                    contextlib.redirect_stderr(io.StringIO()) as err,
                    self.assertRaises(SystemExit) as raised,
                ):
                    runpy.run_path(native.__file__, run_name="__main__")
                self.assertEqual(raised.exception.code, 2)
                self.assertIn(f"layout_native failed: {failure}", err.getvalue())
                self.assertEqual("CXX" in err.getvalue(), isinstance(failure, FileNotFoundError))

    def test_position_independence_is_requested_off_windows_only(self):
        with tempfile.TemporaryDirectory() as directory:
            for name, pic in (("nt", False), ("posix", True)):
                with (
                    self.subTest(name=name),
                    patch.dict(os.environ, CXX="clang++"),
                    patch.object(native, "os", SimpleNamespace(name=name, environ=os.environ)),
                    patch.object(native.subprocess, "run") as run,
                ):
                    native.build(Path(directory) / "native")
                    command = run.call_args.args[0]
                    self.assertEqual(command[0], "clang++")
                    self.assertEqual("-fPIC" in command, pic)


@unittest.skipUnless(native.enabled(), "set HS_LAYOUT_NATIVE to a compiled library")
class ReplayParity(unittest.TestCase):
    """Compare native counters and events with independent Python implementations."""

    def test_batch_and_alternates(self):
        selectors = ["a", "b", "c", "itcm:d", "ram"]
        placements = [
            dict(zip(selectors, [
                (0x60000000 + shift, 0x10000), (0x60010000, 32),
                (0x60014000, 32), (0, 64), (0x20000000, 64),
            ])) for shift in (0, 2, 31, 32, 0x4000)
        ]
        runs = array("I", [
            0, 30, 4, 3, 3, 2, 32, 11, 1, 0, 4, 2, 0, 0, 1, 1,
            2, 0, 2, 1, 1, 4, 10, 1, 4, 0, 12, 2, 0, 0, 33000, 3,
        ])
        for policy in lm.PER_SET_POLICIES:
            for state in lm.INITIAL_CACHE_STATES:
                with self.subTest(policy=policy, state=state):
                    options = dict(policy=policy, initial_state=state,
                                   warmup_lines=(0x60000000 >> 5, 0x60010000 >> 5))
                    alt = []
                    expected_alt = []
                    batch = replay.replay_batch(
                        runs, selectors, placements, adversarial_counts=alt, **options
                    )
                    expected = [
                        replay.replay_python(
                            runs, selectors, pl, adversarial_counts=expected_alt, **options
                        ) for pl in placements
                    ]
                    self.assertEqual(batch, expected)
                    self.assertEqual(alt, expected_alt)
                    totals = [(s.sequential_refills, s.nonsequential_refills) for s, _, _ in expected]
                    compared = []
                    self.assertEqual(native.replay_batch(
                        runs, selectors, placements, counts_only=True,
                        compute_locality=False, adversarial_counts=compared, **options
                    ), totals)
                    self.assertEqual(compared, expected_alt)
                    self.assertEqual(native.replay_batch(
                        runs, selectors, placements, counts_only=True, **options
                    ), totals)
                    self.assertEqual(replay.replay(runs, selectors, placements[0], **options), batch[0])
        self.assertEqual(len(native.build_digest()), 64)

    def test_randomized_dirty_sets(self):
        rng = random.Random(1024)
        for _ in range(10000):
            options = dict(policy=rng.choice(lm.PER_SET_POLICIES),
                           initial_state=rng.choice(lm.INITIAL_CACHE_STATES),
                           set_warmup=[512 * rng.randrange(4) for _ in range(4)])
            events = [((1 << 35) + i, 512 * rng.randrange(5)) for i in range(rng.randrange(32))]
            self.assertEqual(native.replay_set(events, **options),
                             lm.replay_single_two_way_set(events, **options))

    def test_belady(self):
        rng = random.Random(23)
        for capacity in (0, 1, 2, 7, 1024):
            for length in (0, 1, 256, 5000):
                lines = array("I", (rng.randrange(2 * capacity + 1) for _ in range(length)))
                for warm in ([], [0, 1, 2, 0]):
                    expected = lm.replay_belady_single_set(capacity, warm, lines)
                    self.assertEqual(native.belady(lines, warm, capacity), expected.count(False))
                    if capacity:
                        result = lm.compute_workload_floor(
                            lines, capacity_lines=capacity, warmup_lines=warm
                        )
                        incoming = lm.ideal_incoming_lines(warm, lines, capacity)
                        self.assertEqual(result.optimal_refills, lm.replay_belady_single_set(
                            capacity, incoming, lines
                        ).count(False))

    def test_empty_and_invalid_runs(self):
        empty = array("I")
        self.assertEqual(native.replay(empty, [], {}), replay.replay_python(empty, [], {}))
        self.assertEqual(native.replay_batch(empty, [], []), [])
        self.assertEqual(native.replay_batch(empty, [], [{}], counts_only=True), [(0, 0)])
        for runs in ([1, 0, 4, 1], [0, 0], [0, 0, 0, 1], [0, 0, 1, 0]):
            with self.assertRaises(ValueError):
                native.replay(array("I", runs), ["x"], {"x": (0x60000000, 32)})
            with self.assertRaises(ValueError):
                native.replay_batch(array("I", runs), ["x"], [{"x": (0x60000000, 32)}], counts_only=True)


if __name__ == "__main__":
    unittest.main()
