# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Tests of joint modulo-16 KiB assignment, epigraphs and optional CP-SAT."""

from __future__ import annotations

from importlib.util import find_spec
import math
from pathlib import Path
import sys
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import layout_cpsat as lc
from layout_polish import retain


def _reference(sizes, *, gates=None):
    """Build a single zone using selector strings as keys."""
    selectors = {key: key for key in sizes}
    sections = {key: SimpleNamespace(size=value) for key, value in sizes.items()}
    return SimpleNamespace(
        selector_by_key=selectors, key_by_selector=selectors,
        gated_by_effect=gates or {}, zones={"hot": list(sizes)},
        program=SimpleNamespace(by_key=sections), alignments=dict.fromkeys(sizes, 64))


def _solve(ref, windows, seed, *, budget=0.9, **kwargs):
    """Run a short single-worker search on a tight target."""
    return lc.solve(ref, windows, seed, {("A", 1): 59_000}, {"A": 59_150}, {}, {"A"},
                    cost=0.8952, calibrated=True, objective="headroom_value",
                    workers=1, time_limit_s=budget, random_seed=17, **kwargs)


class SolverTests(unittest.TestCase):
    """Dependency-free selection and fallback checks."""

    def test_absent_ortools_passes_seed_to_polisher(self):
        """Without OR-Tools the seed remains available to the polisher."""
        journal = Mock()
        with patch.dict(sys.modules, {"ortools.sat.python": None}), self.assertLogs(level="WARNING"):
            self.assertEqual(_solve(None, [], {"a": 2}, telemetry=journal), [{"a": 2}])
        self.assertEqual(journal.event.call_args.kwargs["fallback_reason"], "absent_library")

    def test_gate_peers_and_target_filter(self):
        """Include direct gate peers without unfreezing unrelated workloads."""
        ref = _reference(dict.fromkeys("abcd", 32), gates={"Knotwork.columns": {"a", "b"}})
        windows = [SimpleNamespace(workload_id=wid, lines=((sel, 0), (0, 0), (0, 512)),
                                   clusters={7: 9}) for wid, sel in [("A", "a"), ("B", "c")]]
        self.assertEqual(lc._contested(ref, windows, {"A"}), {"a", "b"})

    def test_diverse_pool(self):
        """Replace neighbors and keep the best eight separated solutions."""
        solutions = []
        for n in range(12):
            retain(solutions, n, dict.fromkeys(range(16), n), keep=8)
        retain(solutions, 15, {**dict.fromkeys(range(16), 11), 0: 0}, keep=8)
        self.assertEqual([v for v, _ in solutions], [15, 10, 9, 8, 7, 6, 5, 4])


@unittest.skipUnless(find_spec("ortools"), "OR-Tools is optional")
class CpSatTests(unittest.TestCase):
    """Constraints and objectives through the optional solver."""

    @classmethod
    def setUpClass(cls):
        """Load the optional backend only in the enabled test suite."""
        from ortools.sat.python import cp_model
        cls.cp = cp_model

    def test_joint_distance(self):
        """Pinned rows cannot count toward the required change or make small domains infeasible."""
        seed = dict.fromkeys(("a", "b", "c"), 0)
        ref = _reference(dict.fromkeys(seed, 32))
        ring = lc._Ring(self.cp, ref, seed, seed, {"a": [0, 2], "b": [0, 4], "c": [0]})
        self.assertEqual(ring.require_distance(16), 2)
        solver = self.cp.CpSolver()
        self.assertEqual(solver.solve(ring.model), self.cp.OPTIMAL)
        self.assertTrue(solver.value(ring.x["a"][2]))
        self.assertTrue(solver.value(ring.x["b"][4]))
        self.assertTrue(solver.value(ring.x["c"][0]))

    def test_gate_wrap_and_alignment(self):
        """A 513-line section hits its base twice and cannot start at an odd set."""
        ref = _reference({"a": 16_385, "b": 2}, gates={"Knotwork.columns": {"a", "b"}})
        for c, status in ((0, self.cp.INFEASIBLE), (2, self.cp.OPTIMAL)):
            ring = lc._Ring(self.cp, ref, {"a": 0, "b": 0}, {"a"})
            self.assertNotIn(1, ring.x["a"])
            ring.model.add(ring.x["a"][c] == 1)
            self.assertEqual(self.cp.CpSolver().solve(ring.model), status)

    def test_active_depth_excludes_filler(self):
        """Long unused code does not increase the allowable active depth."""
        ref = _reference({"a": 32, "b": 32, "c": 32, "filler": 60_000})
        ring = lc._Ring(self.cp, ref, {"a": 0, "b": 0, "c": 2}, {"c"})
        ring.model.add(ring.x["c"][0] == 1)
        self.assertEqual(self.cp.CpSolver().solve(ring.model), self.cp.INFEASIBLE)

    def test_conflict_cliff(self):
        """Two lines miss no reuses and a third charges the full cycle."""
        ref = _reference(dict.fromkeys("abc", 32))
        ref.zones = {"hot": ["a"], "warm": ["b"], "cold": ["c"]}
        for c, expected in [(2, 0), (0, 8)]:
            ring = lc._Ring(self.cp, ref, {"a": 0, "b": 0, "c": 2}, {"c"})
            ring.model.add(ring.x["c"][c] == 1)
            penalty = ring._cluster((("a", 0), ("b", 0), ("c", 0)), 2.5)
            solver = self.cp.CpSolver()
            self.assertEqual(solver.solve(ring.model), self.cp.OPTIMAL)
            self.assertEqual(solver.value(penalty), expected)

    def test_moving_sets(self):
        """Joint collisions at a fixed and a free set count once each."""
        ref = _reference(dict.fromkeys("abcd", 64))
        ref.zones = {}
        lines = (("a", 0), ("a", 1), ("b", 2), ("b", 3), ("c", 0), ("c", 1),
                 ("d", 0), ("d", 512), (1, 512))
        for colors in (dict(a=0, b=510, c=0, d=2), dict(a=2, b=0, c=2, d=2),
                       dict(a=0, b=510, c=2, d=0), dict(a=2, b=2, c=2, d=6)):
            ring = lc._Ring(self.cp, ref, colors, set(colors))
            for sel, color in colors.items():
                ring.model.add(ring.x[sel][color] == 1)
            penalty = ring._cluster(lines, 1.7)
            solver = self.cp.CpSolver()
            self.assertEqual(solver.solve(ring.model), self.cp.OPTIMAL, ring.model.validate())
            sets = [(colors.get(s, 0) + k) % 512 for s, k in lines]
            expected = sum(round(1.7 * sets.count(s)) for s in set(sets) if sets.count(s) >= 3)
            self.assertEqual(solver.value(penalty), expected)

    def test_anchor_and_epigraph(self):
        """A 200 us peak regression exceeds allowance despite a faster second window."""
        for calibrated, loss in [(True, 50), (False, 90)]:
            model = self.cp.CpModel()
            lc._objective(model, {("A", 1): -3000, ("A", 2): 200},
                          {("A", 1): 42_000, ("A", 2): 58_000}, {"A": 58_150}, {},
                          1.0, calibrated, "max_min")
            solver = self.cp.CpSolver()
            self.assertEqual(solver.solve(model), self.cp.OPTIMAL)
            self.assertEqual(solver.objective_value, (1850 - loss) * 10 - lc.SLACK_COST * loss * 10)

    def test_targeted_window_improvement_below_untraced_anchor(self):
        model = self.cp.CpModel()
        lc._objective(model, {("A", 1): -20000, ("A", 2): 100},
                      {("A", 1): 59000, ("A", 2): 58900}, {"A": 59150},
                      {"A": 58800}, 1.0, True, "max_min", target_frames={("A", 1)})
        solver = self.cp.CpSolver()
        self.assertEqual(solver.solve(model), self.cp.OPTIMAL)
        self.assertEqual(solver.objective_value, 21000 * 10)

    def test_over_budget_peaks_keep_their_relative_cost(self):
        """Prefer the faster assignment even if both exceed the qualification limit."""
        for objective, expected in (("max_min", -340_000), ("headroom_value", -34_001 * lc.LOG_SCALE)):
            model = self.cp.CpModel()
            faster = model.new_bool_var("faster")
            lc._objective(model, {("A", 1): -1000 * faster}, {("A", 1): 95000},
                          {"A": 95150}, {}, 1.0, True, objective)
            solver = self.cp.CpSolver()
            self.assertEqual(solver.solve(model), self.cp.OPTIMAL)
            self.assertEqual(solver.objective_value, expected)
            self.assertEqual(solver.value(faster), 1)

    def test_neighborhood_deltas(self):
        """Frozen neighborhood changes remain relative to the original seed."""
        ref = _reference(dict.fromkeys("abcd", 32))
        ref.zones = {"hot": ["a"], "cold": ["b", "c", "d"]}
        lines = (("a", 0), ("b", 0), ("c", 0), ("d", 0), (1, 512))
        windows = [SimpleNamespace(workload_id="A", frame=1, lines=lines, clusters={31: 2.5})]
        seed = dict(a=2, b=2, c=4, d=4)
        current = dict(a=2, b=0, c=0, d=4)
        for new, expected in [(0, 10), (2, 8)]:
            ring = lc._Ring(self.cp, ref, current, {"a"}, {"a": [0, 1, 2]})
            self.assertEqual(list(ring.x["a"]), [0, 2])
            ring.model.add(ring.x["a"][new] == 1)
            deltas = ring.deltas(windows, seed, math.inf)
            solver = self.cp.CpSolver()
            self.assertEqual(solver.solve(ring.model), self.cp.OPTIMAL)
            self.assertEqual(solver.value(deltas["A", 1]), expected)

    def test_secants(self):
        """Knot values use scaled logs of microsecond headroom."""
        for h in (10, 250, 50_000, 600_000):
            model = self.cp.CpModel()
            value = lc._log_envelope(model, model.new_constant(h))
            model.maximize(value)
            solver = self.cp.CpSolver()
            self.assertEqual(solver.solve(model), self.cp.OPTIMAL)
            self.assertEqual(solver.value(value), math.floor(10_000 * math.log(h / 10)))

    def test_solve_avoids_fixed_veneer_set(self):
        """Recover the peak by moving away from two stationary lines."""
        window = SimpleNamespace(workload_id="A", frame=1, lines=(("a", 0), (2, 0), (2, 512)),
                                 clusters={7: 100})
        journal = Mock()
        best = _solve(_reference({"a": 32}), [window], {"a": 0}, telemetry=journal, lns=False)[0]
        self.assertNotEqual(best["a"], 0)
        self.assertEqual(best["a"] % 2, 0)
        solve, summary = journal.event.call_args_list
        self.assertEqual(solve.args, ("cp_global",))
        self.assertIn(solve.kwargs["status"], {"OPTIMAL", "FEASIBLE"})
        for name in ("variables", "constraints", "solution_count", "first_feasible_s",
                     "construction_s", "solve_s"):
            self.assertGreater(solve.kwargs[name], 0)
        self.assertGreaterEqual(solve.kwargs["best_bound"], solve.kwargs["objective_value"])
        self.assertIsNone(summary.kwargs["fallback_reason"])
        self.assertEqual(summary.kwargs["accepted_colorings"], 1)

    def test_neighborhoods_keep_alignment_and_avoid_the_fixed_set(self):
        """Repair passes with and without a required change stay feasible after the global pass."""
        window = SimpleNamespace(workload_id="A", frame=1, lines=(("a", 0), (2, 0), (2, 512)),
                                 episodes=(((6, 100),), ((5, 100),), ((3, 100),)), clusters={7: 100})
        for diversify in (False, True):
            with self.subTest(diversify=diversify):
                journal = Mock()
                best = _solve(_reference({"a": 16_384}), [window], {"a": 0}, budget=2,
                              telemetry=journal, diversify=diversify)[0]
                self.assertNotEqual(best["a"], 0)
                self.assertEqual(best["a"] % 2, 0)
                passes = [call.kwargs for call in journal.event.call_args_list
                          if call.args == ("cp_neighborhood",)]
                self.assertTrue(passes)
                self.assertTrue(any(p["status"] in {"OPTIMAL", "FEASIBLE"} for p in passes))
                self.assertEqual(passes[0]["minimum_changes"], int(diversify))

    def test_seed_fallbacks(self):
        """Construction expiry, zero budget and a solved seed are separate outcomes."""
        window = SimpleNamespace(workload_id="A", frame=1, lines=(("a", 0),), clusters={})
        for budget, reason in [(0, "zero_budget"), (1e-15, "construction_timeout"),
                               (0.9, "equal_to_seed")]:
            journal = Mock()
            result = _solve(_reference({"a": 32}), [window], {"a": 0}, budget=budget,
                            telemetry=journal, lns=False)
            self.assertEqual(result, [{"a": 0}])
            self.assertEqual(journal.event.call_args.kwargs["fallback_reason"], reason)

    def test_infeasible_model_uses_seed_without_claiming_a_solution(self):
        """An overfull fixed gate makes the model infeasible before coloring."""
        ref = _reference(dict.fromkeys("abc", 32), gates={"A": {"a", "b", "c"}})
        window = SimpleNamespace(workload_id="A", frame=1, lines=(), clusters={})
        journal = Mock()
        seed = dict.fromkeys("abc", 0)
        self.assertEqual(_solve(ref, [window], seed, telemetry=journal, lns=False), [seed])
        solve, summary = journal.event.call_args_list
        self.assertEqual(solve.kwargs["status"], "INFEASIBLE")
        self.assertEqual(solve.kwargs["solution_count"], 0)
        self.assertIsNone(solve.kwargs["objective_value"])
        self.assertEqual(summary.kwargs["fallback_reason"], "no_feasible_result")
