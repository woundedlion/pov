# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Joint I-cache ring coloring and conflict-directed neighborhood search."""

from __future__ import annotations

from collections import Counter, defaultdict
from itertools import pairwise
import logging
import math
import random
from time import perf_counter
from typing import TYPE_CHECKING

import layout_model as lm
from hot_layout import CACHE_LINE_BYTES, CACHE_SETS, MAX_LINES_PER_SET

if TYPE_CHECKING:
    from layout_reference import ReferenceState
    from layout_trg import TrgWindow


LIMIT_TICKS = round(10 * lm.QUALIFICATION_LIMIT_US)
KNOTS = (10, 250, 500, 1000, 2000, 4000, 7500, 12500, 20000, 35000, 50000,
         80000, 130000, 200000, 320000, 450000, LIMIT_TICKS)
MAX_TICKS = 100_000_000
MAX_ONE_HOT_VARS = 199_999
LOG_SCALE = 10_000
SLACK_COST = 10_000_000
Coloring = dict[str, int]


def _members(window, mask):
    """Decode a window-local cluster bitmask."""
    while mask:
        bit = mask & -mask
        yield window.lines[bit.bit_length() - 1]
        mask ^= bit


def _contested(ref_state, windows, targets):
    """Keep the busiest target sections and direct gate peers within the one-hot variable budget."""
    weights = Counter()
    for window in windows:
        if window.workload_id in targets:
            for mask, frequency in window.clusters.items():
                for section, _ in _members(window, mask):
                    if isinstance(section, str):
                        weights[section] += frequency
    peers = set()
    for gate in ref_state.gated_by_effect.values():
        members = {ref_state.selector_by_key[key] for key in gate}
        if not members.isdisjoint(weights):
            peers.update(members)
    ordered = sorted(peers.union(weights), key=lambda sel: (-weights[sel], sel))
    return set(ordered[:MAX_ONE_HOT_VARS // CACHE_SETS])


def _log_envelope(model, headroom):
    """Bound scaled log utility by secants over decimicrosecond knots."""
    utility = model.new_int_var(0, math.ceil(LOG_SCALE * math.log(lm.QUALIFICATION_LIMIT_US)), "")
    scale = 100_000_000
    for a, b in pairwise(KNOTS):
        slope = LOG_SCALE * math.log(b / a) / (b - a)
        start = LOG_SCALE * math.log(a / 10)
        model.add(scale * utility <= math.floor(scale * start)
                  + math.floor(scale * slope) * (headroom - a))
    return utility


def _objective(model, deltas, anchors, limits, untraced, cost, calibrated, objective, target_frames=None):
    """Optimize peak headroom with lexicographically dominant repair slack."""
    costs = (round(10 * cost),) if calibrated else (round(7.5 * cost), round(12.5 * cost))
    slack, headrooms = [], []
    by_workload = defaultdict(list)
    for key, delta in deltas.items():
        by_workload[key[0]].append((key, round(10 * anchors[key]), delta))
    for wid in sorted(by_workload.keys() | untraced.keys()):
        floor = round(10 * (untraced.get(wid) or 0))
        peak = model.new_int_var(0 if by_workload[wid] else floor, MAX_TICKS, "")
        ceiling = None
        if wid in limits and math.isfinite(limits[wid]):
            repair = model.new_int_var(0, MAX_TICKS, "")
            ceiling = round(10 * limits[wid]) + repair
            model.add(ceiling >= floor)
            slack.append(repair)
        for key, anchor, delta in by_workload[wid]:
            for rate in costs:
                predicted = anchor + rate * delta
                if target_frames is None or key in target_frames:
                    model.add(peak >= predicted)
                if ceiling is not None:
                    model.add(ceiling >= predicted)
        headrooms.append(LIMIT_TICKS - peak)
    if objective == "max_min":
        value = model.new_int_var(LIMIT_TICKS - MAX_TICKS, LIMIT_TICKS, "")
        model.add_min_equality(value, headrooms)
    else:
        terms = []
        for headroom in headrooms:
            # Match the replay objective's linear continuation below one microsecond.
            positive = model.new_int_var(10, LIMIT_TICKS, "")
            model.add_max_equality(positive, [10, headroom])
            terms.append(_log_envelope(model, positive) - (LOG_SCALE // 10) * (positive - headroom))
        value = sum(terms)
    model.maximize(value - SLACK_COST * sum(slack))


class _Ring:
    """One-hot colors and static gate and active zone line capacities."""

    def __init__(self, cp, ref_state, colors, moving, domains=None):
        """Freeze sections outside the global pass or current neighborhood."""
        self.model = cp.CpModel()
        self.expr = cp.LinearExpr
        self.sparse = domains is not None
        self.colors = colors
        self.x = {}
        self.color_vars = {}
        self.distances = {}
        self.matches = {}
        self.lengths = {}
        self.gates = defaultdict(set)
        for sel, color in sorted(colors.items()):
            key = ref_state.key_by_selector[sel]
            size = ref_state.program.by_key[key].size
            self.lengths[sel] = (size + CACHE_LINE_BYTES - 1) // CACHE_LINE_BYTES
            if sel in moving:
                alignment = ref_state.alignments[key]
                candidates = range(CACHE_SETS) if domains is None else domains[sel]
                row = {c: self.model.new_bool_var("") for c in candidates
                       if (CACHE_LINE_BYTES * c) % alignment == 0}
                self.x[sel] = row
                self.model.add_exactly_one(row.values())
                self.model.add_hint(row[color], 1)
        for name, gate in ref_state.gated_by_effect.items():
            group = sorted(sel for k in gate if (sel := ref_state.selector_by_key[k]) in colors)
            for sel in group:
                self.gates[sel].add(name)
            self._cap(group, MAX_LINES_PER_SET)
        for entries in ref_state.zones.values():
            active = [ref_state.selector_by_key[k] for k in entries
                      if not isinstance(k, int) and ref_state.selector_by_key[k] in colors]
            self._cap(active, math.ceil(sum(self.lengths[s] for s in active) / CACHE_SETS) + 1)

    def require_distance(self, requested):
        """Require a joint change among rows with a legal alternative to the hint."""
        unchanged = [row[self.colors[sel]] for sel, row in self.x.items() if len(row) > 1]
        count = min(requested, len(unchanged))
        if count:
            self.model.add(self.expr.sum(unchanged) <= len(unchanged) - count)
        return count

    def _cap(self, group, capacity):
        """Constrain circular line depth via starts and ends, including full wraps."""
        total = sum(self.lengths[s] for s in group)
        if total <= capacity:
            return
        fixed = [0] * CACHE_SETS
        starts = [[] for _ in fixed]
        ends = [[] for _ in fixed]
        for sel in group:
            length = self.lengths[sel]
            if sel in self.x:
                for c, var in self.x[sel].items():
                    starts[c].append(var)
                    ends[(c + length) % CACHE_SETS].append(var)
            else:
                for k in range(length):
                    fixed[(self.colors[sel] + k) % CACHE_SETS] += 1
        if max(fixed) > capacity:
            self.model.add(False)
            return
        if not any(starts):
            return
        depth = [self.model.new_int_var(0, capacity - n, "") for n in fixed]
        # The cyclic difference equations leave a free constant for complete revolutions.
        self.model.add(self.expr.sum(depth) == total - sum(fixed))
        for s in range(CACHE_SETS):
            self.model.add(depth[s] - depth[s - 1] ==
                           self.expr.sum(starts[s]) - self.expr.sum(ends[s]))

    def _cliff(self, terms, fixed, frequency, blockers=()):
        """Charge round(frequency * m) exactly when at least three lines collide."""
        m = sum(terms) + fixed
        upper = len(terms) + fixed - 2
        if blockers:
            count = self.model.new_int_var(0, upper + 2, "")
            self.model.add(count == m).only_enforce_if([~b for b in blockers])
            for blocked in blockers:
                self.model.add(count == 0).only_enforce_if(blocked)
            m = count
        z = self.model.new_bool_var("")
        e = self.model.new_int_var(0, upper, "")
        self.model.add(m - 2 <= upper * z)
        self.model.add(3 * z <= m)
        self.model.add(e >= m - 2)
        self.model.add(e <= upper * z)
        self.model.add(e == m - 2).only_enforce_if(z)
        if frequency == int(frequency):
            return int(frequency) * (2 * z + e)
        if upper == 1:
            return round(frequency * 3) * z
        values = [0] + [round(frequency * (2 + i)) for i in range(1, upper + 1)]
        penalty = self.model.new_int_var(0, values[-1], "")
        self.model.add_element(e, values, penalty)
        return penalty

    def _color(self, sel):
        """Channel an integer section color from its legal one-hot columns."""
        if sel not in self.color_vars:
            color = self.model.new_int_var(0, CACHE_SETS - 1, "")
            row = self.x[sel]
            self.model.add(color == self.expr.weighted_sum(list(row.values()), list(row)))
            self.color_vars[sel] = color
        return self.color_vars[sel]

    def _same(self, a, k, b, j):
        """Return the shared literal for a pair of lines having the same set."""
        if a > b:
            a, b, k, j = b, a, j, k
        delta = (j - k) % CACHE_SETS
        if (a, b) not in self.distances:
            diff = self.model.new_int_var(0, CACHE_SETS - 1, "")
            self.model.add_modulo_equality(
                diff, self._color(a) - self._color(b) + CACHE_SETS, CACHE_SETS)
            self.distances[a, b] = diff
        if (a, b, delta) not in self.matches:
            match = self.model.new_bool_var("")
            diff = self.distances[a, b]
            self.model.add(diff == delta).only_enforce_if(match)
            self.model.add(diff != delta).only_enforce_if(~match)
            self.matches[a, b, delta] = match
        return self.matches[a, b, delta]

    def _moving_sets(self, moving, fixed, frequency):
        """Represent each set without fixed lines by its first occupying line."""
        order = sorted(moving, key=lambda sel: len(moving[sel]))
        total = 0
        for i, a in enumerate(order):
            later = order[i + 1:]
            reach = sum(max(moving[b].values()) for b in later)
            for k, n in moving[a].items():
                if n + reach < 3:
                    continue
                blockers = [self._same(a, k, b, j) for b in order[:i] for j in moving[b]]
                for s in fixed:
                    var = self.x[a].get((s - k) % CACHE_SETS)
                    if var is not None:
                        blockers.append(var)
                terms = [self._same(a, k, b, j) for b in later for j in moving[b].elements()]
                total += self._cliff(terms, n, frequency, blockers)
        return total

    def _cluster(self, lines, frequency):
        """Build penalties only for cache sets reachable by three distinct lines."""
        fixed = Counter()
        moving = defaultdict(Counter)
        for sel, k in lines:
            if sel in self.x:
                moving[sel][k % CACHE_SETS] += 1
            else:
                fixed[(self.colors.get(sel, 0) + k) % CACHE_SETS] += 1
        reach = sum(max(offsets.values()) for offsets in moving.values())
        if not reach:
            return sum(round(n * frequency) for n in fixed.values() if n >= 3)
        if reach + max(fixed.values(), default=0) < 3:
            return 0
        if not fixed and set.intersection(*(self.gates[sel] for sel in moving)):
            return 0
        if self.sparse:
            terms = defaultdict(list)
            for sel, offsets in moving.items():
                for k in offsets.elements():
                    for c, var in self.x[sel].items():
                        terms[(c + k) % CACHE_SETS].append(var)
            return sum(self._cliff(terms[s], fixed[s], frequency)
                       for s in terms.keys() | fixed.keys() if len(terms[s]) + fixed[s] >= 3)
        penalties = []
        if reach >= 3:
            penalties.append(self._moving_sets(moving, fixed, frequency))
        for s in fixed:
            if fixed[s] + reach < 3:
                continue
            terms = []
            possible = fixed[s]
            for sel, offsets in moving.items():
                multiplicity = 0
                for k, n in offsets.items():
                    var = self.x[sel].get((s - k) % CACHE_SETS)
                    if var is not None:
                        terms.extend([var] * n)
                        multiplicity = max(multiplicity, n)
                possible += multiplicity
            if possible >= 3:
                penalties.append(self._cliff(terms, fixed[s], frequency))
        return sum(penalties)

    def deltas(self, windows, seed, deadline):
        """Return per-window refill deltas from the original seed even during LNS."""
        result = {}
        for window in windows:
            terms = []
            for mask, frequency in window.clusters.items():
                if perf_counter() >= deadline:
                    raise TimeoutError
                lines = tuple(_members(window, mask))
                base = Counter((seed.get(sel, 0) + k) % CACHE_SETS for sel, k in lines)
                anchor = sum(round(n * frequency) for n in base.values() if n >= 3)
                terms.append(self._cluster(lines, frequency) - anchor)
            result[window.workload_id, window.frame] = self.expr.sum(terms)
        return result


def _retain(solutions, score, candidate, separation=16):
    """Keep at most eight high-scoring assignments separated by active colors."""
    close = [(v, c) for v, c in solutions
             if sum(c[s] != x for s, x in candidate.items()) < separation]
    if any(v >= score for v, _ in close):
        return
    for other in close:
        solutions.remove(other)
    solutions.append((score, candidate))
    solutions.sort(key=lambda item: item[0], reverse=True)
    del solutions[8:]


def solve(ref_state: ReferenceState, windows: list[TrgWindow], seed: Coloring,
          anchors: dict[tuple[str, int], float], limits: dict[str, float],
          untraced: dict[str, float], targets: set[str], *, cost: float, calibrated: bool,
          objective: str, workers: int, time_limit_s: float, random_seed: int,
          lns: bool = True, telemetry=None, target_frames=None, diversify=False) -> list[Coloring]:
    """Search over contested sections, then repair neighborhoods of costly sets."""
    start = perf_counter()
    solutions = []
    failures = []

    def finish(reason=None):
        """Report the final seed decision independently of the last neighborhood."""
        if not solutions and not reason:
            reason = "construction_timeout" if failures and all(failures) else "no_feasible_result"
        if len(solutions) == 1 and solutions[0][1] == seed:
            reason = "equal_to_seed"
        if telemetry is not None:
            telemetry.event("cp_sat", fallback_reason=reason, accepted_colorings=len(solutions),
                            duration_s=perf_counter() - start, lns=lns, random_seed=random_seed)
        return [colors for _, colors in solutions] or [seed]

    try:
        from ortools.sat.python import cp_model as cp
    except ImportError:
        logging.warning("OR-Tools unavailable, using the standard-library TRG polisher")
        return finish("absent_library")
    if time_limit_s <= 0:
        return finish("zero_budget")
    if not windows or not seed:
        return finish("empty_input")

    deadline = start + time_limit_s

    def run(colors, stop, domains=None, distance=0):
        """Build a bounded coloring model and retain its best diverse assignments."""
        begin = perf_counter()
        moving = _contested(ref_state, windows, targets) if domains is None else domains
        ring = _Ring(cp, ref_state, colors, moving, domains)
        stats = dict(solution_count=0, first_feasible_s=None, objective_value=None,
                     best_bound=None, solve_s=0.0, moving=len(moving),
                     minimum_changes=ring.require_distance(distance) if distance else 0)

        def report(status):
            """Record construction failures as well as completed solver calls."""
            failures.append(status == "construction_timeout")
            if telemetry is not None:
                proto = ring.model.proto
                telemetry.event(
                    "cp_global" if domains is None else "cp_neighborhood",
                    status=status, variables=len(proto.variables), constraints=len(proto.constraints),
                    construction_s=perf_counter() - begin - stats["solve_s"],
                    accepted_colorings=len(solutions), random_seed=random_seed, **stats,
                )

        try:
            deltas = ring.deltas(windows, seed, stop)
        except TimeoutError:
            report("construction_timeout")
            return
        _objective(ring.model, deltas, anchors, limits, untraced, cost, calibrated, objective, target_frames)

        class Collector(cp.CpSolverSolutionCallback):
            """Capture intermediate solutions before CP-SAT replaces its incumbent."""

            def on_solution_callback(self):
                """Decode each one-hot row at a feasible solution."""
                if not stats["solution_count"]:
                    stats["first_feasible_s"] = perf_counter() - begin
                stats["solution_count"] += 1
                candidate = colors.copy()
                for sel, row in ring.x.items():
                    candidate[sel] = next(c for c, x in row.items() if self.value(x))
                _retain(solutions, self.objective_value, candidate,
                        separation=min(16, stats["minimum_changes"] or 16))

        solver = cp.CpSolver()
        solver.parameters.random_seed = random_seed % 2_147_483_647
        solver.parameters.num_search_workers = workers
        if domains is not None:
            solver.parameters.cp_model_presolve = False
        if len(moving) > 32:
            # First-solution workers also replicate the entire one-hot model.
            # Limit the portfolio itself on large rings, retaining our own LNS.
            solver.parameters.num_full_subsolvers = min(workers, 2)
            if domains is None and workers > 2:
                solver.parameters.filter_subsolvers.extend(["no_lp", "quick_restart_no_lp"])
            solver.parameters.use_lns = False
            solver.parameters.max_presolve_iterations = 1
            solver.parameters.cp_model_probing_level = 0
            solver.parameters.symmetry_level = 0
            solver.parameters.linearization_level = 0
        remaining = stop - perf_counter()
        if remaining <= 0:
            report("construction_timeout")
            return
        # A forced move rules out the supplied hint. Allow time to find a new
        # feasible assignment while respecting the same overall deadline.
        cap = 12.0 if stats["minimum_changes"] else 3.0
        solver.parameters.max_time_in_seconds = remaining if domains is None else min(cap, remaining)
        solve_start = perf_counter()
        status = solver.solve(ring.model, Collector())
        stats["solve_s"] = perf_counter() - solve_start
        if stats["solution_count"]:
            stats["objective_value"] = solver.objective_value
        if math.isfinite(solver.best_objective_bound):
            stats["best_bound"] = solver.best_objective_bound
        report(solver.status_name(status))
        if status == cp.MODEL_INVALID:
            raise ValueError(ring.model.validate())

    run(seed, start + time_limit_s * 0.7 if lns else deadline)
    if lns and deadline - perf_counter() >= 1:
        from layout_polish import worst_sets

        rng = random.Random(random_seed)
        previous = None
        attempt = 0
        while deadline - perf_counter() >= 1:
            best = solutions[0][1] if solutions else seed
            if best != previous:
                previous = best
                worst = worst_sets(windows, seed, best, anchors, untraced,
                                   cost=cost, calibrated=calibrated, count=16, target_frames=target_frames)
                moving = []
                for sel, c in sorted(best.items()):
                    key = ref_state.key_by_selector[sel]
                    size = ref_state.program.by_key[key].size
                    if any(((s - c) % CACHE_SETS) * CACHE_LINE_BYTES < size for s in worst):
                        moving.append(sel)
                if not moving:
                    break
            domains = {}
            for sel in moving:
                alignment = ref_state.alignments[ref_state.key_by_selector[sel]]
                stride = max(1, alignment // CACHE_LINE_BYTES)
                alternatives = {rng.randrange(0, CACHE_SETS, stride) for _ in range(8)}
                alternatives.update(best[rng.choice(moving)] for _ in range(4))
                domains[sel] = sorted({best[sel], seed[sel]} | alternatives)
            # Keep ordinary repair interleaved with excursions beyond the retention radius.
            distances = (16, 0, 32, 0, 64, 0)
            run(best, deadline, domains, distances[attempt % len(distances)] if diversify else 0)
            attempt += 1
    return finish()
