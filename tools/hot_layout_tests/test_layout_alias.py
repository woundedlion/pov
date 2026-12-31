# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Regression cases for address aliases that fit in a two-way set."""

from array import array
from dataclasses import replace
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from fixtures import TempDirCase, write_compact_trace
import hot_layout as hl
import layout_alias as alias
import layout_model as lm
import layout_replay as replay
import layout_reference as lref
import layout_search as search


def alternating_runs(repeats):
    """Alternate one-instruction runs of the first two selectors."""
    return array("I", [0, 0, 2, 1, 1, 0, 2, 1] * repeats)


class AliasModelTests(TempDirCase):
    def test_alternating_tags_distinguish_equal_demand_counts(self):
        """The extra address bit matters even when both lines remain resident."""
        names = ("caller", "shader")
        runs = alternating_runs(5)
        base = 0x60010000
        for step, expected in ((0x4000, {}), (0x8000, {names: 8})):
            placement = dict(zip(names, [(base, 32), (base + step, 32)]))
            state = replay.replay_python(runs, names, placement, policy="round_robin")[0]
            self.assertEqual(state.refills, 2)
            self.assertEqual(lm.alias_switches(runs, names, placement), expected)

    def test_uses_physical_lines_and_excludes_itcm_and_cold_accesses(self):
        names = ("a", "b", "itcm:helper")
        layout = {"a": (0x6001001e, 4), "b": (0x60018020, 2)}
        runs = array("I", [0, 0, 4, 1, 2, 0, 2, 3, 1, 0, 2, 100])
        self.assertEqual(lm.alias_switches(runs, names, layout), {})
        runs.extend([0, 0, 4, 1])
        self.assertEqual(lm.alias_switches(runs, names, layout), {("a", "b"): 1})
        with self.assertRaises(ValueError):
            lm.alias_switches(array("I", [3, 0, 2, 1]), names, layout)

    def test_exchanges_preserve_order_and_do_not_mutate_the_parent(self):
        zones = {"hot": ["a", "b", "c", "d", "e"], "warm": ["x", "y"]}
        for move, hot in [
            (alias.Exchange(3, "hot", 0, 2, 0), ["d", "c", "a", "b", "e"]),
            (alias.Exchange(0, "hot", 3, 2, 0), ["d", "e", "b", "c", "a"]),
            (alias.Exchange(1, "warm", 0, 2, 0), ["a", "x", "y", "c", "d", "e"]),
        ]:
            self.assertEqual(move.apply({"zones": zones})["zones"]["hot"], hot)
            self.assertEqual(zones["hot"], list("abcde"))
            self.assertEqual(zones["warm"], ["x", "y"])

    def make_plan(self, gated=False, order=("fixed", 32736, "caller", "other", "x", "y")):
        """Build a plan where `fixed` and `caller` alias, with `peer` owned like `caller`."""
        order = list(order)
        sizes = {name: 32 for name in order if isinstance(name, str)}
        align = dict.fromkeys(sizes, 4)
        gates = ["fixed", "caller"] if gated else ["fixed"]
        owned = ("caller", "other", "x", "y") if gated else ("caller",)
        if "peer" in sizes:
            owned += ("fixed", "peer")
        ref = lref.build_reference_zones(
            {"hot": order}, sizes, align, owners={name: ["test"] for name in owned},
            gated_by_effect={"test": gates},
        )
        recipe = {
            "schema": 2, "solver_version": lref.SCHEMA2_SOLVER_VERSION,
            "inputs": {name: [ref.digest_by_key[k], 32, 4, sorted(ref.owners.get(k, ()))]
                       for k, name in ref.selector_by_key.items()},
            "zones": {"hot": order, "warm": [], "cold": []},
            "phase_locks": {"hot_start_mod_16k": 0, "warm_end_mod_16k": 128, "cold_end_mod_16k": 128},
        }
        plan = lref.resolve_recipe_against_reference(ref, recipe)
        return ref, plan

    def test_restore_linked_islands_only_for_verified_partition(self):
        ref, plan = self.make_plan()
        name = "veneer:island|callee"
        probe = (0x60009000, 8)
        linked = (probe[0] + 3264, 8)
        ref = replace(ref, extra_placement={name: probe})
        measured = {**plan.placement, name: linked}
        candidate = alias.Exchange(2, "hot", 4, 1, 0).apply(plan.recipe)
        fixed = lref.with_linked_blocks(ref, plan, measured)
        resolve = lref.resolve_recipe_against_reference
        self.assertEqual(resolve(fixed, candidate).placement[name], linked)
        different = {**candidate, "stub_group_bytes": 256}
        self.assertEqual(resolve(fixed, different).placement[name], probe)
        measured["fixed"] = (0x60002000, 32)
        self.assertIs(lref.with_linked_blocks(ref, plan, measured), ref)

    def test_pinned_pair_can_only_redirect_to_a_private_section_above_the_limit(self):
        ref, plan = self.make_plan()
        pairs = {("fixed", "shared"): 8000, ("caller", "fixed"): 800}
        wl = search.SearchWorkload("w", "test", anchor_peak_us=60000)
        sources = alias._sources
        self.assertEqual(sources(ref, plan, pairs, set(), wl), [ref.key_by_selector["caller"]])
        self.assertFalse(sources(ref, plan, pairs, {"caller"}, wl))
        self.assertFalse(sources(ref, plan, pairs, set(), replace(wl, anchor_peak_us=59000)))

    def test_destinations_cap_all_visits_of_a_line_by_its_slot_traffic(self):
        ref, plan = self.make_plan()
        names = ("caller", "busy", "quiet")
        layout = {"caller": plan.placement["caller"]}
        for name, slot in (("busy", "x"), ("quiet", "y")):
            layout[name] = (plan.placement[slot][0] + 4 * lm.ALIAS_BYTES, 32)
        runs = array("I", [0, 0, 2, 8, 0, 4, 2, 8, 1, 0, 2, 15, 2, 0, 2, 10])
        spans = list(alias._hot_lines(runs, names))
        taken = {ref.key_by_selector[name] for name in ("fixed", "caller", "other")}
        moves = alias._destinations(ref, plan, "caller", taken, spans, layout, runs, names, "round_robin")
        self.assertEqual([move.address for move in moves],
                         [plan.placement["y"][0], plan.placement["x"][0]])

    def compact_trace(self, names, runs):
        """Write `runs` as a compact trace and pair it with a workload at its peak."""
        trace = write_compact_trace(self.root / "runs", "w", names, {111: (75000, runs)})
        return trace, search.SearchWorkload("w", "test", anchor_peak_us=75000)

    def assert_caller_moved(self, plan, candidate, metrics):
        """Check that moving `caller`, not `fixed`, removes every alias switch."""
        self.assertEqual(metrics["switches_after"], 0)
        self.assertEqual(candidate.placement["fixed"], plan.placement["fixed"])
        self.assertNotEqual(candidate.placement["caller"], plan.placement["caller"])

    def test_gated_orders_stop_at_padding_or_a_shared_input(self):
        ref, plan = self.make_plan(gated=True)
        caller = ref.key_by_selector["caller"]
        orders = list(alias._pivot_orders(ref, plan, caller, "test", {"y"}))
        self.assertEqual(len(orders), 3)
        for left, order, positions in orders:
            self.assertEqual(left, 2)
            self.assertEqual(set(positions), {"caller", "other", "x"})
            self.assertCountEqual(order, plan.zones["hot"][2:5])
        self.assertFalse(list(alias._pivot_orders(ref, plan, caller, "test", {"caller"})))

    def test_gated_repair_requires_opt_in_and_reduces_pressure(self):
        ref, plan = self.make_plan(gated=True)
        names = ("fixed", "caller")
        attempts = []

        def check(candidate, **metrics):
            self.assertTrue(metrics["gated"])
            self.assert_caller_moved(plan, candidate, metrics)
            attempts.append(candidate)
            return True

        trace, wl = self.compact_trace(names, alternating_runs(3000))
        for enabled in (False, True):
            alias.repair(ref, plan, {"w": trace}, {"w": wl}, set(names),
                         lambda: False, check, allow_gated=enabled)
            self.assertEqual(len(attempts), int(enabled))

    def test_gated_repair_tries_the_second_section_when_the_first_cannot_improve(self):
        names = ("fixed", "caller", "peer")
        order = ["fixed", "peer", 32704, "caller", "other", "x", "y"]
        ref, plan = self.make_plan(gated=True, order=order)
        # `peer` conflicts with `caller` as much as `fixed` does, so swapping them changes nothing.
        runs = array("I", [0, 0, 2, 1, 1, 0, 2, 1, 2, 0, 2, 1, 1, 0, 2, 1] * 3000)
        attempts = []

        def check(candidate, **metrics):
            self.assertLess(metrics["switches_after"], metrics["switches_before"])
            attempts.append(metrics["selector"])
            return True

        trace, wl = self.compact_trace(names, runs)
        layout = replay.trace_placement(names, plan.placement)
        candidates = [
            list(alias._gated_moves(
                ref, plan, ref.key_by_selector[name], wl, set(), runs, names, layout,
                list(alias._hot_lines(runs, names)), "round_robin", lambda: False,
            )) for name in ("fixed", "caller")
        ]
        before = sum(lm.alias_switches(runs, names, layout).values())
        self.assertTrue(candidates[0])
        self.assertGreaterEqual(candidates[0][0][0], before)
        self.assertLess(candidates[1][0][0], before)
        alias.repair(ref, plan, {"w": trace}, {"w": wl}, set(names),
                     lambda: False, check, allow_gated=True)
        self.assertEqual(attempts, ["caller"])

    def test_search_tries_another_donor_after_rejection(self):
        ref, plan = self.make_plan()
        names = ("fixed", "caller")
        attempts = []

        def check(candidate, **metrics):
            self.assert_caller_moved(plan, candidate, metrics)
            self.assertEqual(candidate.placement["other"], plan.placement["other"])
            self.assertEqual(metrics["switches_before"], 5998)
            attempts.append(candidate.placement["caller"])
            return len(attempts) == 2

        trace, wl = self.compact_trace(names, alternating_runs(3000))
        for stopped in (True, False):
            alias.repair(ref, plan, {"w": trace}, {"w": wl}, {*names, "other"}, lambda: stopped, check)
            self.assertEqual(len(set(attempts)), 0 if stopped else 2)

    def test_hot_warm_siblings_share_the_incumbent_and_respect_the_budget(self):
        zones = {"hot": ["fixed", 32760, "caller"], "warm": ["x", "y"], "cold": []}
        sizes = {"fixed": 8, "caller": 344, "x": 344, "y": 344}
        ref = lref.build_reference_zones(
            zones, sizes, dict.fromkeys(sizes, 4), owners={"caller": ["test"]}, gated=["fixed"],
        )
        plan = lref.resolve_recipe_against_reference(ref, {
            "schema": 2, "solver_version": lref.SCHEMA2_SOLVER_VERSION,
            "inputs": {name: ref.input_record(key) for key, name in ref.selector_by_key.items()},
            "zones": zones, "phase_locks": hl.phase_locks(ref.start, ref.ref_warm_end, ref.ref_cold_end),
        })
        names = ("fixed", "caller")
        wl = search.SearchWorkload("w", "test", anchor_peak_us=73000)
        attempts = []

        def accept(candidate, *, parent_plan, **metrics):
            self.assertIs(parent_plan, plan)
            self.assert_caller_moved(plan, candidate, metrics)
            donor = candidate.recipe["zones"]["hot"][-1]
            self.assertEqual(candidate.placement["caller"], plan.placement[donor])
            self.assertEqual(candidate.placement[donor], plan.placement["caller"])
            attempts.append(donor)
            return True

        peak = {1164: (73000, alternating_runs(3000))}
        # A twelve-byte fetch crosses a line at x but fits at y.
        both = {**peak, 971: (69000, array("I", [1, 0, 12, 1]))}
        for frames, budget, expected in [(peak, 1, ["x"]), (peak, 2, ["x", "y"]), (both, 2, ["y", "x"])]:
            attempts.clear()
            trace = write_compact_trace(self.root / "runs", "w", names, frames)
            alias.repair(ref, plan, {"w": trace}, {"w": wl}, set(names),
                         lambda: len(attempts) >= budget, accept)
            self.assertEqual(attempts, expected)


if __name__ == "__main__":
    unittest.main()
