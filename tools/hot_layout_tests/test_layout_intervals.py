# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Tests for interval moves and their recipes."""

from __future__ import annotations

from pathlib import Path
import random
import sys
import unittest
from unittest.mock import patch

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
import hot_layout as hl  # noqa: E402
import layout_intervals as li  # noqa: E402
import layout_model as lm  # noqa: E402
import layout_reference as lref  # noqa: E402


class IntervalTests(unittest.TestCase):
    def test_zone_cursors_count_padding_before_alignment_and_across_zones(self) -> None:
        ref = lref.build_reference_zones(
            {"hot": ["a", 4], "warm": ["b", 8, "c"], "cold": ["d"]},
            sizes=dict.fromkeys("abcd", 8),
            alignments=dict.fromkeys("abcd", 16),
            start=0x60010004,
        )
        self.assertEqual(li._zone_cursor_at(ref, "hot", 1), 0x60010018)
        with patch.object(hl, "planned_end", side_effect=AssertionError):
            self.assertEqual(li._zone_cursor_at(ref, "warm", 0), 0x6001001C)
            self.assertEqual(li._zone_cursor_at(ref, "warm", 2), 0x60010030)
            self.assertEqual(li._zone_cursor_at(ref, "cold", 0), 0)

    def test_alignment_hole_fill_requires_first_input_anchor_and_excludes_gated(self) -> None:
        # At cursor = 0x60010004: `a` (8 B @ align 8) spans [0x60010008, 0x60010010).
        # Replacing `a` with `b` (4 B @ 4) + `c` (4 B @ 4) requires `anchor="first_input"`.
        ref = lref.build_reference_zones(
            zones={"hot": ["a", "gated_sec", "b", "c"], "warm": [], "cold": ["cold_x", "cold_y"]},
            sizes={"a": 8, "gated_sec": 32, "b": 4, "c": 4, "cold_x": 8, "cold_y": 8},
            alignments={"a": 8, "gated_sec": 4, "b": 4, "c": 4, "cold_x": 8, "cold_y": 4},
            gated=("gated_sec",),
            start=0x60010004,
        )
        k_a = ref.key_by_selector["a"]
        k_b = ref.key_by_selector["b"]
        k_c = ref.key_by_selector["c"]
        k_cx = ref.key_by_selector["cold_x"]

        self.assertEqual(li.find_valid_anchor(ref, "hot", 0, (k_a,), (k_b, k_c)), "first_input")
        # The cold spans both end at 8 for residue 0 and diverge to 16 and 12 for residue 4.
        self.assertIsNone(li.find_valid_anchor(ref, "cold", 0, (k_cx,), (k_b, k_c)))

        proposals = li.propose_neighbor_moves(
            ref,
            {},
            rng=random.Random(7),
            max_proposals=32,
        )
        found_first_input = False
        for active in proposals:
            recipe = li.build_recipe_from_intervals(ref, active)
            self.assertNotIn("gated_sec", recipe["inputs"])
            resolved = lref.resolve_recipe_against_reference(ref, recipe)
            if any(g["anchor"] == "first_input" for g in recipe["intervals"]):
                found_first_input = True
                self.assertEqual(resolved.placement["gated_sec"], ref.reference_placement["gated_sec"])
        self.assertTrue(found_first_input)

    def test_complement_searches_share_one_state_limit_and_skip_refused_sets(self) -> None:
        names = [f"s{i}" for i in range(16)]
        ref = lref.build_reference_zones(
            {"hot": names}, dict.fromkeys(names, 64), dict.fromkeys(names, 4),
        )
        limit = 4096
        visited = 0
        visit = li._HoleFillBudget.visit

        def count_visit(budget):
            nonlocal visited
            accepted = visit(budget)
            visited += int(accepted)
            self.assertLessEqual(visited, limit)
            return accepted

        with patch.object(li._HoleFillBudget, "visit", count_visit), patch.object(
            li, "_hole_fill", wraps=li._hole_fill,
        ) as fill:
            self.assertIsNone(li.find_aligned_hole_fill(
                ref.zones["hot"], ref.program, ref.alignments, 0, 512,
                require_all=False, complement_check=(1024, 1540), max_states=limit,
            ))
        self.assertGreater(visited, 0)
        complements = [frozenset(call.args[0]) for call in fill.call_args_list if call.kwargs["require_all"]]
        self.assertTrue(complements)
        self.assertEqual(len(complements), len(set(complements)))

    def test_chain_order_keeps_the_heaviest_edge_adjacent(self) -> None:
        ordered = li.cache_directed_chain_order(
            ["cb_ornament", "cb_common_2", "cb_common_1"],
            {"cb_ornament": 64, "cb_common_1": 64, "cb_common_2": 64},
            {("cb_common_1", "cb_common_2"): 5_000.0, ("cb_common_2", "cb_ornament"): 10.0},
        )
        self.assertEqual(ordered, ["cb_common_1", "cb_common_2", "cb_ornament"])

    def test_move_quotas_allow_distant_swaps_and_conflict_coloring(self) -> None:
        # The exchange quota must admit a cross-zone exchange alongside local swaps.
        hot_names = [f"h{i}" for i in range(12)]
        warm_names = [f"w{i}" for i in range(4)]
        all_names = hot_names + warm_names
        ref_state = lref.build_reference_zones(
            zones={"hot": hot_names, "warm": warm_names, "cold": []},
            sizes={name: 32 for name in all_names},
            alignments={name: 32 for name in all_names},
            gated=[],
        )
        h0_key = ref_state.key_by_selector["h0"]
        h0_set = (ref_state.reference_placement["h0"][0] >> 5) % lm.CACHE_SETS
        w3_set = (ref_state.reference_placement["w3"][0] >> 5) % lm.CACHE_SETS
        props = li.propose_neighbor_moves(
            ref_state,
            {},
            focus_keys=frozenset({h0_key}),
            rng=random.Random(7),
            max_proposals=16,
            conflicting_sets=frozenset({h0_set}),
            free_sets=frozenset({w3_set}),
        )
        self.assertGreater(len(props), 4)
        # At least one proposal must be a 2-slot distant swap touching warm.
        has_cross_zone = any(
            len(p) == 2 and any(slot[0] == "warm" for slot in p)
            for p in props
        )
        self.assertTrue(has_cross_zone, "expected a cross-zone exchange under the quotas")

    def test_exchange_pools_count_active_singletons_once(self) -> None:
        names = ("a", "b", "c")
        ref = lref.build_reference_zones(
            {"hot": names}, dict.fromkeys(names, 32), dict.fromkeys(names, 32),
        )
        a, b, _ = ref.zones["hot"]
        active = {("hot", 0, 1): ((b,), "previous_end"), ("hot", 1, 2): ((a,), "previous_end")}
        with patch.object(li, "_propose_exchanges") as exchanges:
            li.propose_neighbor_moves(ref, active, rng=random.Random(7), focus_keys=frozenset({a, b}))
        focus, destinations = exchanges.call_args.args[1:3]
        self.assertCountEqual(focus, active)
        self.assertCountEqual(destinations, [*active, ("hot", 2, 3)])

    def test_local_moves_keep_every_section_when_slot_width_and_contents_differ(self) -> None:
        for sizes, hot, cold in (
            ({"t": 64, "a": 32, "b": 32}, ("t",), ("a", "b")),
            ({"p": 32, "q": 32, "a": 32, "b": 4, "c": 28}, ("p", "q"), ("a", "b", "c")),
        ):
            with self.subTest(hot=hot, cold=cold):
                ref = lref.build_reference_zones(
                    {"hot": hot, "cold": cold}, sizes,
                    {name: 32 if size >= 32 else 4 for name, size in sizes.items()},
                )
                hot_slot, cold_slot = ("hot", 0, len(hot)), ("cold", 0, len(cold))
                keys = {zone: tuple(ref.key_by_selector[n] for n in names)
                        for zone, names in (("hot", hot), ("cold", cold))}
                active = {hot_slot: (keys["cold"], "previous_end"),
                          cold_slot: (keys["hot"], "previous_end")}
                for seed in range(8):
                    proposals = li.propose_neighbor_moves(ref, active, rng=random.Random(seed))
                    self.assertTrue(proposals)
                    for proposal in proposals:
                        placed = []
                        for zone in ("hot", "cold"):
                            entries = list(ref.zones[zone])
                            for (z, start, end), (after, _) in sorted(proposal.items(), reverse=True):
                                if z == zone:
                                    entries[start:end] = after
                            placed += entries
                        self.assertCountEqual(placed, ref.selector_by_key)

    def test_hole_fills_of_exchanged_slots_preserve_the_reference_interval(self) -> None:
        for count in (1, 2):
            with self.subTest(exchanged=count):
                donors = tuple(f"d{i}" for i in range(3 * count))
                names = ("wide0", "narrow0", "spacer", "wide1", "narrow1", *donors)
                ref = lref.build_reference_zones(
                    {"hot": names},
                    {**dict.fromkeys(names[:5], 48), "spacer": 4, **dict.fromkeys(donors, 16)},
                    {**dict.fromkeys(names, 4), "wide0": 16, "wide1": 16},
                    start=0x60010004,
                )
                active = {}
                for i in range(count):
                    wide, narrow = (ref.key_by_selector[f"{name}{i}"] for name in ("wide", "narrow"))
                    active["hot", 3 * i, 3 * i + 1] = (narrow,), "first_input"
                    active["hot", 3 * i + 1, 3 * i + 2] = (wide,), "previous_end"
                lref.resolve_recipe_against_reference(ref, li.build_recipe_from_intervals(ref, active))
                filled = False
                for seed in range(4):
                    for move in li.propose_neighbor_moves(
                        ref, active, rng=random.Random(seed), max_proposals=200
                    ):
                        lref.resolve_recipe_against_reference(
                            ref, li.build_recipe_from_intervals(ref, move)
                        )
                        moved = [slot for slot, value in move.items() if active.get(slot) != value]
                        filled |= len(moved) == count + 1 and all(
                            len(move.get(("hot", 3 * i, 3 * i + 1), ((),))[0]) > 1
                            for i in range(count)
                        )
                self.assertTrue(filled)

    def test_three_section_active_block_fills_a_hole_in_another_order(self) -> None:
        # The hole starts four bytes off the block's eight-byte phase, which admits other orders.
        ref = lref.build_reference_zones(
            {"hot": ["z", "y", "x", "spacer", "wide"]},
            {"x": 4, "y": 36, "z": 8, "spacer": 4, "wide": 48},
            {"x": 4, "y": 8, "z": 8, "spacer": 4, "wide": 4},
        )
        z, y, x, _, wide = ref.zones["hot"]
        block, hole = ("hot", 0, 3), ("hot", 4, 5)
        active = {block: ((y, x, z), "previous_end")}
        moves = [move for seed in range(4)
                 for move in li.propose_neighbor_moves(ref, active, rng=random.Random(seed), max_proposals=200)
                 if move.get(block) != active[block] and hole in move]
        self.assertIn(((wide,), (x, z, y)), [(move[block][0], move[hole][0]) for move in moves])
        for move in moves:
            lref.resolve_recipe_against_reference(ref, li.build_recipe_from_intervals(ref, move))

    def test_cold_swap_prefers_a_free_cache_set(self) -> None:
        names = ("hot_section", "cold_conflict", "cold_free")
        ref = lref.build_reference_zones(
            {"hot": names[:1], "cold": names[1:]},
            sizes=dict.fromkeys(names, 32),
            alignments=dict.fromkeys(names, 32),
        )
        focus = ref.key_by_selector["hot_section"]
        conflict = (ref.reference_placement["cold_conflict"][0] >> 5) % lm.CACHE_SETS
        free = (ref.reference_placement["cold_free"][0] >> 5) % lm.CACHE_SETS
        proposals = li.propose_neighbor_moves(
            ref, {}, focus_keys=frozenset({focus}), rng=random.Random(1),
            conflicting_sets=frozenset({conflict}), free_sets=frozenset({free}),
        )
        self.assertEqual(proposals[0][("cold", 1, 2)][0], (focus,))
        self.assertEqual(proposals[1][("cold", 0, 1)][0], (focus,))

    def test_unchanged_gated_interval_leaves_the_recipe_ungated(self) -> None:
        names = ("gate", "a", "b")
        ref = lref.build_reference_zones(
            {"hot": names}, dict.fromkeys(names, 32), dict.fromkeys(names, 32), gated=["gate"])
        gate, a, b = ref.zones["hot"]
        recipe = li.build_recipe_from_intervals(ref, {
            ("hot", 0, 1): ((gate,), "previous_end"), ("hot", 1, 3): ((b, a), "previous_end")})
        self.assertCountEqual(recipe["inputs"], ["a", "b"])
        self.assertNotIn("allow_gated", recipe)

    def test_allow_gated_unlocks_gated_moves_while_enforcing_two_lines_per_set(self) -> None:
        # g3 can move to s_ok in set 2. At s_bad in set 0 it would join g1 and g2.
        ref_state = lref.build_reference_zones(
            zones={
                "hot": ["g1", 16_384 - 32, "g2", "g3", "s_ok", 16_384 - 96, "s_bad"],
                "warm": [],
                "cold": [],
            },
            sizes={"g1": 32, "g2": 32, "g3": 32, "s_ok": 32, "s_bad": 32},
            alignments={"g1": 32, "g2": 32, "g3": 32, "s_ok": 32, "s_bad": 32},
            owners={"g1": {"EffectA"}, "g2": {"EffectA"}, "g3": {"EffectA"}},
            gated=["g1", "g2", "g3"],
        )
        g3_key = ref_state.key_by_selector["g3"]
        s_ok_key = ref_state.key_by_selector["s_ok"]
        s_bad_key = ref_state.key_by_selector["s_bad"]
        g3_idx = ref_state.zones["hot"].index(g3_key)
        s_ok_idx = ref_state.zones["hot"].index(s_ok_key)
        s_bad_idx = ref_state.zones["hot"].index(s_bad_key)

        # Safe swap: g3 <-> s_ok (EffectA stays <= 2 lines/set).
        safe_recipe = li.build_recipe_from_intervals(
            ref_state,
            {
                ("hot", g3_idx, g3_idx + 1): ((s_ok_key,), "previous_end"),
                ("hot", s_ok_idx, s_ok_idx + 1): ((g3_key,), "previous_end"),
            },
        )
        self.assertTrue(safe_recipe.get("allow_gated"))
        resolved = lref.resolve_recipe_against_reference(ref_state, safe_recipe)
        self.assertIn("g3", resolved.changed_selectors)

        # Without allow_gated, hot_layout.recipe_inputs still rejects moving g3.
        no_gate_recipe = {k: v for k, v in safe_recipe.items() if k != "allow_gated"}
        with self.assertRaises(hl.RecipeDrift):
            lref.resolve_recipe_against_reference(ref_state, no_gate_recipe)

        bad_recipe = li.build_recipe_from_intervals(
            ref_state,
            {
                ("hot", g3_idx, g3_idx + 1): ((s_bad_key,), "previous_end"),
                ("hot", s_bad_idx, s_bad_idx + 1): ((g3_key,), "previous_end"),
            },
        )
        with self.assertRaises(hl.RecipeDrift):
            lref.resolve_recipe_against_reference(ref_state, bad_recipe)
        check = lref.check_incumbent_recipe(ref_state, bad_recipe)
        self.assertIsNone(check.resolved)
        self.assertIn("requalify", check.status)


if __name__ == "__main__":
    unittest.main()
