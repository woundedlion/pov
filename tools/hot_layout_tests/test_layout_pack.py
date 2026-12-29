# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Adversarial placements for phase-locked flash packing."""

from pathlib import Path
import sys
import unittest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
import hot_layout as hl  # noqa: E402
from layout_pack import pack_colored_zones  # noqa: E402
import layout_reference as lref  # noqa: E402
from teensy_budget_schema import BUDGETS, load_budgets  # noqa: E402


class RingPacking(unittest.TestCase):
    """Check exact colors, line isolation, filler coverage and flash growth."""

    def test_cold_fillers_cross_zones_and_preserve_both_phases(self):
        """Pack cold inputs into hot and warm gaps without adding any bytes."""
        lead, gap, tail, payload = (".text.unlikely." + name for name in ("lead", "gap", "tail", "payload"))
        sizes = {"A": 12, "B": 26, lead: 32, gap: 20, tail: 6, payload: 32}
        ref = lref.build_reference_zones(
            {"hot": [32, "A"], "warm": [20, "B", 6], "cold": [lead, gap, tail, payload]},
            sizes, dict.fromkeys(sizes, 2), gated=["A"], cold_offset=12,
        )
        recipe = pack_colored_zones(ref, {"A": 1, "B": 2, payload: 4}, max_added_padding_bytes=0)
        resolved = lref.resolve_recipe_against_reference(ref, recipe)
        self.assertEqual(resolved.zones["hot"], [ref.key_by_selector[lead], ref.key_by_selector["A"]])
        self.assertEqual(resolved.zones["warm"], [ref.key_by_selector[k] for k in (gap, "B", tail)])
        self.assertEqual(resolved.zones["cold"], [20, ref.key_by_selector[payload], 38])
        self.assertEqual(resolved.placement[payload][0], ref.start + 128)
        self.assertEqual(set(resolved.placement), set(sizes))

    def test_line_isolation_and_wrapped_sections(self):
        """Align the first cold byte independently of the intermediate library block."""
        cold = ".text.unlikely.active"
        sizes = {"A": hl.CACHE_WAY_BYTES + 4, cold: 10}
        ref = lref.build_reference_zones(
            {"hot": ["A"], "cold": [cold]}, sizes, {"A": 4, cold: 64},
            gated=["A"], cold_offset=7594,
        )
        recipe = pack_colored_zones(ref, {"A": 0, cold: 250})
        resolved = lref.resolve_recipe_against_reference(ref, recipe)
        self.assertEqual(resolved.placement["A"][0], ref.start)
        self.assertEqual(sum(resolved.zones["warm"]), hl.CACHE_WAY_BYTES)
        self.assertEqual(resolved.placement[cold][0], ref.start + 2 * hl.CACHE_WAY_BYTES + 8000)
        self.assertGreaterEqual(resolved.zones["cold"][-1], 22)
        with self.assertRaisesRegex(hl.LayoutError, "alignment"):
            pack_colored_zones(ref, {"A": 0, cold: 249})

    def test_prioritize_deep_successor_then_hot_edge(self):
        """Leave room for a deep adjacent bucket and prefer the higher-weight call."""
        sizes = {"wide": 64, "short": 32, "rare": 32, "common": 32}
        ref = lref.build_reference_zones({"hot": list(sizes)}, sizes, dict.fromkeys(sizes, 4))
        recipe = pack_colored_zones(
            ref, {"wide": 0, "short": 0, "rare": 1, "common": 1},
            edges=[("short", "common", 100), ("short", "rare", 1)],
        )
        self.assertEqual(recipe["zones"]["hot"][:2], ["short", "common"])

    def test_padding_and_total_flash_limits(self):
        """Charge an entire extra phase to both budgets."""
        ref = lref.build_reference_zones({"hot": ["A"]}, {"A": 32}, {"A": 4}, gated=["A"])
        page = hl.CACHE_WAY_BYTES
        limit = load_budgets(BUDGETS)["phantasm"]["regions"]["flash"]["max_bytes"]
        with self.assertRaisesRegex(hl.LayoutError, "padding budget"):
            pack_colored_zones(ref, {"A": 1}, max_added_padding_bytes=page - 1)
        with self.assertRaisesRegex(hl.LayoutError, "flash budget"):
            pack_colored_zones(ref, {"A": 1}, flash_bytes=limit - page + 1)
        recipe = pack_colored_zones(ref, {"A": 1}, max_added_padding_bytes=page, flash_bytes=limit - page)
        self.assertEqual(recipe["zones"]["warm"], [page - 32])

    def test_pinned_gated_sections_keep_their_addresses(self):
        """Colored inputs go around the pins, whose addresses need no line alignment."""
        sizes = {"a": 100, "g": 40, "b": 64, "h": 8, "c": 600, "fill": 12}
        ref = lref.build_reference_zones(
            {"hot": ["a", "g", "b", "h"], "warm": ["c"], "cold": ["fill"]},
            sizes, dict.fromkeys(sizes, 4), gated=["g", "h"],
        )
        for colors in ({"a": 0, "b": 1, "c": 5}, {"a": 6, "b": 5, "c": 0}, {"a": 40, "b": 40, "c": 40}):
            with self.subTest(colors=colors):
                recipe = pack_colored_zones(ref, colors, pin_gated=True)
                placement = lref.resolve_recipe_against_reference(ref, recipe).placement
                for name in "gh":
                    self.assertEqual(placement[name], ref.reference_placement[name])
                self.assertEqual({n: placement[n][0] // 32 % 512 for n in colors}, colors)
        with self.assertRaisesRegex(hl.LayoutError, "pinned"):
            pack_colored_zones(ref, {"a": 0, "b": 1, "c": 5, "g": 9}, pin_gated=True)

    def test_invalid_active_sets(self):
        """Reject invalid colors, moved unknowns and missing gates."""
        ref = lref.build_reference_zones({"hot": ["A"]}, {"A": 32}, {"A": 4}, gated=["A"])
        for colors in ({}, {"A": True}, {"A": -1}, {"A": 512}, {"A": 0, "X": 3}):
            with self.subTest(colors=colors), self.assertRaises(hl.LayoutError):
                pack_colored_zones(ref, colors)


if __name__ == "__main__":
    unittest.main()
