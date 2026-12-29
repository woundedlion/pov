# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Fixed-slot exchanges, replayable relocation records, and gate checks."""

from copy import deepcopy
import json
from pathlib import Path
import sys
from types import SimpleNamespace
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import hot_layout as hl
import layout_moves as moves
import layout_portfolio as portfolio
import layout_reference as lref


class MoveTests(unittest.TestCase):
    def setUp(self):
        self.users = {"a": {"A"}, "b": {"A", "B"}, "c": {"C"}, "d": {"A"}}
        self.configure({"hot": ["a", "x", "b", "c", "d", 64], "warm": ["y"], "cold": ["z"]},
                       {"A": ["a"]})

    def configure(self, zones, gates):
        sizes = {name: 32 for zone in zones.values() for name in zone if isinstance(name, str)}
        self.ref = lref.build_reference_zones(zones, sizes, dict.fromkeys(sizes, 4),
                                              gated_by_effect=gates)
        self.recipe = dict(schema=1, departure=dict(effect="A"))
        self.base = SimpleNamespace(recipe=self.recipe, zones=self.ref.zones,
                                    placement=self.ref.reference_placement)

    def generate(self, **kwargs):
        return list(moves.propose(self.ref, self.recipe, self.base.placement, self.users,
                                  "A", 100, 7, resolved=self.base, **kwargs))

    def replay(self, records):
        ref = self.ref
        hot, warm = hl.phase_relocations(ref.program, ref.owners, ref.gated_by_effect,
                                         ref.zones["hot"], ref.zones["warm"],
                                         ref.alignments, ref.start, records)
        placed, _ = lref.compute_zones_placement(
            ref.program, dict(hot=hot, warm=warm, cold=ref.zones["cold"]), ref.alignments,
            ref.start, selector_by_key=ref.selector_by_key)
        return {s: v for s, v in placed.items() if v != self.base.placement[s]}

    def test_families_reproduce_exact_changes_and_observed_users(self):
        rows = self.generate()
        self.assertEqual(self.generate(), rows)
        self.assertEqual({r["operator"] for r in rows},
                         {"private", "cross-zone", "padding", "shared", "joint"})
        signatures = set()
        for row in rows:
            moved = row["moved"]
            self.assertEqual(moved, self.replay(row["recipe"]["departure"]["relocations"]))
            self.assertNotIn("z", moved)
            self.assertEqual(row["effects"], sorted(set().union(*(self.users.get(s, ()) for s in moved))))
            signature = frozenset((s, v) for s, v in moved.items() if "A" in self.users.get(s, ()))
            self.assertTrue(signature)
            self.assertNotIn(signature, signatures)
            signatures.add(signature)
        self.assertNotIn("relocations", self.recipe["departure"])
        self.assertEqual({tuple(r["effects"]) for r in self.generate(max_effects=1)}, {("A",)})

    def test_single_private_function_can_use_distant_unexecuted_slot(self):
        self.configure({"hot": ["a", "c", 16384, "x"], "warm": ["y"]}, {"A": ["a"]})
        rows = self.generate(max_effects=1)
        self.assertTrue(any(set(r["moved"]) == {"a", "x"} for r in rows))
        self.assertFalse(any("y" in r["moved"] for r in rows))

    def test_fingerprint_gate_padding_and_extent_drift(self):
        row = next(r for r in self.generate() if r["operator"] == "padding")
        original = row["recipe"]["departure"]["relocations"]
        move = deepcopy(original)
        next(iter(move[0]["inputs"].values()))[2] *= 2
        with self.assertRaises(hl.RecipeDrift):
            self.replay(move)
        move = deepcopy(original)
        move[0]["gates"] = {}
        with self.assertRaises(hl.RecipeDrift):
            self.replay(move)
        for pad, error in ((True, hl.LayoutError), (-4, hl.LayoutError), (32, hl.RecipeDrift)):
            move = deepcopy(original)
            move[0]["slots"][0]["after"].append(pad)
            with self.assertRaises(error):
                self.replay(move)

    def test_replay_rejects_changed_slot_neighborhood(self):
        slot = next(s for s in moves._slots(self.ref, self.ref.zones)
                    if s.before == tuple(self.ref.zones["hot"][:2]))
        record = moves._record(self.ref, [(slot, slot.before[::-1])])
        self.assertEqual(set(self.replay([record])), {"a", "x"})
        self.configure({"hot": ["a", "n", "x", "b", "c", "d", 64], "warm": ["y"], "cold": ["z"]},
                       {"A": ["a"]})
        with self.assertRaisesRegex(hl.RecipeDrift, "neighborhood"):
            self.replay([record])

    def test_collateral_gate_checked_on_generation_and_replay(self):
        self.configure({"hot": ["a", 16352, "b", 16352, "x", "d"]}, {"B": ["a", "b", "d"]})
        conflict = {"d": self.base.placement["x"], "x": self.base.placement["d"]}
        self.assertFalse(any(r["moved"] == conflict for r in self.generate()))
        slot = next(s for s in moves._slots(self.ref, self.ref.zones)
                    if s.before == tuple(self.ref.zones["hot"][-2:]))
        record = moves._record(self.ref, [(slot, slot.before[::-1])])
        with self.assertRaisesRegex(hl.RecipeDrift, "gated set limit exceeded for B"):
            self.replay([record])

    def test_rejected_swap_keeps_legal_rotation_with_same_target_address(self):
        self.users = {"a": {"A"}, "p": {"B"}}
        gap = hl.CACHE_WAY_BYTES - 32
        self.configure({"hot": ["x", gap, "y", gap, "a", "p", "q"]}, {"B": ["x", "y", "p"]})
        placed = self.base.placement
        rotation = {"a": placed["p"], "p": placed["q"], "q": placed["a"]}
        self.assertIn(rotation, [r["moved"] for r in self.generate()])

    def test_suffix_verification_rejects_incorrect_delta_or_parent(self):
        row = self.generate()[0]
        original = self.base.placement
        inputs = {k: dict(address=a, size=b) for k, (a, b) in original.items()}
        spec = dict(incumbent_recipe=self.recipe, manifest=dict(inputs=inputs, veneers={}))
        checked = portfolio._checked_recipe(self.ref, spec, original, row, self.base)
        self.assertEqual(checked["departure"], row["recipe"]["departure"])
        self.assertIn("placement_sha256", checked)
        modified = deepcopy(row)
        modified["moved"][next(iter(row["moved"]))] = (0, 1)
        with self.assertRaisesRegex(ValueError, "differs"):
            portfolio._checked_recipe(self.ref, spec, original, modified, self.base)
        modified = deepcopy(row)
        modified["recipe"]["departure"]["effect"] = "different"
        with self.assertRaisesRegex(ValueError, "parent"):
            portfolio._checked_recipe(self.ref, spec, original, modified, self.base)

    def test_composition_reuses_index_only_within_one_reference(self):
        row = self.generate()[0]
        with patch.object(hl, "input_index", wraps=hl.input_index) as index:
            moves.compose(self.ref, self.recipe, [row], self.base)
            stale = deepcopy(row)
            inputs = stale["recipe"]["departure"]["relocations"][-1]["inputs"]
            next(iter(inputs.values()))[1] += 4
            with self.assertRaisesRegex(ValueError, "changed extent"):
                moves.compose(self.ref, self.recipe, [stale], self.base)
            index.assert_called_once()

            self.configure({"hot": ["d", "b", "x", "a"], "warm": ["y"], "cold": ["z"]}, {"A": ["a"]})
            other = self.generate()[0]
            merged = moves.compose(self.ref, self.recipe, [other], self.base)
            self.assertEqual(merged["moved"], other["moved"])
            self.assertEqual(index.call_count, 2)

    def test_joint_requires_disjoint_exact_changes(self):
        self.recipe["placement_sha256"] = "parent"
        rows = self.generate()
        left = next(r for r in rows if set(r["moved"]) == {"a", "x"})
        right = next(r for r in rows if set(r["moved"]) == {"b", "y"})
        self.assertNotIn("placement_sha256", left["recipe"])
        right["recipe"]["placement_sha256"] = "individual"
        combined = moves.compose(self.ref, self.recipe, json.loads(json.dumps([left, right])), self.base)
        self.assertNotIn("placement_sha256", combined["recipe"])
        self.assertEqual(combined["moved"], left["moved"] | right["moved"])
        self.assertEqual(combined["effects"], ["A", "B"])
        self.assertEqual(combined["moved"], self.replay(combined["recipe"]["departure"]["relocations"]))
        with self.assertRaisesRegex(ValueError, "overlapping"):
            moves.compose(self.ref, self.recipe, [left, left], self.base)
        with self.assertRaisesRegex(ValueError, "differs"):
            moves.compose(self.ref, self.recipe, [dict(left, moved={"a": (0, 32)})], self.base)


if __name__ == "__main__":
    unittest.main()
