"""Address-free layout recipe contracts."""

import hashlib
import json
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
import hot_layout as hl  # noqa: E402


class Recipe(unittest.TestCase):
    def setUp(self):
        origin = hl.Origin("src/Phantasm.ino.cpp.o")
        sections = [hl.Section(hl.FLASH_OUTPUT, name, origin, 0, size)
                    for name, size in (("a", 8), ("b", 4), ("c", 4))]
        self.program = SimpleNamespace(sections=sections, by_key={s.key: s for s in sections})
        self.keys = {s.name: s.key for s in sections}
        a, b, c = self.keys.values()
        self.align = {a: 8, b: 4, c: 4}
        self.zones = {"hot": [a, b, c], "warm": [], "cold": []}
        self.policy = dict(schema=1, inputs={
            s.name: [hashlib.sha256(hl.input_name(s.key).encode()).hexdigest(),
                     s.size, self.align[s.key], []] for s in sections},
            intervals=[
                dict(zone="hot", before=["a"], after=["b", "c"], anchor="first_input"),
                dict(zone="hot", before=["b", "c"], after=["a"], anchor="previous_end")])

    def resolve(self, owners=None, gates=()):
        return hl.recipe_inputs(self.policy, self.program, self.align, owners or {}, gates)

    def arrange(self, start):
        return hl.recipe_order(self.policy, self.resolve(), self.program, self.align, self.zones, start)

    def test_translation_preserves_gap_and_neighbors(self):
        a, b, c = self.keys.values()
        self.zones["hot"].append(20)
        for at in (4, 36, 4 + hl.CACHE_WAY_BYTES):
            self.assertEqual(self.arrange(at)["hot"], [4, b, c, a, 20])
        self.assertEqual(self.zones["hot"], [a, b, c, 20])

    def test_original_alignment_hole_required(self):
        self.policy["intervals"][0]["anchor"] = "previous_end"
        with self.assertRaises(hl.RecipeDrift):
            self.arrange(4)

    def test_unknown_input_or_changed_size(self):
        self.policy["inputs"]["a"][1] += 4
        with self.assertRaises(hl.RecipeDrift):
            self.resolve()
        self.program.sections.pop(0)
        with self.assertRaises(hl.RecipeDrift):
            self.resolve()

    def test_gate_or_new_owner_blocks_move(self):
        for owners, gated in (({self.keys["a"]: {"New"}}, ()), ({}, [self.keys["a"]])):
            with self.assertRaises(hl.RecipeDrift):
                self.resolve(owners, gated)

    def test_bad_policy_cannot_drop_input(self):
        self.policy["intervals"][0]["after"] = ["c"]
        with self.assertRaises(hl.LayoutError):
            self.resolve()

    def test_neighbor_interruption_is_atomic(self):
        self.zones["hot"].insert(2, 4)
        with self.assertRaises(hl.RecipeDrift):
            self.arrange(4)
        self.assertEqual(len(self.zones["hot"]), 4)

    def test_incompatible_cold_alignment(self):
        self.zones["cold"] = self.zones["hot"]
        self.zones["hot"] = []
        for group in self.policy["intervals"]:
            group.update(zone="cold", anchor="previous_end")
        with self.assertRaises(hl.RecipeDrift):
            self.arrange(0)

    def test_inapplicable_fallback_keeps_reference(self):
        result = hl.apply_recipe(self.program, {}, {}, self.zones["hot"], [], self.align, 0)
        self.assertEqual(result[0], self.zones["hot"])
        self.assertEqual(result[2], [])
        self.assertIn("requalify", result[3])

    def test_checked_in_order_is_a_permutation(self):
        policy = json.loads((TOOLS / "phantasm_layout.json").read_text(encoding="utf-8"))
        for side in ("before", "after"):
            self.assertCountEqual(list(policy["inputs"]),
                                  [k for group in policy["intervals"] for k in group[side]])

    def test_trial_recipe_path_applies_without_touching_default(self):
        default_recipe = TOOLS / "phantasm_layout.json"
        before_bytes = default_recipe.read_bytes()
        a, b, c = self.keys.values()
        with tempfile.TemporaryDirectory() as tmp:
            trial = Path(tmp) / "trial_recipe.json"
            trial.write_text(json.dumps(self.policy), encoding="utf-8")
            hot, warm, cold, status = hl.apply_recipe(
                self.program, {}, {}, list(self.zones["hot"]), [], self.align, 4,
                recipe_path=trial)
            self.assertEqual(status, "applied")
            self.assertEqual(hot, [4, b, c, a])
            self.assertEqual(warm, [])
            self.assertEqual(cold, [])

            bad_json = Path(tmp) / "malformed.json"
            bad_json.write_text("{not-json", encoding="utf-8")
            with self.assertRaises(hl.LayoutError):
                hl.apply_recipe(self.program, {}, {}, list(self.zones["hot"]), [], self.align, 4,
                                recipe_path=bad_json)
            with self.assertRaises(hl.LayoutError):
                hl.apply_recipe(self.program, {}, {}, list(self.zones["hot"]), [], self.align, 4,
                                recipe_path=Path(tmp) / "missing.json")
        self.assertEqual(default_recipe.read_bytes(), before_bytes)
