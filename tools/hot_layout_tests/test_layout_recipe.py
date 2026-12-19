"""Address-free layout recipe contracts."""

import hashlib
import json
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest import mock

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

    def phase(self):
        self.policy["departure"] = dict(
            effect="Alpha", shared_shader="Beta",
            inputs={k: vals[:3] for k, vals in self.policy["inputs"].items()},
            bundle=["b", "a"], tail=["c"])
        return self.policy["departure"]

    def test_departure_expansion_preserves_alignment_and_original_gate(self):
        a, b, c = self.keys.values()
        phase = self.phase()
        group = hl.EffectHotSet("Alpha", [(0, a), (0, b), (1, c)], [a, b, c])
        self.program.count_budget = lambda g: hl.Program.count_budget(self.program, g)
        with mock.patch.object(hl, "plan_layout", return_value=([b], [])) as plan, \
                mock.patch.object(hl, "apply_recipe", return_value=([b], [], [], "applied")):
            result = hl.phase_order(self.program, {"Alpha": group}, {}, [], self.align, 4, phase)
        self.assertEqual(result[:3], ([4, b, a], [c], []))
        self.assertEqual(group.gated, [a, b, c])
        self.assertEqual(plan.call_args.args[1]["Alpha"].gated, [])
        self.assertEqual(self.program.by_key[b].size, 4)
        self.assertEqual(self.align[b], 4)

    def test_departure_rejects_shared_or_repeated_sections(self):
        a = self.keys["a"]
        other = hl.EffectHotSet("Other", [(0, a)], [a])
        phase = self.phase()
        with self.assertRaises(hl.RecipeDrift):
            hl.phase_order(self.program, {"Other": other}, {}, [], self.align, 0, phase)
        phase["tail"] = ["a"]
        with self.assertRaises(hl.LayoutError):
            hl.phase_order(self.program, {}, {}, [], self.align, 0, phase)

    def test_steady_span_expands_once_and_preserves_real_gate(self):
        a, b, c = self.keys.values()
        phase = self.phase()
        phase["bundle"] = ["b"]
        phase["steady"] = dict(inputs={"a": phase["inputs"].pop("a")},
                               blocks=[dict(members=["a"], slots=[["a", 16]])])
        group = hl.EffectHotSet("Alpha", [(0, a), (0, b), (1, c)], [a, b, c])
        self.program.count_budget = lambda g: hl.Program.count_budget(self.program, g)
        with mock.patch.object(hl, "plan_layout", return_value=([a, b], [])) as plan, \
                mock.patch.object(hl, "apply_recipe", return_value=([a, b], [], [], "applied")):
            result = hl.phase_order(self.program, {"Alpha": group}, {}, [], self.align, 0, phase)
        self.assertEqual(result[:3], ([a, 8, b], [c], []))
        self.assertEqual(plan.call_args.args[0].by_key[a].size, 16)
        self.assertEqual(self.program.by_key[a].size, 8)
        self.assertEqual(group.gated, [a, b, c])
        other = hl.EffectHotSet("Other", [(0, a)], [a])
        with self.assertRaises(hl.RecipeDrift):
            hl.phase_order(self.program, {"Alpha": group, "Other": other}, {}, [], self.align, 0, phase)

    def test_steady_blocks_reject_changed_gate_alignment_and_extent(self):
        a, b, c = self.keys.values()
        group = hl.EffectHotSet("Alpha", [(0, a), (0, b), (1, c)], [a, b])

        def pack(members, size):
            policy = dict(blocks=[dict(members=members,
                                       slots=[[members[0], size - 4], [members[1], 4]])])
            return hl.steady_blocks(self.program, group, self.align, policy, self.keys)

        self.assertEqual(pack(["a", "b"], 20), ({a: 16, b: 4}, [([a, b], [a, b, 8])]))
        for members, size in [(["a", "c"], 16), (["b", "a"], 16), (["a", "b"], 8)]:
            with self.assertRaises(hl.RecipeDrift):
                pack(members, size)
        with self.assertRaises(hl.LayoutError):
            pack(["a", "a"], 16)
        with self.assertRaises(hl.RecipeDrift):
            hl.steady_blocks(self.program, group, self.align,
                             dict(blocks=[dict(members=["a"], slots=[["a", 4]])]), self.keys)

    def test_steady_order_only_exchanges_adjacent_peers(self):
        a, b, c = self.keys.values()
        ranks = {a: 5, b: 4, c: 9}
        group = hl.EffectHotSet("Alpha", [(0, b), (0, a), (1, c)], order=ranks)
        hl.order_steady_peers(group, dict(order=[["a", "b"]]), self.keys)
        self.assertEqual(group.ranked, [(0, a), (0, b), (1, c)])
        self.assertEqual(group.order, {a: 4, b: 5, c: 9})
        self.assertEqual(ranks, {a: 5, b: 4, c: 9})
        for pair in [["a", "c"], ["b", "c"]]:
            with self.assertRaises(hl.RecipeDrift):
                hl.order_steady_peers(group, dict(order=[pair]), self.keys)

    def render_policy(self):
        inputs = self.policy["inputs"]
        return dict(effect="Alpha", roles={k: v[:2] + [["Alpha"]] for k, v in inputs.items()},
                    before=["a", "b", "c"], after=["b", "c", "a"])

    def render_order(self, interval, extra=None):
        order = list(self.keys.values())
        hot = hl.EffectHotSet("Alpha", [(0, k) for k in order], list(order))
        groups = {"Alpha": hot, **(extra or {})}
        hl.phase_intervals(self.program, groups, order, self.align, 0, [interval])
        return order

    def test_private_render_permutation_keeps_occupied_span(self):
        a, b, c = self.keys.values()
        self.assertEqual(self.render_order(self.render_policy()), [b, c, a])
        with self.assertRaises(hl.RecipeDrift):
            self.render_order(dict(self.render_policy(), after=["b", "a", "c"]))

    def test_render_permutation_rejects_changed_or_shared_sections(self):
        a = self.keys["a"]
        other = hl.EffectHotSet("Beta", [(0, a)], [])
        with self.assertRaises(hl.RecipeDrift):
            self.render_order(self.render_policy(), {"Beta": other})
        changed = self.render_policy()
        changed["roles"]["a"][2] = []
        with self.assertRaises(hl.RecipeDrift):
            self.render_order(changed)
        with self.assertRaises(hl.LayoutError):
            self.render_order(dict(self.render_policy(), after=["b", "b", "a"]))
        with self.assertRaises(hl.RecipeDrift):
            self.render_order(dict(self.render_policy(), before=["b", "c", "a"]))

    def test_checked_in_order_is_a_permutation(self):
        policy = json.loads((TOOLS / "phantasm_layout.json").read_text(encoding="utf-8"))
        for side in ("before", "after"):
            self.assertCountEqual(list(policy["inputs"]),
                                  [k for group in policy["intervals"] for k in group[side]])

    def test_trial_recipe_path_reaches_departure_placement(self):
        a, b, c = self.keys.values()
        self.phase()
        group = hl.EffectHotSet("Alpha", [(0, a), (0, b), (1, c)], [a, b, c])
        self.program.count_budget = lambda g: hl.Program.count_budget(self.program, g)
        with tempfile.TemporaryDirectory() as tmp:
            trial = Path(tmp) / "trial_recipe.json"
            trial.write_text(json.dumps(self.policy), encoding="utf-8")
            with mock.patch.object(hl, "plan_layout", return_value=([b], [])), \
                    mock.patch.object(hl, "apply_recipe", return_value=([b], [], [], "applied")) as apply:
                result = hl.measured_order(self.program, {"Alpha": group}, {}, [], self.align, 4,
                                           recipe_path=trial)
        self.assertEqual(result[:3], ([4, b, a], [c], []))
        self.assertEqual(apply.call_args.kwargs, {"recipe_path": trial})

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
