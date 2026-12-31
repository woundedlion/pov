"""Address-free layout recipe contracts."""

from contextlib import contextmanager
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
import layout_records as lr  # noqa: E402
import layout_reference as lref  # noqa: E402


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

    def test_ambiguous_input_is_refused(self):
        self.resolve()
        section = hl.Section(hl.FLASH_OUTPUT, "a", hl.Origin("C:/build/src/Phantasm.ino.cpp.o"), 0, 8)
        self.program.sections.append(section)
        self.program.by_key[section.key] = section
        self.align[section.key] = 8
        with self.assertRaisesRegex(hl.RecipeDrift, "a: missing or ambiguous input"):
            self.resolve()

    def test_gate_or_new_owner_blocks_move(self):
        for owners, gated in (({self.keys["a"]: {"New"}}, ()), ({}, [self.keys["a"]])):
            with self.assertRaises(hl.RecipeDrift):
                self.resolve(owners, gated)

    def test_bad_policy_cannot_drop_input(self):
        self.policy["intervals"][0]["after"] = ["c"]
        with self.assertRaises(hl.LayoutError):
            self.resolve()

    def test_unknown_top_level_key_is_refused(self):
        self.policy.update(dict.fromkeys(hl.RECIPE_KEYS[1] - self.policy.keys() - {"allow_gated"}))
        self.resolve()
        self.policy["stub_ordr"] = []
        with self.assertRaisesRegex(hl.LayoutError, "unknown recipe keys: stub_ordr"):
            self.resolve()

    def test_schema_1_refuses_schema_2_keys(self):
        for key in ("zones", "phase_locks"):
            with self.subTest(key), mock.patch.dict(self.policy, {key: {}}), \
                    self.assertRaisesRegex(hl.LayoutError, f"unknown recipe keys: {key}"):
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

    @contextmanager
    def planned(self, order):
        """Keep the real gate budget and have the planner and recipe place `order`."""
        self.program.count_budget = lambda g: hl.Program.count_budget(self.program, g)
        with mock.patch.object(hl, "plan_layout", return_value=(list(order), [])) as plan, \
                mock.patch.object(hl, "apply_recipe", return_value=(list(order), [], [], "applied")) as apply:
            yield plan, apply

    def test_departure_expansion_preserves_alignment_and_original_gate(self):
        a, b, c = self.keys.values()
        phase = self.phase()
        group = hl.EffectHotSet("Alpha", [(0, a), (0, b), (1, c)], [a, b, c])
        with self.planned([b]) as (plan, _):
            result = hl.phase_order(self.program, {"Alpha": group}, {}, [], self.align, 4, phase)
        self.assertEqual(result[:3], ([4, b, a], [c], []))
        self.assertEqual(group.gated, [a, b, c])
        self.assertEqual(plan.call_args.args[1]["Alpha"].gated, [])
        self.assertEqual(self.program.by_key[b].size, 4)
        self.assertEqual(self.align[b], 4)

    def test_misspelled_departure_and_steady_keys_are_rejected(self):
        group = hl.EffectHotSet("Alpha", [(i, k) for i, k in enumerate(self.keys.values())], list(self.keys.values()))
        for name, change in (("departure", {"relocation": [{}]}), ("steady", {"steady": {"block": []}})):
            phase = {**self.phase(), **change}
            with self.subTest(name), self.planned([self.keys["b"]]), \
                    self.assertRaisesRegex(hl.LayoutError, f"unknown {name} keys: (relocation|block)"):
                hl.phase_order(self.program, {"Alpha": group}, {}, [], self.align, 4, phase)

    def test_departure_rejects_shared_or_repeated_sections(self):
        a = self.keys["a"]
        other = hl.EffectHotSet("Other", [(0, a)], [a])
        phase = self.phase()
        with self.assertRaisesRegex(hl.RecipeDrift, "a: changed phase input"):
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
        with self.planned([a, b]) as (plan, _):
            result = hl.phase_order(self.program, {"Alpha": group}, {}, [], self.align, 0, phase)
        self.assertEqual(result[:3], ([a, 8, b], [c], []))
        self.assertEqual(plan.call_args.args[0].by_key[a].size, 16)
        self.assertEqual(self.program.by_key[a].size, 8)
        self.assertEqual(group.gated, [a, b, c])
        other = hl.EffectHotSet("Other", [(0, a)], [a])
        with self.assertRaisesRegex(hl.RecipeDrift, "a: changed phase input"):
            hl.phase_order(self.program, {"Alpha": group, "Other": other}, {}, [], self.align, 0, phase)

    def test_steady_blocks_reject_changed_gate_alignment_and_extent(self):
        a, b, c = self.keys.values()
        group = hl.EffectHotSet("Alpha", [(0, a), (0, b), (1, c)], [a, b])

        def pack(members, size):
            policy = dict(blocks=[dict(members=members,
                                       slots=[[members[0], size - 4], [members[1], 4]])])
            return hl.steady_blocks(self.program, group, self.align, policy, self.keys)

        self.assertEqual(pack(["a", "b"], 20), ({a: 16, b: 4}, [([a, b], [a, b, 8])]))
        for members, size, reason in [(["a", "c"], 20, "gate membership"),
                                      (["b", "a"], 16, "alignment"), (["a", "b"], 8, "alignment")]:
            with self.assertRaisesRegex(hl.RecipeDrift, reason):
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
        policy = json.loads(hl.SHIPPING_RECIPE.read_text(encoding="utf-8"))
        hl.check_recipe_keys(policy)
        if policy["schema"] == 2:
            labels = [entry for zone in ("hot", "warm", "cold")
                      for entry in policy["zones"][zone] if isinstance(entry, str)]
            self.assertCountEqual(list(policy["inputs"]), labels)
            return

        self.assertEqual(policy["schema"], 1)
        for side in ("before", "after"):
            self.assertCountEqual(list(policy["inputs"]),
                                  [k for group in policy["intervals"] for k in group[side]])

    def test_recipe_read_errors_are_distinct_from_departure_errors(self):
        trial = Path(self.enterContext(tempfile.TemporaryDirectory())) / "trial.json"
        for text, kind in ((None, "Phantasm"), ("{", "Phantasm"), ("[]", "Phantasm"),
                           ('{"schema": 1, "departure": {"bundle": []}}', "departure")):
            with self.subTest(text=text):
                if text is not None:
                    trial.write_text(text, encoding="utf-8")
                with self.assertRaisesRegex(hl.LayoutError, f"^invalid {kind} recipe:"):
                    hl.measured_order(self.program, {}, {}, [], self.align, 0, recipe_path=trial)

    def test_trial_recipe_path_reaches_departure_placement(self):
        a, b, c = self.keys.values()
        self.phase()
        group = hl.EffectHotSet("Alpha", [(0, a), (0, b), (1, c)], [a, b, c])
        with tempfile.TemporaryDirectory() as tmp:
            trial = Path(tmp) / "trial_recipe.json"
            trial.write_text(json.dumps(self.policy), encoding="utf-8")
            with self.planned([b]) as (_, apply):
                result = hl.measured_order(self.program, {"Alpha": group}, {}, [], self.align, 4,
                                           recipe_path=trial)
        self.assertEqual(result[:3], ([4, b, a], [c], []))
        self.assertEqual(apply.call_args.kwargs, {"recipe": self.policy})

    def test_departure_of_an_absent_effect_is_not_reported_as_applied(self):
        self.phase()["effect"] = "Alhpa"
        group = hl.EffectHotSet("Alpha")
        trial = Path(self.enterContext(tempfile.TemporaryDirectory())) / "trial_recipe.json"
        trial.write_text(json.dumps(self.policy), encoding="utf-8")
        with self.planned([self.keys["b"]]):
            status = hl.measured_order(self.program, {"Alpha": group}, {}, [], self.align, 4, recipe_path=trial)[3]
        self.assertIn("departure not applied, requalify: departure effect unavailable", status)
        self.assertFalse(lr.is_applied_recipe_status(status))

    def test_trial_recipe_path_applies_without_touching_default(self):
        default_recipe = hl.SHIPPING_RECIPE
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


class CompleteRecipe(unittest.TestCase):
    def setUp(self):
        self.base = 0x60010000
        self.filler = ".text.unlikely.filler"
        self.ref = lref.build_reference_zones(
            {"hot": ["a"], "warm": ["b"], "cold": [self.filler]},
            {"a": 8, "b": 8, self.filler: 8}, {"a": 4, "b": 4, self.filler: 4},
            start=self.base, cold_offset=16, gated_by_effect={"Knotwork.columns": ["a"]},
            extra_placement={"prefix": (self.base - 8, 8), "inter": (self.base + 16, 16),
                             "veneer:stub": (self.base + 40, 8), "itcm:x": (100, 8)})
        self.recipe = self.make_recipe(self.ref)
        self.recipe["zones"] = {"hot": ["a", "filler"], "warm": ["b", 16376], "cold": [16392]}

    @staticmethod
    def make_recipe(ref):
        return {
            "schema": 2,
            "inputs": {ref.label_by_key[key]: [digest, ref.program.by_key[key].size, ref.alignments[key],
                                                sorted(ref.owners.get(key, ()))]
                       for key, digest in ref.digest_by_key.items()},
            "zones": {zone: [ref.label_by_key.get(item, item) for item in items]
                      for zone, items in ref.zones.items()},
            "phase_locks": {"hot_start_mod_16k": ref.start % 16384,
                            "warm_end_mod_16k": ref.ref_warm_end % 16384,
                            "cold_end_mod_16k": ref.ref_cold_end % 16384},
        }

    def test_cross_zone_filler_and_fixed_block_shifts(self):
        result = lref.resolve_recipe_against_reference(self.ref, self.recipe)
        self.assertEqual(result.canonical_key[0], 2)
        self.assertEqual(result.placement[self.filler], (self.base + 8, 8))
        self.assertEqual(result.placement["inter"], (self.base + 16 + 16384, 16))
        self.assertEqual(result.placement["veneer:stub"], (self.base + 40 + 32768, 8))
        for key in ("prefix", "itcm:x"):
            self.assertEqual(result.placement[key], self.ref.extra_placement[key])

    def test_measured_partition_can_differ_from_probe_phase(self):
        recipe = self.make_recipe(self.ref)
        recipe["zones"] = {"hot": ["a", "filler"], "warm": ["b"], "cold": [8]}
        recipe["phase_locks"] = hl.phase_locks(self.base, self.base + 24, self.base + 48)
        measured = {**self.ref.reference_placement, self.filler: (self.base + 8, 8),
                    "b": (self.base + 16, 8), "inter": (self.base + 24, 16),
                    "veneer:stub": (self.base + 64, 8)}
        check = lref.check_incumbent_recipe
        self.assertIn("fixed flash block changed cache phase", check(self.ref, recipe).reason)
        plan = check(self.ref, recipe, measured=measured).resolved
        self.assertEqual(plan.placement, measured)
        fixed = lref.with_linked_blocks(self.ref, plan, measured)
        self.assertEqual(fixed.linked_blocks.bounds, (self.base + 24, self.base + 40, self.base + 48))
        swapped = recipe | {"zones": {"hot": ["a", "b"], "warm": ["filler"], "cold": [8]}}
        result = lref.resolve_recipe_against_reference(fixed, swapped)
        self.assertEqual(result.placement, measured | {"b": measured[self.filler], self.filler: measured["b"]})
        for change in ({"stub_group_bytes": 512}, {"stub_order": [["stub"]]},
                       {"zones": {**recipe["zones"], "warm": ["b", 16384]}}):
            with self.subTest(change=change), self.assertRaisesRegex(hl.RecipeDrift, "fixed flash block"):
                lref.resolve_recipe_against_reference(fixed, recipe | change)

    def test_measured_partition_requires_complete_matching_inputs_and_valid_locks(self):
        recipe = self.make_recipe(self.ref)
        measured = self.ref.reference_placement
        check = lref.check_incumbent_recipe
        for bad in (measured | {"a": (self.base + 4, 8)}, measured | {"b": (self.base + 8, 4)},
                    {k: v for k, v in measured.items() if k != self.filler},
                    {k: v for k, v in measured.items() if k != "veneer:stub"},
                    measured | {"inter": (self.base + 16, 12)}):
            self.assertIsNone(check(self.ref, recipe, measured=bad).resolved)
        recipe["phase_locks"]["cold_end_mod_16k"] += 4
        self.assertEqual(check(self.ref, recipe, measured=measured).reason, "cache phase changed")

    def test_invalid_structure_precedes_probe_drift(self):
        self.recipe["inputs"]["a"][1] += 1
        for name in ("inputs", "zones", "phase_locks"):
            with self.subTest(name=name), self.assertRaises(hl.LayoutError):
                lref.resolve_recipe_against_reference(self.ref, {k: v for k, v in self.recipe.items() if k != name})
        for override in ({"schema": 3}, {"schema": True}):
            with self.subTest(override=override), self.assertRaises(hl.LayoutError):
                lref.resolve_recipe_against_reference(self.ref, self.recipe | override)
        misspelled = {**self.recipe["phase_locks"], "warm_start_mod_16k": 0}
        with self.assertRaisesRegex(hl.LayoutError, "unknown phase lock keys: warm_start_mod_16k"):
            lref.resolve_recipe_against_reference(self.ref, self.recipe | {"phase_locks": misspelled})
        for bad in (0, True, -8, "a", "missing"):
            with self.subTest(bad=bad), self.assertRaises(hl.LayoutError):
                self.recipe["zones"]["cold"] = [bad]
                lref.resolve_recipe_against_reference(self.ref, self.recipe)

    def test_empty_recipe_checks_keys_with_explicit_or_default_schema(self):
        for recipe in ({}, {"schema": 1}):
            with self.subTest(recipe=recipe):
                resolved = lref.resolve_recipe_against_reference(self.ref, recipe)
                self.assertEqual(resolved.placement, self.ref.reference_placement)
                with self.assertRaisesRegex(hl.LayoutError, "unknown recipe keys: departures"):
                    lref.resolve_recipe_against_reference(self.ref, recipe | {"departures": {}})

    def test_schema_2_refuses_schema_1_keys(self):
        for key, value in (("intervals", []), ("allow_gated", True), ("departure", None)):
            with self.subTest(key), self.assertRaisesRegex(hl.LayoutError, f"unknown recipe keys: {key}"):
                lref.resolve_recipe_against_reference(self.ref, self.recipe | {key: value})

    def test_source_drift_and_bad_partition(self):
        with self.assertRaises(hl.RecipeDrift):
            self.recipe["zones"]["hot"][0], self.recipe["zones"]["warm"][0] = "b", "a"
            lref.resolve_recipe_against_reference(self.ref, self.recipe)
        for name in ("hot_start_mod_16k", "warm_end_mod_16k", "cold_end_mod_16k"):
            policy = self.make_recipe(self.ref)
            policy["phase_locks"][name] += 64
            with self.subTest(name=name), self.assertRaises(hl.RecipeDrift):
                lref.resolve_recipe_against_reference(self.ref, policy)
        policy = self.make_recipe(self.ref)
        del policy["inputs"]["filler"]
        policy["zones"]["cold"] = [8]
        with self.assertRaisesRegex(hl.RecipeDrift, "partition"):
            lref.resolve_recipe_against_reference(self.ref, policy)
        policy = self.make_recipe(self.ref)
        policy["zones"]["warm"] = [8]
        policy["zones"]["cold"] = ["filler", "b", 16376]
        with self.assertRaisesRegex(hl.RecipeDrift, "non-cold section"):
            lref.resolve_recipe_against_reference(self.ref, policy)

    def test_changes_include_a_selector_that_the_placement_lacks(self):
        placement = dict(self.ref.reference_placement, a=(self.base + 64, 8))
        del placement["inter"]
        self.assertEqual(self.ref.changes(placement), ({"a", "inter"}, 8))

    def test_a_similarly_named_object_is_not_the_phantasm_image(self):
        for path, expected in (("src/OtherPhantasm.ino.cpp.o", False), ("src/Phantasm.ino.cpp.o", True)):
            section = hl.Section(hl.FLASH_OUTPUT, ".text.a", hl.Origin(path), 0, 8)
            with self.subTest(path):
                self.assertIs(hl.is_phantasm([section]), expected)

    def test_shared_lines_and_column_gate(self):
        ref = lref.build_reference_zones(
            {"hot": ["a", "b", 16376, "c", 16380, "d"]},
            dict.fromkeys("abcd", 4), dict.fromkeys("abcd", 4),
            owners=dict.fromkeys("abcd", ["ForkFest"]),
            gated_by_effect={"ForkFest": ["a", "b", "c"], "Knotwork.columns": ["b", "d"]})
        policy = self.make_recipe(ref)
        lref.resolve_recipe_against_reference(ref, policy)
        policy["zones"]["hot"] = ["a", "d", 16376, "c", 16380, "b"]
        with self.assertRaisesRegex(hl.RecipeDrift, "ForkFest"):
            lref.resolve_recipe_against_reference(ref, policy)

    def test_intermediate_block_consumes_unplaced_inputs_in_probe_order(self):
        lib = hl.Origin("libm.a", "f.o")
        user = hl.Origin("src/Phantasm.ino.cpp.o")
        sections = [
            hl.Section(hl.FLASH_OUTPUT, ".text.f", lib, 0, 6),
            hl.Section(hl.FLASH_OUTPUT, ".text.g", lib, 6, 4),
            hl.Section(hl.FLASH_OUTPUT, ".text.construct_effect", user, 10, 8),
            hl.Section(hl.FLASH_OUTPUT, ".text._ZN1X4initEv", user, 18, 2),
            hl.Section(hl.FLASH_OUTPUT, ".text.unlikely.x", user, 20, 4),
        ]
        program = SimpleNamespace(sections=sections, by_key={s.key: s for s in sections})
        align = {s.key: a for s, a in zip(sections, (2, 16, 8, 4, 4), strict=True)}
        probe_inter = hl.probe_intermediate(program, 0)
        self.assertEqual(probe_inter, tuple(s.key for s in sections[:4]))
        zones = {"hot": [sections[0].key], "warm": [], "cold": [sections[-1].key]}
        self.assertEqual(hl.layout_bounds(program, zones, align, 0, probe_inter), (6, 34, 40))

    def test_intermediate_input_cannot_move_from_warm_to_cold(self):
        origin = hl.Origin("src/Phantasm.ino.cpp.o")
        factory = hl.Section(hl.FLASH_OUTPUT, ".text.unlikely.construct_effect", origin, 0, 8)
        filler = hl.Section(hl.FLASH_OUTPUT, self.filler, origin, 8, 4)
        program = SimpleNamespace(by_key={factory.key: factory, filler.key: filler})
        align = dict.fromkeys(program.by_key, 4)
        keys = {"factory": factory.key, "filler": filler.key}
        reference = {"hot": [], "warm": [factory.key], "cold": [filler.key]}
        probe_inter = (factory.key,)

        def resolve(warm, cold):
            labels = {"hot": [], "warm": warm, "cold": cold}
            zones = {name: [keys[item] for item in items] for name, items in labels.items()}
            warm_end, _, cold_end = hl.layout_bounds(program, zones, align, self.base, probe_inter)
            recipe = {"zones": labels, "phase_locks": hl.phase_locks(self.base, warm_end, cold_end)}
            return hl.complete_order(recipe, keys, program, align, reference, self.base, {}, probe_inter)

        self.assertEqual(resolve(["factory"], ["filler"]), reference)
        with self.assertRaisesRegex(hl.RecipeDrift, "intermediate input membership"):
            resolve([], ["factory", "filler"])

    def test_build_fragments_and_drift_fallback(self):
        ref = self.ref
        program = SimpleNamespace(sections=ref.program.sections, by_key=ref.program.by_key,
                                  hot_sets=lambda effects: {}, warm=lambda groups, bounds: [],
                                  warm_sets=lambda *args: {})
        self.recipe["phase_locks"]["cold_end_mod_16k"] -= 16
        with tempfile.TemporaryDirectory() as tmp, \
                mock.patch.object(hl, "load_program", return_value=(program, {hl.START_SYMBOL: self.base})), \
                mock.patch.object(hl, "load_alignments", return_value=ref.alignments), \
                mock.patch.object(hl, "plan_layout", return_value=(ref.zones["hot"], ref.zones["warm"])), \
                mock.patch.object(hl, "group_sampling_callbacks"), mock.patch.object(hl, "group_shared_shaders"):
            trial = Path(tmp, "trial.json")
            trial.write_text(json.dumps(self.recipe), encoding="utf-8")
            hl.write_plan(mock.Mock(), "probe.elf", "probe.map", [], str(Path(tmp, hl.FRAGMENT_NAME)), ".", trial)
            for fragment, end in ((hl.FRAGMENT_NAME, 16), (hl.WARM_FRAGMENT_NAME, 16400),
                                  (hl.COLD_FRAGMENT_NAME, 32792)):
                self.assertIn(f"ASSERT(ABSOLUTE(.) == 0x{self.base + end:08x}",
                              Path(tmp, fragment).read_text(encoding="utf-8"))
            self.recipe["inputs"]["b"][1] += 2
            trial.write_text(json.dumps(self.recipe), encoding="utf-8")
            hot, warm, cold, status = hl.apply_recipe(program, {}, {}, ref.zones["hot"], ref.zones["warm"],
                                                       ref.alignments, ref.start, trial)
            self.assertEqual((hot, warm, cold), (ref.zones["hot"], ref.zones["warm"], []))
            self.assertIn("requalify", status)


if __name__ == "__main__":
    unittest.main()
