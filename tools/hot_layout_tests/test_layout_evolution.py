# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Evolution of measured and replayed sibling layouts."""

from pathlib import Path
import sys
from types import SimpleNamespace
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import layout_evolution as evolution
import layout_features as features
import layout_learning as learning
import layout_moves as moves
import layout_portfolio as portfolio
import layout_reference as lref


class EvolutionTests(unittest.TestCase):
    def setUp(self):
        names = list("abcdefghijklmnop")
        sizes = dict.fromkeys(names, 32)
        self.ref = lref.build_reference_zones(dict(hot=names, warm=[], cold=[]), sizes, dict.fromkeys(names, 4))
        self.recipe = dict(schema=1, departure=dict(effect="a"))
        self.incumbent = self.ref.reference_placement
        self.base = SimpleNamespace(recipe=self.recipe, zones=self.ref.zones, placement=self.incumbent)
        self.metas, self.controls, self.singles = {}, {}, []
        for slot in moves._slots(self.ref, self.base.zones):
            effect = self.ref.selector_by_key[slot.before[0]]
            if len(slot.before) != 2 or effect not in names[::2]:
                continue
            self.metas[effect] = SimpleNamespace(selectors=[effect], windows=[SimpleNamespace(frame=2)])
            self.controls[effect] = dict(frames={2: 58000})
            edits = [(slot, slot.before[::-1])]
            child = dict(self.recipe, departure=dict(effect="a", relocations=[moves._record(self.ref, edits)]))
            self.singles.append(dict(effect=effect, effects=[effect], recipe=child, score=1, utility=1,
                                     moved=moves._changes(self.ref, self.incumbent, edits),
                                     eligible=True, missing=[]))
        self.loss = {}
        self.batches = []

    def compare(self, meta, layouts, targets):
        self.assertIsNone(targets)
        gain = self.loss.get(meta.selectors[0], 20)
        sample = dict(replay_gain_us=gain, stress32_gain_us=gain, stress64_gain_us=gain)
        return {2: [sample] * (len(layouts) - 1)}

    def screen(self, batch):
        self.batches.append(len(batch))
        portfolio.screen(batch, self.incumbent, self.controls, self.metas, self, learning.fit([]), False, 0, full=True)

    def search(self, budget, *, seeds=None, joint=(), **kwargs):
        return evolution.evolve(self.ref, self.recipe, self.base, self.incumbent, self.metas,
                                self.singles if seeds is None else seeds, joint, self.screen,
                                budget=budget, seed=119, **kwargs)

    def test_evolution_spends_one_replay_per_new_layout(self):
        results = self.search(20)
        self.assertEqual(sum(self.batches), 20)
        self.assertEqual(len({evolution._changes(p) for p in results}), 20)
        self.assertEqual({p["variation"] for p in results}, {"mutation", "crossover", "restart"})
        self.assertEqual(sum(p["variation"] == "restart" for p in results), 4)
        self.assertGreater(max(p["generation"] for p in results), 1)
        self.assertEqual(results, self.search(20))
        for p in results:
            expected = features.projected(self.metas[p["effect"]].selectors, self.incumbent | p["moved"])
            self.assertEqual(p["placement"], expected)
            self.assertEqual(sorted(p["checks"]), p["effects"])
            self.assertTrue(p["eligible"])
            self.assertGreaterEqual(p["members"], 2)
            self.assertEqual(p["members"], len(p["effects"]))

    def test_measured_choices_prioritized_and_checked_together(self):
        choices = [dict(p, source=p["effect"]) for p in self.singles[-2:]]
        self.loss["o"] = -151
        child, = self.search(1, measured=choices)
        self.assertEqual(child["sources"], ["m", "o"])
        self.assertEqual(child["variation"], "measured")
        self.assertFalse(child["eligible"])
        self.assertFalse(child["checks"]["o"]["eligible"])
        self.metas["o"].windows = []
        missing, = self.search(1, measured=choices)
        self.assertEqual(missing["missing"], ["o"])
        self.assertFalse(missing["eligible"])

    def test_takes_feasible_loss_to_combine_a_new_winner(self):
        components = self.singles[:2]
        components[0].update(utility=-1, score=-1)
        self.loss["a"] = -10
        child, = self.search(8, seeds=components)
        self.assertGreater(child["score"], 0)
        self.assertTrue(child["eligible"])
        self.assertFalse(self.search(8, seeds=components, joint=[child]))
        components[0]["eligible"] = False
        self.assertFalse(self.search(8, seeds=components))

    def test_joint_seed_can_grow_beyond_pairs(self):
        first = self.singles[:3]
        pairs = []
        for i in range(3):
            pair = moves.compose(self.ref, self.recipe, [first[i], first[(i + 1) % 3]], self.base)
            pairs.append(pair)
        self.screen(pairs)
        child, = self.search(1, seeds=first, joint=pairs)
        self.assertEqual(child["members"], 3)

    def test_member_limit_applies_to_restarts_and_measured_seeds(self):
        choices = [dict(p, source=p["effect"]) for p in self.singles]
        children = self.search(10, seeds=[], measured=choices, max_members=2)
        self.assertEqual(len(children), 10)
        self.assertTrue(all(len(child["sources"]) == child["members"] == 2 for child in children))
        self.assertEqual(children[0]["sources"], ["a", "c"])

    def test_invalid_or_exhausted_neighborhood_does_not_consume_replays(self):
        self.assertFalse(self.search(0))
        with self.assertRaises(ValueError):
            self.search(-1)
        left, right = self.singles[:2]
        self.assertFalse(self.search(5, seeds=[left, left]))
        right["moved"]["c"] = (0, 32)
        self.assertFalse(self.search(5, seeds=[left, right]))
        self.assertEqual(self.batches, [])
