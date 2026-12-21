# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Regularized pairwise preferences for placements measured in matching slots."""

from collections import Counter, defaultdict
from itertools import combinations
import math
import random
from statistics import mean, median

import numpy as np

import layout_learning as learning


def mixed_gain(features):
    return features["replay_gain_us"] + learning._fetch_correction(features)


# Fixed soft limits keep outlier swaps from dominating preference differences.
_SCALE = dict(replay_gain_us=500, fetch16_gain_us=500, stress32_gain_us=500,
              stress64_gain_us=500, conflict_pressure=500, excess_lines=10,
              aligned_32=500, transfer_32=500, cross_32=500,
              realigned=1000, alias_errors_saved=500, branch_errors_saved=500)


def _vector(features):
    return np.array([math.tanh(features.get(key, 0) / scale) for key, scale in _SCALE.items()])


def _prior(features):
    return math.asinh(mixed_gain(features) / 500)


class Ranker:
    def __init__(self, weights, pairs, effects):
        self.weights = weights
        self.pairs = pairs
        self.effects = effects

    def score(self, features):
        """Return an ordinal utility for a pre-flash feature vector."""
        if not all(map(math.isfinite, features.values())):
            raise ValueError("nonfinite prediction features")
        return _prior(features) + float(_vector(features) @ self.weights)


def _pool(row):
    # Campaign encodes capture kind, board and predecessor within one control set.
    return row["effect"], row["campaign"], row["serial"]


def _groups(rows):
    groups = defaultdict(lambda: defaultdict(list))
    for row in rows:
        groups[_pool(row), row["frame"]][row["placement"]].append(row)
    for (pool, frame), placements in sorted(groups.items()):
        if len(placements) > 1:
            yield pool, frame, placements


def _outcome(repeats):
    return median(row["actual_gain_us"] for row in repeats)


def _validate(rows):
    learning._validate(rows)
    features = {}
    for row in rows:
        if not row.get("campaign") or not row.get("serial") or not row.get("placement"):
            raise ValueError("paired measurements need a capture context and placement")
        key = row["effect"], row["placement"], row["frame"]
        if features.setdefault(key, row["features"]) != row["features"]:
            raise ValueError("inconsistent features on repeated placement")
        if row["features"]["replay_gain_us"] != row["replay_gain_us"]:
            raise ValueError("inconsistent demand replay")
        if any(type(row[key]) is not bool for key in ("target", "eligible")):
            raise ValueError("target and eligible must be booleans")


def fit(rows):
    """Learn a correction to mixed-fetch log odds from matched frame differences."""
    rows = list(rows)
    _validate(rows)
    differences, offsets, labels, effects = [], [], [], []
    for (effect, _, _), _, placements in _groups(rows):
        candidates = []
        for _, repeats in sorted(placements.items()):
            x = repeats[0]["features"]
            candidates.append((_outcome(repeats), _vector(x), _prior(x)))
        for (a, x, u), (b, y, v) in combinations(candidates, 2):
            if a != b:
                differences.append(x - y)
                offsets.append(u - v)
                labels.append(float(a > b))
                effects.append(effect)
    counts = Counter(effects)
    weights = np.zeros(len(_SCALE))
    if effects:
        design = np.array(differences)
        mass = np.array([1.0 / counts[effect] for effect in effects])
        for _ in range(12):
            logits = np.clip(design @ weights + offsets, -40, 40)
            p = 1 / (1 + np.exp(-logits))
            gradient = design.T @ (mass * (p - labels)) + 2 * weights
            curvature = (design.T * (mass * p * (1 - p))) @ design
            step = np.linalg.solve(curvature + 2 * np.eye(len(weights)), gradient)
            weights -= step
            if np.linalg.norm(step) < 1e-7:
                break
    return Ranker(weights, len(effects), len(counts))


_METHODS = ("demand", "mixed", "pairwise")


def _selection(scores, method, budget):
    chosen = sorted(scores, key=lambda row: row[method], reverse=True)[:budget]
    correct = []
    for a, b in combinations(scores, 2):
        if a["actual"] != b["actual"]:
            product = (a["actual"] - b["actual"]) * (a[method] - b[method])
            correct.append(0.5 if product == 0 else float(product > 0))
    reward = max(item["reward"] for item in chosen)
    return dict(placements=[item["placement"] for item in chosen], gain_us=reward,
                regret_us=max(item["reward"] for item in scores) - reward,
                failure_rate=mean(item["failure"] for item in chosen)
                if all(item["failure"] is not None for item in chosen) else None,
                ineligible_rate=mean(item["unsafe"] for item in chosen),
                accuracy=mean(correct) if correct else None)


def _average(records, key):
    values = [r[key] for r in records if r[key] is not None]
    return mean(values) if values else None


def _summary(details, seed, complete, frozen, methods):
    winners = [r for r in details if r["best_available_us"] > 0]
    by_effect = defaultdict(list)
    for row in details:
        by_effect[row["effect"]].append(row)
    result = dict(groups=len(details), effects=len(by_effect), winning_groups=len(winners),
                  winning_effects=len({r["effect"] for r in winners}), details=details,
                  allowance_observed=complete, passes_gate=False, improvement_pct=None,
                  lower_gain_us=None)
    keys = ("regret_us", "gain_us", "failure_rate", "ineligible_rate", "accuracy")
    for method in methods:
        means = [{k: _average([r[method] for r in group], k) for k in keys} for group in by_effect.values()]
        result[method] = {k: _average(means, k) for k in keys}
    if not details:
        return result

    best = min(("demand", "mixed"), key=lambda m: (result[m]["regret_us"], result[m]["failure_rate"]))
    baseline, candidate = result[best], result["pairwise"]
    result["best_simple"] = best
    if baseline["regret_us"] > 0:
        result["improvement_pct"] = 100 * (1 - candidate["regret_us"] / baseline["regret_us"])

    # Resample whole effects and reselect the strongest simple method on each draw.
    gains = np.array([[mean(r["pairwise"]["gain_us"] - r[m]["gain_us"] for r in group)
                       for m in ("demand", "mixed")] for group in by_effect.values()])
    draws = np.random.default_rng(abs(seed)).integers(len(gains), size=(2000, len(gains)))
    result["lower_gain_us"] = float(np.quantile(gains[draws].mean(axis=1).min(axis=1), 0.025))
    result["passes_gate"] = (complete and frozen and len(winners) >= 20 and result["winning_effects"] >= 10
                             and candidate["regret_us"] <= 0.8 * baseline["regret_us"] and result["lower_gain_us"] > 0
                             and candidate["failure_rate"] <= baseline["failure_rate"])
    return result


def evaluate(rows, seed=1, budget=1, holdout=()):
    """Select blind batches per matched slot, withholding all rival images and aliases.

    A nonempty holdout selects one frozen round. Otherwise each campaign is
    evaluated separately for diagnostics. Only a held-out round can pass the
    selection gate. Equal placement budgets assume equal slot costs.
    """
    if type(budget) is not int or budget < 1:
        raise ValueError("budget must be a positive integer")
    rows, holdout = list(rows), frozenset(holdout)
    _validate(rows)
    test = [r for r in rows if not holdout or r["hex"] in holdout]
    methods = _METHODS
    if test and all("flash_stall_us_saved" in r["features"] for r in test):
        methods += ("flash",)
    complete = bool(test) and all(type(r.get("allowance_failure")) is bool for r in test)
    pools = defaultdict(lambda: defaultdict(list))
    unsafe, failures = set(), set()
    for row in test:
        key = _pool(row), row["placement"]
        if not row["eligible"]:
            unsafe.add(key)
        if row.get("allowance_failure"):
            failures.add(key)
        if row["target"]:
            pools[_pool(row)][row["placement"]].append(row)

    rng = random.Random(seed)
    details = []
    folds = {}
    for pool, rivals in sorted(pools.items()):
        if len(rivals) <= budget:
            continue
        effect, campaign, serial = pool
        images = holdout or frozenset(r["hex"] for group in rivals.values() for r in group)
        if images not in folds:
            aliases = {learning._placement(r) for r in rows if r["hex"] in images}
            train = [r for r in rows if learning._placement(r) not in aliases]
            folds[images] = fit(train), len(train)
        model, train_rows = folds[images]
        frames = {row["frame"] for group in rivals.values() for row in group}
        scores = []
        for placement, group in sorted(rivals.items()):
            repeats = defaultdict(list)
            for row in group:
                repeats[row["frame"]].append(row)
            if repeats.keys() != frames:
                continue
            features = [items[0]["features"] for items in repeats.values()]
            actual = min(_outcome(items) for items in repeats.values())
            scores.append(dict(placement=placement, actual=actual, unsafe=(pool, placement) in unsafe,
                               failure=(pool, placement) in failures if complete else None,
                               reward=0 if (pool, placement) in unsafe else max(0, actual),
                               demand=min(x["replay_gain_us"] for x in features),
                               mixed=min(map(mixed_gain, features)), pairwise=min(map(model.score, features))))
            if "flash" in methods:
                scores[-1]["flash"] = min(x["flash_stall_us_saved"] for x in features)
        if len(scores) <= budget:
            continue
        rng.shuffle(scores)
        details.append(dict(effect=effect, campaign=campaign, serial=serial, train_pairs=model.pairs,
                            train_rows=train_rows, candidates=len(scores),
                            best_available_us=max(item["reward"] for item in scores),
                            **{m: _selection(scores, m, budget) for m in methods}))
    return dict(budget=budget, holdout=sorted(holdout), **_summary(details, seed, complete, bool(holdout), methods))
