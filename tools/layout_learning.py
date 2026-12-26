# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Learn hardware minus replay gain from pre-flash features, in microseconds.

Rows compare matching frames against one control. An optional placement key
identifies the code executed by an effect even when other parts of a HEX vary.
Eligibility and measured gain must stay outside the feature dictionary.
"""

from collections import Counter, defaultdict
import math
import random

import numpy as np


def acquisition(gain_us, uncertainty_us):
    """Expected improvement of a Gaussian gain over the incumbent."""
    if not all(map(math.isfinite, (gain_us, uncertainty_us))) or uncertainty_us < 0:
        raise ValueError("invalid acquisition inputs")
    if uncertainty_us == 0:
        return max(0.0, gain_us)
    z = gain_us / uncertainty_us
    cdf = 0.5 * math.erfc(-z / math.sqrt(2))
    density = math.exp(-0.5 * z * z) / math.sqrt(2 * math.pi)
    return max(0.0, gain_us * cdf + uncertainty_us * density)


def row_placement(row):
    return row["effect"], row.get("placement") or row["hex"]


def campaign_key(kind, serial, predecessor):
    """Name the capture type, board and lead-in that comparable rows share."""
    return f"{kind}/{serial}/{predecessor}"


def validate_rows(rows):
    placements = {}
    for row in rows:
        key = row["hex"], row["effect"]
        if not all(key) or placements.setdefault(key, row_placement(row)) != row_placement(row):
            raise ValueError("expected one placement per image and effect")
        if {"actual_gain_us", "eligible", "measured_gain_us"}.intersection(row["features"]):
            raise ValueError("measurement used as a prediction feature")
        if not all(map(math.isfinite, (row["actual_gain_us"], row["replay_gain_us"],
                                       *row["features"].values()))):
            raise ValueError("nonfinite training data")
        if any(type(row[key]) is not bool for key in ("target", "eligible")):
            raise ValueError("target and eligible must be booleans")


def _weights(rows):
    # One unit per executed placement, split between frames then repeats.
    keys = [(row_placement(row), row["frame"]) for row in rows]
    repeats = Counter(keys)
    frames = Counter(placement for placement, _ in repeats)
    return np.array([1.0 / (frames[key[0]] * repeats[key]) for key in keys])


_FETCH = ("replay_gain_us", "fetch16_gain_us", "stress64_gain_us")


def fetch_correction(features):
    # Average demand, half-line (double weight) and two-line replay. Return
    # the difference from demand since callers add the demand gain back.
    if not all(key in features for key in _FETCH):
        return 0.0
    demand, short, long = (features[key] for key in _FETCH)
    return 0.5 * (short - demand) + 0.25 * (long - demand)


class _Samples:
    """Encode once. Every split removes complete placements, preserving remaining weights."""

    def __init__(self, rows):
        self.rows = rows
        self.names = sorted({key for row in rows for key in row["features"]})
        self.x = np.array([[row["features"].get(k, 0.0) for k in self.names] for row in rows], dtype=float)
        self.present = None
        if any(len(row["features"]) != len(self.names) for row in rows):
            self.present = np.array([[k in row["features"] for k in self.names] for row in rows])
        self.y = np.array([row["actual_gain_us"] - row["replay_gain_us"] for row in rows], dtype=float)
        self.fetch = np.array([fetch_correction(row["features"]) for row in rows])
        self.has_fetch = np.array([all(k in row["features"] for k in _FETCH) for row in rows])
        self.w = _weights(rows)
        self.images = defaultdict(set)
        placements = {}
        groups = []
        for row in rows:
            index = placements.setdefault(row_placement(row), len(placements))
            self.images[row["hex"]].add(index)
            groups.append(index)
        self.placement = np.asarray(groups, dtype=int)
        self.size = len(placements)

    def excluding(self, images):
        keep = np.ones(self.size, dtype=bool)
        for image in images:
            keep[list(self.images[image])] = False
        return keep[self.placement]


class ResidualModel:
    """Bayesian ridge on the error remaining after a fixed fetch estimate."""

    def __init__(self, samples, train=slice(None)):
        if not isinstance(samples, _Samples):
            samples = _Samples(list(samples))
        self.names = samples.names
        self.weights = None
        x, y, w = samples.x[train], samples.y[train], samples.w[train]
        if not y.size:
            return
        # Ignore columns found only in the holdout, including for novelty.
        self.unseen = None if samples.present is None else ~samples.present[train].any(axis=0)
        self.use_fetch = samples.has_fetch[train].all()
        if self.use_fetch:
            y = y - samples.fetch[train]
        self.center = np.average(x, axis=0, weights=w)
        dev = np.sqrt(np.average((x - self.center) ** 2, axis=0, weights=w))
        self.scale = np.where(dev > 1e-9, dev, 1.0)
        z = (x - self.center) / self.scale
        self.low = np.maximum(-3, z.min(axis=0))
        self.high = np.minimum(3, z.max(axis=0))
        design = np.column_stack((np.ones(len(y)), np.clip(z, self.low, self.high)))

        # Limit the influence of outlier losses from large global movements.
        order = np.argsort(np.abs(y))
        median = abs(y[order[np.searchsorted(np.cumsum(w[order]), w.sum() / 2)]])
        self.limit = max(1.0, 5 * median)
        y = np.clip(y, -self.limit, self.limit)
        weighted = design.T * w
        gram = weighted @ design
        self.covariance = np.linalg.inv(gram + 6 * np.eye(len(gram)))
        self.weights = self.covariance @ (weighted @ y)
        effective = np.trace(gram @ self.covariance)
        error = np.dot(w, (design @ self.weights - y) ** 2)
        self.noise = math.sqrt(max(1.0, error / max(1, w.sum() - effective)))

    def predict(self, features):
        """Return gain correction and posterior predictive standard deviation."""
        if not all(map(math.isfinite, features.values())):
            raise ValueError("nonfinite prediction features")
        if self.weights is None:
            return 0.0, 0.0
        x = np.array([features.get(k, 0.0) for k in self.names])
        correction, sigma = self.predict_batch(x[None, :], fetch_correction(features))
        return float(correction[0]), float(sigma[0])

    def predict_batch(self, x, fetch):
        z = (x - self.center) / self.scale
        if self.unseen is not None:
            z[:, self.unseen] = 0
        bounded = np.clip(z, self.low, self.high)
        design = np.column_stack((np.ones(len(x)), bounded))
        correction = np.clip(design @ self.weights, -self.limit, self.limit)
        distance = np.max(abs(z - bounded), axis=1, initial=0)
        novelty = np.minimum(1.0, distance)
        # Outside the training range, rely increasingly on physical replay.
        if self.use_fetch:
            correction = fetch + correction / (1.0 + distance)
        leverage = np.einsum("ij,ij->i", design @ self.covariance, design)
        return correction, self.noise * np.sqrt(1 + leverage + novelty)


def fit(rows):
    """Include unsafe outcomes so that training retains expensive regressions."""
    rows = list(rows)
    validate_rows(rows)
    return ResidualModel(_Samples(rows))


def _metrics(errors):
    if not errors:
        return dict(tested_rows=0, replay_mae_us=None, fetch_mae_us=None, corrected_mae_us=None,
                    improvement_pct=None, passes_30pct=False, coverage_1sigma=None, coverage_2sigma=None)
    measurements = [error for _, error in errors]
    weights = _weights([row for row, _ in errors])
    replay, fetch, corrected, within_one, within_two = np.average(measurements, axis=0, weights=weights).tolist()
    return dict(tested_rows=len(errors), replay_mae_us=replay, fetch_mae_us=fetch, corrected_mae_us=corrected,
                improvement_pct=100 * (1 - corrected / replay) if replay else None,
                coverage_1sigma=within_one, coverage_2sigma=within_two,
                passes_30pct=replay > 0 and corrected <= 0.7 * replay)


def _fold(samples, train, test):
    if not train.any() or not test:
        return [], []
    model = ResidualModel(samples, train)
    correction, sigma = model.predict_batch(samples.x[test], samples.fetch[test])
    residual = samples.y[test]
    error = abs(residual - correction)
    fetch_error = abs(residual - samples.fetch[test])
    measurements = zip(abs(residual), fetch_error, error, error <= sigma, error <= 2 * sigma, strict=True)
    return [(samples.rows[i], values) for i, values in zip(test, measurements, strict=True)], correction


def evaluate_batch(rows, images):
    """Withhold the entire hardware round, including all aliases on older images."""
    rows, images = list(rows), set(images)
    validate_rows(rows)
    samples = _Samples(rows)
    train = samples.excluding(images)
    test = [i for i, row in enumerate(rows) if row["hex"] in images]
    errors, correction = _fold(samples, train, test)
    details = []
    for (row, _), delta in zip(errors, correction, strict=True):
        if row["target"]:
            details.append(dict(hex=row["hex"], effect=row["effect"], frame=row["frame"],
                                placement=row_placement(row)[1], eligible=row["eligible"],
                                replay_gain_us=row["replay_gain_us"], actual_gain_us=row["actual_gain_us"],
                                corrected_gain_us=row["replay_gain_us"] + float(delta)))
    return dict(images=sorted(images), train_rows=int(train.sum()), rows=len(test),
                aliases_removed=len(rows) - int(train.sum()) - len(test), details=details,
                target=_metrics([(row, error) for row, error in errors if row["target"]]), **_metrics(errors))


def _validation(samples, key):
    rows = samples.rows
    groups = defaultdict(list)
    for i, row in enumerate(rows):
        groups[row[key]].append(i)
    errors = []
    folds = []
    for name, test in sorted(groups.items()):
        if key == "hex":
            train = samples.excluding([name])
        else:
            train = np.ones(len(rows), dtype=bool)
            train[test] = False
        fold, _ = _fold(samples, train, test)
        folds.append(dict(group=name, train_rows=int(train.sum()), rows=len(test), **_metrics(fold)))
        errors.extend(fold)
    target = _metrics([(row, error) for row, error in errors if row["target"]])
    return dict(groups=len(groups), rows=len(rows), folds=folds, target=target, **_metrics(errors))


def _random_best(rewards, budget):
    # Probability that sorted item i is the maximum of a sample without replacement.
    count = math.comb(len(rewards), budget)
    return math.fsum(value * (math.comb(i, budget - 1) / count)
                     for i, value in enumerate(sorted(rewards)))


def check_budget(budget):
    if type(budget) is not int or budget < 1:
        raise ValueError("budget must be a positive integer")


def contested_pools(rows, pool_of, budget):
    """Group target rows by pool and placement, keeping pools with more placements than `budget`.

    Return sorted (pool, placements) pairs and the set of ineligible (pool, placement) keys.
    """
    pools = defaultdict(lambda: defaultdict(list))
    unsafe = set()
    for row in rows:
        pool, placement = pool_of(row), row_placement(row)
        if not row["eligible"]:
            unsafe.add((pool, placement))
        if row["target"]:
            pools[pool][placement].append(row)
    return [item for item in sorted(pools.items()) if len(item[1]) > budget], unsafe


def top_scores(scores, method, budget):
    """Pick the `budget` highest scores of one method. Ties keep the given order."""
    return sorted(scores, key=lambda score: score[method], reverse=True)[:budget]


def _selection(samples, seed, budget):
    pools, unsafe = contested_pools(samples.rows, lambda row: (row["effect"], row.get("campaign", "")), budget)
    rng = random.Random(seed)
    details = []
    for (effect, campaign), candidates in pools:
        frames = set.intersection(*({row["frame"] for row in group} for group in candidates.values()))
        if not frames:
            continue
        # Fit once without any rival's outcomes, including non-target frames.
        images = {row["hex"] for group in candidates.values() for row in group}
        train = samples.excluding(images)
        if not train.any():
            continue
        model = ResidualModel(samples, train)
        scores = []
        for placement, group in sorted(candidates.items()):
            targets = [row for row in group if row["frame"] in frames]
            predictions = []
            for row in targets:
                correction, sigma = model.predict(row["features"])
                predictions.append(acquisition(row["replay_gain_us"] + correction, sigma))
            replay = min(row["replay_gain_us"] for row in targets)
            reward = max(0.0, min(row["actual_gain_us"] for row in targets))
            if ((effect, campaign), placement) in unsafe:
                reward = 0.0
            scores.append(dict(placement=placement[1], replay=replay, learned=min(predictions),
                               reward=reward))
        rng.shuffle(scores)  # Shared tie breaking, independent of observed gains.
        report = dict(effect=effect, campaign=campaign, candidates=len(scores), train_rows=int(train.sum()),
                      best_available_us=max(score["reward"] for score in scores),
                      random_pick_us=_random_best([score["reward"] for score in scores], budget))
        for method in ("replay", "learned"):
            selected = top_scores(scores, method, budget)
            report[method + "_placements"] = [score["placement"] for score in selected]
            report[method + "_pick_us"] = max(score["reward"] for score in selected)
        details.append(report)

    means = {key: math.fsum(row[key] for row in details) / len(details) if details else None
             for key in ("random_pick_us", "replay_pick_us", "learned_pick_us", "best_available_us")}
    better = bool(details) and means["learned_pick_us"] > max(means["random_pick_us"], means["replay_pick_us"])
    return dict(pools=len(details), budget=budget, beats_both=better, details=details, **means)


def evaluate(rows, seed=1, budget=1):
    """Compare placement-weighted errors and equal-budget blind batches.

    Each selection trial uses one effect and campaign, one purchase per unique
    placement, and the worst gain over common target frames and repeats.
    Unsafe choices consume budget but earn zero. Random reports its exact mean.
    """
    check_budget(budget)
    rows = list(rows)
    validate_rows(rows)

    def report(subset):
        samples = _Samples(subset)
        return dict(image=_validation(samples, "hex"), effect=_validation(samples, "effect"),
                    selection=_selection(samples, seed, budget))

    result = report(rows)
    private = [row for row in rows if row.get("private")]
    result["private"] = report(private) if len(private) < len(rows) else result.copy()
    return result
