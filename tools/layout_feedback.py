# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Residual timing estimates for measured private layouts of one effect."""

from itertools import combinations
import math


def _dot(left, right):
    return sum(a * b for a, b in zip(left, right, strict=True))


class ResidualModel:
    """Additive Gaussian process on executed (section, address, size) changes."""

    def __init__(self, samples):
        self.keys = []
        self.lower = []
        self.weights = []
        errors = []
        for signature, error in samples:
            if not signature or not math.isfinite(error):
                raise ValueError("invalid measured residual")
            projection = self._project(signature)
            # Each observed gain has 1% noise variance relative to its prior variance.
            diagonal = math.sqrt(1.01 * len(signature) - _dot(projection, projection))
            self.weights.append((error - _dot(projection, self.weights)) / diagonal)
            self.lower.append([*projection, diagonal])
            self.keys.append(signature)
            errors.append(error)
        self.scale = math.sqrt(_dot(errors, errors) / len(errors)) if errors else 0.0

    def _project(self, signature):
        result = []
        for key, row in zip(self.keys, self.lower, strict=True):
            result.append((len(key & signature) - _dot(row[:-1], result)) / row[-1])
        return result

    def predict(self, signature):
        projection = self._project(signature)
        correction = _dot(projection, self.weights)
        # Normalize novelty so a larger permutation alone earns no larger bonus.
        uncertainty = self.scale * math.sqrt(max(0.0, 1 - _dot(projection, projection) / len(signature)))
        return correction, uncertainty

    def validation(self, records):
        """Hold out whole placements for timing and both alternatives for selection."""
        if len(records) < 2:
            return None
        # For omitted indices H, conditional errors are (P_HH)^-1 (P y)_H.
        # P is the precision matrix, computed from columns of the inverse Cholesky factor.
        columns = []
        for i in range(len(records)):
            column = []
            for j, row in enumerate(self.lower):
                column.append(((i == j) - _dot(row[:-1], column)) / row[-1])
            columns.append(column)
        diagonal = [_dot(c, c) for c in columns]
        rhs = [_dot(c, self.weights) for c in columns]
        gains = [r["measured_gain_us"] for r in records]
        for i, record in enumerate(records):
            record["held_out_gain_us"] = gains[i] - rhs[i] / diagonal[i]

        def reward(i):
            return max(0, gains[i]) if records[i]["seed_eligible"] else 0

        def choose(i, j, difference):
            if abs(difference) < 1e-7:
                return (reward(i) + reward(j)) / 2
            return reward(i if difference > 0 else j)

        replay = learned = 0.0
        for i, j in combinations(range(len(records)), 2):
            cross = _dot(columns[i], columns[j])
            determinant = diagonal[i] * diagonal[j] - cross * cross
            error_i = (diagonal[j] * rhs[i] - cross * rhs[j]) / determinant
            error_j = (diagonal[i] * rhs[j] - cross * rhs[i]) / determinant
            learned += choose(i, j, (gains[i] - error_i) - (gains[j] - error_j))
            replay += choose(i, j, records[i]["replay_gain_us"] - records[j]["replay_gain_us"])
        n = len(records)
        pairs = math.comb(n, 2)
        return dict(placements=n, pairs=pairs,
                    replay_mae_us=sum(abs(r["residual_us"]) for r in records) / n,
                    held_out_mae_us=sum(abs(r["held_out_gain_us"] - r["measured_gain_us"])
                                         for r in records) / n,
                    random_pick_us=sum(map(reward, range(n))) / n,
                    replay_pick_us=replay / pairs, learned_pick_us=learned / pairs)


def observations(rows, signature):
    """Group repeated placements before training, validation and seed selection."""
    groups = {}
    for row in rows:
        key = signature(row["moved"])
        if not key:
            raise ValueError("focused capture has no executed movement")
        groups.setdefault(key, []).append(row)
    return [(key, min(group, key=lambda r: (r["replay_target_gain_us"], r["hex"])),
             all(r["eligible"] for r in group))
            for key, group in sorted(groups.items(), key=lambda item: sorted(item[0]))]


def fit(groups, scores):
    samples = []
    records = []
    for (key, row, safe), (gains, _) in zip(groups, scores, strict=True):
        measured = row["replay_target_gain_us"]
        samples.append((key, measured - gains[0]))
        records.append(dict(hex=row["hex"], log_sha256=row["log_sha256"], seed_eligible=safe,
                            frames=row["replay_frames"], measured_gain_us=measured,
                            replay_gain_us=gains[0], residual_us=measured - gains[0]))
    return ResidualModel(samples), records
