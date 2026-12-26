# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Compare placement geometry and execution-context embeddings on measured rivals."""

from collections import defaultdict
from statistics import mean, median

import numpy as np

import hot_layout as hl
import layout_alignment as alignment
import layout_coactivity as coactivity
import layout_compact as compact
import layout_learning as learning
import layout_model as lm
import layout_peaks as peaks
import layout_rank as rank
import layout_records as lr
import layout_replay as replay


RING = hl.CACHE_WAY_BYTES
WIDTHS = (8, 16, 32, 64, 128)
#: Fewest measured placements of an effect that enter a comparison.
MIN_COHORT_PLACEMENTS = 3


def communities(edges):
    """Greedy modularity on undirected transfer counts, with isolated sections left alone."""
    degree = edges.sum(axis=0)
    gain = edges - np.outer(degree, degree) / max(1, edges.sum())
    labels = np.arange(len(degree))
    while len(labels):
        np.fill_diagonal(gain, -np.inf)
        a, b = np.unravel_index(np.argmax(gain), gain.shape)
        if gain[a, b] <= 1e-10:
            break
        labels[labels == b] = a
        gain[a, :] += gain[b, :]
        gain[:, a] = gain[a, :]
        gain[:, b] = -np.inf
        gain[b, :] = -np.inf
    return np.unique(labels, return_inverse=True)[1].ravel()


def embedding(edges, dimensions=16):
    """Factor positive pointwise mutual information over one to four transfers."""
    degree = edges.sum(axis=1)
    walk = edges / np.maximum(1, degree[:, None])
    frequency = degree / max(degree.sum(), 1)
    context = sum(np.linalg.matrix_power(walk, i) for i in range(1, 5)) / 4
    ppmi = np.log(np.maximum(1, context / np.maximum(frequency, 1e-20)))
    values, vectors = np.linalg.eigh((ppmi + ppmi.T) / 2)
    order = np.argsort(-abs(values))[:dimensions]
    result = vectors[:, order] * np.sqrt(abs(values[order]))
    return result / np.maximum(1e-20, np.linalg.norm(result, axis=1, keepdims=True))


def ring_distance(delta):
    return abs((delta + RING / 2) % RING - RING / 2)


def _average(data, weights):
    return float(np.sum(data * weights) / max(weights.sum(), 1e-18))


class Geometry:
    """Freeze the transfer graph, section communities and context vectors before relocation."""

    def __init__(self, selectors, runs):
        raw = np.frombuffer(runs, dtype=np.uint32).reshape(-1, 4)
        if not len(raw):
            raise ValueError("empty target window")
        used, indices = np.unique(raw[:, 0], return_inverse=True)
        ids = indices.ravel().astype(np.int64)
        self.keys = [selectors[i] for i in used]
        n = len(used)
        # Compact repetitions transfer back to the same section.
        mask = ids[:-1] != ids[1:]
        pairs = ids[:-1][mask] * n + ids[1:][mask]
        flow = np.bincount(pairs, minlength=n * n).reshape(n, n).astype(float)
        edges = flow + flow.T
        # Preserve actual source and landing offsets on inter-section transfers.
        ends = raw[:-1, 1][mask].astype(np.int64) + raw[:-1, 2][mask] - 1
        entries = raw[1:, 1][mask].astype(np.int64)
        period = RING
        codes = (pairs * period + ends % period) * period + entries % period
        codes, self.transitions = np.unique(codes, return_counts=True)
        pair, self.end = np.divmod(codes // period, period)
        self.src, self.dst = np.divmod(pair, n)
        self.entry = codes % period
        self.group = communities(edges)
        self.count = int(self.group.max()) + 1
        visits = np.bincount(ids, weights=raw[:, 3], minlength=n)
        frequency = visits / visits.sum()
        self.mass = np.bincount(self.group, weights=frequency)
        self.anchor = np.array([np.argmax(np.where(self.group == c, visits, -1))
                                for c in range(self.count)])

        self.source, self.dest = np.nonzero(flow)
        a, b = self.group[self.source], self.group[self.dest]
        traffic = flow[self.source, self.dest]
        self.internal = traffic * (a == b)
        self.external = traffic * (a != b)
        inter = np.bincount(a * self.count + b, weights=self.external,
                            minlength=self.count**2).reshape(self.count, self.count)
        self.left, self.right = np.nonzero(inter)
        self.between = inter[self.left, self.right]
        self.alignment = alignment.ClusterAlignment(raw, ids, self.group, inter)
        self.coactivity = coactivity.Coactivity(raw, ids, self.group, inter)

        # One record per distinct run entry, including every repetition.
        entry, index = np.unique((ids << 32) | raw[:, 1].astype(np.int64), return_inverse=True)
        self.section = entry >> 32
        self.offset = entry & 0xffffffff
        self.hits = np.bincount(index.ravel(), weights=raw[:, 3])
        self.hits /= self.hits.sum()
        # Each width uses the distribution of run-end offsets, including repetitions.
        self.ends = {}
        stop = raw[:, 1].astype(np.int64) + raw[:, 2] - 1
        self.span = float(np.average(raw[:, 2].astype(np.int64) - 1, weights=raw[:, 3]))
        for width in WIDTHS:
            weights = np.bincount(ids * width + stop % width, weights=raw[:, 3], minlength=n * width)
            self.ends[width] = weights.reshape(n, width) / visits.sum()
        offsets = np.bincount(self.section, weights=self.hits * self.offset, minlength=n)
        self.center = offsets / np.maximum(frequency, 1e-20)

        vectors = embedding(edges)
        self.u, self.v = np.triu_indices(n, 1)
        similarity = np.maximum(0, (vectors @ vectors.T)[self.u, self.v])
        plain = np.sqrt(np.outer(frequency, frequency))[self.u, self.v]
        similar = plain * similarity**2
        self.weights = dict(plain=plain, similar=similar, distinct=plain * (1 - similarity)**2,
                            indirect=similar * (edges[self.u, self.v] == 0))

    def aligned(self, placement):
        return self.alignment.evaluate(np.array([placement[k][0] for k in self.keys], dtype=np.int64))

    def evaluate(self, placement):
        pc = np.array([placement[k][0] for k in self.keys], dtype=np.int64)
        locations = pc + self.center
        anchors = locations[self.anchor]
        gap = anchors[self.left] - anchors[self.right]
        jumps = locations[self.source] - locations[self.dest]
        sets = ((pc[self.section] + self.offset) // lm.CACHE_LINE_BYTES) % lm.CACHE_SETS

        def mass(labels, count):
            return np.bincount(labels * lm.CACHE_SETS + sets, weights=self.hits,
                               minlength=count * lm.CACHE_SETS).reshape(count, lm.CACHE_SETS)

        activity = mass(self.group[self.section], self.count)
        fractions = activity / np.maximum(self.mass[:, None], 1e-20)
        common = np.minimum(fractions[self.left], fractions[self.right]).sum(axis=1)
        ordered = np.sort(activity, axis=0)
        values = dict(distance=_average(abs(gap), self.between),
                      ring=_average(ring_distance(gap), self.between),
                      close=_average(ring_distance(gap) < 1024, self.between),
                      across=_average(abs(jumps), self.external),
                      across_ring=_average(ring_distance(jumps), self.external),
                      within=_average(abs(jumps), self.internal),
                      within_ring=_average(ring_distance(jumps), self.internal),
                      shared=float(ordered[:-1].sum()), third=float(ordered[:-2].sum()),
                      adjacent_overlap=_average(common, self.between),
                      crowded=float(((activity > 0).sum(axis=0) >= 3).sum()))

        offset = locations[self.u] - locations[self.v]
        footprint = mass(self.section, len(pc))
        footprint /= np.maximum(1e-20, np.linalg.norm(footprint, axis=1, keepdims=True))
        overlap = (footprint @ footprint.T)[self.u, self.v]
        for name, weights in self.weights.items():
            values[name + "_gap"] = _average(abs(offset), weights)
            values[name + "_ring"] = _average(ring_distance(offset), weights)
            values[name + "_overlap"] = _average(overlap, weights)
        values.update(self.phases(pc))
        values.update(self.coactivity.evaluate(pc))
        return values

    def phases(self, pc):
        start = pc[self.section] + self.offset
        origin = pc[self.src] + self.end
        destination = pc[self.dst] + self.entry
        sets = (origin // lm.CACHE_LINE_BYTES - destination // lm.CACHE_LINE_BYTES) % lm.CACHE_SETS
        result = dict(set_alias=_average(sets == 0, self.transitions),
                      set_gap=_average(np.minimum(sets, lm.CACHE_SETS - sets), self.transitions))
        for width in WIDTHS:
            entry = start % width
            stop = (pc[:, None] + np.arange(width)) % width
            relative = (destination - origin) % width
            result[f"aligned_{width}"] = float(self.hits[entry == 0].sum())
            # E[crossings] = (E[length-1] + E[start mod w] - E[end mod w]) / w.
            result[f"cross_{width}"] = float((self.span + self.hits @ entry - (self.ends[width] * stop).sum()) / width)
            result[f"gap_{width}"] = _average(np.minimum(relative, width - relative), self.transitions)
            result[f"landing_{width}"] = _average(destination % width == 0, self.transitions)
        return result


def _design(rows):
    def block(names):
        x = np.array([[row["features"][k] for k in names] for row in rows], dtype=float)
        scale = np.abs(x).max(axis=0, keepdims=True)
        return np.divide(x, scale, out=np.zeros_like(x), where=scale > 0)

    anchor = block(["distance", "ring", "close"])
    transfer = block(["across", "across_ring", "within", "within_ring"])
    pressure = block(["shared", "third", "adjacent_overlap", "crowded"])
    clusters = np.column_stack([anchor, transfer, pressure])
    vectors = block([name + "_" + k for name in ("similar", "indirect", "distinct")
                     for k in ("gap", "ring", "overlap")])
    plain = block(["plain_gap", "plain_ring", "plain_overlap"])
    mixed = block(["mixed"])
    interactions = np.column_stack([clusters, vectors, clusters * mixed, vectors * mixed,
                                    block(["similar_overlap"]) * block(["similar_ring"]),
                                    block(["third"]) * block(["ring"])])
    phases = {f"mod{w}": block([f"{name}_{w}" for name in ("aligned", "cross", "gap", "landing")])
              for w in WIDTHS}
    sets = block(["set_alias", "set_gap", "third", "adjacent_overlap"])
    fetch = np.column_stack([phases["mod8"], phases["mod32"]])
    coupled = np.column_stack([fetch, phases["mod8"] * phases["mod32"], sets, sets * phases["mod8"]])
    splits, occupancy = block(alignment.SPLITS), block(alignment.PRESSURE)
    recurrent = block([f"co_{extra}_{k}" for extra in coactivity.LOOKAHEAD for k in coactivity.FIELDS])
    return dict(recurrent=recurrent, splits=splits, occupancy=occupancy, alignment=np.column_stack([splits, occupancy]),
                anchor=anchor, transfer=transfer, pressure=pressure, cluster=clusters,
                plain=plain, embedding=vectors, interactions=interactions, mixed=mixed, sets=sets,
                phases=np.column_stack(list(phases.values())), fetch=fetch, coupled=coupled, **phases)


def _group(effect, rows):
    gain = np.array([r["gain_us"] for r in rows])
    reward = np.array([r["reward_us"] for r in rows])
    i, j = np.triu_indices(len(rows), 1)
    mask = gain[i] != gain[j]
    i, j = i[mask], j[mask]
    return effect, _design(rows), reward, i, j, np.sign(gain[i] - gain[j])


def _predictions(effect, design, training, *, alignment_terms=None):
    predictions = {"mixed": design["mixed"].ravel()}
    for key, values in design.items():
        if key == "mixed":
            continue
        # One unit of weight per effect. Exclude every sibling of the test effect.
        gram = np.eye(values.shape[1]) * 2
        rhs = np.zeros(values.shape[1])
        for other, train, _, a, b, labels in training:
            if other != effect and len(a):
                delta = train[key][a] - train[key][b]
                gram += (delta.T @ delta) / len(a)
                rhs += (delta.T @ labels) / len(a)
        weights = np.linalg.solve(gram, rhs)
        prediction = values @ weights
        if key == "alignment" and alignment_terms is not None:
            names = alignment.SPLITS + alignment.PRESSURE
            for base, row in zip(predictions["mixed"], values * weights, strict=True):
                terms = {k: float(v) for k, v in zip(names, row, strict=True)}
                alignment_terms.append(dict(mixed=float(base), **terms))
        predictions[key] = prediction
        predictions["mixed+" + key] = prediction + predictions["mixed"]
    return predictions


def _measure(test, training):
    effect, design, reward, i, j, direction = test
    rows = {}
    for name, prediction in _predictions(effect, design, training).items():
        choices = prediction == prediction.max()
        accuracy = np.sign(prediction[i] - prediction[j]) * direction
        rows[name] = dict(accuracy=float((accuracy + 1).mean() / 2),
                          regret_us=float(reward.max() - reward[choices].mean()))
    return dict(effect=effect, placements=len(reward), pairs=len(i), methods=rows)


def _cohort(rows):
    grouped = defaultdict(list)
    for row in rows:
        grouped[row["effect"]].append(row)
    return [_group(effect, group) for effect, group in sorted(grouped.items())
            if len(group) >= MIN_COHORT_PLACEMENTS and len({r["gain_us"] for r in group}) > 1]


def compare(discovery, followup, *, unseen=False):
    """Rank whole-effect holdouts and estimate equal-effect selection regret."""
    train = _cohort(discovery)
    known = {r["effect"] for r in discovery}
    tests = [group for group in _cohort(followup) if not unseen or group[0] not in known]
    details = [_measure(test, train) for test in tests]
    summary = {}
    if details:
        indices = np.random.default_rng(37).integers(len(details), size=(2000, len(details)))
        for name in details[0]["methods"]:
            savings = np.array([row["methods"]["mixed"]["regret_us"] - row["methods"][name]["regret_us"]
                                for row in details])
            summary[name] = dict(accuracy=mean(row["methods"][name]["accuracy"] for row in details),
                                 regret_us=mean(row["methods"][name]["regret_us"] for row in details),
                                 savings_us=float(savings.mean()),
                                 interval_us=np.quantile(savings[indices].mean(axis=1), [.025, .975]).tolist())
    return dict(effects=len(details), placements=sum(row["placements"] for row in details),
                pairs=sum(row["pairs"] for row in details), summary=summary, details=details)


class TargetGeometry:
    """Use the same reference, including tied peak frames, before and after capture."""

    def __init__(self, effect, control, meta):
        self.goals = peaks.targets(control["frames"])
        windows = [w for w in meta.windows if w.frame in self.goals]
        if len(windows) != len(self.goals) or {w.frame for w in windows} != self.goals:
            raise ValueError(f"missing or duplicate target trace for {effect}")
        self.selectors = meta.selectors
        placement = replay.trace_placement(self.selectors, control["placement"])
        self.reference = []
        for window in windows:
            graph = Geometry(self.selectors, compact.load_compact_window_runs(meta, window))
            self.reference.append((graph, graph.evaluate(placement), graph.aligned(placement)))

    def features(self, candidate, mixed):
        candidate = replay.trace_placement(self.selectors, candidate)
        deltas = []
        for graph, before, reference in self.reference:
            delta = {k: v - before[k] for k, v in graph.evaluate(candidate).items()}
            delta.update(alignment.changes(reference, graph.aligned(candidate)))
            deltas.append(delta)
        values = {k: round(mean(delta[k] for delta in deltas), 10) for k in deltas[0]}
        return dict(values, mixed=mixed)


def forecasts(experiments, controls, metas, discovery):
    """Freeze diagnostic preferences without affecting the selected hardware schedule."""
    groups = defaultdict(list)
    for trial in experiments:
        groups[trial["effect"]].append(trial)
    result = {}
    for effect, trials in sorted(groups.items()):
        geometry = TargetGeometry(effect, controls[effect], metas[effect])
        offered = []
        for trial in trials:
            if set(trial["target"]["frames"]) != geometry.goals:
                raise ValueError("forecast targets disagree with control")
            candidate = controls[effect]["placement"] | trial["moved"]
            values = geometry.features(candidate, trial["predictions"]["mixed"])
            offered.append(dict(recipe=trial["path"], placement=trial["placement"], features=values))
        contributions = []
        scores = _predictions(effect, _design(offered), _cohort(discovery), alignment_terms=contributions)
        for i, (row, terms) in enumerate(zip(offered, contributions, strict=True)):
            row["scores"] = {k: float(v[i]) for k, v in scores.items()}
            row["alignment_terms"] = terms
        result[effect] = offered
    return result


def _measurements(rows, slots, controls, metas, protocol):
    sets = {name: set(protocol[name]) for name in ("discovery", "followup")}
    if not sets["discovery"] or sets["discovery"] & sets["followup"]:
        raise ValueError("need disjoint image lists with a nonempty discovery set")
    selected = sets["discovery"] | sets["followup"]
    images = {s["hex"]: s["placement"] for s in slots if s["hex"] in selected}
    if images.keys() != selected:
        raise ValueError("unknown study image")
    grouped = defaultdict(lambda: defaultdict(list))
    for row in rows:
        if row["target"] and row["hex"] in selected:
            effect = row["effect"]
            serial = controls[effect]["serial"]
            if row["serial"] != serial or row["campaign"] != learning.campaign_key("focused", serial, "boot"):
                raise ValueError("expected focused, same-board boot captures")
            grouped[effect][row["placement"]].append(row)
    records = defaultdict(list)
    for effect, rivals in sorted(grouped.items()):
        geometry = TargetGeometry(effect, controls[effect], metas[effect])
        for placement, observations in sorted(rivals.items()):
            hashes = {r["hex"] for r in observations}
            cohort = "discovery" if hashes <= sets["discovery"] else "followup"
            if not hashes <= sets[cohort]:
                raise ValueError("placement alias across study cohorts")
            repeats = defaultdict(dict)
            for r in observations:
                repeats[r["log_sha256"]][r["frame"]] = r
            if any(group.keys() != geometry.goals for group in repeats.values()):
                raise ValueError("incomplete tied targets")
            candidate = images[observations[0]["hex"]]
            inputs = geometry.features(candidate, min(rank.mixed_gain(r["features"]) for r in observations))
            gain = median(min(v["actual_gain_us"] for v in group.values()) for group in repeats.values())
            eligible = all(r["eligible"] for r in observations)
            records[cohort].append(dict(effect=effect, images=sorted(hashes), placement=placement,
                                        features=inputs, gain_us=gain, reward_us=max(0, gain) if eligible else 0))
    missing = selected - {h for group in records.values() for row in group for h in row["images"]}
    return records, sorted(missing)


def study(rows, slots, controls, metas, protocol):
    """Keep diagnostic models separate from candidate selection and qualification."""
    lr.check_keys(protocol, {"discovery", "followup"}, "spacing study keys")
    records, missing = _measurements(rows, slots, controls, metas, protocol)
    train, test = records["discovery"], records["followup"]
    return dict(diagnostic_only=True, missing_labels=missing, records=dict(records),
                cross_validation=compare(train, train), followup=compare(train, test),
                unseen=compare(train, test, unseen=True))
