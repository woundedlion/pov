# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Ordered replay of single-section recolorings around a packed layout."""

from __future__ import annotations

from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import math
import random

import hot_layout as hl
import layout_feedback
import layout_model as lm
import layout_native
from layout_polish import _Capacity
import layout_replay
import layout_search as ls
from teensy_memory import MEMORY_MAP

_FLASH = next((lo, hi) for name, lo, hi in MEMORY_MAP if name == "FLASH")


def _project(placement, name, color):
    """Use an isolated flash tag until packing determines sequential boundaries."""
    size = placement[name][1]
    start = _FLASH[1] - hl.CACHE_WAY_BYTES + color * hl.CACHE_LINE_BYTES
    while start + size > _FLASH[1]:
        start -= hl.CACHE_WAY_BYTES
    for addr, length in sorted(placement.values(), reverse=True):
        if addr + length + hl.CACHE_LINE_BYTES <= start:
            break
        while start + size + hl.CACHE_LINE_BYTES > addr:
            start -= hl.CACHE_WAY_BYTES
    if start >= _FLASH[0]:
        return {**placement, name: (start, size)}
    return None


def _counts(runs, names, layouts, policy, warm):
    """Pair nominal and adversarial counts from the same instruction stream."""
    alt = []
    options = dict(policy=policy, warmup_lines=warm, compute_locality=False, adversarial_counts=alt)
    if layout_native.enabled():
        primary = layout_native.replay_batch(runs, names, layouts, counts_only=True, **options)
    else:
        primary = [(state.sequential_refills, state.nonsequential_refills)
                   for state, _, _ in layout_replay.replay_batch(runs, names, layouts, **options)]
    return list(zip(primary, alt, strict=True))


class _WindowReplay:
    """Frame anchors and placement-dependent predictions for one workload."""

    def __init__(self, meta, wl, anchors, model, policy, expired, trace_cache_dir, alternates=None):
        self.wl = wl
        self.names = meta.selectors
        self.policy = policy
        self.expired = expired
        self.cache = trace_cache_dir
        calibrated = model.calibrated and wl.calibrated is not False
        seq, nonseq = model.sequential_refill_cost_us, model.nonsequential_refill_cost_us
        self.costs = dict(calibrated=calibrated, seq_cost_us=seq[0] if calibrated else seq,
                          nonseq_cost_us=nonseq[0] if calibrated else nonseq)
        self.windows = []
        if alternates is None:
            alternates = {}
        self.target_us = max(ls._workload_anchor_for_window(wl, win) for win in meta.windows)
        for win in meta.windows:
            if expired():
                self.windows.clear()
                return
            anchor = anchors[wl.workload_id, win.frame]
            arr = ls._load_compact_window_runs(meta, win)
            if win.frame not in alternates:
                alternates[win.frame] = _counts(arr, self.names, [anchor.placement], policy, ())[0][1]
            self.windows.append((arr, win.frame, ls._workload_anchor_for_window(wl, win), (
                (anchor.sequential_refills, anchor.nonsequential_refills),
                alternates[win.frame],
            )))

    def _predict(self, frame, anchor_us, baseline, counts):
        return tuple(lm.predict_workload_headroom(
            [lm.FrameRefillDelta(frame, anchor_us, *before, *after)], **self.costs
        ).predicted_peak_u_us for before, after in zip(baseline, counts, strict=True))

    def inspect(self, layout, limit=float("inf")):
        """Locate repeated refills on the worst violation or the original target."""
        if not self.windows:
            return None
        warm = ls._physical_warmup(self.wl, layout, self.cache)
        peak = adverse = focus = float("-inf")
        pressure = [0] * lm.CACHE_SETS
        for runs, frame, anchor, baseline in self.windows:
            if self.expired():
                return None
            alt = []
            state = layout_replay.replay(
                runs, self.names, layout, policy=self.policy, warmup_lines=warm,
                compute_locality=False, adversarial_counts=alt,
            )[0]
            counts = (state.sequential_refills, state.nonsequential_refills), alt[0]
            value, risk = self._predict(frame, anchor, baseline, counts)
            adverse = max(adverse, value, risk)
            if anchor == self.target_us:
                peak = max(peak, value)
            worst = max(value, risk)
            if worst > limit:
                priority = worst
            elif anchor == self.target_us:
                priority = value
            else:
                continue
            if priority < focus:
                continue
            if priority > focus:
                pressure = [0] * lm.CACHE_SETS
                focus = priority
            if worst > limit and risk > value:
                state = layout_replay.replay(
                    runs, self.names, layout, policy=self.policy,
                    initial_state="adversarial", compute_locality=False,
                )[0]
            for i, (misses, unique) in enumerate(zip(state.refills_by_set, state.first_touches_by_set)):
                pressure[i] += max(0, misses - unique)
        return (peak, adverse), pressure

    def score(self, layout, moves):
        """Score complete windows only. A predecessor stream follows every move."""
        if not self.windows:
            return {}
        dependent = self.wl.warmup_path is not None or self.wl.warmup_runs
        width = 16 if layout_native.enabled() and not dependent else 1
        results = {}
        for i in range(0, len(moves), width):
            if self.expired():
                break
            proposals = {move: projected for move in moves[i:i + width]
                         if (projected := _project(layout, *move)) is not None}
            if not proposals:
                continue
            layouts = list(proposals.values())
            warm = ls._physical_warmup(self.wl, layouts[0], self.cache)
            peaks = [(float("-inf"), float("-inf"))] * len(layouts)
            for runs, frame, anchor, baseline in self.windows:
                if self.expired():
                    return results
                batch = _counts(runs, self.names, layouts, self.policy, warm)
                for j, counts in enumerate(batch):
                    nominal, adv = self._predict(frame, anchor, baseline, counts)
                    target = max(peaks[j][0], nominal) if anchor == self.target_us else peaks[j][0]
                    peaks[j] = target, max(peaks[j][1], nominal, adv)
            results.update(zip(proposals, peaks, strict=True))
        return results


def _choices(cap, colors, names, pressure, rng, probes, width):
    """Sample aligned colors without retaining reservations from probes."""
    def loss(name):
        return sum(pressure[(colors[name] + j) % lm.CACHE_SETS] for j in range(cap.length[name]))

    moves = []
    for name in sorted(names, key=loss, reverse=True)[:width]:
        if not loss(name):
            break
        choices = list(range(0, lm.CACHE_SETS, cap.stride[name]))
        rng.shuffle(choices)
        count = 0
        for color in choices:
            if color == colors[name] or not cap.try_move(colors, {name: color}):
                continue
            cap.adjust({name: color}, 1)
            cap.adjust({name: colors[name]}, -1)
            moves.append((name, color))
            count += 1
            if count >= probes:
                break
    return moves


def _priority(pair, limit):
    """Address control violations first, then the slowest original target."""
    return max(0, max(pair) - limit), pair[0]


def _rank(peaks, limits, objective):
    slack = sum(max(0, max(pair) - limits[wid]) for wid, pair in peaks.items())
    headrooms = [lm.QUALIFICATION_LIMIT_US - pair[0] for pair in peaks.values()]
    if objective == "headroom_value":
        return -slack, lm.compute_headroom_value(headrooms), min(headrooms)
    return -slack, min(headrooms), sum(sorted(headrooms)[:3])


def _joint_move(moves, users, results, limits, objective):
    """Require every affected workload before ranking a shared move."""
    peaks = {wid: base for wid, (base, _) in results.items()}
    best = _rank(peaks, limits, objective)
    winner = None
    for move in moves:
        affected = users[move[0]]
        if any(move not in results[wid][1] for wid in affected):
            continue
        candidate = peaks.copy()
        for wid in affected:
            candidate[wid] = results[wid][1][move]
        rank = _rank(candidate, limits, objective)
        if rank > best:
            best, winner = rank, move
    return winner


def propose(
    ref_state, colors, placement, traces, wl_by_id, anchor_replays, limits, model, *,
    objective="headroom_value", policy="round_robin", workers=1, random_seed=1,
    expired=lambda: False, rounds=4, shared_rounds=1, telemetry=None,
    pack=None, trace_cache_dir=None,
):
    """Yield private and shared color plans for full packed-layout evaluation."""
    if expired() or not traces:
        return
    users = defaultdict(set)
    names = {}
    for wid, meta in traces.items():
        wl = wl_by_id[wid]
        active = set(meta.selectors) | {run.selector for run in wl.warmup_runs}
        if wl.warmup_path:
            cache = trace_cache_dir or wl.warmup_path.parent / ".compact_traces"
            active.update(ls._ensure_compact_trace(wl.warmup_path, cache).selectors)
        names[wid] = sorted(active)
        for name in active:
            users[name].add(wid)

    native = layout_native.enabled()
    probes, width = (12, 6) if native else (3, 2)
    if not native:
        rounds = min(rounds, 1)
        shared_rounds = min(shared_rounds, 1)

    alternates = {wid: {} for wid in traces}

    def replay(wid):
        return _WindowReplay(traces[wid], wl_by_id[wid], anchor_replays, model, policy,
                             expired, trace_cache_dir, alternates[wid])

    def subset(wid):
        return {name: placement[name] for name in names[wid] if name in placement}

    def private(wid):
        own = [n for n in traces[wid].selectors if n in colors and len(users[n]) == 1]
        if not own or expired():
            return [], 0
        rng = random.Random(f"{random_seed}:{wid}")
        local = colors.copy()
        cap = _Capacity(ref_state, local)
        workload = replay(wid)
        layout = subset(wid)
        path = []
        changed = {}
        count = 0
        for _ in range(rounds):
            state = workload.inspect(layout, limits[wid])
            if not state:
                break
            base, pressure = state
            if not changed:
                start = lm.compute_headroom_value([lm.QUALIFICATION_LIMIT_US - base[0]])
                violation = _priority(base, limits[wid])[0]
            moves = _choices(cap, local, [n for n in own if n not in changed], pressure,
                             rng, probes, width)
            scores = workload.score(layout, moves)
            count += len(scores)
            limit = limits[wid]
            eligible = [(_priority(pair, limit), move, pair) for move, pair in scores.items()
                        if pair[1] <= base[1] and _priority(pair, limit) < _priority(base, limit)]
            if not eligible:
                break
            _, (name, color), pair = min(eligible)
            if not cap.try_move(local, {name: color}):
                break
            local[name] = changed[name] = color
            layout = _project(layout, name, color)
            gain = lm.compute_headroom_value([lm.QUALIFICATION_LIMIT_US - pair[0]]) - start
            repair = violation - _priority(pair, limit)[0]
            path.append(((repair, gain), changed.copy()))
        return path, count

    def parallel(fn, tasks):
        with ThreadPoolExecutor(max_workers=min(workers, 4) if native else 1) as pool:
            return list(pool.map(fn, tasks))

    ordered = sorted(traces)
    if rounds:
        batch = parallel(private, ordered)
        plan = colors.copy()
        cap = _Capacity(ref_state, plan)
        paths = [path for path, _ in batch if path]
        for path in sorted(paths, key=lambda p: p[-1][0], reverse=True):
            for _, changes in reversed(path):
                if cap.try_move(plan, changes):
                    plan.update(changes)
                    break
        if telemetry:
            telemetry.event("exact_private", probes=sum(n for _, n in batch),
                            changed=sum(plan[n] != colors[n] for n in plan))
        if plan != colors and not expired():
            yield dict(colors=plan, operator="exact-private")
            if shared_rounds and pack and not expired():
                try:
                    placement = pack(plan).placement
                    colors = plan
                except (hl.LayoutError, hl.RecipeDrift):
                    pass

    def shared(wid):
        if expired():
            return None
        return replay(wid).inspect(subset(wid), limits[wid])

    for step in range(shared_rounds):
        if expired():
            break
        states = dict(zip(ordered, parallel(shared, ordered), strict=True))
        if expired() or not all(states.values()):
            break
        cap = _Capacity(ref_state, colors)
        rng = random.Random(f"{random_seed}:shared:{step}")
        moves = []
        focus = sorted(ordered, key=lambda w: _priority(states[w][0], limits[w]), reverse=True)
        for wid in focus:
            if expired():
                return
            candidates = [n for n in traces[wid].selectors if n in colors and len(users[n]) > 1]
            options = _choices(cap, colors, candidates, states[wid][1], rng, probes, width)
            if options:
                moves = options[:24 if native else 3]
                break
        if not moves:
            return

        def evaluate(wid):
            choices = [move for move in moves if wid in users[move[0]]]
            scores = replay(wid).score(subset(wid), choices) if choices and not expired() else {}
            return states[wid][0], scores

        results = dict(zip(ordered, parallel(evaluate, ordered), strict=True))
        if expired():
            break
        move = _joint_move(moves, users, results, limits, objective)
        if telemetry:
            telemetry.event("exact_shared", probes=sum(len(scores) for _, scores in results.values()),
                            changed=int(move is not None))
        if not move:
            break
        colors = {**colors, move[0]: move[1]}
        yield dict(colors=colors, operator="exact-shared")
        if not pack or expired() or step + 1 == shared_rounds:
            break
        try:
            placement = pack(colors).placement
        except (hl.LayoutError, hl.RecipeDrift):
            break


def _private_orders(ref, hot, placement, effect, executed, shared, seed):
    """Enumerate equal-extent swaps and rotations within one owner's hot runs."""
    runs = []
    for index, key in enumerate(hot):
        if (isinstance(key, int) or ref.owners.get(key) != {effect}
                or ref.selector_by_key[key] in shared):
            continue
        if not runs or runs[-1][-1] != index - 1:
            runs.append([])
        runs[-1].append(index)
    spans = [(left, right + 1) for run in runs for left in run
             for right in run if left < right <= left + 15]
    random.Random(seed).shuffle(spans)
    gates = {name: group for name, group in ref.gated_by_effect.items()
             if name.partition(".")[0] == effect}
    fixed = {key: placement[ref.selector_by_key[key]][0]
             for group in gates.values() for key in group}
    for left, stop in spans:
        before = hot[left:stop]
        at = hl.planned_end(ref.program, hot[:left], ref.alignments, ref.start)
        end = hl.planned_end(ref.program, before, ref.alignments, at)
        choices = [[before[-1], *before[1:-1], before[0]]]
        if len(before) > 2:
            choices.extend([before[1:] + before[:1], before[-1:] + before[:-1]])
        for after in choices:
            addresses = {}
            cursor = at
            for key in after:
                address = ls._align_up(cursor, ref.alignments[key])
                addresses[key] = address
                cursor = address + ref.program.by_key[key].size
            if cursor != end:
                continue
            moved = {ref.selector_by_key[k]: (addr, ref.program.by_key[k].size)
                     for k, addr in addresses.items() if placement[ref.selector_by_key[k]][0] != addr}
            if executed.isdisjoint(moved):
                continue
            try:
                hl.check_gate_lines(gates, {**fixed, **addresses}, ref.program)
            except hl.RecipeDrift:
                continue
            labels = ref.label_by_key
            yield moved, {
                "effect": effect,
                "roles": {labels[k]: [ref.digest_by_key[k], ref.program.by_key[k].size,
                                      sorted(name for name, group in gates.items() if k in group)]
                          for k in before},
                "before": [labels[k] for k in before],
                "after": [labels[k] for k in after],
            }


def private_targets(wl, meta):
    anchors = [ls._workload_anchor_for_window(wl, w) for w in meta.windows]
    if not anchors or max(anchors) != wl.anchor_peak_us:
        raise ValueError(f"{wl.workload_id}: missing original peak")
    return {w.frame for w, a in zip(meta.windows, anchors, strict=True) if a == wl.anchor_peak_us}


def _private_scores(wl, meta, layouts, model, workers, measured_frames=None):
    """Preserve the original scoring target and check all captured contenders."""
    seq = model.sequential_refill_cost_us
    nonseq = model.nonsequential_refill_cost_us
    policy = model.replacement_policy if model.policy_measured else "lru"
    target_frames = private_targets(wl, meta)
    anchors = [ls._workload_anchor_for_window(wl, w) for w in meta.windows]
    if measured_frames is not None:
        missing = {w.frame for w in meta.windows} - measured_frames.keys()
        if missing:
            raise ValueError(f"{wl.workload_id}: missing measured frames {sorted(missing)}")
        anchors = [measured_frames[w.frame] for w in meta.windows]
    target_us = max(a for w, a in zip(meta.windows, anchors, strict=True) if w.frame in target_frames)
    if wl.warmup_runs or wl.warmup_path or wl.is_transition:
        raise ValueError("isolated search requires standalone traces")
    if wl.warmup_lines:
        raise ValueError("isolated search requires cold frame anchors")
    width = len(layouts)
    scenarios = (0, hl.CACHE_LINE_BYTES, 2 * hl.CACHE_LINE_BYTES)
    peaks = [[0.0] * width for _ in scenarios]
    targets = [[0.0] * width for _ in scenarios]

    def predict(length):
        counts = layout_replay.fetch_footprint_counts(
            runs, meta.selectors, layouts, policy=policy, extra_bytes=length,
            warmup_lines=wl.warmup_lines,
        )
        return [lm.predict_workload_headroom(
            [lm.FrameRefillDelta(window.frame, anchor, *counts[0], *count)],
            calibrated=False, seq_cost_us=seq, nonseq_cost_us=nonseq,
        ).predicted_peak_u_us for count in counts]

    with ThreadPoolExecutor(max_workers=min(workers, len(scenarios))) as pool:
        for window, anchor in zip(meta.windows, anchors, strict=True):
            runs = ls._load_compact_window_runs(meta, window)
            for j, values in enumerate(pool.map(predict, scenarios)):
                for i, value in enumerate(values):
                    peaks[j][i] = max(peaks[j][i], value)
                    if window.frame in target_frames:
                        targets[j][i] = max(targets[j][i], value)
    return [([target_us - ts[i] for ts in targets], max(ps[i] for ps in peaks))
            for i in range(width)]


def _active_signature(moved, executed):
    """Only distinct addresses reached by the traces need separate replay."""
    return tuple(sorted((name, span) for name, span in moved.items() if name in executed))


def _unique_singles(orders, executed, limit):
    """Prefer smaller physical changes when the executed layout is identical."""
    choices = {}
    for moved, block in orders:
        signature = _active_signature(moved, executed)
        if signature and (signature not in choices or len(moved) < len(choices[signature][0])):
            choices[signature] = moved, block
        if len(choices) >= limit:
            break
    return list(choices.values())


def _joint_orders(ref, placement, effect, singles, seed, budget):
    """Try disjoint permutations together before scoring either component."""
    gates = {name: group for name, group in ref.gated_by_effect.items()
             if name.partition(".")[0] == effect}
    rng = random.Random(seed)
    seen = set()
    for _ in range(budget * 8):
        if len(singles) < 2:
            break
        pair = tuple(sorted(rng.sample(range(len(singles)), 2)))
        if pair in seen:
            continue
        seen.add(pair)
        (left, first), (right, second) = (singles[i] for i in pair)
        if not set(first["roles"]).isdisjoint(second["roles"]):
            continue
        moved = {**left, **right}
        addresses = {key: moved.get(sel, placement[sel])[0]
                     for gate in gates.values() for key in gate
                     for sel in [ref.selector_by_key[key]]}
        try:
            hl.check_gate_lines(gates, addresses, ref.program)
        except hl.RecipeDrift:
            continue
        yield moved, [first, second]


def private_evidence(workloads, cache):
    """Index all observed users, including predecessor and warmup selectors."""
    metas = {}
    users = defaultdict(set)
    for other in workloads:
        if other.trace_path is None:
            raise ValueError(f"{other.workload_id}: missing trace file")
        meta = ls._ensure_compact_trace(other.trace_path, cache)
        valid = (meta.device_validated and meta.has_device_observation
                 and meta.control_flow_matched and meta.render_output_matched
                 and not meta.simulator_self_check_only)
        if not meta.windows or lm.classify_trace_evidence(
                meta.evidence_level, trace_source=meta.trace_source, validated=valid) != "ordered":
            raise ValueError(f"{other.workload_id}: ordered hardware-validated trace required")
        if other.workload_id in metas:
            raise ValueError(f"duplicate workload {other.workload_id}")
        metas[other.workload_id] = meta
        names = set(meta.selectors)
        names.update(run.selector for run in other.warmup_runs)
        if other.warmup_path:
            names.update(ls._ensure_compact_trace(other.warmup_path, cache).selectors)
        for name in names:
            users[name].add(other.effect)
    return metas, users


def _neighbors(ref, proposals, placement, current, effect, executed, center, seed, count, signature, seen):
    """Compose moves in execution order and deduplicate against the original control."""
    parent = center["moved"] if center else {}
    prefix = center["intervals"] if center else []

    def compose(delta):
        return {s: span for s, span in (parent | delta).items() if placement[s] != span}

    def unseen():
        for delta, block in proposals:
            key = signature(compose(delta))
            if key and key not in seen:
                yield delta, block

    singles = _unique_singles(unseen(), executed, count)
    split = count - count // 4

    def candidates():
        for delta, block in singles[:split]:
            yield delta, [block]
        yield from _joint_orders(ref, current, effect, singles, seed, count - min(split, len(singles)))
        for delta, block in singles[split:]:
            yield delta, [block]

    orders = []
    for delta, blocks in candidates():
        moved = compose(delta)
        key = signature(moved)
        if key and key not in seen:
            seen.add(key)
            orders.append((moved, [*prefix, *blocks]))
            if len(orders) == count:
                break
    return orders


def _climb(propose, replay, signature, residual, best, limit, hill_steps, ceiling, exploration):
    """Expand the best safe mean gain. Reserve uncertainty bonuses for hardware selection."""
    center = best
    gain = best["replay_target_gain_us"] if best else 0
    trials = []
    steps = []
    rounds = min(limit, hill_steps + 1)
    for step in range(rounds):
        count = math.ceil((limit - len(trials)) / (rounds - step))
        parent = center if step or rounds == 1 else None
        orders = propose(parent, count, step)
        if not orders and not parent and center:
            parent = center
            orders = propose(parent, count, step)
        elif len(orders) < count and parent:
            orders.extend(propose(None, count - len(orders), step))
        start = gain
        scores = replay([moved for moved, _ in orders]) if orders else []
        for (moved, blocks), (gains, peak) in zip(orders, scores, strict=True):
            correction, uncertainty = residual.predict(signature(moved))
            mean = gains[0] + correction
            trial = dict(intervals=blocks, moved=moved, round=step,
                         target_gain_us=gains[0], stress_gain_us=gains[1:], worst_peak_us=peak,
                         corrected_gain_us=mean, uncertainty_us=uncertainty,
                         acquisition_us=mean + exploration * uncertainty,
                         eligible=min(gains) > 0 and peak < lm.QUALIFICATION_LIMIT_US
                         and peak <= ceiling and mean > 0)
            trials.append(trial)
            if trial["eligible"] and mean > gain:
                center, gain = trial, mean
        steps.append(dict(round=step, candidates=len(orders), start_gain_us=start, best_gain_us=gain,
                          parent_intervals=len(parent["intervals"]) if parent else 0))
        if not orders:
            break
    trials.sort(key=lambda t: (not t["eligible"], -t["acquisition_us"], t["worst_peak_us"],
                               len(t["moved"])))
    return trials, steps


def isolated_search(ref, workloads, recipe, placement, effect, model, cache, *,
                    limit=64, workers=1, seed=1, measured_frames=None, feedback=(),
                    hill_steps=0, exploration=0.25, diagnostics=None, evidence=None, margin=0):
    """Screen private permutations against the measured Schema 1 baseline."""
    if recipe.get("schema") != 1 or not recipe.get("departure"):
        raise ValueError("isolated search requires a departure recipe")
    if limit < 1 or workers < 1:
        raise ValueError("positive search budget and worker count required")
    if hill_steps < 0 or not math.isfinite(exploration) or exploration < 0:
        raise ValueError("invalid hill steps or exploration weight")
    if not math.isfinite(margin) or margin < 0:
        raise ValueError("invalid minimum margin")
    incumbent = ls.check_incumbent_recipe(ref, recipe).resolved
    if incumbent is None or any(placement.get(s) != incumbent.placement.get(s)
                                for s in ref.key_by_selector):
        raise ValueError("recipe does not reproduce the measured inputs")
    targets = [w for w in workloads if w.effect == effect]
    if len(targets) != 1:
        raise ValueError("expected one standalone target workload")
    wl = targets[0]
    metas, users = evidence if evidence is not None else private_evidence(workloads, cache)
    target_meta = metas[wl.workload_id]
    shared = {name for name, owners in users.items() if owners - {effect}}
    executed = set(target_meta.selectors)
    inputs = {s: placement[s] for s in target_meta.selectors if not s.startswith("itcm:")}
    ceiling = min(wl.anchor_peak_us, ls._peak_limit(wl, wl.anchor_peak_us, "headroom_value"),
                  lm.QUALIFICATION_LIMIT_US - margin)
    if measured_frames is not None:
        ceiling = min(ceiling, max(measured_frames.values()))

    def replay(moves):
        layouts = [inputs] + [inputs | moved for moved in moves]
        return _private_scores(wl, target_meta, layouts, model, workers, measured_frames)[1:]

    def signature(moved):
        return frozenset(_active_signature(moved, executed))

    groups = layout_feedback.observations(feedback, signature)
    scores = replay([row["moved"] for _, row, _ in groups]) if groups else []
    residual, records = layout_feedback.fit(groups, scores)
    safe = [row for _, row, eligible in groups if eligible and row["replay_target_gain_us"] > 0]
    best = max(safe, key=lambda row: row["replay_target_gain_us"], default=None)
    seen = {key for key, _, _ in groups}
    centers = {}

    def propose(center, count, step):
        hot = incumbent.zones["hot"]
        current = placement
        if center:
            current = placement | center["moved"]
            key = signature(center["moved"])
            if key not in centers:
                phase = recipe["departure"]
                blocks = [*phase.get("intervals", ()), *center["intervals"]]
                candidate = {**recipe, "departure": {**phase, "intervals": blocks}}
                plan = ls.check_incumbent_recipe(ref, candidate).resolved
                if plan is None or any(plan.placement[s] != current[s] for s in ref.key_by_selector):
                    raise ValueError("hill center does not reproduce its placement")
                centers[key] = plan.zones["hot"]
            hot = centers[key]
        proposals = _private_orders(ref, hot, current, effect, executed, shared, seed + step)
        return _neighbors(ref, proposals, placement, current, effect, executed, center,
                          seed + step, count, signature, seen)

    trials, steps = _climb(propose, replay, signature, residual, best, limit, hill_steps,
                           ceiling, exploration)
    if diagnostics is not None:
        diagnostics.update(observations=records, validation=residual.validation(records),
                           rounds=steps, exploration=exploration,
                           measured_seed=best["hex"] if best else None)
    return trials
