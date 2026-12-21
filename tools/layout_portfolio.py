# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Cost-aware move allocation, multi-effect replay and composition for layout_campaign."""

from collections import Counter, defaultdict
import hashlib
import math
import random

import flash_layout as flash
import layout_active as active
import layout_audit as audit
import layout_evolution as evolution
import layout_features as features
import layout_learning as learning
import layout_model as lm
import layout_moves as moves
import layout_rank as rank
import layout_replay as replay
import layout_search as search


def targets(frames):
    peak = max(frames.values())
    return {frame for frame, value in frames.items() if value == peak}


def score_window(frames, rows, model, trust):
    """Credit the measured target in full. All traced frames still have to fit."""
    peak = max(frames.values())
    goal = targets(frames)
    if not goal <= rows.keys():
        raise ValueError("missing measured peak")
    limit = min(lm.QUALIFICATION_LIMIT_US, peak + lm.default_allowance_us(peak))
    demand, estimates, stressed, uncertainty = [], [], [], []
    worst = 0
    for frame, x in rows.items():
        correction, sigma = model.predict(x)
        gain = x["replay_gain_us"]
        corrected = gain + correction if trust else gain
        lower = min(gain, corrected, x["stress32_gain_us"], x["stress64_gain_us"])
        worst = max(worst, frames[frame] - lower)
        if frame in goal:
            demand.append(gain)
            estimates.append(corrected)
            stressed.append(lower)
            uncertainty.append(sigma)
    mean, sigma = min(estimates), max(uncertainty)
    margin = lm.QUALIFICATION_LIMIT_US - peak
    return dict(peak_us=peak, frames=sorted(goal), replay_gain_us=min(demand), gain_us=mean,
                sigma_us=sigma, stress_gain_us=min(stressed), worst_us=worst, limit_us=limit,
                eligible=worst <= limit and worst < lm.QUALIFICATION_LIMIT_US,
                score=math.log1p(max(-0.999999, mean / margin)),
                acquisition=math.log1p(learning.acquisition(mean, sigma) / margin))


def allocate(pool, budget, seed, adaptive=True, history=(), evaluate=None):
    """Simulate a fixed number of target replays. Reveal a reward only after a pull."""
    rng = random.Random(seed)
    buckets, counts, sums = defaultdict(list), Counter(), Counter()
    for trial in pool:
        buckets[trial["operator"]].append(trial)
    arms = sorted(buckets)
    rng.shuffle(arms)
    for bucket in buckets.values():
        rng.shuffle(bucket)
    selected = []

    def update(arm, gain, cost):
        counts[arm] += 1
        sums[arm] += math.tanh(gain / 250) / cost

    for record in history:
        update(record["operator"], record["gain_us"], record["cost"])

    def priority(arm):
        if not counts[arm]:
            return math.inf
        return sums[arm] / counts[arm] + math.sqrt(math.log(1 + counts.total()) / counts[arm])

    while arms and len(selected) < budget:
        arm = max(arms, key=priority) if adaptive else arms[0]
        trial = buckets[arm].pop()
        selected.append(trial)
        if evaluate is not None:
            evaluate([trial])
        reward = trial["target"]
        gain = reward["gain_us"] if reward["eligible"] else min(0, reward["stress_gain_us"])
        update(arm, gain, len(trial["effects"]))
        arms.remove(arm)
        if buckets[arm]:
            arms.append(arm)
    return selected


def compare_allocations(pool, budget, seed, history, repeats=1):
    """Paired offline replay benchmark. The union is available for the actual search."""
    result = {}
    for name in ("fixed", "adaptive"):
        gains = []
        for offset in range(repeats):
            picks = allocate(pool, budget, seed + offset, name == "adaptive", history)
            gains.append(max([0.0, *(p["target"]["gain_us"] for p in picks if p["target"]["eligible"])]))
            if offset == 0:
                result[name] = dict(pulls=len(picks), arms=dict(Counter(p["operator"] for p in picks)),
                                    best_target_gain_us=gains[0])
                for p in picks:
                    p[name] = True
        result[name].update(repeats=repeats, mean_best_target_gain_us=sum(gains) / repeats)
    return result


def screen(proposals, incumbent, controls, metas, cache, predictor, trust, *, full):
    """Batch the same physical placement once per effect. Never impute a missing target."""
    groups = defaultdict(list)
    for trial in proposals:
        trial["checks"] = {}
        trial["missing"] = []
        for e in trial["effects"]:
            groups[e].append(trial)
    for effect, trials in groups.items():
        meta, frames = metas[effect], controls[effect]["frames"]
        goal = targets(frames)
        if not goal <= {w.frame for w in meta.windows}:
            for trial in trials:
                trial["missing"].append(effect)
            continue
        layouts = [incumbent] + [incumbent | p["moved"] for p in trials]
        results = cache.compare(meta, layouts, None if full else goal)
        for i, trial in enumerate(trials):
            values = {f: samples[i] for f, samples in results.items()}
            trial["checks"][effect] = score_window(frames, values, predictor, trust)
    for p in proposals:
        checks = list(p["checks"].values())
        p["eligible"] = bool(checks) and not p["missing"] and all(c["eligible"] for c in checks)
        p["score"] = sum(c["score"] for c in checks)
        # Independent effects may carry opposite signs. Preserve collateral costs.
        p["utility"] = p["score"] + (sum(c["acquisition"] - max(0, c["score"]) for c in checks)
                                     if trust else 0)


def diverse(proposals, limit, key):
    ranked = sorted(proposals, key=key, reverse=True)
    # Reserve one independent alternative per effect. Otherwise a single
    # attractive destination can monopolize an entire hardware shortlist.
    picked, independent, rest = [], [], []
    destinations, alternatives = {}, set()
    for p in ranked:
        name = p["effect"]
        moveset = {(section, span[0]) for section, span in p["moved"].items()}
        if name not in destinations:
            destinations[name] = moveset
            picked.append(p)
        elif name not in alternatives and destinations[name].isdisjoint(moveset):
            independent.append(p)
            alternatives.add(name)
        else:
            rest.append(p)
    return (picked + independent + rest)[:limit]


def audit_capture(digest, slots, controls, users, metas, cache):
    """Audit recorded addresses on an expanded corpus independently of model training."""
    captured = [r for r in slots if r["hex"] == digest]
    if not captured:
        raise ValueError("unknown or incompatible audit image")
    placement = captured[0]["placement"]
    incumbent = next(iter(controls.values()))["placement"]
    if placement.keys() != incumbent.keys() or any(a[1] != placement[s][1] for s, a in incumbent.items()):
        raise ValueError("audit image has different section inventory or sizes")
    moved = {s: span for s, span in placement.items() if span != incumbent[s]}
    effects = sorted(set().union(*(users.get(s, ()) for s in moved)))
    trial = dict(hex=digest, moved=moved, effects=effects)
    screen([trial], incumbent, controls, metas, cache, learning.fit([]), False, full=True)
    observed = []
    for slot in captured:
        effect = slot["effect"]
        base = controls[effect]
        peak = max(base["frames"].values())
        goal = targets(base["frames"])
        matched = goal <= slot["frames"].keys() and all(
            base[k] == slot[k] for k in ("segment", "slot_index", "rpm", "mode"))
        after = max(slot["frames"].values())
        observed.append(dict(effect=effect, serial=slot["serial"], log_sha256=slot["log_sha256"],
                             matched=matched, target_delta_us=max(slot["frames"][f] for f in goal) - peak
                             if matched else None, peak_delta_us=after - peak, observed_peak_us=after,
                             allowance_us=lm.default_allowance_us(peak),
                             within_allowance=after - peak <= lm.default_allowance_us(peak),
                             spills=slot["spills"], dma_overruns=slot["dma_overruns"]))
    trial.update(observed=observed, unmeasured=sorted(set(effects) - {r["effect"] for r in observed
                                                                  if r["matched"]}), requires_qualification=True)
    return trial


def _measured_priors(rows, receipts):
    """Only credit hardware outcomes for exact projected candidates with verified labels."""
    samples = defaultdict(list)
    for row in rows:
        if row["target"]:
            samples[row["effect"], row["placement"]].append(row)
    priors = defaultdict(list)
    seen = set()
    for item in receipts:
        key = item["effect"], item["placement"]
        if key in seen or not samples[key]:
            continue
        seen.add(key)
        worst = min(r["actual_gain_us"] if r["eligible"] else min(0, r["actual_gain_us"])
                    for r in samples[key])
        priors[key[0]].append(dict(operator=item["operator"], gain_us=worst, cost=len(item["effects"])))
    return priors


def _sample_gain(model, base, candidate):
    result = lm.predict_workload_headroom(
        [lm.FrameRefillDelta(0, 0, *base, *candidate)], calibrated=False,
        seq_cost_us=model.sequential_refill_cost_us,
        nonseq_cost_us=model.nonsequential_refill_cost_us)
    return -result.predicted_peak_u_us


def _refinement_indices(gains, disagreement):
    slots = len(gains) // 2
    winners = sorted(range(len(gains)), key=gains.__getitem__, reverse=True)
    preferred = winners[:slots - max(1, round(slots / 4))]
    chosen = set(preferred)
    rivals = sorted((i for i in winners if i not in chosen), key=disagreement.__getitem__, reverse=True)
    return preferred + rivals[:slots - len(preferred)]


def _flash_sample(program, selectors, runs, batch, config):
    import layout_fetch

    stream = layout_fetch.fetch_window(program, selectors, runs)
    return [stream.features(batch[0], trial, config)["flash_stall_us_saved"] for trial in batch[1:]]


def _sample_gains(meta, goal, incumbent, pool, model, *, scout_parts=4, adaptive=None, fetch_program=None, fetch_config=None):
    """Rank a broad neighborhood cheaply. Each contiguous sample starts cold.

    No sample can authorize a move. Every selected candidate goes through
    full-length target replay and the independent collateral screens.
    """
    selectors = meta.selectors
    policy = model.replacement_policy if model.policy_measured else "lru"
    control = replay._trace_placement(selectors, incumbent)
    layouts = [control, *(control | p["moved"] for p in pool)]
    gains = [math.inf] * len(pool)
    for window in meta.windows:
        if window.frame not in goal:
            continue
        runs = search._load_compact_window_runs(meta, window)
        count = len(runs) // 4
        if not count:
            raise ValueError("empty target trace")
        budget = 16384
        # The central refinement must fit between the two quarter-point samples.
        refine = adaptive is not None and len(pool) >= 4 and count >= 5 * budget // 2
        parts = 1 if count <= budget else scout_parts
        width = min(count, budget) // parts
        if refine:
            parts, width = 2, budget // 4
        totals = [[0, 0] for _ in layouts]
        sampled = [parts * width] * len(pool)
        samples = []
        for i in range(parts):
            start = ((2 * i + 1) * count // parts - width) // 2
            sample = runs[4 * start:4 * (start + width)]
            if fetch_program is not None:
                samples.append(_flash_sample(fetch_program, selectors, sample, layouts, fetch_config))
                continue
            counts = replay.fetch_footprint_counts(
                sample, selectors, layouts, policy=policy, extra_bytes=0)
            if refine:
                samples.append([_sample_gain(model, counts[0], c) for c in counts[1:]])
            for total, (seq, other) in zip(totals, counts, strict=True):
                total[0] += seq
                total[1] += other
        if fetch_program is not None:
            values = [sum(group) for group in zip(*samples, strict=True)]
        else:
            values = [_sample_gain(model, totals[0], c) for c in totals[1:]]
        if adaptive is not None:
            adaptive["layout_runs"] += parts * width * len(layouts)
        if refine:
            disagreement = [abs(a - b) for a, b in zip(*samples, strict=True)]
            indices = _refinement_indices(values, disagreement)
            batch = [control, *(layouts[i + 1] for i in indices)]
            # Charge the second control replay against the same aggregate budget.
            extra = (budget - parts * width) * len(layouts) // len(batch)
            start = (count - extra) // 2
            sample = runs[4 * start:4 * (start + extra)]
            adaptive["layout_runs"] += extra * len(batch)
            adaptive["refined"] += len(indices)
            if fetch_program is not None:
                refined = _flash_sample(fetch_program, selectors, sample, batch, fetch_config)
                for i, gain in zip(indices, refined, strict=True):
                    values[i] += gain
            else:
                counts = replay.fetch_footprint_counts(sample, selectors, batch, policy=policy, extra_bytes=0)
                base = [a + b for a, b in zip(totals[0], counts[0], strict=True)]
                for i, row in zip(indices, counts[1:], strict=True):
                    combined = [a + b for a, b in zip(totals[i + 1], row, strict=True)]
                    values[i] = _sample_gain(model, base, combined)
            for i in indices:
                sampled[i] += extra
        for i, value in enumerate(values):
            gains[i] = min(gains[i], value * count / sampled[i])
    if not all(map(math.isfinite, gains)):
        raise ValueError("missing target trace")
    for trial, gain in zip(pool, gains, strict=True):
        trial["sample_gain_us"] = gain


def _scout(ref, recipe, resolved, incumbent, pool, meta, goal, model, args, known, *, fetch_program=None, fetch_config=None):
    """Include compound moves even when neither single passes on its own."""
    options = {}
    if fetch_program is not None:
        options["fetch_program"] = fetch_program
        options["fetch_config"] = fetch_config
    parts = args.scout_parts
    if getattr(args, "adaptive_scout", False):
        parts = 2
        options["adaptive"] = Counter(layout_runs=0, refined=0)
    _sample_gains(meta, goal, incumbent, pool, model, scout_parts=parts, **options)
    ranked = sorted(pool, key=lambda p: p["sample_gain_us"], reverse=True)
    # Interleave high-ranked moves with moves from the seeded operator mix.
    # Include neutral partners to cross plateaus without quadratic replay.
    width = min(len(pool), max(4, math.isqrt(2 * args.scout)))
    parents = ranked[:width]
    seen = {p["placement"] for p in pool} | known
    pairs = []
    for offset in range(1, len(pool)):
        for i, left in enumerate(parents):
            right = (ranked if offset % 2 else pool)[(i + offset) % len(pool)]
            if left["moved"].keys() & right["moved"].keys():
                continue
            effects = sorted(set(left["effects"]) | set(right["effects"]))
            if len(effects) > args.max_effects:
                continue
            moved = left["moved"] | right["moved"]
            placement = features.projected(meta.selectors, incumbent | moved)
            if placement in seen:
                continue
            seen.add(placement)
            pairs.append(dict(moved=moved, placement=placement, effects=effects, parents=(left, right)))
            if len(pairs) == args.scout:
                break
        if len(pairs) == args.scout:
            break
    if pairs:
        _sample_gains(meta, goal, incumbent, pairs, model, scout_parts=parts, **options)
    pairs.sort(key=lambda p: p["sample_gain_us"], reverse=True)
    # Preserve some of the original order in case short intervals misrank.
    keep = args.limit // 4 if fetch_program is not None else max(1, args.limit // 4)
    selected = pool[:keep]
    used = {p["placement"] for p in selected}
    # A strong move plus many neutral partners can fill the entire budget.
    # Reserve room for the best standalone changes and distinct pair scores.
    fresh_pairs = []
    distinct = set()
    for trial in pairs:
        gain = round(trial["sample_gain_us"])
        if gain not in distinct:
            fresh_pairs.append(trial)
            distinct.add(gain)
    priority = ranked[:args.limit // 4] + fresh_pairs[:args.limit // 4]
    for trial in priority + sorted(ranked + pairs, key=lambda p: p["sample_gain_us"], reverse=True):
        if len(selected) >= args.limit:
            break
        if trial["placement"] in used:
            continue
        if "parents" in trial:
            try:
                child = moves.compose(ref, recipe, trial["parents"], resolved=resolved)
            except ValueError:
                continue
            child.update(effect=pool[0]["effect"], placement=trial["placement"],
                         sample_gain_us=trial["sample_gain_us"], operator="paired")
            if fetch_program is not None:
                child["parent_operators"] = [p["operator"] for p in trial["parents"]]
            trial = child
        selected.append(trial)
        used.add(trial["placement"])
    report = dict(singles=len(pool), pairs=len(pairs), selected=len(selected), parts=parts,
                  paired=sum(p["operator"] == "paired" for p in selected))
    if fetch_program is not None:
        report["policy"] = "flash"
    if "adaptive" in options:
        report["adaptive"] = options["adaptive"]
    return selected, report


def _round(ref, recipe, resolved, incumbent, controls, metas, users, cache, predictor, trust, rows, args):
    effects = args.effect or sorted(metas)
    ranker = rank.fit(rows) if getattr(args, "active", 0) else None
    if not set(effects) <= metas.keys():
        raise ValueError("unknown effect")
    known = {(r["effect"], r["placement"]) for r in rows if r["target"]}
    history = []
    for path in args.history:
        previous = flash._load_json(path)
        if previous["baseline_hex"] != next(iter(controls.values()))["hex"]:
            raise ValueError("prior portfolio has a different baseline")
        history.extend(previous["shortlist"])
    priors = _measured_priors(rows, history)
    coverage, comparisons, candidates = {}, {}, []
    for effect in effects:
        meta, frames = metas[effect], controls[effect]["frames"]
        pool = list(moves.propose(ref, recipe, incumbent, users, effect, args.scout or args.limit, args.seed,
                                  resolved=resolved, max_effects=args.max_effects))
        if getattr(args, "prefetch_moves", False) and targets(frames) <= {w.frame for w in meta.windows}:
            import layout_prefetch

            reads = layout_prefetch.peak_reads(meta, targets(frames), incumbent, cache.fetch_config)
            budget = args.scout or args.limit
            preferred = []
            seen = set()
            for trial in moves.propose(ref, recipe, incumbent, users, effect, budget, args.seed,
                                       resolved=resolved, max_effects=args.max_effects, reads=reads):
                signature = features.projected(meta.selectors, incumbent | trial["moved"])
                if (effect, signature) in known or signature in seen:
                    continue
                preferred.append(trial)
                seen.add(signature)
                if len(preferred) >= max(1, budget // 2):
                    break
            pool = (preferred + [p for p in pool
                                 if features.projected(meta.selectors, incumbent | p["moved"]) not in seen])[:budget]
        coverage[effect] = dict(Counter(p["operator"] for p in pool))
        if not pool or not targets(frames) <= {w.frame for w in meta.windows}:
            continue
        for p in pool:
            p["effect"] = effect
            p["placement"] = features.projected(meta.selectors, incumbent | p["moved"])
        pool = [p for p in pool if (effect, p["placement"]) not in known]
        if not pool:
            continue
        sampled = None
        if args.scout:
            pool, sampled = _scout(ref, recipe, resolved, incumbent, pool, meta, targets(frames), cache.model,
                                   args, {placement for name, placement in known if name == effect},
                                   fetch_program=cache.program if getattr(cache, "fetch_stalls", False) else None,
                                   fetch_config=getattr(cache, "fetch_config", None))

        def evaluate(batch):
            layouts = [incumbent] + [incumbent | p["moved"] for p in batch]
            results = cache.compare(meta, layouts, targets(frames))
            for i, trial in enumerate(batch):
                values = {f: v[i] for f, v in results.items()}
                trial["target"] = score_window(frames, values, predictor, trust)
                if ranker:
                    trial["predictions"] = active.predictions(values.values(), predictor, ranker)

        if args.allocation == "benchmark":
            evaluate(pool)
            comparisons[effect] = compare_allocations(pool, args.budget, args.seed, priors[effect], args.repeats)
        else:
            pool = allocate(pool, args.budget, args.seed, args.allocation == "adaptive",
                            priors[effect], evaluate=evaluate)
            comparisons[effect] = {args.allocation: dict(pulls=len(pool),
                                                        arms=dict(Counter(p["operator"] for p in pool)))}
        if sampled:
            passing = [p for p in pool if p["target"]["eligible"] and p["target"]["gain_us"] > 0]
            sampled.update(replayed=len(pool), passed=len(passing),
                           best_gain_us=max((p["target"]["gain_us"] for p in passing), default=0.0))
            comparisons[effect]["scout"] = sampled
        candidates.extend(p for p in pool if p["target"]["eligible"] and
                          (ranker is not None or p["target"]["gain_us"] > 0))
    return coverage, comparisons, candidates


def _checked_recipe(ref, spec, incumbent, trial, resolved=None):
    recipe = dict(trial["recipe"], placement_sha256=audit.placement_digest(spec["manifest"], trial["moved"]))
    if resolved is not None:
        # Campaign siblings share an already resolved base. Reapply their
        # suffix and check the complete address delta, extent and hot gates.
        child = moves.compose(ref, spec["incumbent_recipe"], [trial], resolved=resolved)
        if child["recipe"] != trial["recipe"]:
            raise ValueError("finalist did not reproduce its relocation recipe")
        return recipe
    plan = search.check_incumbent_recipe(ref, recipe).resolved
    if plan is None or {s: plan.placement[s] for s in ref.key_by_selector
                        if plan.placement[s] != incumbent[s]} != trial["moved"]:
        raise ValueError("finalist did not reproduce proposed addresses")
    return recipe


def _component(directory, captures, incumbent, controls, users, *, require_gain=True):
    """Bind an experimental recipe to the exact image whose deltas were measured."""
    with (directory / "firmware.hex").open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    slots = [r for r in captures if r["hex"] == digest]
    if not slots:
        raise ValueError(f"{directory}: missing verified compatible timings")
    recipe = flash._load_json(directory / "recipe.json")
    image = flash._load_json(directory / "manifest.json")
    placement = slots[0]["placement"]
    if (recipe.get("placement_sha256") != audit.placement_digest(image)
            or flash.incumbent_placement(image) != placement
            or placement.keys() != incumbent.keys()):
        raise ValueError(f"{directory}: placement mismatch")
    moved = {s: span for s, span in placement.items() if incumbent[s] != span}
    if not moved or not moved.keys() <= image["inputs"].keys() or any(
            span[1] != incumbent[key][1] for key, span in moved.items()):
        raise ValueError(f"{directory}: expected fixed-size input exchanges")
    affected = sorted(set().union(*(users.get(name, ()) for name in moved)))
    observations = []
    for slot in slots:
        effect = slot["effect"]
        base = controls[effect]
        goal = targets(base["frames"])
        if not goal <= slot["frames"].keys() or any(
                slot[k] != base[k] for k in ("mode", "segment", "slot_index", "rpm")):
            continue
        before = max(base["frames"].values())
        peak = max(slot["frames"].values())
        safe = (peak < lm.QUALIFICATION_LIMIT_US and peak <= before + lm.default_allowance_us(before)
                and not slot["spills"] and not slot["dma_overruns"] and not slot["board_dma_overruns"]
                and slot["margin_us"] > 0)
        observations.append(dict(effect=effect, log_sha256=slot["log_sha256"], safe=safe,
                                 peak_delta_us=peak - before, affected=effect in affected,
                                 target_delta_us=max(slot["frames"][f] for f in goal) - before))
    if require_gain and not any(r["affected"] and r["safe"] and r["target_delta_us"] < 0 for r in observations):
        raise ValueError(f"{directory}: no verified improvement on an affected target")
    return (dict(recipe=recipe, moved=moved, effects=affected),
            dict(hex=digest, effects=affected, measurements=observations))


def _measured_choices(members, ref, recipe, controls, users):
    """Recover independently measured placements from sibling multi-effect trials.

    A label belongs to an effect's entire projected placement, never to one
    arbitrary move inside it. Reject shared or incomplete projections and
    require every matched repeat to improve the target and the live peak.
    """
    choices = []
    labels = {s: ref.label_by_key[k] for s, k in ref.key_by_selector.items()}
    prefix = recipe["departure"].get("relocations", [])
    for proposal, evidence in members:
        moveset = proposal["recipe"]["departure"].get("relocations", [])
        if moveset[:len(prefix)] != prefix:
            raise ValueError("different measured relocation parent")
        for effect in proposal["effects"]:
            observed = [m for m in evidence["measurements"] if m["effect"] == effect]
            if not observed or not all(m["safe"] and m["peak_delta_us"] < 0 and m["target_delta_us"] < 0
                                       for m in observed):
                continue
            active = {s for s in proposal["moved"] if effect in users.get(s, ())}
            wanted = {labels[s] for s in active}
            edits = [item for item in moveset[len(prefix):] if wanted.intersection(item["inputs"])]
            included = {name for item in edits for name in item["inputs"]}
            moved = {s: pos for s, pos in proposal["moved"].items() if labels[s] in included}
            if not edits or not active <= moved.keys() or any(users.get(s, set()) - {effect} for s in moved):
                continue
            phase = dict(recipe["departure"], relocations=prefix + edits)
            reduced = dict(recipe, departure=phase)
            reduced.pop("placement_sha256", None)
            gain = -max(m["target_delta_us"] for m in observed)
            margin = lm.QUALIFICATION_LIMIT_US - max(controls[effect]["frames"].values())
            choices.append(dict(recipe=reduced, moved=moved, effects=[effect], effect=effect,
                                utility=math.log1p(gain / margin), source=evidence["hex"],
                                target_gain_us=gain, peak_gain_us=-max(m["peak_delta_us"] for m in observed)))
    return sorted(choices, key=lambda p: p["utility"], reverse=True)


def compose_measured(directories, ref, spec, captures, controls, users, metas, cache, *, best_per_effect=False):
    """Compose siblings only for a new device trial. Prior failures remain visible."""
    incumbent = flash.incumbent_placement(spec["manifest"])
    members = [_component(d, captures, incumbent, controls, users, require_gain=not best_per_effect)
               for d in directories]
    if not members or (len(members) < 2 and not best_per_effect):
        raise ValueError("composition requires at least two measured layouts")
    proposals, evidence = zip(*members, strict=True)
    parent = spec["incumbent_recipe"]
    selected = []
    if best_per_effect:
        base = search.check_incumbent_recipe(ref, parent).resolved
        if base is None:
            raise ValueError("incompatible incumbent")
        for proposal in proposals:
            moves.compose(ref, parent, [proposal], resolved=base)
        choices = _measured_choices(members, ref, parent, controls, users)
        for group in _bundles(choices, len(choices), minimum=2):
            try:
                combined = moves.compose(ref, parent, group, resolved=base)
            except ValueError:
                continue
            selected = [{k: p[k] for k in ("effect", "source", "target_gain_us", "peak_gain_us")} for p in group]
            break
        else:
            raise ValueError("no compatible independently measured improvements")
    else:
        combined = moves.compose(ref, parent, proposals)
    screen([combined], incumbent, controls, metas, cache, learning.fit([]), False, full=True)
    recipe = None
    if combined["eligible"] and combined["score"] > 0:
        recipe = _checked_recipe(ref, spec, incumbent, combined)
    combined.pop("recipe")
    return recipe, dict(baseline_hex=spec["hex_sha256"], components=evidence, selected=selected, requires_hardware=True,
                        proposed=recipe is not None, **combined)


def _bundles(singles, limit, width=64, minimum=3):
    """Bounded beam over noninteracting moves with additive log headroom.

    A candidate cannot reuse an effect or any moved section. Actual recipe
    composition still has to reproduce all addresses and pass replay.
    """
    states = [(0.0, frozenset(), frozenset(), ())]
    for move in singles:
        additions = []
        for score, effects, moved, path in states:
            if (len(path) < limit and effects.isdisjoint(move["effects"])
                    and moved.isdisjoint(move["moved"])):
                additions.append((score + move["utility"], effects.union(move["effects"]),
                                  moved.union(move["moved"]), path + (move,)))
        states = sorted(states + additions, key=lambda state: state[0], reverse=True)[:width]
    for _, _, _, path in states:
        if len(path) >= minimum:
            yield path


def run(args, ref, spec, controls, metas, users, cache, rows, validation, *, captures=()):
    recipe = spec["incumbent_recipe"]
    incumbent = flash.incumbent_placement(spec["manifest"])
    resolved = search.check_incumbent_recipe(ref, recipe).resolved
    if resolved is None:
        raise ValueError("incompatible incumbent")
    predictor = learning.fit(rows)
    trust = (all((validation[k]["improvement_pct"] or 0) >= 30 for k in ("image", "effect"))
             and validation["selection"]["beats_both"])
    coverage, comparisons, candidates = _round(ref, recipe, resolved, incumbent, controls, metas, users,
                                              cache, predictor, trust, rows, args)
    print(f'{len(candidates)} passing target screens', flush=True)
    key = "acquisition" if trust else "score"
    active_count = getattr(args, "active", 0)
    population = getattr(args, "population", 0)
    pool = diverse([p for p in candidates if p["target"]["gain_us"] > 0],
                   args.finalists * 4, lambda p: p["target"][key])
    params = incumbent, controls, metas, cache, predictor, trust
    screen(pool, *params, full=False)
    survivors = [p for p in pool if p["eligible"] and p["score"] > 0]
    finalists = diverse(survivors, args.finalists * 2, lambda p: p["utility"])
    screen(finalists, *params, full=True)
    singles = sorted((p for p in finalists if p["eligible"] and p["score"] > 0),
                     key=lambda p: p["utility"], reverse=True)
    challengers = []
    if active_count:
        probes = active.select(candidates, max(6, active_count * 2), args.seed, screened=False)
        screen(probes, *params, full=True)
        challengers = active.select(probes, active_count, args.seed)
    joint = []
    for i, left in enumerate(singles):
        for right in singles[i + 1:]:
            if len(joint) >= args.finalists:
                break
            try:
                combined = moves.compose(ref, recipe, [left, right], resolved=resolved)
            except ValueError:
                continue
            effect = left["effect"]
            combined.update(effect=effect, placement=features.projected(
                metas[effect].selectors, incumbent | combined["moved"]))
            joint.append(combined)
    if args.bundle:
        for group in _bundles(singles, args.bundle):
            try:
                combined = moves.compose(ref, recipe, group, resolved=resolved)
            except ValueError:
                continue
            effect = group[0]["effect"]
            combined.update(operator="bundle", effect=effect, members=len(group), placement=features.projected(
                metas[effect].selectors, incumbent | combined["moved"]))
            joint.append(combined)
            break
    screen(joint, *params, full=True)
    if population:
        members = [_component(d, captures, incumbent, controls, users, require_gain=False)
                   for d in args.parent or ()]
        for proposal, _ in members:
            moves.compose(ref, recipe, [proposal], resolved=resolved)
        measured = _measured_choices(members, ref, recipe, controls, users)
        seeds = finalists + challengers
        joint.extend(evolution.evolve(ref, recipe, resolved, incumbent, metas, seeds, joint,
                                      lambda batch: screen(batch, *params, full=True),
                                      budget=population, seed=args.seed, measured=measured))
    viable = [p for p in singles + joint if p["eligible"] and p["score"] > 0]
    selected = diverse(viable, args.finalists, lambda p: p["utility"])
    for i, p in enumerate(selected):
        checked = _checked_recipe(ref, spec, incumbent, p, resolved)
        p["path"] = f"trial-{i}.json"
        flash._write_json(args.output_dir / p["path"], checked)

    for i, p in enumerate(challengers):
        p["path"] = f"experiment-{i}.json"
        p["serial"] = controls[p["effect"]]["serial"]
        p["port"] = controls[p["effect"]]["port"]
        checked = _checked_recipe(ref, spec, incumbent, p, resolved)
        flash._write_json(args.output_dir / p["path"], checked)

    def summary(p):
        return {k: v for k, v in p.items() if k != "recipe"}

    return dict(baseline_hex=spec["hex_sha256"], seed=args.seed, requires_hardware=True,
                validated_learning=trust, allocation=args.allocation, coverage=coverage, comparisons=comparisons,
                target_passes=len(candidates), screens=[summary(p) for p in pool],
                experiments=[summary(p) for p in challengers],
                joint=[summary(p) for p in joint], shortlist=[summary(p) for p in selected])
