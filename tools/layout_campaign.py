# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Run an offline, repeatable learning and search pass on verified hardware captures."""

import argparse
import math
import sqlite3
import subprocess
import time
from collections import Counter, defaultdict
from pathlib import Path
from statistics import mean

import flash_layout as flash
import hot_layout as hl
import layout_active as active
import layout_audit
import layout_experiments as experiments
import layout_features as features
import layout_learning as learning
import layout_model as lm
import layout_native as native
import layout_neighborhood as neighborhood
import layout_peaks as peaks
import layout_rank as rank
import layout_records as lr
import layout_replay as replay
import layout_search as ls

#: Search input keys that a campaign has an option for or does not use.
UNUSED_SEARCH_KEYS = {"objective", "seeds", "budgets", "min_gain_us", "shortlist_size", "policy_version",
                      "coverage_revision"}

#: Results that a run never overwrites.
RESULT_FILES = PORTFOLIO, COMPOSITION, COMBINED = "portfolio.json", "composition.json", "combined.json"


def trace_queue(captures, metas, within_us=0):
    """Union of observed peaks including tied counterexamples on rejected images."""
    missing = defaultdict(set)
    for row in captures:
        if row["segment"] == 0 and row["effect"] in metas:
            effect = row["effect"]
            traced = {w.frame for w in metas[effect].windows}
            missing[effect].update(lr.peak_frames(row["frames"], within_us) - traced)
    return {e: sorted(frames) for e, frames in sorted(missing.items()) if frames}


def reference_slots(captures, baseline, incumbent, effects, control_dirs=(), *, refining=False):
    sweeps = [slot for slot in captures if slot["hex"] == baseline and slot["kind"] == "full"]
    if control_dirs:
        directories = {path.resolve() for path in control_dirs}
        chosen = [slot for slot in sweeps if Path(slot["log_path"]).resolve().parent in directories]
        if chosen or not refining:
            sweeps = chosen
    controls = {}
    for slot in sweeps:
        if slot["placement"] != incumbent or not peaks.healthy(slot):
            raise ValueError("unhealthy control or mismatched control placement")
        effect = slot["effect"]
        if effect in controls and slot["frames"] != controls[effect]["frames"]:
            raise ValueError("ambiguous control, choose one sweep with --control-dir")
        controls[effect] = slot
    if set(controls) != set(effects):
        raise ValueError("control roster mismatch")
    return controls


def control_users(users, placement):
    """Key each trace selector's effects by its name in the control placement.

    Spellings of one stub merge. A flash name the control cannot resolve is kept as is.
    """
    resolve = replay.selector_resolver(placement)
    keyed = defaultdict(set)
    for name, effects in users.items():
        if lr.is_itcm(name):
            continue
        try:
            name = resolve(name)
        except ValueError:
            pass
        keyed[name] |= effects
    return keyed


def _moved_users(users, incumbent, placement):
    """Selectors whose span differs between two links. An unresolvable name counts as moved."""
    resolve = replay.selector_resolver(placement)
    moved = set()
    for name in users:
        try:
            if incumbent[name] == placement[resolve(name)]:
                continue
        except (KeyError, ValueError):
            pass
        moved.add(name)
    return moved


def measurements(captures, controls, metas, users, cache):
    """Join by physical effect layout and frame number. Keep failures as negative evidence.

    `users` is keyed by the control's selector names, as `control_users` returns it.
    """
    groups = defaultdict(list)
    diagnostics = Counter()
    for slot in captures:
        control = controls.get(slot["effect"])
        if control is None or slot["log_sha256"] == control["log_sha256"]:
            continue
        if any(control[k] != slot[k] for k in peaks.WORKLOAD_KEYS):
            diagnostics["condition_mismatch"] += 1
            continue
        groups[slot["effect"]].append(slot)

    rows, stationary = [], []
    for effect, slots in groups.items():
        control, meta = controls[effect], metas[effect]
        incumbent, frames = control["placement"], control["frames"]
        before = features.projected(meta.selectors, incumbent)
        by_layout = defaultdict(list)
        for slot in slots:
            try:
                signature = features.projected(meta.selectors, slot["placement"])
            except ValueError:
                diagnostics["unresolved_trace"] += 1
                continue
            if signature == before:
                diagnostics["stationary_slots"] += 1
                stationary.extend(abs(frames[i] - slot["frames"][i]) for i in frames.keys() & slot["frames"].keys())
            else:
                by_layout[signature].append(slot)
        if not by_layout:
            continue
        layouts = [incumbent] + [group[0]["placement"] for group in by_layout.values()]
        results = cache.compare(meta, layouts)
        peak, goal = max(frames.values()), lr.peak_frames(frames)
        for index, (signature, group) in enumerate(by_layout.items()):
            for slot in group:
                observed = slot["frames"]
                moved = _moved_users(users, incumbent, slot["placement"])
                private = all(users[name] <= {effect} for name in moved)
                eligible = peaks.healthy(slot) and max(observed.values()) <= peak and goal <= observed.keys()
                failure = not peaks.healthy(slot) or max(observed.values()) > lm.regression_ceiling_us(peak)
                for frame in results.keys() & frames.keys() & observed.keys():
                    x = results[frame][index]
                    rows.append(dict(hex=slot["hex"], effect=effect, frame=frame, placement=signature,
                                     log_sha256=slot["log_sha256"], features=x, replay_gain_us=x["replay_gain_us"],
                                     actual_gain_us=frames[frame] - observed[frame], eligible=eligible,
                                     allowance_failure=failure, target=frame in goal,
                                     private=private, serial=slot["serial"],
                                     campaign=learning.campaign_key(slot["kind"], slot["serial"], slot["predecessor"])))
    return rows, dict(diagnostics, stationary_frames=len(stationary),
                      stationary_mae_us=mean(stationary) if stationary else None,
                      stationary_max_us=max(stationary, default=None))


def refine(spec, captures, directory, control_dirs=()):
    """Start from a measured whole layout only if it beat the previous control."""
    base = spec["manifest"]
    image = flash.load_json(directory / "manifest.json")
    recipe = flash.load_json(directory / "recipe.json")
    if image["playlist"] != base["playlist"] or image["gates"] != base["gates"]:
        raise ValueError("different gate or playlist configuration")
    placement = lm.incumbent_placement(image)
    candidates = {slot["hex"] for slot in captures
                  if slot["kind"] == "full" and slot["placement"] == placement}
    if len(candidates) != 1:
        raise ValueError("expected one measured image at the refinement placement")
    candidate, = candidates
    before = reference_slots(captures, spec["hex_sha256"], lm.incumbent_placement(base),
                             base["playlist"], control_dirs, refining=True)
    after = reference_slots(captures, candidate, placement, base["playlist"], control_dirs, refining=True)
    score = 0.0
    for effect in before:
        if any(before[effect][k] != after[effect][k] for k in (*peaks.SLOT_KEYS, "serial")):
            raise ValueError(f"refinement conditions changed on {effect}")
        a = max(before[effect]["frames"].values())
        b = max(after[effect]["frames"].values())
        if b > lm.regression_ceiling_us(a):
            raise ValueError(f"refinement regression on {effect}")
        score += math.log((lm.QUALIFICATION_LIMIT_US - b) / (lm.QUALIFICATION_LIMIT_US - a))
    if score <= 0:
        raise ValueError("refinement needs measured improvement")
    if recipe.get("placement_sha256") != layout_audit.placement_digest(image):
        raise ValueError("refinement recipe placement mismatch")
    refined = dict(spec, manifest=image, incumbent_recipe=recipe, hex_sha256=candidate)
    flash.require_recipe_stub_group(refined)
    return refined, score


def run(args):
    started = time.monotonic()
    out = flash.guard_output_path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    spec = flash.load_json(args.input)
    lr.check_keys(spec, flash.PROBE_SEARCH_KEYS - UNUSED_SEARCH_KEYS, "campaign input keys")
    flash.require_no_quarantine(spec, "a campaign")
    flash.require_recipe_stub_group(spec)
    spec["manifest"] = flash.load_manifest(spec["manifest"])
    compiler = spec.get("compiler", hl.DEFAULT_COMPILER)
    tools = hl.Toolchain.beside(compiler)
    if (args.limit or args.combine) and any((out / p).exists() for p in RESULT_FILES):
        raise ValueError("use a fresh output directory to preserve prior portfolios")
    if args.scan or args.records:
        experiments.scan(args.db, args.scan, compiler, records=args.records)
    baseline = spec["hex_sha256"]
    group = experiments.compatibility_for(args.db, baseline)
    captures = [slot for slot in experiments.captures(args.db) if slot["compatibility"] == group]
    score = 0.0
    images = {baseline}
    if args.refine:
        spec, score = refine(spec, captures, args.refine, args.control_dir)
        baseline = spec["hex_sha256"]
        images.add(baseline)
    incumbent = lm.incumbent_placement(spec["manifest"])
    if args.control_dir:
        swept = {Path(slot["log_path"]).resolve().parent for slot in captures
                 if slot["kind"] == "full" and slot["hex"] in images}
        if unmatched := [str(path) for path in args.control_dir if path.resolve() not in swept]:
            raise ValueError(f"no archived full sweep of a control image in --control-dir {', '.join(unmatched)}")
    controls = reference_slots(captures, baseline, incumbent, spec["manifest"]["playlist"],
                              args.control_dir, refining=bool(args.refine))
    source = flash.load_json(args.traces)["workloads"] if args.traces else spec["workloads"]
    workloads = flash.parse_search_workloads(source)
    if any(w.warmup_lines or w.warmup_runs or w.warmup_path or w.is_transition for w in workloads):
        raise ValueError("campaign needs standalone cold traces")
    evidence, users = neighborhood.private_evidence(workloads, args.trace_cache or out / "compact")
    users = control_users(users, incumbent)
    metas = {w.effect: evidence[w.workload_id] for w in workloads}
    if set(metas) != set(controls) or len(metas) != len(workloads):
        raise ValueError("expected one trace per control effect")
    missing = trace_queue(captures, metas, args.within_us)
    flash.write_json(out / "trace_queue.json", missing)
    current = trace_queue(controls.values(), metas)
    program = None
    if args.trace_elf:
        program = replay.BranchProgram.load(args.trace_elf, flash.load_json(args.trace_manifest), tools)
    model = lr.ModelRecord.from_dict(spec["model"])
    margin = ls.effective_margin(model, flash.spec_margin(spec)) or 0.0
    fetch_stalls = args.fetch_stalls
    cache = features.FeatureCache(args.cache or out / "features.sqlite", model, program, args.workers,
                                  fetch_stalls=fetch_stalls, prefetch_bytes=args.prefetch_bytes)
    rows, diagnostics = measurements(captures, controls, metas, users, cache)
    if args.spacing_study:
        import layout_spacing

        protocol = flash.load_json(args.spacing_study)
        study = layout_spacing.study(rows, captures, controls, metas, protocol)
        flash.write_json(out / "spacing.json", dict(baseline_hex=baseline, **study))
    risk = peaks.estimate(captures, controls, metas, args.audit_hex or ())
    flash.write_json(out / "peak_risk.json", risk)
    validation = learning.evaluate(rows, args.seed, args.batch)
    if args.active or args.audit_hex or fetch_stalls:
        ranking = rank.evaluate(rows, seed=args.seed, budget=args.batch, holdout=args.audit_hex or ())
        if fetch_stalls:
            ranking["prefetch_bytes"] = cache.fetch_config.prefetch_bytes
        ranking["coverage"] = active.coverage(rows, captures, incumbent)
        flash.write_json(out / "ranking.json", ranking)
    report = dict(baseline_hex=baseline, measured_seed_score_gain=score, compatibility=group, slots=len(captures), frames=sum(
        len(r["frames"]) for r in captures), trace_windows=sum(len(m.windows) for m in metas.values()),
        missing_control=current, missing_observed=missing, feature_version=cache.version, rows=len(rows),
        images=len({r["hex"] for r in rows}), diagnostics=diagnostics, validation=validation,
        stationary_peaks=risk["leave_one_image_out"])
    report["validation_seconds"] = time.monotonic() - started
    if fetch_stalls:
        report["experimental_fetch_stalls"] = True
        report["prefetch_bytes"] = cache.fetch_config.prefetch_bytes
    flash.write_json(out / "validation.json", report)
    print(f'{len(rows)} measured comparisons, {len(current)} missing control effects', flush=True)
    if args.audit_hex or args.limit or args.combine:
        import layout_portfolio

    if args.audit_hex:
        audits = [layout_portfolio.audit_capture(h, captures, controls, users, metas, cache, margin)
                  for h in args.audit_hex]
        pairs = flash.load_json(args.repeat_pairs) if args.repeat_pairs else {}
        if not isinstance(pairs, dict) or pairs.keys() - set(args.audit_hex):
            raise ValueError("expected repeat pairs keyed by audited image")
        repeats = [peaks.repeat_plan(captures, controls, h, forecasts=risk["forecasts"],
                                     pairs=pairs.get(h, ()), min_pairs=args.min_pairs) for h in args.audit_hex]
        flash.write_json(out / "repeats.json", repeats)
        batch = learning.evaluate_batch(rows, args.audit_hex)
        flash.write_json(out / "audits.json", dict(baseline_hex=baseline, audits=audits, held_out=batch))
    if args.limit or args.combine:
        ref = flash.load_reference(spec, tools, incumbent)
    if args.combine:
        recipe, comparison = layout_portfolio.compose_measured(
            args.combine, ref, spec, captures, controls, users, metas, cache, margin,
            best_per_effect=args.best_per_effect)
        flash.write_json(out / COMPOSITION, comparison)
        if recipe is None:
            raise ValueError(f"combined trial failed replay, see {COMPOSITION}")
        flash.write_json(out / COMBINED, recipe)
    if args.limit:
        result = layout_portfolio.run(args, ref, spec, controls, metas, users, cache, margin, rows, validation,
                                      captures=captures)
        for trial in result["shortlist"]:
            trial["stationary_rechecks"] = peaks.rechecks(risk["forecasts"], trial["effects"])
        result["search_seconds"] = time.monotonic() - started - report["validation_seconds"]
        if args.active:
            plan = active.plan(result, controls, args.seed)
            flash.write_json(out / "hardware.json", plan)
            if args.spacing_study:
                forecasts = layout_spacing.forecasts(result["experiments"], controls, metas,
                                                     study["records"]["discovery"])
                flash.write_json(out / "spacing_forecasts.json",
                                  dict(baseline_hex=baseline, schedule_sha256=plan["schedule_sha256"],
                                       diagnostic_only=True, discovery=protocol["discovery"], forecasts=forecasts))
        flash.write_json(out / PORTFOLIO, result)


_PORTFOLIO_DEFAULTS = dict(budget=8, max_effects=4, finalists=4, allocation="benchmark", history=(), repeats=32)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True, help="Shipping search input JSON")
    parser.add_argument("--db", type=Path, required=True, help="SQLite database of verified captures")
    parser.add_argument("--output-dir", type=Path, required=True, help="Directory for reports and trial recipes")
    parser.add_argument("--trace-cache", type=Path, help="Compact traces (default <output-dir>/compact)")
    parser.add_argument("--cache", type=Path, help="Feature database (default <output-dir>/features.sqlite)")
    parser.add_argument("--refine", type=Path,
                        help="Use an improved recipe and manifest directory as control (default input image)")
    parser.add_argument("--traces", type=Path, help="Trace index JSON (default workloads from --input)")
    parser.add_argument("--trace-elf", type=Path, help="Original trace ELF for optional branch predictions")
    parser.add_argument("--trace-manifest", type=Path, help="Manifest JSON paired with --trace-elf")
    for option, description in (
        ("scan", experiments.SCAN_HELP),
        ("records", "Import trusted image records from this JSON file"),
        ("control-dir", "Select full control sweeps from this directory (default archived sweeps)"),
    ):
        parser.add_argument("--" + option, type=Path, action="append", default=[], help=f"{description} (repeatable)")
    for option, default, description in (
        ("seed", 7, "Random seed for validation and proposals"),
        ("workers", 3, "Parallel replay workers"),
        ("within-us", 0, "Queue untraced frames within this many microseconds of each measured peak"),
        ("batch", 1, "Placements each selector may choose per comparison group"),
        ("limit", 0, "Proposals per effect for exact screening, 0 disables search"),
    ):
        parser.add_argument("--" + option, type=int, default=default, help=f"{description} (default %(default)s)")
    for option, description in (
        ("budget", "Target replays per effect in each allocation schedule"),
        ("max-effects", "Maximum effects touched by one proposed move"),
        ("finalists", "Maximum trial recipes in the shortlist"),
    ):
        default = _PORTFOLIO_DEFAULTS[option.replace("-", "_")]
        parser.add_argument("--" + option, type=int, help=f"{description} (default {default}, requires --limit)")
    parser.add_argument("--repeats", type=int,
                        help="Schedules averaged by --allocation benchmark "
                             f"(default {_PORTFOLIO_DEFAULTS['repeats']}, requires --limit)")
    parser.add_argument("--effect", action="append",
                        help="Target effect (repeatable, defaults to all effects, requires --limit)")
    parser.add_argument("--bundle", type=int, default=0,
                        help="Combine up to N disjoint finalists, in addition to pair trials")
    parser.add_argument("--scout", type=int, default=0,
                        help="Sample up to N single moves and N pairs before the exact --limit screen")
    parser.add_argument("--active", type=int, default=0, metavar="N",
                        help="Export up to N replay-screened hardware challengers per effect")
    parser.add_argument("--prefetch-moves", action="store_true",
                        help="Reserve search slots for forward reuse between successive flash misses")
    parser.add_argument("--prefetch-bytes", type=int, choices=(0, 128, 256, 1024),
                        help="Simulated FlexSPI forward read size in bytes "
                             f"(default {native.FetchConfig.prefetch_bytes}, 0 disables prefetch)")
    parser.add_argument("--fetch-stalls", action="store_true",
                        help="Compare experimental flash stalls and prioritize them in --scout and --active")
    parser.add_argument("--adaptive-scout", action="store_true",
                        help="Split the scout budget between broad and adaptive contiguous samples")
    parser.add_argument("--population", type=int, default=0, metavar="N",
                        help="Screen up to N additional evolutionary joint proposals")
    parser.add_argument("--parent", type=Path, action="append",
                        help="Verified measured sibling to seed evolution (repeatable)")
    parser.add_argument("--spacing-study", type=Path,
                        help="Compare function spacing on discovery and followup lists of measured HEX digests")
    parser.add_argument("--repeat-pairs", type=Path,
                        help="JSON mapping audited HEX to pairs of control and trial log digests")
    parser.add_argument("--min-pairs", type=int, help="Repeat pairs per audited image (default 3)")
    parser.add_argument("--scout-parts", type=int, choices=(1, 2, 4, 8, 16),
                        help="Split the 16384-run --scout budget into this many contiguous samples per target "
                             "(default 4, not used with --adaptive-scout)")
    parser.add_argument("--audit-hex", action="append",
                        help="Replay an imported image and hold out all audited images together for validation")
    parser.add_argument("--best-per-effect", action="store_true",
                        help="Recombine disjoint improvements from the supplied measured siblings")
    parser.add_argument("--combine", type=Path, action="append",
                        help="Measured sibling recipe directory with a linked HEX and manifest")
    parser.add_argument("--allocation", choices=("benchmark", "adaptive", "fixed"),
                        help=f"Target replay allocation (default {_PORTFOLIO_DEFAULTS['allocation']}, requires --limit)")
    parser.add_argument("--history", type=Path, action="append",
                        help="Prior portfolio.json with the same control "
                             "(repeatable, requires --limit, not used with --allocation fixed)")
    args = parser.parse_args()
    unused = ["--" + name.replace("_", "-") for name in ("effect", *_PORTFOLIO_DEFAULTS)
              if getattr(args, name) is not None]
    if unused and not args.limit:
        parser.error(f"{', '.join(unused)} requires --limit")
    if args.repeats is not None and args.allocation not in (None, "benchmark"):
        parser.error("--repeats requires --allocation benchmark")
    if args.history and args.allocation == "fixed":
        parser.error("--history requires --allocation benchmark or adaptive")
    if args.min_pairs is not None and not args.audit_hex:
        parser.error("--min-pairs requires --audit-hex")
    if args.scout_parts is not None and (args.adaptive_scout or not args.scout):
        parser.error("--scout-parts requires --scout without --adaptive-scout")
    for name, default in dict(_PORTFOLIO_DEFAULTS, min_pairs=3, scout_parts=4).items():
        if getattr(args, name) is None:
            setattr(args, name, default)
    if bool(args.trace_elf) != bool(args.trace_manifest):
        parser.error("supply both original trace ELF and manifest for branch predictions")
    if args.prefetch_bytes is not None and not args.fetch_stalls:
        parser.error("--prefetch-bytes requires --fetch-stalls")
    if args.prefetch_bytes is None:
        args.prefetch_bytes = native.FetchConfig.prefetch_bytes
    if args.prefetch_moves and not (args.fetch_stalls and args.prefetch_bytes and args.limit):
        parser.error("--prefetch-moves requires --fetch-stalls, enabled prefetch and --limit")
    if args.fetch_stalls and not args.trace_elf:
        parser.error("--fetch-stalls requires --trace-elf and --trace-manifest")
    if args.adaptive_scout and not args.scout:
        parser.error("--adaptive-scout requires --scout")
    if args.parent and not args.population:
        parser.error("--parent requires --population")
    if (args.population or args.active) and not args.limit:
        parser.error("--active and --population require --limit")
    if args.repeat_pairs and not args.audit_hex:
        parser.error("--repeat-pairs requires --audit-hex")
    if min(args.population, args.active) < 0 or args.min_pairs < 1:
        parser.error("invalid experiment budget")
    if args.best_per_effect and not args.combine:
        parser.error("--best-per-effect requires --combine")
    if args.bundle and (not args.limit or args.bundle < 3):
        parser.error("--bundle requires --limit and at least three moves")
    if args.scout and not 0 < args.limit <= args.scout:
        parser.error("--scout requires 0 < --limit <= --scout")
    if args.limit < 0 or args.within_us < 0 or min(args.workers, args.budget, args.max_effects, args.repeats,
                                                 args.finalists, args.batch) < 1:
        parser.error("invalid campaign budget")
    if args.trace_elf and not native.enabled():
        parser.error(f"--trace-elf requires {native.LIBRARY_ENV} to name a compatible shared library")
    try:
        run(args)
    except (OSError, LookupError, RuntimeError, ValueError, TypeError, hl.LayoutError,
            subprocess.CalledProcessError, sqlite3.Error) as exc:
        parser.exit(2, f"layout_campaign failed: {exc}\n")


if __name__ == "__main__":
    main()
