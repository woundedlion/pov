#!/usr/bin/env python3
# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Paired Stage 4 ablations on one frozen flash_layout.py search input.

Run with --input search.json --output-dir NEW_DIRECTORY. Supplying --pilot
adds a separate warm-start arm. Install psutil to qualify aggregate RSS.
The search input may include trace_acquisition_s and hardware_s for reporting.
The campaign sets the seeds, shortlist size and time limit of every trial, so an
input that gives another value for one of them is an error.
"""

from __future__ import annotations

import argparse
import importlib.metadata
import itertools
import math
import os
from pathlib import Path
import platform
import shutil
import signal
import statistics
import subprocess
import sys
import time
from typing import Any

import hot_layout as hl
import layout_cache as lc
import layout_compact
import layout_model as lm
import layout_native
from layout_records import SearchDefaults
import layout_search as ls

CAMPAIGN_CODE = sorted({
    "flash_layout.py", "hot_layout.py", "armv7m_emulator.py", "armv7m_trace.py", "elf32.py",
    "cpp_roster.py", "teensy_gate.py", "qualify_phantasm.py",
    "parse_phantasm_profile.py", "parse_profile.py",
    *ls.SEARCH_CODE, *(p.name for p in lc.TOOLS_DIR.glob("layout_*.py")),
})

VARIANTS = ("local", *ls.SEARCH_VARIANTS)
DEFAULT_VARIANTS = ("local", "seed", "lahc", "global", "global-lahc", "lns-lahc",
                    "legacy", "population", "population-global")
COMPARISONS = (("seed", "lahc"), ("seed", "global"), ("lahc", "global-lahc"),
               ("global", "global-lahc"), ("global-lahc", "lns-lahc"),
               ("lns-lahc", "legacy"), ("local", "population"),
               ("legacy", "population"), ("population", "population-global"),
               ("population", "population-exact"), ("population-global", "population-global-exact"))
SEEDS = (1, 2, 3, 4, 5)
TIME_LIMIT = 600
SEARCH_TIME_LIMIT = TIME_LIMIT - 60
SHORTLIST_SIZE = 4
RSS_LIMIT = 6_000_000_000
PILOT_SCORE = 417.421175
PILOT_TOLERANCE = 0.0001
PILOT_MIN_SEEDS = 3
PILOT_EXCESS_REFILLS = 20_295
PILOT_FILE = "774a71a76719abd1847ccc1789d66e2cc4109e7ce54d91a81f814f9ed969a5b9"
FROZEN_MANIFEST = "6a62c853b45f5994dcc97778724cc1d3b85a201babadea9de32a67e472112c29"
FROZEN_CORPUS = "932f55f44291487876cb39ae5fd6b4bd6753d1e78ae44f7607b7c088e3ca3664"
FROZEN_FLOORS = "0ebaa741fbab38cde431bd47cd50bbfae4b445711f18e592cf4581786d9d2d14"
DIVERSITY_TARGET = dict(starts=4, distinct_exact=16, median_distance=0.25)
Record = dict[str, Any]


def schedule(variants: tuple[str, ...]) -> list[tuple[int, str]]:
    """Alternate paired arm order across independent seeds."""
    return [(seed, arm) for seed in SEEDS for arm in (variants if seed % 2 else variants[::-1])]


def gate(value: bool | None) -> str:
    """Convert missing observations to unverified gates."""
    return "unverified" if value is None else ("pass" if value else "fail")


def diversity(rows: list[Record]) -> Record:
    """Measure exact packed descendants on one fixed selector set."""
    by_id = {r["proposal_id"]: r for r in rows if r["event"] == "proposal"}
    starts = {r["start_id"] for r in by_id.values() if r.get("start_id") is not None}
    packed = {}
    for row in rows:
        if row["event"] == "complete" and row.get("exact"):
            p = by_id.get(row["proposal_id"])
            if p and p.get("canonical_key") and p.get("active_colors"):
                packed.setdefault(p["canonical_key"], p)
    descendants = {p.get("start_id") for p in packed.values()} - {None}
    keys = {(p.get("active_keys_digest"), len(p["active_colors"])) for p in packed.values()}
    distance = None
    if len(keys) == 1 and next(iter(keys))[0] and len(packed) > 1:
        colors = [p["active_colors"] for p in packed.values()]
        distance = statistics.median(
            sum(x != y for x, y in zip(a, b, strict=True)) / len(a)
            for a, b in itertools.combinations(colors, 2)
        )
    return {
        "distinct_exact": len(packed), "starts": len(starts),
        "represented": len(descendants), "median_distance": distance,
        "thresholds": DIVERSITY_TARGET,
        "status": gate(None if not by_id else len(starts) >= DIVERSITY_TARGET["starts"] and starts == descendants
                       and len(packed) >= DIVERSITY_TARGET["distinct_exact"]
                       and distance is not None and distance >= DIVERSITY_TARGET["median_distance"]),
    }


def attribution(rows: list[Record], target: float | None) -> Record:
    """Recover first-batch progress, predeclared target time and fallback evidence."""
    proposals = {r["proposal_id"]: r for r in rows if r["event"] == "proposal"}
    scores = []
    for event in rows:
        if event["event"] != "complete":
            continue
        exact = event.get("exact") or {}
        if event["proposal_id"] in ls.BASELINES:
            continue
        if exact.get("admissible") and exact.get("score") is not None:
            p = proposals.get(event["proposal_id"], {})
            batch = (p.get("batch", 0), p.get("surrogate_revision", 0))
            scores.append((batch, float(exact["score"]), event["elapsed_s"]))
    first_batch = min(((p.get("batch", 0), p.get("surrogate_revision", 0))
                       for key, p in proposals.items() if key not in ls.BASELINES),
                      default=None)
    return {
        "first_pass_score": max((s for b, s, _ in scores if b == first_batch), default=None),
        "target_s": min((t for _, s, t in scores if target is not None and s >= target),
                        default=None),
        "journal_gate": gate(any(r["event"] == "complete" for r in rows) if rows else None),
        "graph_s": next((r["duration_s"] for r in rows if r["event"] == "graph"), None),
        "cp_s": sum(r["duration_s"] for r in rows if r["event"] == "cp_sat"),
        "fallbacks": [r["fallback_reason"] for r in rows if r.get("fallback_reason")],
        "elite_supplied": any(p.get("origin", p.get("operator")) == "elite" for p in proposals.values()),
        "diversity": diversity(rows),
    }


def compare(control: list[Record], trial: list[Record]) -> Record:
    """Compare paired exact scores and time to a common, predeclared objective."""
    a, b = ({r["seed"]: r for r in arm} for arm in (control, trial))
    pairs = []
    wins = losses = ties = failed = 0
    for seed in SEEDS:
        left, right = a.get(seed), b.get(seed)
        if not left or not right:
            continue
        if left["failure"] or right["failure"]:
            failed += 1
            continue
        pairs.append((left, right))
        old, new = ((r["score"], r.get("min_headroom_us")) for r in (left, right))
        wins += new > old
        ties += new == old
        losses += new < old
    complete = all(seed in a and seed in b for seed in SEEDS)
    fraction = None
    faster = False
    if len(pairs) == len(SEEDS) and all(
        r.get("target_s") is not None and r["target_s"] > 0 for pair in pairs for r in pair
    ):
        old, new = (statistics.median(p[i]["target_s"] for p in pairs) for i in (0, 1))
        fraction = new / old
        faster = (fraction <= 0.9 and statistics.median(r["score"] for _, r in pairs)
                  >= statistics.median(l["score"] for l, _ in pairs))
    proven = wins > len(SEEDS) // 2 or faster
    # A solve that settles on its seed is evidence, not a fallback.
    if any(set(r.get("fallbacks") or ()) - {"equal_to_seed"} or r.get("journal_gate", "pass") != "pass"
           for r in (*a.values(), *b.values())):
        proven = None
    return {"wins": wins, "ties": ties, "losses": losses, "failed_pairs": failed,
            "median_target_time_ratio": fraction, "retain": gate(proven if complete else None)}


def summarize(runs: list[Record], variants: tuple[str, ...]) -> Record:
    """Produce per-arm distributions, component decisions and the blind pilot gate."""
    arms = {v: [r for r in runs if r["variant"] == v and r["cache"] == "warm"]
            for v in variants}
    summary = {}
    for v, arm in arms.items():
        values = [r["score"] for r in arm if not r["failure"]]
        summary[v] = {"completed": len(arm), "failures": len(arm) - len(values),
                      "median_score": statistics.median(values) if values else None,
                      "worst_score": min(values, default=None)}
        summary[v]["budgets"] = gate(
            False if any(r.get("memory_gate") == "fail" or r["failure"] for r in arm)
            else True if len(arm) == len(SEEDS) and all(r.get("memory_gate") == "pass" for r in arm)
            else None)
        for key in ("elapsed_s", "peak_rss", "first_pass_score"):
            samples = [r[key] for r in arm if r.get(key) is not None]
            summary[v]["median_" + key] = statistics.median(samples) if samples else None
            worst = min if key == "first_pass_score" else max
            summary[v]["worst_" + key] = worst(samples, default=None)
    paired = {f"{b} vs {a}": compare(arms[a], arms[b]) for a, b in COMPARISONS
              if a in arms and b in arms}
    blind = arms.get("population", [])
    eligible = {r["seed"] for r in blind if not r["failure"] and r["historical"]
                and not r["elite_supplied"] and r["score"] >= PILOT_SCORE - PILOT_TOLERANCE}
    frozen = (len(blind) == len(SEEDS) and {r["seed"] for r in blind} == set(SEEDS)
              and all(r.get("historical") and r.get("journal_gate", "pass") == "pass" for r in blind))
    return {"summary": summary, "comparisons": paired,
            "rediscovery": {"score": PILOT_SCORE, "tolerance": PILOT_TOLERANCE, "required": PILOT_MIN_SEEDS,
                            "seeds": sorted(eligible),
                            "status": gate(len(eligible) >= PILOT_MIN_SEEDS if frozen else None)}}


def write(path: Path, contents: Record) -> None:
    """Publish a report atomically between runs."""
    lc.write_json_atomic(path, contents, allow_nan=False)


def package_version(name: str) -> str | None:
    """Capture installed optional backend versions."""
    try:
        return importlib.metadata.version(name)
    except importlib.metadata.PackageNotFoundError:
        return None


def pilot_identity(path: Path, manifest: Record) -> Record:
    """Recover the Schema 2 packed recipe identity independently of display labels."""
    selectors = {hl.input_digest(name): name
                 for name in lm.placement_from_manifest(manifest)}
    recipe = lc.read_json(path)
    if not all(info[0] in selectors for info in recipe["inputs"].values()):
        raise ValueError("pilot and image manifest have incompatible inputs")
    key = (2,) + tuple(tuple(
        (0, value) if isinstance(value, int) else (1, selectors[recipe["inputs"][value][0]])
        for value in recipe["zones"][name]
    ) for name in hl.ZONES)
    return {"file_sha256": PILOT_FILE, "canonical_key": lc.digest(key)}


def freeze(spec: Record, args: argparse.Namespace, variants: tuple[str, ...]) -> tuple[Record, list[Record]]:
    """Bind trace bytes, workload controls, image inputs and worker settings."""
    inputs = {}
    frames = {}
    workloads = []
    for raw in spec["workloads"]:
        item = dict(raw)
        for key in ("trace_path", "trace", "warmup_path"):
            if isinstance(item.get(key), str):
                path = Path(item[key]).resolve()
                item[key] = inputs[str(path)] = lc.file_digest(path)
        workloads.append(item)
        if raw.get("trace_path") and raw.get("trace") is None:
            compact = layout_compact.ensure_compact_trace(Path(raw["trace_path"]), args.output_dir / "compact")
            numbers = [w.frame for w in compact.windows]
        else:
            trace = raw.get("trace", {})
            if isinstance(trace, str):
                trace = lc.read_json_object(Path(trace))
            numbers = [w["frame"] for w in (trace or {}).get("windows", ())]
        if raw.get("warmup_path"):
            layout_compact.ensure_compact_trace(Path(raw["warmup_path"]), args.output_dir / "compact")
        if raw["workload_id"] in frames:
            raise ValueError("duplicate workload in benchmark")
        frames[raw["workload_id"]] = {
            "frames": numbers,
            "warmup_digest": lc.digest([item.get("warmup_path"), item.get("warmup_runs"),
                                        item.get("warmup_lines")]),
        }
    native = layout_native.library_path()
    for value in (spec.get("elf"), spec.get("map"), args.pilot):
        if value:
            path = Path(value).resolve()
            inputs[str(path)] = lc.file_digest(path)
    if spec.get("map"):
        # The reference reads its section alignments from the objects that the map names.
        sections, _ = hl.parse_map(Path(spec["map"]).read_text(encoding="utf-8", errors="replace"))
        for name in {s.origin.path for s in hl.flash_sections(sections)}:
            path = Path(spec["root"], name).resolve()
            inputs[str(path)] = lc.file_digest(path)
    if native:
        inputs[str(Path(native).resolve())] = lc.file_digest(Path(native))
    if args.pilot and inputs[str(args.pilot.resolve())] != PILOT_FILE:
        raise ValueError("pilot must be the frozen test0 recipe")
    return {
        "schema": 1, "search_spec": spec, "digests": inputs, "frames": frames,
        "workloads_digest": lc.digest(workloads), "variants": variants, "seeds": SEEDS,
        "workers": 8, "cp_s": 120, "cp_solver_s": 115,  # leaves room for the solver to stop
        "time_s": TIME_LIMIT, "search_time_s": SEARCH_TIME_LIMIT, "rss_bytes": RSS_LIMIT,
        "cold_graph_limit_s": 15, "target_score": args.target_score,
        "episodes": SearchDefaults.max_episodes_per_window, "padding": SearchDefaults.max_added_padding_bytes,
        "cache": "cold seed then paired warm graphs", "indexed": args.indexed_replay,
        "python": platform.python_version(), "machine": platform.node(),
        "platform": platform.platform(), "ortools": package_version("ortools"),
        "psutil": package_version("psutil"), "native": native,
        "code": lc.code_digest(CAMPAIGN_CODE),
        "pilot": pilot_identity(args.pilot, spec["manifest"]) if args.pilot else None,
    }, workloads


def measure(command: list[str], path: Path) -> Record:
    """Time one isolated process tree and bound its wall clock, including startup."""
    try:
        import psutil
    except ImportError:
        psutil = None
    samples = []
    invalid = False
    started = time.monotonic()
    timed_out = False
    with path.open("wb") as log, subprocess.Popen(
        command, stdout=log, stderr=subprocess.STDOUT, start_new_session=os.name != "nt"
    ) as process:
        try:
            while process.poll() is None:
                if psutil:
                    try:
                        root = psutil.Process(process.pid)
                        rss = root.memory_info().rss
                        for child in root.children(recursive=True):
                            try:
                                rss += child.memory_info().rss
                            except psutil.NoSuchProcess:
                                pass
                        samples.append((time.monotonic() - started, rss))
                    except psutil.NoSuchProcess:
                        pass
                    except psutil.AccessDenied:
                        invalid = True
                remaining = TIME_LIMIT - (time.monotonic() - started)
                if remaining <= 0:
                    timed_out = True
                    break
                try:
                    process.wait(timeout=min(remaining, 0.4))
                except subprocess.TimeoutExpired:
                    continue
        finally:
            if process.poll() is None:
                if os.name == "nt":
                    subprocess.run(["taskkill", "/T", "/F", "/PID", str(process.pid)],
                                   stdout=log, stderr=log, check=False)
                else:
                    os.killpg(process.pid, signal.SIGKILL)
                process.wait()
    elapsed = time.monotonic() - started
    write(path.with_suffix(".rss.json"), {"time_s_and_rss_bytes": samples})
    peak = max((rss for _, rss in samples), default=None)
    times = [0.0, *(t for t, _ in samples), elapsed]
    if any(b - a > 1 for a, b in itertools.pairwise(times)):
        invalid = True
    return {"returncode": process.returncode, "elapsed_s": elapsed,
            "timeout": timed_out or elapsed >= TIME_LIMIT, "peak_rss": None if invalid else peak}


def result(directory: Path, data: Record, workloads: list[Record], spec: Record) -> None:
    """Accept only a checked, admissible shortlist winner on the frozen roster."""
    report = lc.read_json(directory / lc.SEARCH_REPORT)
    trial = lc.read_json(directory / lc.TRIAL_RECORD)
    checks = trial["static_checks"]
    data["shortlist"] = report["shortlist_ids"]
    data["shortlist_gate"] = gate(len(data["shortlist"]) == SHORTLIST_SIZE)
    data["historical"] = (
        lc.digest(spec.get("manifest")) == FROZEN_MANIFEST
        and lc.digest([workloads, trial["model"], spec.get("incumbent_recipe"),
                   spec.get("hex_sha256"), trial["parent_layout_sha256"]]) == FROZEN_CORPUS
        and lc.digest({k: v["optimal_refills"] for k, v in trial["workload_floors"].items()})
        == FROZEN_FLOORS
    )
    data["trg_hits"] = checks.get("trg_hits")
    data["trg_misses"] = checks.get("trg_misses")
    if not data["shortlist"]:
        data["failure"] = "empty shortlist"
        return
    if data["cache"] == "warm" and data["variant"] != "local" and not data["trg_hits"]:
        data["failure"] = "warm graph unavailable"
        return
    winner = data["shortlist"][0]
    rows = report["ranking"]["ranked"]
    best = next(row for row in rows if row["candidate_id"] == winner)
    peaks = best["workload_u_us"]
    if (not best["admissible"] or best["held_for_direct_measurement"]
            or not peaks or set(peaks) != {w["workload_id"] for w in workloads}
            or trial["seeds"] != [data["seed"]]):
        data["failure"] = "unchecked or incomplete shortlist"
        return
    opportunities = checks.get("frontier", {}).get("opportunities", {}).get(winner, {})
    gap = None
    if set(peaks) == set(opportunities):
        gap = sum(w["aggregate_gap_refills"] for w in opportunities.values())
    data.update(score=lm.compute_headroom_value([lm.QUALIFICATION_LIMIT_US - v for v in peaks.values()]),
                min_headroom_us=lm.QUALIFICATION_LIMIT_US - max(peaks.values()),
                winner=winner, peaks=peaks, excess_refills=gap,
                delta_to_pilot_refills=(gap - PILOT_EXCESS_REFILLS
                                        if gap is not None and data["historical"] else None),
                solver_version=trial["solver_version"])


def run(args: argparse.Namespace, manifest: Record, workloads: list[Record],
        variant: str, seed: int, cache: str) -> Record:
    """Run Stage 4 without reusing any candidate, search result or checkpoint."""
    from layout_telemetry import read_events

    out = args.output_dir
    directory = out / f"{cache}-{seed}-{variant}"
    directory.mkdir()
    if (out / "compact").is_dir():
        shutil.copytree(out / "compact", lc.StageCache(directory / "cache").compact_traces, copy_function=os.link)
    graph = out / "cold-1-seed" / "cache" / "trg"
    if cache == "warm" and graph.is_dir():
        shutil.copytree(graph, directory / "cache" / "trg", copy_function=os.link)
    log = directory / lc.CANDIDATE_LOG
    command = [
        sys.executable, str(lc.TOOLS_DIR / "flash_layout.py"), "search",
        "--input", str(out / "input.json"), "--output-dir", str(directory),
        "--solver", "local" if variant == "local" else "cpsat",
        "--search-variant", {"local": "legacy", "pilot": "population"}.get(variant, variant),
        "--candidate-log", str(log), "--seeds", str(seed),
        "--workers", str(manifest["workers"]), "--cpsat-time-limit-s", str(manifest["cp_solver_s"]),
        "--max-added-padding-bytes", str(manifest["padding"]),
        "--max-episodes-per-window", str(manifest["episodes"]),
    ]
    if args.indexed_replay:
        command.append("--indexed-replay")
    if variant == "pilot":
        command.extend(["--elite-recipe", str(args.pilot)])
    data = {"variant": variant, "seed": seed, "cache": cache, "failure": None,
            "directory": directory.name, "historical": False, "command": command}
    data.update(measure(command, directory / "search.log"))
    data.update(attribution(read_events(log) if log.exists() else [], args.target_score))
    data["memory_gate"] = gate(data["peak_rss"] < RSS_LIMIT if data["peak_rss"] else None)
    if cache == "cold":
        data["cold_graph_gate"] = gate(
            data["graph_s"] < manifest["cold_graph_limit_s"] if data["graph_s"] is not None else None
        )
    data["time_gate"] = gate(not data["timeout"])
    data["cp_gate"] = gate(data["cp_s"] <= manifest["cp_s"]
                           if data["journal_gate"] == "pass" else None)
    if data["timeout"]:
        data["failure"] = "timeout"
    elif data["cp_s"] > manifest["cp_s"]:
        data["failure"] = "CP-SAT budget exceeded"
    elif data["returncode"]:
        data["failure"] = "search error"
    elif variant == "pilot" and not data["elite_supplied"]:
        data["failure"] = "pilot rejected or absent"
    else:
        try:
            result(directory, data, workloads, manifest["search_spec"])
        except (OSError, KeyError, ValueError, StopIteration) as exc:
            data["failure"] = f"invalid result {lc.error_message(exc)}"
    return data


def main(argv: list[str] | None = None) -> int:
    """Freeze a new campaign and publish cumulative evidence after each search."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True, help="flash_layout.py search input")
    parser.add_argument("--output-dir", type=Path, required=True, help="new campaign directory")
    parser.add_argument("--pilot", type=Path, help="separate permitted test0 warm-start arm")
    parser.add_argument("--target-score", type=float, help="predeclared time-to-score threshold")
    parser.add_argument("--indexed-replay", action="store_true",
                        help="Reuse ordered set indexes across compact replay moves in every arm")
    parser.add_argument("--variants", choices=VARIANTS, nargs="+", default=DEFAULT_VARIANTS,
                        help="search arms to compare (default: all but the exact population arms)")
    args = parser.parse_args(argv)
    variants = tuple(args.variants) + (("pilot",) if args.pilot else ())
    if len(set(variants)) != len(variants):
        parser.error("duplicate search arm")
    if args.target_score is not None and not math.isfinite(args.target_score):
        parser.error("target must be finite")
    if layout_native.library_path() and not layout_native.enabled():
        parser.error(f"{layout_native.LIBRARY_ENV} does not name a compatible library")
    out = args.output_dir
    created = False
    try:
        spec = lc.read_json_object(args.input)
        if not spec.get("workloads") or spec.get("objective", SearchDefaults.objective) != "headroom_value":
            parser.error("paired campaign requires workloads and the log-headroom objective")
        if isinstance(spec.get("manifest"), str):
            spec["manifest"] = lc.read_json_object(Path(spec["manifest"]))
        budgets = spec.get("budgets", {})
        if not isinstance(budgets, dict):
            parser.error("budgets must be an object")
        if "max_steps_per_seed" in budgets:
            parser.error("the cold seed search does not support budgets.max_steps_per_seed")
        for name, given, fixed in (("shortlist_size", spec.get("shortlist_size"), SHORTLIST_SIZE),
                                   ("budgets.time_limit_s", budgets.get("time_limit_s"), SEARCH_TIME_LIMIT),
                                   ("seeds", spec.get("seeds"), list(SEEDS))):
            if given not in (None, fixed):
                parser.error(f"the campaign sets {name} to {fixed}, but the input gives {given}")
        spec["shortlist_size"] = SHORTLIST_SIZE
        spec["budgets"] = {**budgets, "time_limit_s": SEARCH_TIME_LIMIT}
        spec["budgets"].setdefault("max_candidates", 17)
        out.mkdir(parents=True, exist_ok=False)
        created = True
        manifest, workloads = freeze(spec, args, variants)
    except (OSError, KeyError, TypeError, ValueError, hl.LayoutError) as exc:
        if created:
            try:
                shutil.rmtree(out)
            except OSError as cleanup:
                parser.error(f"{lc.error_message(exc)}; failed to clean up {out}: {cleanup}")
        parser.error(lc.error_message(exc))
    write(out / "input.json", spec)
    write(out / "manifest.json", manifest)
    files = [Path(p) for p in manifest["digests"]] + [out / "input.json", out / "manifest.json"]
    files.extend(lc.TOOLS_DIR / name for name in CAMPAIGN_CODE)
    # Every trial hard-links these, which updates their change time.
    linked = list((out / "compact").glob("*"))

    def stamps():
        """Detect replacement or modification of frozen inputs between trials."""
        return ([lc.file_version(p) for p in files],
                [(st.st_ino, st.st_size, st.st_mtime_ns) for st in map(Path.stat, linked)])

    versions = stamps()
    runs = []
    for seed, variant, cache in [(1, "seed", "cold"), *((s, v, "warm") for s, v in schedule(variants))]:
        print(f"{cache} graph, seed {seed}, {variant}", flush=True)
        runs.append(run(args, manifest, workloads, variant, seed, cache))
        if versions != stamps():
            raise ValueError("frozen inputs changed during campaign")
        if cache == "cold":
            linked.extend((out / "cold-1-seed" / "cache" / "trg").rglob("*"))
            versions = stamps()
        write(out / "report.json", {
            "schema": 1, "manifest_digest": lc.digest(manifest), "runs": runs,
            "trace_acquisition_s": spec.get("trace_acquisition_s"),
            "hardware_s": spec.get("hardware_s"),
            **summarize(runs, variants),
        })
    return int(any(r["failure"] for r in runs))


if __name__ == "__main__":
    raise SystemExit(main())
