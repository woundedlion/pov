#!/usr/bin/env python3
# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Reproduce the frozen Phantasm benchmark and audit predeclared search journals.

Run "plan PLAN MANIFEST LOG..." before the searches. Supply fresh journal paths
and a JSON benchmark manifest containing the coverage_revision, the objective
and optionally the allowed seeds.
"lock LOCK PLAN" freezes the first unique packed predictions in round-robin
journal order. "score LOCK" checks that the prediction prefix is intact and
joins later exact events. "historical DIR" replays the saved frame counters.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import itertools
import json
import math
from pathlib import Path
import statistics

from layout_benchmark import gate
import layout_cache as lc
import layout_model as lm
from layout_records import ModelRecord, check_keys, json_digest, workload_id


_FROZEN = {
    "portfolio.json": "03a330d021dd3c8332537c1cafb679cd957961b781d44c8fccadc8a9c7d9e3d4",
    "portfolio-trial.json": "f9cf64ca92f1d42dd145c47c8a006ee1e04a7b13f5817706e21daaca006b8fe4",
    "portfolio.log": "16d0773752e0b61f225164422ff526ab1cef7889d7fabae61a2623dece33e3d5",
    "refinement-audit.csv": "2d5fab075d68ae6b286091824a9161c794874dd85c4fc9d543738614c1236d99",
    "analysis-frames.txt": "e4b6b5fc8337fa343fba1959c7fb2f8732ccfca6b5cef4363e04c94587b18829",
    "headroom-by-frame.csv": "163f169e229a18aa740f4f1ae14ae3cea3bc10f0f4c9a790ce0c888a4463b879",
}
_HISTORICAL_TARGET = dict(spearman=-0.146, tolerance=0.01, top_four_overlap=0, count=15)
_REPLAY_TARGET = dict(floors=46, totals=782, peak_tolerance_us=0.01, score_tolerance=0.0001)
_FORWARD_TARGET = dict(spearman=0.70, top_four_overlap=3)
_STRATA = {"near-limit", "random", "rejected"}


def _sha(data):
    return hashlib.sha256(data).hexdigest()


def _gate(thresholds, observed, passed):
    return dict(thresholds=thresholds, observed=observed, status=gate(passed))


def _ranks(scores):
    """Descending midranks with canonical IDs breaking only the top-four boundary."""
    order = sorted(sorted(scores), key=scores.get, reverse=True)
    ranks = {}
    for _, group in itertools.groupby(order, scores.get):
        ids = list(group)
        midrank = len(ranks) + (len(ids) + 1) / 2
        ranks.update(dict.fromkeys(ids, midrank))
    return order, [ranks[key] for key in sorted(scores)]


def _validate(item, roster):
    if (type(item["admissible"]) is not bool or not item["peaks"]
            or item["peaks"].keys() != roster
            or any(type(x) not in (int, float) or not math.isfinite(x)
                   for x in (item["score"], *item["peaks"].values()))):
        raise ValueError("incomplete or non-finite audit record")


def metrics(predictions, results):
    """Measure control mistakes on all layouts and ranks on exact-admissible layouts."""
    if not predictions or predictions.keys() != results.keys():
        raise ValueError("unpaired predictions and replay results")
    roster = next(iter(predictions.values()))["peaks"].keys()
    estimates, exact, errors = {}, {}, []
    false_accepts = false_rejects = 0
    for key, prediction in predictions.items():
        actual = results[key]
        _validate(prediction, roster)
        _validate(actual, roster)
        if actual["admissible"]:
            estimates[key] = prediction["score"]
            exact[key] = actual["score"]
            false_rejects += not prediction["admissible"]
        elif prediction["admissible"]:
            false_accepts += 1
        errors.extend(abs(prediction["peaks"][w] - actual["peaks"][w]) for w in roster)
    errors.sort()
    p_order, p = _ranks(estimates)
    e_order, e = _ranks(exact)
    rho = statistics.correlation(p, e) if len(set(p)) > 1 and len(set(e)) > 1 else None
    overlap = len(set(p_order[:4]) & set(e_order[:4])) if len(e) >= 4 else None
    return dict(
        count=len(predictions), exact_admissible=len(e), false_accepts=false_accepts,
        false_rejects=false_rejects, spearman=rho, top_four_overlap=overlap,
        top_four_recall=overlap / 4 if overlap is not None else None,
        predicted_order=p_order, exact_order=e_order,
        absolute_peak_error_us={f"p{k}": errors[math.ceil(k * len(errors) / 100) - 1]
                                for k in (50, 95, 100)},
    )


def _historical_ranking(rows):
    estimates, exact = {}, {}
    for row in rows:
        cid = row["candidate"]
        if not row["exact_rank"]:
            continue
        peak = float(row["surrogate_us"])
        pred = estimates.setdefault(cid, dict(score=float(row["surrogate_score"]),
                                              admissible=True, peaks={}))
        pred["admissible"] &= peak <= float(row["limit_us"])
        pred["peaks"][row["workload"]] = peak
        outcome = exact.setdefault(cid, dict(score=float(row["exact_score"]),
                                             admissible=True, peaks={}))
        outcome["peaks"][row["workload"]] = float(row["exact_us"])
    observed = metrics(estimates, exact)
    target = _HISTORICAL_TARGET
    ok = (observed["count"] == target["count"] and observed["spearman"] is not None
          and abs(observed["spearman"] - target["spearman"]) <= target["tolerance"]
          and observed["top_four_overlap"] == target["top_four_overlap"])
    return _gate(_HISTORICAL_TARGET, observed, ok)


def _replay(saved, trial, scores, anchors, counters):
    model = ModelRecord.from_dict(trial["model"])
    frames = {}
    for row in anchors:
        frames.setdefault(workload_id(row["effect"]), []).append(row)
    counts = {}
    for line in counters:
        cid, wid, frame, total, seq, opt, *_ = line.split()
        key = cid, wid, int(frame)
        if key in counts:
            raise ValueError(f"duplicate frame {key}")
        counts[key] = int(total), int(seq), int(opt)
    floors, totals = {}, {}
    max_peak = max_score = 0
    for candidate in saved["candidates"]:
        cid = candidate["candidate_id"]
        headrooms = []
        for wid, windows in frames.items():
            deltas = []
            for win in windows:
                frame = int(win["frame"])
                base, base_seq, _ = counts["incumbent", wid, frame]
                total, seq, floor = counts[cid, wid, frame]
                totals[cid, wid] = totals.get((cid, wid), 0) + total
                if cid == "incumbent":
                    floors[wid] = floors.get(wid, 0) + floor
                deltas.append(lm.FrameRefillDelta(frame, float(win["baseline_us"]), base_seq,
                                                 base - base_seq, seq, total - seq))
            pred = lm.predict_workload_headroom(
                deltas, calibrated=model.calibrated, seq_cost_us=model.sequential_refill_cost_us,
                nonseq_cost_us=model.nonsequential_refill_cost_us,
                untraced_anchor_peak_us=float(windows[0]["untraced_peak_us"]),
            )
            expected = candidate["workload_evaluations"][wid]["predicted_peak_u_us"]
            max_peak = max(max_peak, abs(pred.predicted_peak_u_us - expected))
            headrooms.append(pred.predicted_headroom_us)
        max_score = max(max_score, abs(lm.compute_headroom_value(headrooms) - scores[cid]))
    expected_totals = {(c["candidate_id"], w): n for c in saved["candidates"]
                       for w, n in c["total_refills_by_workload"].items()}
    expected_floors = {w: x["optimal_refills"] for w, x in trial["workload_floors"].items()}
    observed = dict(floors=len(floors), totals=len(totals), floors_match=floors == expected_floors,
                    totals_match=totals == expected_totals, max_peak_error_us=max_peak,
                    max_score_error=max_score)
    ok = (floors == expected_floors and totals == expected_totals
          and len(floors) == _REPLAY_TARGET["floors"] and len(totals) == _REPLAY_TARGET["totals"]
          and len(counts) == 2 * len(totals) and max_peak <= _REPLAY_TARGET["peak_tolerance_us"]
          and max_score <= _REPLAY_TARGET["score_tolerance"])
    return _gate(_REPLAY_TARGET, observed, ok)


def historical(directory: Path, replay: Path | None = None) -> dict:
    """Compare the pinned checkpoint to frame counters from the original or a new replay."""
    gates = dict(historical_ranking=_gate(_HISTORICAL_TARGET, None, None),
                 historical_replay=_gate(_REPLAY_TARGET, None, None))
    report = dict(schema=1, config_digest=json_digest(_FROZEN), gates=gates,
                  evidence={}, directory=str(directory), replay=str(replay or directory))
    files = {}
    for name, expected in _FROZEN.items():
        source = (replay or directory) if name == "analysis-frames.txt" else directory
        path = source / name
        if path.is_file():
            data = path.read_bytes()
            report["evidence"][name] = _sha(data)
            if report["evidence"][name] == expected or (replay and name == "analysis-frames.txt"):
                files[name] = data
    if "refinement-audit.csv" in files:
        gates["historical_ranking"] = _historical_ranking(
            csv.DictReader(io.StringIO(files["refinement-audit.csv"].decode())))
    if files.keys() != _FROZEN.keys():
        report["missing_or_changed"] = sorted(_FROZEN.keys() - files.keys())
        return report
    scores = {}
    for line in files["portfolio.log"].decode().splitlines():
        fields = line.split()
        if len(fields) >= 3 and fields[1] in ("True", "False"):
            scores[fields[0]] = float(fields[2])
    try:
        gates["historical_replay"] = _replay(
            json.loads(files["portfolio.json"]), json.loads(files["portfolio-trial.json"]),
            scores, csv.DictReader(io.StringIO(files["headroom-by-frame.csv"].decode())),
            files["analysis-frames.txt"].decode().splitlines(),
        )
    except (KeyError, ValueError) as exc:
        gates["historical_replay"] = _gate(_REPLAY_TARGET, dict(error=str(exc)), False)
    return report


def _freeze(path, record):
    """Create a single-use evidence file and digest its canonical content."""
    encoded = json.dumps(dict(record, digest=json_digest(record)), sort_keys=True, allow_nan=False, indent=2)
    with path.open("x", encoding="utf-8") as stream:
        stream.write(encoded + "\n")


def _load(path, kind):
    record = lc.read_json(path)
    digest = record.pop("digest")
    if record.get("schema") != 1 or record.get("kind") != kind or digest != json_digest(record):
        raise ValueError(f"{kind} changed or invalid")
    return record


def plan(path: Path, manifest: Path, logs: list[Path], count: int = 100):
    """Declare a fixed-size blind sample before any journal receives results."""
    paths = [file.resolve() for file in logs]
    if count < 100 or not paths or len(set(paths)) != len(paths):
        raise ValueError("declare at least 100 proposals and distinct journals")
    if any(file.exists() or file == path.resolve() for file in paths):
        raise ValueError("audit journals must be fresh")
    config = lc.read_json(manifest)
    check_keys(config, {"objective", "coverage_revision", "seeds"}, "benchmark manifest keys")
    if config["objective"] not in lm.OBJECTIVES or not config["coverage_revision"]:
        raise ValueError("invalid objective or coverage revision")
    _freeze(path, dict(schema=1, kind="plan", count=count, config=config,
                       manifest=str(manifest.resolve()), logs=list(map(str, paths))))


def _journal(path, config):
    pending, done, eligible, seen = set(), {}, [], set()
    shortlist = None
    identity = None
    with Path(path).open("rb") as stream:
        for line in stream:
            if not line.endswith(b"\n"):
                break
            row = json.loads(line)
            event = row["event"]
            stamp = (row["search_key"], row["seed"])
            if (row["schema"] != 1 or row["coverage_revision"] != config["coverage_revision"]
                    or row["objective"] != config["objective"] or not stamp[0]):
                raise ValueError(f"journal identity mismatch in {path}")
            if event == "start":
                if identity is not None:
                    raise ValueError(f"unexpected replacement run in {path}")
                if "seeds" in config and row["seed"] not in config["seeds"]:
                    raise ValueError(f"undeclared seed in {path}")
                identity = stamp
            if identity != stamp:
                raise ValueError(f"unexpected search configuration in {path}")
            if event == "proposal":
                cid = row["proposal_id"]
                if cid in pending:
                    raise ValueError(f"duplicate prediction {cid}")
                pending.add(cid)
                key = row["canonical_key"]
                if key and key not in seen and row.get("estimated") and row.get("sampling"):
                    eligible.append(row)
                seen.add(key)
            elif event in ("complete", "rejected"):
                cid = row["proposal_id"]
                if cid in done or (event == "complete" and cid not in pending):
                    raise ValueError(f"duplicate or unpaired outcome {cid}")
                done[cid] = row
            elif event == "shortlist":
                shortlist = set(row["proposal_ids"])
                if any(done.get(cid, {}).get("event") != "complete" for cid in shortlist):
                    raise ValueError("shortlist includes an unchecked proposal")
    return eligible, done, shortlist


def _sample(protocol):
    if json_digest(lc.read_json(Path(protocol["manifest"]))) != json_digest(protocol["config"]):
        raise ValueError("benchmark manifest changed")
    journals = [_journal(path, protocol["config"]) for path in protocol["logs"]]
    sample = {}
    for group in itertools.zip_longest(*(rows for rows, _, _ in journals)):
        for index, row in enumerate(group):
            if row is None:
                if journals[index][2] is None:
                    raise ValueError(f"incomplete journal: {protocol['logs'][index]}")
                continue
            sample.setdefault(row["canonical_key"], dict(journal=index, prediction=row))
            if len(sample) == protocol["count"]:
                return sample, journals
    raise ValueError(f"incomplete sample, only {len(sample)} unique packed predictions")


def lock(path: Path, plan_path: Path):
    """Freeze the first unique predictions without consulting exact replay values."""
    protocol = _load(plan_path, "plan")
    sample, _ = _sample(protocol)
    starts, strata = set(), set()
    for item in sample.values():
        row = item["prediction"]
        starts.add((row["seed"], row["start_id"]))
        if row["sampling"] != "rejected" or not row["estimated"]["admissible"]:
            strata.add(row["sampling"])
    if len(starts) < 5 or not _STRATA <= strata:
        raise ValueError("need five starts, including random, near-limit and rejected predictions")
    _freeze(path, dict(schema=1, kind="lock", plan=str(plan_path.resolve()),
                       protocol_digest=json_digest(protocol), sample=sample))


def score(lock_path: Path) -> dict:
    """Join locked predictions with a single exact result per sampled layout."""
    frozen = _load(lock_path, "lock")
    protocol = _load(Path(frozen["plan"]), "plan")
    if json_digest(protocol) != frozen["protocol_digest"]:
        raise ValueError("plan changed after lock")
    sample, journals = _sample(protocol)
    if json_digest(sample) != json_digest(frozen["sample"]):
        raise ValueError("journal predictions differ from lock")
    report = dict(schema=1, config_digest=json_digest(protocol["config"]),
                  evidence=dict(lock=str(lock_path.resolve()), lock_digest=json_digest(frozen),
                                logs=protocol["logs"]),
                  gates=dict(corrected_ranking=_gate(_FORWARD_TARGET, None, None)))
    estimates, raw, results, promoted = {}, {}, {}, []
    for key, item in sample.items():
        row = item["prediction"]
        estimates[key] = row["estimated"]
        if row.get("raw_estimated"):
            raw[key] = row["raw_estimated"]
        _, completed, shortlist = journals[item["journal"]]
        if shortlist is not None and row["proposal_id"] in shortlist:
            promoted.append(key)
        outcome = completed.get(row["proposal_id"])
        if outcome and outcome["event"] == "complete":
            results[key] = outcome["exact"]
    report["missing_exact"] = sorted(sample.keys() - results.keys())
    if report["missing_exact"]:
        return report
    report["raw"] = metrics(raw, results) if raw.keys() == sample.keys() else None
    corrected = metrics(estimates, results)
    report["promotion"] = None
    if all(shortlist is not None for _, _, shortlist in journals):
        top = corrected["exact_order"][:4]
        report["promotion"] = dict(
            sampled_shortlisted=len(promoted),
            inadmissible=sum(not results[cid]["admissible"] for cid in promoted),
            exact_winner_retained=top[0] in promoted if top else None,
            top_four_recall=len(set(top) & set(promoted)) / 4 if len(top) == 4 else None,
        )
    rho, overlap = corrected["spearman"], corrected["top_four_overlap"]
    passed = None if rho is None or overlap is None else (
        rho >= _FORWARD_TARGET["spearman"] and overlap >= _FORWARD_TARGET["top_four_overlap"])
    report["gates"]["corrected_ranking"] = _gate(_FORWARD_TARGET, corrected, passed)
    return report


def main(argv=None):
    """Return nonzero if required evidence is absent, changed or below threshold."""
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_subparsers(dest="action", required=True)
    prepare = actions.add_parser("plan")
    prepare.add_argument("plan", type=Path)
    prepare.add_argument("manifest", type=Path)
    prepare.add_argument("logs", type=Path, nargs="+")
    prepare.add_argument("--count", type=int, default=100)
    freeze = actions.add_parser("lock")
    freeze.add_argument("lock", type=Path)
    freeze.add_argument("plan", type=Path)
    forward = actions.add_parser("score")
    forward.add_argument("lock", type=Path)
    history = actions.add_parser("historical")
    history.add_argument("directory", type=Path)
    history.add_argument("--replay", type=Path, help="directory holding fresh analysis-frames.txt")
    for command in (history, forward):
        command.add_argument("--output", type=Path)
    args = parser.parse_args(argv)
    try:
        if args.action == "plan":
            plan(args.plan, args.manifest, args.logs, args.count)
            return 0
        if args.action == "lock":
            lock(args.lock, args.plan)
            return 0
        report = (score(args.lock) if args.action == "score"
                  else historical(args.directory, args.replay))
        output = json.dumps(report, allow_nan=False, indent=2)
        if args.output:
            with args.output.open("x", encoding="utf-8") as stream:
                stream.write(output + "\n")
        else:
            print(output)
        return int(any(gate["status"] != "pass" for gate in report["gates"].values()))
    except (OSError, ValueError, KeyError, TypeError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    raise SystemExit(main())
