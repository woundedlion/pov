# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Append-only search journal with separate predictions and exact replay results."""

from __future__ import annotations

from collections.abc import Iterator
import json
import shutil
from pathlib import Path
from time import monotonic, perf_counter
from typing import Any

from layout_cache import digest
from layout_model import rank_candidates
from layout_records import SearchDefaults


def _resident_bytes():
    """Current resident bytes for this process and its children when observable."""
    try:
        import psutil
    except ImportError:
        return None
    try:
        process = psutil.Process()
        return sum(p.memory_info().rss for p in [process, *process.children(recursive=True)])
    except (OSError, psutil.Error):
        return None


def journal_rows(path: Path) -> Iterator[dict[str, Any]]:
    """Yield the rows of every run, ignoring an interrupted final append."""
    with Path(path).open("rb") as stream:
        for line in stream:
            if not line.endswith(b"\n"):
                break
            row = json.loads(line)
            if row["schema"] != 1:
                raise ValueError(f"unknown candidate journal schema in {path}")
            yield row


def read_events(path: Path) -> list[dict]:
    """Read the most recent run."""
    rows = []
    for row in journal_rows(path):
        if row["event"] == "start":
            rows.clear()
        rows.append(row)
    return rows


def _trim_partial_record(path: Path) -> None:
    with path.open("r+b") as stream:
        for line in stream:
            if not line.endswith(b"\n"):
                stream.truncate(stream.tell() - len(line))


def restore_journal(cached: Path, path: Path) -> None:
    """Restore cached search events without discarding earlier runs at the destination."""
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(cached, path)
        return
    rows = read_events(cached)
    _trim_partial_record(path)
    if rows != read_events(path):
        with path.open("ab") as stream:
            for row in rows:
                stream.write(json.dumps(row, separators=(",", ":")).encode("utf-8") + b"\n")


class CandidateLog:
    """Single-writer journal keyed by frozen search configuration and proposal ID."""

    def __init__(self, path: Path | None, search_key: str, seed: int, coverage_revision: str,
                 *, rebuild=False, objective=SearchDefaults.objective, started_at=None,
                 quarantined_workloads=(), minimum_margin_us=None, required_assumptions=()):
        """Resume matching evidence or begin a new run without discarding older records."""
        self.path = Path(path) if path is not None else None
        self.started_at = perf_counter()
        self.identity = dict(schema=1, search_key=search_key, seed=seed,
                             coverage_revision=coverage_revision, objective=objective)
        self.quarantined = tuple(quarantined_workloads)
        self.minimum_margin_us = minimum_margin_us
        self.required_assumptions = tuple(required_assumptions)
        self.reference = None
        self.proposals = {}
        self.results = {}
        self.offset = 0.0 if started_at is None else monotonic() - started_at
        self.sampled_at = None
        if self.path is None:
            return
        self.path.parent.mkdir(parents=True, exist_ok=True)
        rows = []
        if self.path.exists():
            _trim_partial_record(self.path)
            if not rebuild:
                rows = read_events(self.path)
        if not rows or any(rows[0].get(k) != v for k, v in self.identity.items()):
            self.event("start")
            return
        for row in rows:
            if row["event"] == "proposal":
                self.proposals[row["proposal_id"]] = row
            if row["event"] in ("complete", "rejected"):
                self.results[row["proposal_id"]] = row
        self.offset += rows[-1]["elapsed_s"]
        self.event("resume")

    def event(self, stage, **metrics):
        """Append one checkpoint or operator summary with cumulative wall time."""
        if self.path is None:
            return None
        row = dict(metrics, **self.identity, event=stage,
                   elapsed_s=self.offset + perf_counter() - self.started_at)
        if self.sampled_at is None or row["elapsed_s"] - self.sampled_at >= 1:
            row["resident_bytes"] = _resident_bytes()
            self.sampled_at = row["elapsed_s"]
        record = json.dumps(row, allow_nan=False, separators=(",", ":"))
        with self.path.open("ab") as stream:
            stream.write(record.encode("utf-8") + b"\n")
        return row

    def proposal_id(self, coloring, parent_id, operator, attempt):
        """Identify unscored proposals independently of rejection and completion order."""
        return digest((self.identity, parent_id, operator, attempt, coloring))

    def unfinished_id(self, parent_id, operator, canonical_key):
        """Return the first proposal of this packed recipe and lineage without an outcome."""
        wanted = parent_id, operator, digest(canonical_key)
        return next((cid for cid, row in self.proposals.items() if cid not in self.results
                     and (row["parent_id"], row["operator"], row["canonical_key"]) == wanted), None)

    def propose(self, cid, parent_id, operator, canonical_key, estimated=None, **metrics):
        """Persist the pre-replay estimates and immutable packing identity."""
        if self.path is None:
            return
        key = digest(canonical_key) if canonical_key is not None else None
        if cid in self.proposals:
            saved = self.proposals[cid]
            if saved["canonical_key"] != key:
                raise ValueError(f"proposal {cid} changed packed recipe during resume")
            if (saved["parent_id"], saved["operator"]) != (parent_id, operator):
                raise ValueError(f"proposal {cid} changed lineage during resume")
            return
        self.proposals[cid] = self.event(
            "proposal", proposal_id=cid, parent_id=parent_id, operator=operator,
            canonical_key=key, estimated=estimated, **metrics,
        )

    def reject(self, cid, reason, **metrics):
        """Record an unscorable proposal with its rejection reason."""
        if self.path is None:
            return
        if cid not in self.proposals:
            raise ValueError(f"unknown proposal {cid}")
        if cid in self.results:
            if self.results[cid].get("reason") != reason:
                raise ValueError(f"conflicting disposition for {cid}")
            return
        self.results[cid] = self.event("rejected", proposal_id=cid, reason=reason, **metrics)

    def complete(self, cid, scored, *, predictions=None, windows=None, limits=None, **metrics):
        """Record exact replay once, measuring improvement against a scored parent only."""
        if self.path is None:
            return
        if cid == "reference":
            self.reference = scored.layout
        if self.reference is None:
            raise ValueError("record the reference before scoring proposals")
        if scored.candidate_id != cid:
            raise ValueError("replay candidate ID does not match proposal")
        if cid in self.results:
            if self.results[cid]["event"] != "complete":
                raise ValueError(f"conflicting disposition for {cid}")
            return
        proposal = self.proposals[cid]
        if proposal["canonical_key"] != digest(scored.resolved.canonical_key):
            raise ValueError(f"replay for {cid} used a different packed recipe")
        objective = self.identity["objective"]
        pool = [self.reference] if cid == "reference" else [self.reference, scored.layout]
        report = rank_candidates(
            pool, objective=objective, quarantined_workloads=self.quarantined,
            minimum_margin_us=self.minimum_margin_us, required_assumptions=self.required_assumptions,
        )
        ranked = next((x for x in report.ranked if x.candidate_id == scored.candidate_id), None)
        peaks = dict(ranked.workload_u_us) if ranked else {}
        score = ranked.objective_pair(objective)[0] if ranked else None
        exact_windows = {
            wid: {str(frame): value for frame, value in zip(
                windows[wid], prediction.frame_predictions_us, strict=True
            )} for wid, prediction in (predictions or {}).items() if wid in (windows or {})
        }
        estimates = (proposal["estimated"] or {}).get("windows", {})
        residuals = {
            wid: {frame: value - estimates[wid][frame] for frame, value in frames.items()
                  if frame in estimates.get(wid, {})}
            for wid, frames in exact_windows.items()
        }
        control_peaks = {
            wid: predictions[wid].predicted_peak_u_us if wid in (predictions or {}) else peak
            for wid, peak in peaks.items()
        }
        exact = dict(
            score=score, peaks=peaks, windows=exact_windows,
            refills=dict(scored.total_refills_by_workload),
            window_refills={
                wid: {str(d.frame): dict(sequential=d.candidate_seq_refills,
                                         nonsequential=d.candidate_nonseq_refills)
                      for d in getattr(ev, "window_deltas", ())}
                for wid, ev in scored.layout.workload_evaluations.items()
            },
            admissible=bool(ranked and ranked.selectable),
            worst_margin_us=ranked.worst_margin_us if ranked else None,
            limiting_workload=ranked.limiting_workload if ranked else None,
            reasons=(ranked.inadmissible_reasons if ranked
                     else report.exploratory_reasons.get(cid, (report.status,))),
            held=bool(ranked and ranked.held_for_direct_measurement),
            slack={wid: limits[wid] - peak for wid, peak in control_peaks.items() if wid in (limits or {})},
        )
        parent = self.results.get(proposal["parent_id"], {}).get("exact", {})
        gain = score - parent["score"] if score is not None and parent.get("score") is not None else None
        seconds = self.offset + perf_counter() - self.started_at - proposal["elapsed_s"]
        self.results[cid] = self.event(
            "complete", proposal_id=cid, exact=exact, residuals_us=residuals,
            exact_gain=gain, exact_gain_per_s=gain / seconds if seconds > 0 and gain is not None else None,
            replay_s=seconds, exact_layouts_per_s=1 / seconds if seconds > 0 else None, **metrics,
        )
