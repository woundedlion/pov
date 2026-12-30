# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Calibrate focused early-exit captures and compare measured target frames.

Run profile_one.sh twice on one board with the same pinned image and effect.
Keep one slot complete and use --screen-through N for the other. Save
each wrapper transcript beside its log as NAME.run.log. Pass those logs as
--continuous and --screen. Use --plan instead of --screen for a speed estimate.
To measure a different layout, supply its prefix as --candidate. Every comparison
rechecks the calibration and upload receipts.
"""

import argparse
import json
from pathlib import Path
import re

from hot_layout import LayoutError, phantasm_playlist
import layout_cache as lc
import layout_model as lm
from layout_records import FIRST_LIVE_FRAME, SHIPPING_RPM, is_commit, is_sha256
from parse_phantasm_profile import (
    DISPLAY_WINDOW_US, FRAME, PROVENANCE, SCREEN_MARKER, SELECTION, raw_payload, receipt_path,
    require_continuous_capture,
)
from qualify_phantasm import BUILD, require, verify_upload

ROOT = Path(__file__).resolve().parents[1]
MAX_ERROR_US = 100
TARGET_SPEEDUP = 5


def read_capture(path, roster, *, prefix):
    """Verify one boot-selected slot, retaining the complete ordered timing series."""
    body = path.read_text(encoding="utf-8")
    payload = raw_payload(body)
    fields = dict(PROVENANCE.findall(body))
    source = fields.get("source_sha", "")
    image = fields.get("phantasm_hex_sha256", "")
    require(is_commit(source) and is_sha256(image),
            f"{path}: missing image provenance")
    if not prefix:
        require_continuous_capture(body, path)

    index = None
    builds = 0
    times = {}
    for line in payload.splitlines():
        if line.startswith("profile selected "):
            row = SELECTION.fullmatch(line)
            require(index is None and row and int(row[1]) < len(roster)
                    and int(row[4]) == len(roster) and int(row[5]) == SHIPPING_RPM,
                    f"{path}: invalid selection")
            index = int(row[1])
        elif line.startswith("build idx="):
            row = BUILD.fullmatch(line)
            require(row and index is not None and int(row[1]) == (index + builds) % len(roster),
                    f"{path}: unexpected build")
            _, build, window, budget, margin = map(int, row.groups())
            require(0 < build <= window and budget - window == margin > 0,
                    f"{path}: invalid setup margin")
            builds += 1
        elif line.startswith("ft "):
            row = FRAME.fullmatch(line)
            require(builds == 1 and row and int(row[2]) == len(times) + FIRST_LIVE_FRAME,
                    f"{path}: missing or unexpected live frame")
            require(0 < int(row[1]) <= DISPLAY_WINDOW_US, f"{path}: spill or invalid draw")
            times[int(row[2])] = int(row[1])
        elif line.startswith("overrun"):
            require(line == "overrun 0", f"{path}: DMA overrun")
    require(builds == (1 if prefix else 2) and times, f"{path}: incomplete or extended capture")
    through = len(times) + 1
    if prefix:
        require(payload.startswith(f"{SCREEN_MARKER}through={through}\n") and body.count(SCREEN_MARKER) == 1,
                f"{path}: missing or incorrect screen marker")
    upload = verify_upload(path, body, source, image)
    receipt = receipt_path(path).read_text(encoding="utf-8")
    elapsed = re.findall(r"^profile_one: elapsed_us=(\d+)$", receipt, re.M)
    require(len(elapsed) <= 1, f"{path}: duplicate elapsed time")
    wall_us = int(elapsed[0]) if elapsed else None
    if wall_us is not None:
        require(wall_us > (len(times) - 1) * DISPLAY_WINDOW_US, f"{path}: invalid elapsed time")
    return dict(upload, effect=roster[index], through=through, wall_us=wall_us), times


def plan(continuous, roster, *, targets=()):
    """Estimate speed from the recorded staging and upload cost plus scheduled playback."""
    full, times = read_capture(continuous, roster, prefix=False)
    frames = sorted(set(targets) or {max(times, key=times.get)})
    require(all(f in times for f in frames), "Target outside continuous capture")
    wall = full["wall_us"]
    require(wall is not None, "Planning needs a timed profile_one.sh receipt")
    fixed = max(0, wall - len(times) * DISPLAY_WINDOW_US)
    draws = max(0, (wall // TARGET_SPEEDUP - fixed) // DISPLAY_WINDOW_US)
    through = frames[-1] if frames[-1] < full["through"] else None
    estimate = wall / (fixed + (through - 1) * DISPLAY_WINDOW_US) if through else 1.0
    return dict(screening_only=True, continuous=full, through=through, estimated_speedup=estimate,
                target_speedup=TARGET_SPEEDUP, last_frame_at_goal=draws + 1 if draws else None,
                within_budget=[f for f in frames if f <= draws + 1],
                outside_budget=[f for f in frames if f > draws + 1])


def compare(continuous, screen, roster, *, targets=(), candidate=None):
    """Require p95 and every requested target to pass the same-board timing tolerance."""
    full, reference = read_capture(continuous, roster, prefix=False)
    prefix, measured = read_capture(screen, roster, prefix=True)
    require(all(full[k] == prefix[k] for k in ("serial", "effect", "image", "source")),
            "Calibration needs the same board, effect, source and image")
    require(prefix["through"] < full["through"], "Screen must end before the complete slot")
    frames = sorted(set(targets) or {prefix["through"]})
    require(all(f in measured for f in frames), "Target outside measured prefix")
    errors = {f: abs(t - reference[f]) for f, t in measured.items()}
    p95 = lm.percentile(errors.values(), 0.95)
    worst_target = max(errors[f] for f in frames)
    calibrated = max(p95, worst_target) <= MAX_ERROR_US
    speedup = (full["wall_us"] / prefix["wall_us"]
               if full["wall_us"] and prefix["wall_us"] else None)
    report = dict(screening_only=True, continuous=full, screen=prefix, calibrated=calibrated,
                  limit_us=MAX_ERROR_US, p95_abs_error_us=p95, max_abs_error_us=max(errors.values()),
                  target_errors_us={f: errors[f] for f in frames},
                  unobserved_frames=len(reference) - len(measured), wall_speedup=speedup,
                  met_speed_target=speedup is not None and speedup >= TARGET_SPEEDUP)
    if candidate and calibrated:
        trial, times = read_capture(candidate, roster, prefix=True)
        require(all(trial[k] == prefix[k] for k in ("serial", "effect", "through", "source")),
                "Candidate needs the calibrated board, effect, prefix and source")
        require(trial["image"]["hex"] != prefix["image"]["hex"], "Candidate repeats control HEX")
        report.update(candidate=trial, targets=[
            dict(frame=f, old_us=measured[f], new_us=times[f], delta_us=times[f] - measured[f])
            for f in frames])
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--continuous", type=Path, required=True)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--screen", type=Path)
    action.add_argument("--plan", action="store_true", help="Estimate the cutoff for 5x faster screening")
    parser.add_argument("--candidate", type=Path)
    parser.add_argument("--frames", type=int, nargs="+", default=(),
                        help="Live targets, defaulting to the final screen frame or the full peak for --plan")
    args = parser.parse_args()
    try:
        roster = phantasm_playlist(str(ROOT))
        if args.plan:
            if args.candidate:
                parser.error("--candidate requires --screen")
            report = plan(args.continuous, roster, targets=args.frames)
        else:
            report = compare(args.continuous, args.screen, roster, targets=args.frames, candidate=args.candidate)
    except (KeyError, LayoutError, OSError, ValueError) as error:
        parser.error(lc.error_message(error))
    print(json.dumps(report, indent=2))
    return 0 if args.plan or report["calibrated"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
