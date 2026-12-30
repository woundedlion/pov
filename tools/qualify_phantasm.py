"""Qualify the exact shipping Phantasm HEX against a paired full-playlist capture."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import re
import subprocess
import sys

from hot_layout import LayoutError, phantasm_playlist
from layout_audit import cached_image
from layout_cache import error_message, file_digest as digest
from layout_records import FIRST_LIVE_FRAME, LIVE_PEAK_LIMIT_US, SHIPPING_RPM
from parse_phantasm_profile import PROVENANCE, SELECTION, capture, raw_payload, receipt_path, sweep_logs

ROOT = Path(__file__).resolve().parents[1]
LIMIT_US = LIVE_PEAK_LIMIT_US
ARTIFACTS = ("hex", "elf", "map")
BUILD = re.compile(r"build idx=(\d+) build=(\d+) window=(\d+) budget=(\d+) margin=(-?\d+) us")
OVERRUN = re.compile(r"overrun (\d+)")


def artifact_path(directory, ext):
    """Return the path of the firmware artifact with extension `ext` in `directory`."""
    return directory / f"firmware.{ext}"


def artifact_digests(directory):
    """Return the SHA-256 of each firmware artifact in `directory`, keyed by extension."""
    return {ext: digest(artifact_path(directory, ext)) for ext in ARTIFACTS}


def image_digests(directory):
    """Return the firmware digests of `directory`, keyed as in a build record."""
    return {f"{ext}_sha256": sha for ext, sha in artifact_digests(directory).items()}


def archive_dir(log):
    """Return the folder that holds the firmware image captured with `log`."""
    return log.with_name(log.stem + "_image")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def parse_build(line, where):
    """Read the slot, build time, window, budget and signed margin from a build record."""
    row = BUILD.fullmatch(line)
    require(row is not None, f"{where}: malformed build")
    idx, build, window, budget, margin = map(int, row.groups())
    require(window >= build > 0 and budget - window == margin,
            f"{where}: invalid build window accounting at row {idx}")
    return idx, build, window, budget, margin


def verify_receipt(path, payload, source, image):
    """Verify the uploaded firmware and captured serial transcript against the run log."""
    log = receipt_path(path)
    receipt = log.read_text(encoding="utf-8")
    board = re.findall(r"^device: (\S+) serial=(\S+) ", receipt, re.M)
    require(len(board) == 1, f"{path}: missing unique device receipt")
    require(re.findall(r"^firmware: .* sha256=([a-f0-9]+)$", receipt, re.M) == [image] and
            f"Phantasm firmware {image} from {source}" in receipt, f"{path}: wrong upload receipt")
    require(payload in receipt and f"{path.name} ({len(payload.splitlines())} lines)" in receipt,
            f"{path}: incomplete serial transcript")
    port, serial = board[0]
    return port, serial, digest(log)


def verify_upload(path, body, source, image):
    """Bind the standalone serial transcript to its uploader receipt and staged artifacts."""
    provenance = PROVENANCE.findall(body)
    fields = dict(provenance)
    require(len(fields) == len(provenance), f"{path}: repeated provenance")
    require("port" in fields, f"{path}: missing port provenance")
    selection = next(line for line in body.splitlines() if line.startswith("profile selected "))
    selected = SELECTION.fullmatch(selection)
    require(selected and selected.group(2, 3) == ("0", "standalone"), f"{path}: wrong segment or mode")
    payload = raw_payload(body)
    port, serial, receipt_sha = verify_receipt(path, payload, source, image)
    require(port == fields["port"], f"{path}: port mismatch against receipt")
    hashes = artifact_digests(archive_dir(path))
    require(hashes["hex"] == image, f"{path}: captured firmware differs")
    return dict(source=source, port=port, serial=serial, image=hashes,
                log_sha256=digest(path), receipt_sha256=receipt_sha)


def inspect_log(path, roster, expected):
    (source, image), slots = capture(path, roster)
    require(image == expected, f"{path}: different HEX, new sweep required")
    body = path.read_text(encoding="utf-8")
    upload = verify_upload(path, body, source, image)
    payload = raw_payload(body)
    builds = []
    draws = 0
    overruns = 0
    for line in payload.splitlines():
        if line.startswith("build idx="):
            idx, _, _, _, margin = parse_build(line, path)
            require(margin > 0, f"{path}: setup margin invalid at row {idx}")
            builds.append((idx, margin))
        if line.startswith("overrun"):
            counter = OVERRUN.fullmatch(line)
            require(counter is not None, f"{path}: malformed DMA counter")
            overruns = max(overruns, int(counter[1]))
        if line.startswith("ft "):
            draws += 1
    require(len(builds) == len(slots) + 1 and draws == sum(len(s.frames) for s in slots),
            f"{path}: incomplete closing row")
    results = []
    for (index, margin), slot in zip(builds, slots):
        timeline = [frame for _, frame in slot.frames]
        require(timeline == list(range(FIRST_LIVE_FRAME, FIRST_LIVE_FRAME + len(timeline))),
                f"{slot.effect}: missing live frame")
        times = sorted(render for render, _ in slot.frames)
        require(times[0] > 0, f"{slot.effect}: invalid draw duration")
        peak, frame = slot.peak_row
        results.append(dict(effect=slot.effect, index=index, frames=len(times), peak_us=peak,
                            frame=frame, p99_us=times[(99 * len(times) - 1) // 100], spills=slot.spills,
                            setup_us=slot.build_us, margin_us=margin, port=upload["port"]))
    return dict(**upload, dma_overruns=overruns, slots=results)


def certificate(directory, roster, build, revision, fresh=False):
    logs = sweep_logs(directory)
    require(len(logs) == 2 and len(list(directory.glob("full-sweep-*.log"))) == 4,
            "expected two full sweeps with upload receipts")
    boards = [inspect_log(path, roster, build["hex_sha256"]) for path in logs]
    first, second = boards
    require(first["port"].upper() != second["port"].upper() and first["serial"] != second["serial"],
            "expected two different Teensys")
    require(first["source"] == second["source"] and first["image"] == second["image"],
            "mixed capture commits or artifacts")
    if fresh:
        require(first["source"] == revision and all(first["image"][e] == build[e + "_sha256"]
                for e in ARTIFACTS), "fresh sweep differs from pinned build")
    rows = [row for board in boards for row in board["slots"]]
    require(sorted(row["index"] for row in rows) == list(range(len(roster))),
            "incomplete or duplicated Phantasm roster")
    worst = max(rows, key=lambda row: row["peak_us"])
    spills = sum(row["spills"] for row in rows)
    overruns = sum(board["dma_overruns"] for board in boards)
    return dict(schema=1, passed=worst["peak_us"] < LIMIT_US and spills == 0 and overruns == 0,
                dma_overruns=overruns,
                qualification_source=revision, build_source=build["commit"],
                capture_source=first["source"], reused=not fresh, segment=0, rpm=SHIPPING_RPM,
                image={e: build[e + "_sha256"] for e in ARTIFACTS}, boards=boards,
                effects=len(rows), frames=sum(row["frames"] for row in rows), spills=spills,
                limit_exclusive_us=LIMIT_US, peak_us=worst["peak_us"], worst=worst["effect"])


def normalize_port(port):
    """Match Windows COM names to the spelling used by the device lock."""
    return port.upper() if port.lower().startswith("com") else port


def run_pair(directory, ports, image, build, revision, dry_run):
    ports = [normalize_port(port) for port in ports]
    require(ports[0].upper() != ports[1].upper(), "choose distinct ports")
    require(all(re.fullmatch(r"COM[1-9][0-9]*", p) for p in ports), "invalid port, expected COM port names")
    require(not directory.exists(), "use a new evidence directory")
    roster = phantasm_playlist(str(ROOT))
    require(len(roster) > 1, "paired qualification needs at least two effects")
    first = "Knotwork" if "Knotwork" in roster else roster[0]
    split = "IslamicStars" if "IslamicStars" in roster else roster[len(roster) // 2]
    if split == first:
        split = roster[(roster.index(first) + len(roster) // 2) % len(roster)]
    if not dry_run:
        directory.mkdir(parents=True)

    def invoke(part):
        port = ports[part]
        out = directory / f"full-sweep-{Path(port).name.lower()}.log"
        env = os.environ.copy()
        env.update(HS_SWEEP_FIRST=first, HS_SWEEP_SPLIT=split,
                   HS_UPLOAD_BACKEND="headless",
                   HS_TEENSY_PORT=port, HS_PROFILE_TREE=ROOT.as_posix(),
                   HS_PROFILE_OUT=out.as_posix(), HS_PROFILE_PINNED_IMAGE=image.as_posix(),
                   HS_PROFILE_PINNED_KEY=build["key"], HS_PROFILE_PINNED_SOURCE=revision,
                   HS_PROFILE_VALIDATE_ONLY=str(int(dry_run)))
        for ext in ARTIFACTS:
            env[f"HS_PROFILE_EXPECTED_{ext.upper()}"] = build[f"{ext}_sha256"]
        command = ["bash", "tools/profile_sweep.sh", f"full-{part + 1}"]
        if dry_run:
            subprocess.run(command, cwd=ROOT, env=env, check=True)
        else:
            with receipt_path(out).open("xb") as receipt:
                subprocess.run(command, cwd=ROOT, env=env, stdout=receipt,
                               stderr=subprocess.STDOUT, check=True)

    with ThreadPoolExecutor(max_workers=2) as pool:
        list(pool.map(invoke, range(2)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_subparsers(dest="command", required=True)
    run = actions.add_parser("run", help="run both locked shipping sweeps and verify")
    run.add_argument("--ports", nargs=2, required=True)
    run.add_argument("--previous", type=Path, help="comparison evidence for Daydream Profiler report.json")
    run.add_argument("--profiles", type=Path, help="instrumented *_ship.log directory for report.json")
    run.add_argument("--dry-run", action="store_true", help="verify staging only, no board access")
    verify = actions.add_parser("verify", help="reuse evidence only for identical shipping HEX")
    for mode in (run, verify):
        mode.add_argument("--image", required=True, type=Path)
        mode.add_argument("--evidence", required=True, type=Path)
        mode.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    try:
        image = args.image.resolve()
        build = cached_image(image, ROOT)
        revision = subprocess.check_output(["git", "-C", str(ROOT), "rev-parse", "HEAD"],
                                           text=True).strip()
        roster = phantasm_playlist(str(ROOT))
        fresh = args.command == "run"
        if fresh:
            run_pair(args.evidence.resolve(), args.ports, image, build, revision, args.dry_run)
            if args.dry_run:
                return 0
        result = certificate(args.evidence, roster, build, revision, fresh)
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
        print("Build under test", revision, "capture source", result["capture_source"])
        print("PASS" if result["passed"] else "FAIL", build["hex_sha256"],
              result["effects"], "effects,", result["frames"], "frames,",
              result["worst"], result["peak_us"], "us,", result["spills"], "spills,",
              result["dma_overruns"], "reported DMA overruns")
        if fresh:
            # Preserve the hardware verdict even if the Daydream data export fails.
            try:
                from phantasm_report import write_report
                report = args.evidence / "report.json"
                if report.resolve() == args.output.resolve():
                    raise ValueError("report path conflicts with qualification output")
                write_report(args.evidence, report, args.previous, args.profiles, result)
            except (ImportError, OSError, ValueError, KeyError) as exc:
                print(f"Could not build report.json: {error_message(exc)}", file=sys.stderr)
        return int(not result["passed"])
    except (LayoutError, OSError, ValueError, KeyError, StopIteration, subprocess.CalledProcessError) as exc:
        print(f"qualification failed: {error_message(exc)}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
