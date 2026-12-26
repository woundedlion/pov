#!/usr/bin/env python3
# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Expand a certified segment-zero library with observed peak frames.

Give plan, generate and publish the same selection arguments. Plan emits requests
for teensy_render_hash.py. Generate needs Unicorn but no board. Publish needs
the hardware observations, never substitutes emulator digests, and writes
the new index last. Use a fresh output directory for each expansion.
"""

from __future__ import annotations

import argparse
from array import array
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from functools import lru_cache
import gzip
import hashlib
import json
from pathlib import Path
import re
import shutil
import struct
import time

import armv7m_trace as at
import layout_cache as lc
from layout_cache import file_digest, file_version, write_bytes_atomic
import layout_compact as compact
import layout_pipeline as lp
import layout_qualify as lq
import layout_records as lr
from qualify_phantasm import require
from teensy_memory import CPU_HZ


# Compact schemas with the same run encoding and certification fields.
_PARENT_SCHEMAS = (3, 4)


def _stamp(path):
    version = file_version(path)
    digest = file_digest(path)
    require(file_version(path) == version, f"file changed during audit: {path}")
    return dict(version=version, sha256=digest)


def _encode(value):
    return json.dumps(value, separators=(",", ":")).encode()


def _write(path, value):
    write_bytes_atomic(path, _encode(value))


def _audited_compact(root, effect):
    """Return the compact metadata and binary paths that the library's audit names for `effect`."""
    names = [name.replace("\\", "/") for name in lc.read_json(root / "audit-stamp.json")["inputs"]]
    found = [name for name in names if re.fullmatch(rf"compact/{effect}_[0-9a-f]+\.meta\.json", name)]
    require(len(found) == 1, f"{effect}: incomplete audit")
    return root / found[0], root / (found[0].removesuffix(".meta.json") + ".runs.bin")


def _library(root, *, full):
    """Verify the audit inputs. Only publication needs the large streams."""
    stamp = lc.read_json(root / "audit-stamp.json")
    require(stamp["schema"] == 1 and not stamp["report"]["partial"], "incomplete audit")
    stamps = {k.replace("\\", "/"): v for k, v in stamp["files"].items()}
    files = {name: v["sha256"] for name, v in stamps.items()}
    small = {k.replace("\\", "/"): v for k, v in stamp["inputs"].items()}
    for name, digest in {**small, **files}.items():
        if full or name in ("traces_index.json", "inputs/firmware.elf", "inputs/manifest.json"):
            path = root / name
            require(path.resolve().is_relative_to(root), f"invalid audit path {name}")
            if name in stamps and stamps[name].get("version") == file_version(path):
                continue
            require(file_digest(path) == digest, f"changed audit input {name}")
    rows = lc.read_json(root / "traces_index.json")["workloads"]
    roster = lc.read_json(root / "inputs/manifest.json")["playlist"]
    require("traces_index.json" in small and len(rows) == stamp["effects"]
            and sum(len(r["certified_frames"]) for r in rows) == stamp["windows"]
            and len(set(roster)) == len(roster) and [r["effect"] for r in rows] == roster,
            "inconsistent library roster or index")
    for row in rows:
        effect = row["effect"]
        require(re.fullmatch("[A-Za-z][A-Za-z0-9]*", effect)
                and row["workload_id"] == lr.workload_id(effect), f"invalid workload {effect}")
        if not full:
            continue
        path = root / "traces" / f"{effect}.json.gz"
        _, binary = _audited_compact(root, effect)
        require(path.resolve() == Path(row["trace_path"]).resolve()
                and path.relative_to(root).as_posix() in files
                and binary.relative_to(root).as_posix() in files
                and f"{effect}.device.json" in small, f"{effect}: incomplete audit")
        require(at.trace_image(path) == files["inputs/firmware.elf"], f"{effect}: different trace ELF")
    return rows, files["inputs/firmware.elf"]


def _sweep(directory, roster):
    archived = lc.read_json(directory / "qualification.json")
    proof, slots = lq.verified_sweep(directory, roster, archived["image"]["hex"])
    # Requalified images can have a rebuilt ELF with the same HEX. Compare both upload receipts.
    keys = ("boards", "capture_source", "segment", "rpm", "frames", "passed")
    require(all(proof[k] == archived[k] for k in keys), f"{directory}: different certificate")
    return proof["image"]["hex"], slots


def plan(rows, sweeps, queue, band_us=0):
    """Collect all tied peaks and optional near peaks, always using original anchors.

    Sweeps of one image merge their frames and keep each frame's slowest time.
    """
    require(band_us >= 0, "negative peak band")
    missing = {}
    targets = {}
    observed = {}
    roster = [r["effect"] for r in rows]
    require(set(queue) <= set(roster), "unknown queued effect")
    for row in rows:
        effect = row["effect"]
        frames = set(queue.get(effect, ()))
        for image, slots in sweeps:
            slot = slots[effect]
            require(slot.segment == 0 and slot.has_contiguous_live_frames(), f"{effect}: invalid slot")
            times = slot.frames_by_number
            peak = max(times.values())
            wanted = sorted(f for f, us in times.items() if us >= peak - band_us)
            merged = targets.setdefault(image, {})
            merged[effect] = sorted({*merged.get(effect, ()), *wanted})
            slowest = observed.setdefault(image, {}).setdefault(effect, {})
            for f, us in times.items():
                slowest[f] = max(us, slowest.get(f, us))
            frames.update(wanted)
        for image, merged in targets.items():
            observed[image][effect] = {str(f): observed[image][effect][f] for f in merged[effect]}
        require(all(type(f) is int and f >= 2 and str(f) in row["live_frames"] for f in frames),
                f"{effect}: missing original live timing")
        todo = sorted(frames.difference(row["certified_frames"]))
        if todo:
            missing[effect] = todo
    requests = [f"{roster.index(e)}:{e}:" + ",".join(map(str, fs)) for e, fs in missing.items()]
    return dict(missing=missing, windows=sum(map(len, missing.values())), targets=targets,
                observed_us=observed, requests=requests)


def _tracer_digest(root):
    """Identify the emulator, tracer code and manifest that determine a generated stream."""
    return lc.digest(dict(tracer=lp._unicorn_identity(), code=lc.code_digest(lp.TRACE_CODE),
                          manifest=file_digest(root / "inputs/manifest.json")))


def _record(root, effect, frame, elf, tracer):
    folder = root / "raw" / effect
    info = lc.read_json(folder / f"{frame}.json")
    blob = folder / f"{frame}.bin.gz"
    require(info["frame"] == frame and info["workload"] == effect and info["elf"] == elf
            and info["blob"] == file_digest(blob), f"{effect} {frame}: wrong stream or image")
    require(info.get("tracer") == tracer,
            f"{effect} {frame}: generated by another tracer; use fresh output or delete {folder}")
    with gzip.open(blob) as stream:
        raw = stream.read()
    require(info["runs"] > 0 and len(raw) == 16 * info["runs"], "truncated stream")
    return info, raw


class _Spool(at.UnicornPhantasmTracer):
    """Persist one frame at a time so an interrupted job only retraces missing windows."""

    def _compress_blocks_to_window(self, frame, blocks):
        window, record = super()._compress_blocks_to_window(frame, blocks)
        require(window.phase == "live" and window.runs, "empty or non-live window")
        ids = {}
        encoded = array("I")
        for run in window.runs:
            encoded.extend((ids.setdefault(run.selector, len(ids)), run.offset, run.length, run.repeat))
        blob = self.folder / f"{frame}.bin.gz"
        tmp = blob.with_suffix(".partial")
        with gzip.open(tmp, "wb", compresslevel=2) as stream:
            stream.write(encoded)
        tmp.replace(blob)
        self.pending = dict(frame=frame, selectors=list(ids), runs=len(window.runs),
                            elf=self.elf_digest, tracer=self.tracer_digest,
                            blob=file_digest(blob), workload=self.effect)
        slim = replace(window, runs=())
        return slim, replace(record, window=slim)

    def _hash_active_framebuffer(self, ptr):
        digest = super()._hash_active_framebuffer(ptr)
        _write(self.folder / f"{self.pending['frame']}.json", dict(self.pending, hash=digest))
        return digest


def _generate(root, out, effect, frames, elf):
    folder = out / "raw" / effect
    folder.mkdir(parents=True, exist_ok=True)
    tracer_digest = _tracer_digest(root)
    missing = []
    for frame in frames:
        if (folder / f"{frame}.json").exists():
            _record(out, effect, frame, elf, tracer_digest)
        else:
            missing.append(frame)
    if missing:
        tracer = _Spool(root / "inputs/firmware.elf", lc.read_json(root / "inputs/manifest.json"))
        require(tracer.elf_sha256 == elf, "changed emulator image")
        tracer.effect, tracer.elf_digest, tracer.tracer_digest, tracer.folder = effect, elf, tracer_digest, folder
        capture = tracer.trace_effect(effect, frames=missing, workload_id=lr.workload_id(effect))
        require(capture.trace.diagnostic_image_sha256 == elf and capture.traced_frames == tuple(missing),
                f"{effect}: incomplete generation")
    return effect, missing


def _validate(out, effect, frame, elf, tracer, anchor, observed):
    info, raw = _record(out, effect, frame, elf, tracer)
    require(lr.is_sha256(observed) and info["hash"] == observed,
            f"{effect} {frame}: render hash mismatch")
    selectors = info["selectors"]

    @lru_cache(maxsize=32768)
    def run(i, offset, length, repeat):
        return lr.ByteRun(selectors[i], offset, length, repeat)

    runs = tuple(run(*args) for args in struct.iter_unpack("<IIII", raw))
    window = lr.FrameTraceWindow(frame, runs, phase="live")
    trace = lr.TraceRecord(diagnostic_image_sha256=elf, workload_id=lr.workload_id(effect),
                           evidence_level="ordered", sampling_method=lr.UNICORN_SAMPLING_METHOD,
                           rate_hz=CPU_HZ, lost_events=lr.LostEvents(), symbols=selectors,
                           spans=(), windows=(window,), control_flow_matched=False,
                           render_output_matched=False, unknowns=(lr.HYPOTHETICAL_STREAM_UNKNOWN,))
    obs = dict(source=lr.DEVICE_OBSERVATION_SOURCE, frames={str(frame): dict(render_hash=observed, anchor_us=anchor)})
    result = at.validate_ordered_trace_against_device(
        trace, obs, recorded_render_hashes={frame: info["hash"]}, strict=True)
    checked = result.trace
    require(result.status == "validated" and checked.device_validated
            and checked.windows[0].anchor_us == anchor, f"{effect} {frame}: validation failed")
    return checked


def _merge(path, meta, binary, additions):
    """Preserve original run IDs and stream JSON without expanding old ByteRun objects."""
    ids = {s: i for i, s in enumerate(meta["selectors"])}
    edges = Counter({(a, b): n for a, b, n in meta["edges"]})
    old = {w["frame"]: w for w in meta["windows"]}
    require(not old.keys() & additions.keys(), "duplicate window")
    for trace in additions.values():
        for sel in trace.symbols:
            ids.setdefault(sel, len(ids))
    header = replace(next(iter(additions.values())), windows=(), symbols=tuple(ids)).to_dict()
    del header["windows"]
    symbols = list(ids)

    @lru_cache(maxsize=32768)
    def token(i, offset, length, repeat):
        return _encode(dict(selector=symbols[i], offset=offset, length=length, repeat=repeat))

    windows = []
    tmp = path.with_suffix(".binary")
    with binary.open("rb") as original, tmp.open("wb") as packed, gzip.open(path, "wb", compresslevel=1) as trace:
        trace.write(_encode(header)[:-1] + b',"windows":[')
        for frame in sorted(old.keys() | additions.keys()):
            if frame in old:
                win = old[frame]
                original.seek(win["byte_offset"])
                raw = original.read(16 * win["n_runs"])
                require(len(raw) == 16 * win["n_runs"], "truncated parent stream")
                anchor = win["anchor_us"]
            else:
                new = additions[frame].windows[0]
                anchor = new.anchor_us
                raw = array("I")
                last = None
                for run in new.runs:
                    raw.extend((ids[run.selector], run.offset, run.length, run.repeat))
                    if run.selector.startswith(compact.NON_SECTION_PREFIXES):
                        continue
                    if last is not None and last != run.selector:
                        edges[last, run.selector] += 1
                    last = run.selector
                raw = raw.tobytes()
            if windows:
                trace.write(b",")
            windows.append(dict(frame=frame, anchor_us=anchor, n_runs=len(raw) // 16, byte_offset=packed.tell()))
            packed.write(raw)
            trace.write(_encode(dict(frame=frame, phase="live", anchor_us=anchor))[:-1] + b',"runs":[')
            for start in range(0, len(raw), 65536):
                if start:
                    trace.write(b",")
                trace.write(b",".join(token(*args) for args in struct.iter_unpack("<IIII", raw[start:start+65536])))
            trace.write(b"]}")
        trace.write(b"]}")
    token.cache_clear()
    new_meta = dict(meta, windows=windows, selectors=symbols, edges=[[a, b, n] for (a, b), n in edges.items()])
    return new_meta, tmp


def _publish_effect(root, out, row, frames, elf, observations):
    effect = row["effect"]
    source = Path(row["trace_path"])
    meta_path, binary = _audited_compact(root, effect)
    meta = lc.read_json(meta_path)
    anchors = row["live_frames"]
    hashes = lc.read_json(root / f"{effect}.device.json")
    require(meta["schema"] in _PARENT_SCHEMAS
            and meta["workload_id"] == row["workload_id"] and meta["device_validated"]
            and meta["has_device_observation"] and not meta["simulator_self_check_only"]
            and meta["control_flow_matched"] and meta["render_output_matched"]
            and meta["evidence_level"] == "ordered" and meta["trace_source"] == lr.EMULATOR_TRACE_SOURCE
            and [w["frame"] for w in meta["windows"]] == row["certified_frames"]
            and all(w["anchor_us"] == anchors[str(w["frame"])] and str(w["frame"]) in hashes
                    and w["n_runs"] > 0 for w in meta["windows"]), f"{effect}: uncertified parent")
    path = out / "traces" / source.name
    if frames:
        obs = observations[effect]
        require(obs["source"] == lr.DEVICE_OBSERVATION_SOURCE, f"{effect}: missing hardware evidence")
        measured = {f: v["render_hash"] for f, v in obs["frames"].items()}
        require(all(hashes[f] == measured[f] for f in hashes.keys() & measured.keys()),
                f"{effect}: historical render drift")
        additions = {}
        tracer = _tracer_digest(root)
        for f in frames:
            key = str(f)
            require(key in measured, f"{effect} {f}: missing device observation")
            additions[f] = _validate(out, effect, f, elf, tracer, anchors[key], measured[key])
            hashes[key] = measured[key]
        meta, tmp = _merge(path, meta, binary, additions)
    else:
        shutil.copyfile(source, path)
    version = file_version(path)
    new_meta, new_binary = compact.compact_trace_paths(path, out / "compact", version=version)
    if frames:
        tmp.replace(new_binary)
    else:
        shutil.copyfile(binary, new_binary)
    _write(new_meta, dict(meta, schema=compact.COMPACT_TRACE_SCHEMA, source_version=version))
    observed = out / f"{effect}.device.json"
    _write(observed, hashes)
    stored = compact.ensure_compact_trace(path, out / "compact")
    certified = sorted(row["certified_frames"] + frames)
    require(stored.device_validated and [w.frame for w in stored.windows] == certified
            and sum(w.n_runs for w in stored.windows) * 16 == new_binary.stat().st_size
            and all(w.anchor_us == anchors[str(w.frame)] for w in stored.windows),
            f"{effect}: compact readback failed")
    remaining = max((us for f, us in anchors.items() if int(f) not in certified), default=None)
    index = dict(row, trace_path=str(path), certified_frames=certified, untraced_anchor_peak_us=remaining)
    return index, (new_meta, observed), (new_binary, path)


def _ready_effects(rows, missing, out, wait_seconds):
    """Yield completed effects while long emulator jobs are still warming up.

    The deadline applies only after a scan that found no completed effect.
    """
    pending = {row["effect"]: row for row in rows}
    deadline = time.monotonic() + wait_seconds
    while pending:
        idle = True
        for effect in list(pending):
            frames = missing.get(effect, [])
            if all((out / "raw" / effect / f"{f}.json").is_file() for f in frames):
                idle = False
                yield pending.pop(effect), frames
        if pending and idle:
            require(time.monotonic() < deadline, "missing generated windows: " + ", ".join(pending))
            time.sleep(2)


def publish(root, out, rows, elf, report, observations, wait_seconds=0):
    """Publish an independent corpus. A failed check leaves no usable index."""
    require(not (out / "traces_index.json").exists(), "use fresh output for a new expansion")
    for folder in ("inputs", "traces", "compact"):
        (out / folder).mkdir(parents=True, exist_ok=True)
    for name in ("firmware.elf", "manifest.json"):
        shutil.copyfile(root / "inputs" / name, out / "inputs" / name)
    large = [out / "inputs/firmware.elf"]
    small = [out / "inputs/manifest.json"]
    completed = {}
    for row, frames in _ready_effects(rows, report["missing"], out, wait_seconds):
        effect = row["effect"]
        new, metadata, blobs = _publish_effect(root, out, row, frames, elf, observations)
        completed[effect] = new
        large.extend(blobs)
        small.extend(metadata)
        if frames:
            print(f"{effect} certified {frames}", flush=True)
    index = [completed[row["effect"]] for row in rows]
    run_count = sum(path.stat().st_size // 16 for path in large if path.suffix == ".bin")
    summary = dict(ordered_runs=run_count, effects=len(rows), windows=sum(len(r["certified_frames"]) for r in index),
                   added=report["windows"], expanded=len(report["missing"]), partial=False)
    _write(out / "coverage.json", dict(report, summary=summary, parent=file_digest(root / "audit-stamp.json")))
    small.append(out / "coverage.json")
    inputs = {p.relative_to(out).as_posix(): file_digest(p) for p in small}
    inputs["traces_index.json"] = hashlib.sha256(_encode(dict(workloads=index))).hexdigest()
    files = {p.relative_to(out).as_posix(): _stamp(p) for p in large}
    require(files["inputs/firmware.elf"]["sha256"] == elf, "different output ELF")
    _write(out / "audit-stamp.json", dict(schema=1, inputs=inputs, files=files, report=summary, **summary))
    _write(out / "traces_index.json", dict(workloads=index))
    return summary


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_subparsers(dest="action", required=True)
    for action, text in (("plan", "List the frames to trace and hash"),
                         ("generate", "Trace the planned frames in Unicorn"),
                         ("publish", "Certify the generated frames in a new library"),
                         ("verify", "Check a published library")):
        command = actions.add_parser(action, help=text, description=text)
        command.add_argument("--library", required=True, type=Path)
        if action == "verify":
            continue
        command.add_argument("--out", required=True, type=Path)
        command.add_argument("--sweep", action="append", type=Path, default=[])
        command.add_argument("--queue", type=Path, help="JSON object mapping effect names to frame lists")
        command.add_argument("--band-us", type=int, default=0,
                             help="Also select frames this close to each sweep's peak")
        if action == "generate":
            command.add_argument("--jobs", type=int, default=3)
        if action == "publish":
            command.add_argument("--wait-seconds", type=int, default=0, help="Wait for pending emulator jobs")
            command.add_argument("--observations", type=Path, help="Output of teensy_render_hash.py")
    args = parser.parse_args(argv)
    if args.action != "verify":
        if not (args.sweep or args.queue):
            parser.error("supply at least one --sweep or --queue")
        if args.band_us and not args.sweep:
            parser.error("--band-us needs --sweep")
    root = args.library.resolve()
    rows, elf = _library(root, full=args.action in ("publish", "verify"))
    if args.action == "verify":
        print(json.dumps(lc.read_json(root / "audit-stamp.json")["report"]))
        return
    out = args.out.resolve()
    require(not out.is_relative_to(root) and not root.is_relative_to(out), "use a separate output directory")
    roster = [r["effect"] for r in rows]
    sweeps = [_sweep(directory, roster) for directory in args.sweep]
    report = plan(rows, sweeps, lc.read_json(args.queue) if args.queue else {}, args.band_us)
    report["elf"] = elf
    report["sweep_receipts"] = {str(d.resolve()): file_digest(d / "qualification.json") for d in args.sweep}
    report["manifest_sha256"] = file_digest(root / "inputs/manifest.json")
    print(f"{report['windows']} new windows across {len(report['missing'])} effects", flush=True)
    if args.action == "plan":
        _write(out / "requests.json", report)
        for request in report["requests"]:
            print("--request", request)
    elif args.action == "generate":
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            work = [pool.submit(_generate, root, out, e, fs, elf)
                    for e, fs in sorted(report["missing"].items(), key=lambda item: -max(item[1]))]
            for future in work:
                print(*future.result(), flush=True)
    else:
        if report["windows"] and not args.observations:
            parser.error("supply --observations with hardware hashes")
        observations = lc.read_json(args.observations) if args.observations else {}
        if args.observations:
            report["device_observations_sha256"] = file_digest(args.observations)
        print(json.dumps(publish(root, out, rows, elf, report, observations, args.wait_seconds)))


if __name__ == "__main__":
    main()
