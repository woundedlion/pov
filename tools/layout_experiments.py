# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Import receipt-verified Phantasm hardware experiments into a SQLite archive."""

from __future__ import annotations

import argparse
from contextlib import closing
import json
from pathlib import Path
import sqlite3
import subprocess
import sys
from tempfile import TemporaryDirectory

import hot_layout as hl
import layout_audit
import layout_cache as lc
import layout_measured
import layout_model as lm
import layout_qualify
from layout_records import is_sha256, json_digest
from parse_phantasm_profile import receipt_path, sweep_logs
import qualify_phantasm as qp
from qualify_phantasm import require
from teensy_gate import sibling_tool


#: Sources under `tools/` that determine the placement stored with an image.
PLACEMENT_CODE = (*layout_audit.MANIFEST_CODE, "layout_measured.py", "layout_model.py")
#: Sources under `tools/` that parse a capture into its stored slots and frames.
CAPTURE_CODE = (
    "layout_qualify.py", "layout_records.py", "parse_phantasm_profile.py", "parse_profile.py", "qualify_phantasm.py",
)

#: Input paths accepted by the experiment importer.
SCAN_HELP = "Scan a directory for profiles and full sweeps, or pass a named focused log as a file"

_SCHEMA = """
CREATE TABLE IF NOT EXISTS image (
    hex TEXT PRIMARY KEY, compatibility TEXT NOT NULL, placement TEXT NOT NULL, code TEXT
);
CREATE TABLE IF NOT EXISTS capture (
    log_sha256 TEXT PRIMARY KEY, receipt_sha256 TEXT NOT NULL, evidence TEXT NOT NULL,
    hex TEXT NOT NULL REFERENCES image, elf_sha256 TEXT NOT NULL, map_sha256 TEXT NOT NULL,
    log_path TEXT NOT NULL, kind TEXT NOT NULL, source TEXT NOT NULL,
    port TEXT NOT NULL, serial TEXT NOT NULL, board_dma_overruns INTEGER NOT NULL,
    parser TEXT
);
CREATE TABLE IF NOT EXISTS slot (
    id INTEGER PRIMARY KEY, log_sha256 TEXT NOT NULL REFERENCES capture,
    effect TEXT NOT NULL, slot_index INTEGER NOT NULL, predecessor TEXT NOT NULL,
    segment INTEGER NOT NULL, rpm INTEGER NOT NULL, mode TEXT NOT NULL,
    setup_us INTEGER NOT NULL, margin_us INTEGER NOT NULL, window_us INTEGER NOT NULL,
    budget_us INTEGER NOT NULL, spills INTEGER NOT NULL, dma_overruns INTEGER NOT NULL,
    UNIQUE(log_sha256, slot_index)
);
CREATE TABLE IF NOT EXISTS frame (
    slot_id INTEGER NOT NULL REFERENCES slot, number INTEGER NOT NULL,
    us INTEGER NOT NULL, PRIMARY KEY (slot_id, number)
) WITHOUT ROWID;
PRAGMA user_version = 3;
"""


def compatibility_key(object_digests, playlist):
    """Only match full pre-link object hashes. Size-only fallback records cannot establish identity."""
    require(isinstance(object_digests, dict) and object_digests
            and all(k.endswith(".o") and is_sha256(v) for k, v in object_digests.items()),
            "expected pre-link .o digests")
    return json_digest(dict(object_digests=object_digests, playlist=playlist))


def _records(paths, playlist):
    groups = {}
    for path in paths:
        value = lc.read_json(Path(path))
        for record in value if isinstance(value, list) else [value]:
            image = record.get("hex_sha256")
            require(is_sha256(image) and record.get("playlist") == playlist,
                    f"{path}: invalid image identity or different playlist")
            group = compatibility_key(record.get("object_digests"), playlist)
            require(groups.setdefault(image, group) == group, f"{image}: conflicting object records")
    return groups


def _groups(roots):
    profiles, sweeps, named = set(), set(), set()
    files = {Path(root).resolve() for root in roots}
    for root in roots:
        root = Path(root).resolve()
        # Focused captures may have per-effect names. Keep the original
        # basename because it is part of the signed-off serial transcript.
        if root.is_file():
            require(root.suffix == ".log" and not root.name.endswith(".run.log")
                    and not root.name.startswith("full-sweep-"), f"{root}: expected a focused log")
            yield [root]
            continue
        require(root.is_dir(), f"{root}: missing experiment directory")
        found = False
        for pattern in ("*_image", "*.run.log"):
            for path in root.rglob(pattern):
                if path.name in ("profile_image", "profile.run.log"):
                    profiles.add(path.parent)
                    found = True
                elif path.name.startswith("full-sweep-"):
                    sweeps.add(path.parent)
                    found = True
                else:
                    log = path.with_name(path.name.removesuffix(pattern[1:]) + ".log")
                    if log.is_file() and log not in files:
                        named.add(log)
        require(found, f"{root}: no profiles or sweeps found, pass named focused logs as files")
    if named:
        print("skipped named focused logs, pass them as files:", *map(str, sorted(named)), file=sys.stderr)
    for directory in sorted(profiles | sweeps):
        if directory in profiles:
            yield [directory / "profile.log"]
        if directory in sweeps:
            logs = sweep_logs(directory)
            require(len(logs) == 2, f"{directory}: expected paired sweeps")
            yield logs


def _hashes(log):
    return dict(log_sha256=qp.digest(log), receipt_sha256=qp.digest(receipt_path(log)),
                image=qp.artifact_digests(qp.archive_dir(log)))


def _placement(directory, compiler, effects, playlist, expected):
    """Check the archived ELF produces the uploaded bytes and reconstruct spans from its map."""
    with TemporaryDirectory() as tmp:
        output = Path(tmp) / "firmware.hex"
        subprocess.run([sibling_tool(compiler, "objcopy"), "-O", "ihex", "-R", ".eeprom",
                        str(directory / "firmware.elf"), str(output)], check=True)
        require(qp.digest(output) == expected, f"{directory}: ELF does not reproduce captured HEX")
    manifest = layout_measured.linked_manifest(directory, hl.Toolchain.beside(compiler), effects, playlist)
    return lm.incumbent_placement(manifest)


def _verify(logs, playlist, expected):
    if len(logs) == 2:
        cert, slots = layout_qualify.verified_sweep(logs[0].parent, playlist, expected)
        for board in cert["boards"]:
            yield board, [slots[row["effect"]] for row in board["slots"]]
    else:
        log, = logs
        run, board = layout_qualify.read_focused(log, playlist, expected)
        yield board, run.slots


def _insert(db, log, kind, evidence, parser, board, slots):
    image = board["image"]
    db.execute("INSERT INTO capture VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?)",
               (board["log_sha256"], board["receipt_sha256"], evidence, image["hex"],
                image["elf"], image["map"], str(log), kind, board["source"], board["port"],
                board["serial"], board["dma_overruns"], parser))
    _insert_slots(db, log, board, slots)


def _refresh(db, log, parser, board, slots):
    """Replace what an earlier parser stored for an archived capture."""
    digest = board["log_sha256"]
    db.execute("DELETE FROM frame WHERE slot_id IN (SELECT id FROM slot WHERE log_sha256=?)", (digest,))
    db.execute("DELETE FROM slot WHERE log_sha256=?", (digest,))
    db.execute("UPDATE capture SET source=?, port=?, serial=?, board_dma_overruns=?, parser=? WHERE log_sha256=?",
               (board["source"], board["port"], board["serial"], board["dma_overruns"], parser, digest))
    _insert_slots(db, log, board, slots)


def _insert_slots(db, log, board, slots):
    for slot in slots:
        require(slot.has_contiguous_live_frames(), f"{log}: incomplete live frames")
        row = db.execute("INSERT INTO slot VALUES (NULL,?,?,?,?,?,?,?,?,?,?,?,?,?)",
                         (board["log_sha256"], slot.effect, slot.slot_index, slot.observed_predecessor,
                          slot.segment, slot.rpm, slot.mode, slot.setup_us, slot.margin_us, slot.window_us,
                          slot.budget_us, slot.spills, slot.dma_overruns))
        db.executemany("INSERT INTO frame VALUES (?,?,?)",
                       ((row.lastrowid, frame, us) for frame, us in slot.frames_by_number.items()))


def _update_log_paths(db, logs, hashes):
    """Follow moved captures without replacing an existing path with a copy."""
    for log, proof in zip(logs, hashes, strict=True):
        digest = proof["log_sha256"]
        stored, = db.execute("SELECT log_path FROM capture WHERE log_sha256=?", (digest,)).fetchone()
        if stored != str(log) and not Path(stored).is_file():
            db.execute("UPDATE capture SET log_path=? WHERE log_sha256=?", (str(log), digest))


def _import(db, logs, compiler, effects, playlist, groups):
    hashes = [_hashes(log) for log in logs]
    image = hashes[0]["image"]["hex"]
    evidence = json_digest([effects, playlist, hashes])
    parsers = [value for value, in db.execute("SELECT parser FROM capture WHERE evidence=?", (evidence,))]
    require(len(parsers) in (0, len(logs)), f"{logs}: incomplete cached group")
    parser, code = lc.code_digest(CAPTURE_CODE), lc.code_digest(PLACEMENT_CODE)
    stored = db.execute("SELECT placement, code FROM image WHERE hex=?", (image,)).fetchone()
    current = stored is not None and stored[1] == code
    if set(parsers) == {parser} and current:
        _update_log_paths(db, logs, hashes)
        return False

    verified = list(_verify(logs, playlist, image))
    for (board, _), proof in zip(verified, hashes, strict=True):
        require(all(board[k] == v for k, v in proof.items()), f"{logs}: changed during verification")
    placement = _placement(qp.archive_dir(logs[0]), compiler, effects, playlist, image)
    require(hashes == [_hashes(log) for log in logs], f"{logs}: changed during audit")
    encoded = json.dumps(placement, sort_keys=True)
    require(not current or encoded == stored[0], f"{image}: inconsistent placement")
    db.execute("INSERT INTO image VALUES (?,?,?,?) ON CONFLICT(hex) DO UPDATE"
               " SET placement=excluded.placement, code=excluded.code",
               (image, groups.get(image, image), encoded, code))
    kind = "full" if len(logs) == 2 else "focused"
    log_hashes = [proof["log_sha256"] for proof in hashes]
    placeholders = ",".join("?" for _ in log_hashes)
    existing = {log: (group, stored_parser) for log, group, stored_parser in db.execute(
        f"SELECT log_sha256, evidence, parser FROM capture WHERE log_sha256 IN ({placeholders})",
        log_hashes,
    )}
    if existing:
        archived = {group for group, _ in existing.values()}
        require(len(existing) == len(logs) and len(archived) == 1,
                f"{logs}: partial match to an archived capture group")
        group, = archived
        size = db.execute("SELECT count(*) FROM capture WHERE evidence=?", (group,)).fetchone()[0]
        require(size == len(logs), f"{logs}: partial match to an archived capture group")
        db.executemany(
            "UPDATE capture SET evidence=?, receipt_sha256=?, elf_sha256=?, map_sha256=? WHERE log_sha256=?",
            ((evidence, proof["receipt_sha256"], proof["image"]["elf"], proof["image"]["map"], proof["log_sha256"])
             for proof in hashes),
        )
        for log, (board, slots) in zip(logs, verified):
            if existing[board["log_sha256"]][1] != parser:
                _refresh(db, log, parser, board, slots)
        _update_log_paths(db, logs, hashes)
        return False
    for log, (board, slots) in zip(logs, verified):
        _insert(db, log, kind, evidence, parser, board, slots)
    return True


def scan(db_path, roots, compiler, records=()):
    """Verify new experiments. Trusted build records can join isolated HEXes to an object cohort."""
    effects, playlist = hl.roster(qp.ROOT), hl.phantasm_playlist(qp.ROOT)
    groups = _records(records, playlist)
    Path(db_path).parent.mkdir(parents=True, exist_ok=True)
    added = reused = 0
    with closing(sqlite3.connect(db_path)) as db, db:
        version = db.execute("PRAGMA user_version").fetchone()[0]
        require(version in (0, 1, 2, 3), "unknown experiment schema")
        if version == 1:
            db.execute("ALTER TABLE image ADD COLUMN code TEXT")
        if version in (1, 2):
            db.execute("ALTER TABLE capture ADD COLUMN parser TEXT")
        db.execute("PRAGMA foreign_keys = ON")
        db.executescript(_SCHEMA)
        for image, key in groups.items():
            old = db.execute("SELECT compatibility FROM image WHERE hex=?", (image,)).fetchone()
            require(not old or old[0] in (image, key), f"{image}: conflicting object records")
            if old and old[0] == image:
                db.execute("UPDATE image SET compatibility=? WHERE hex=?", (key, image))
        for logs in _groups(roots):
            if _import(db, logs, str(compiler), effects, playlist, groups):
                added += len(logs)
            else:
                reused += len(logs)
        counts = {table: db.execute(f"SELECT count(*) FROM {table}").fetchone()[0]
                  for table in ("image", "capture", "slot", "frame")}
        cohorts = dict(db.execute("SELECT compatibility, count(*) FROM image GROUP BY compatibility"))
        stored = {image for image, in db.execute("SELECT hex FROM image")}
        if unused := sorted(groups.keys() - stored):
            print("skipped records of images without a stored capture:", *unused, file=sys.stderr)
        return dict(imported=added, reused=reused, totals=counts, images_per_cohort=cohorts)


def _reader(db_path):
    db = sqlite3.connect(Path(db_path).resolve().as_uri() + "?mode=ro", uri=True)
    db.row_factory = sqlite3.Row
    return db


def compatibility_for(db_path, hex_sha256):
    with closing(_reader(db_path)) as db:
        row = db.execute("SELECT compatibility FROM image WHERE hex=?", (hex_sha256,)).fetchone()
        require(row, f"{hex_sha256}: unknown experiment image")
        return row[0]


def captures(db_path):
    """Yield slots in acquisition order within each log. Repeated measurements stay independent."""
    with closing(_reader(db_path)) as db:
        last = None
        for row in db.execute("SELECT * FROM slot JOIN capture USING(log_sha256) ORDER BY slot.id"):
            entry = dict(row)
            if entry["hex"] != last:
                last = entry["hex"]
                key, spans = db.execute("SELECT compatibility,placement FROM image WHERE hex=?", (last,)).fetchone()
                placement = {name: tuple(span) for name, span in json.loads(spans).items()}
            frames = dict(db.execute("SELECT number, us FROM frame WHERE slot_id=? ORDER BY number", (row["id"],)))
            yield dict(entry, compatibility=key, placement=placement.copy(), frames=frames)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--db", type=Path, required=True, help="SQLite database that receives the verified captures")
    parser.add_argument("--compiler", default=hl.DEFAULT_COMPILER,
                        help="ARM compiler whose sibling binutils read the images (default %(default)s)")
    parser.add_argument("--scan", type=Path, nargs="+", required=True, help=SCAN_HELP)
    parser.add_argument("--records", type=Path, nargs="+", default=(),
                        help="Trusted image record JSON files (one record or a list per file)")
    args = parser.parse_args()
    try:
        print(json.dumps(scan(args.db, args.scan, args.compiler, args.records), indent=2))
    except (OSError, LookupError, ValueError, TypeError, hl.LayoutError, subprocess.CalledProcessError, sqlite3.Error) as exc:
        parser.exit(2, f"layout_experiments failed: {exc}\n")


if __name__ == "__main__":
    main()
