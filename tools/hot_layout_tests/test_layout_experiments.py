# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Hardware evidence import, replay isolation and cache invalidation."""

from contextlib import closing, redirect_stderr
import io
import json
from pathlib import Path
import shutil
import sqlite3
import sys
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from fixtures import TempDirCase, write_capture
import layout_experiments as experiments


class Experiments(TempDirCase):
    def setUp(self):
        super().setUp()
        self.db = self.root / "archive.sqlite"
        self.playlist = ["A", "B"]
        self.spans = {"section": (10, 8), "veneer:target": (20, 8), "itcm:.text.itcm": (0, 42)}
        for name in ("roster", "phantasm_playlist"):
            mock = patch.object(experiments.hl, name, return_value=self.playlist)
            mock.start()
            self.addCleanup(mock.stop)
        mock = patch.object(experiments, "_placement", return_value=self.spans)
        self.audit = mock.start()
        self.addCleanup(mock.stop)

    def write(self, group, index, *, focused=False, source="a", firmware="one", frame=3):
        port = f"COM{index + 3}"
        log = self.root / group / ("profile.log" if focused else f"full-sweep-{port}.log")
        folder = log.with_name(log.stem + "_image")
        folder.mkdir(parents=True, exist_ok=True)
        for ext in experiments.qp.ARTIFACTS:
            (folder / f"firmware.{ext}").write_bytes((firmware + ext).encode())
        image = experiments.qp.digest(folder / "firmware.hex")
        code = source * 40
        payload = (f"profile selected index={index} segment=0 role=standalone rows=2 rpm=480\n"
                   f"build idx={index} build=50 window=60 budget=100 margin=40 us\n"
                   f"ft 50000 2\nft 62501 {frame}\n"
                   f"build idx={1-index} build=30 window=40 budget=100 margin=60 us\n")
        write_capture(log, payload, source_sha=code, hex_sha256=image, port=port, serial=str(index + 1))
        return image

    def scan(self, *records):
        return experiments.scan(self.db, [self.root], "gcc", records)

    def test_command_reports_a_missing_scan_directory(self):
        missing = self.root / "missing"
        argv = ["experiments", "--db", str(self.db), "--scan", str(missing)]
        with patch.object(sys, "argv", argv), redirect_stderr(io.StringIO()) as errors, \
                self.assertRaises(SystemExit) as exit_code:
            experiments.main()
        self.assertEqual(exit_code.exception.code, 2)
        self.assertEqual(errors.getvalue().strip(), f"layout_experiments failed: {missing}: missing experiment directory")

    def test_named_focused_capture_preserves_receipt_binding(self):
        self.write("trial", 0, focused=True)
        path = self.root / "trial"
        for suffix in (".log", ".run.log", "_image"):
            (path / ("profile" + suffix)).rename(path / ("A" + suffix))
        with self.assertRaisesRegex(ValueError, "pass named focused logs as files"):
            experiments.scan(self.db, [path], "gcc")
        log = path / "A.log"
        with self.assertRaisesRegex(ValueError, "incomplete serial transcript"):
            experiments.scan(self.db, [log], "gcc")
        receipt = path / "A.run.log"
        receipt.write_text(receipt.read_text().replace("profile.log", "A.log"))
        self.assertEqual(experiments.scan(self.db, [log], "gcc")["imported"], 1)
        self.assertEqual(list(experiments.captures(self.db))[0]["log_path"], str(log))
        with self.assertRaisesRegex(ValueError, "expected a focused log"):
            experiments.scan(self.db, [receipt], "gcc")

    def test_named_capture_beside_a_sweep_is_reported_until_passed_as_a_file(self):
        for index in range(2):
            self.write("mixed", index)
        self.write("mixed", 0, focused=True, firmware="two")
        path = self.root / "mixed"
        for suffix in (".log", ".run.log", "_image"):
            (path / ("profile" + suffix)).rename(path / ("A" + suffix))
        log = path / "A.log"
        receipt = path / "A.run.log"
        receipt.write_text(receipt.read_text().replace("profile.log", "A.log"))
        with redirect_stderr(io.StringIO()) as errors:
            self.assertEqual(experiments.scan(self.db, [path], "gcc")["imported"], 2)
        self.assertEqual(errors.getvalue().count(str(log)), 1)
        self.assertEqual(len(errors.getvalue().splitlines()), 1)
        with redirect_stderr(io.StringIO()) as errors:
            self.assertEqual(experiments.scan(self.db, [path, log], "gcc")["imported"], 1)
        self.assertEqual(errors.getvalue(), "")

    def test_preserve_failed_sweeps_and_deduplicate_copies(self):
        for index in range(2):
            self.write("base", index)
        shutil.copytree(self.root / "base", self.root / "copy")
        summary = self.scan()
        self.assertEqual(summary["totals"], dict(image=1, capture=2, slot=2, frame=4))
        self.assertEqual(summary["reused"], 2)
        self.assertEqual(self.scan()["reused"], 4)
        self.audit.assert_called_once()
        a, b = experiments.captures(self.db)
        self.assertEqual([a["effect"], b["effect"]], self.playlist)
        self.assertEqual(a["placement"], self.spans)
        self.assertEqual(a["frames"], {2: 50000, 3: 62501})
        self.assertEqual((a["spills"], a["setup_us"], a["margin_us"]), (1, 50, 40))
        self.assertEqual((b["port"], b["serial"], b["kind"]), ("COM4", "2", "full"))
        self.assertEqual({Path(row["log_path"]).parent for row in (a, b)}, {self.root / "base"})

    def test_rescan_follows_a_moved_sweep(self):
        for index in range(2):
            self.write("base", index)
        self.scan()
        moved = (self.root / "base").rename(self.root / "moved")
        self.assertEqual(self.scan()["reused"], 2)
        self.audit.assert_called_once()
        for row in experiments.captures(self.db):
            self.assertEqual(Path(row["log_path"]), moved / f"full-sweep-{row['port']}.log")

    def test_same_objects_across_source_revisions_only_when_trusted(self):
        images = [self.write(name, 0, focused=True, firmware=name, source=source)
                  for name, source in (("one", "a"), ("two", "b"), ("three", "a"))]
        self.scan()
        rows = list(experiments.captures(self.db))
        self.assertTrue(all(row["kind"] == "focused" for row in rows))
        self.assertEqual({r["compatibility"] for r in rows}, set(images))
        path = self.root / "records.json"
        def records(digest):
            path.write_text(json.dumps([dict(hex_sha256=hex_sha, playlist=self.playlist,
                                             object_digests={"obj.o": digest}) for hex_sha in images[:2]]))
        records("c" * 64)
        self.assertEqual(self.scan(path)["imported"], 0)
        self.scan()
        a, b, c = (experiments.compatibility_for(self.db, image) for image in images)
        self.assertEqual(a, b)
        self.assertNotEqual(a, c)
        records("d" * 64)
        with self.assertRaisesRegex(ValueError, "conflicting"):
            self.scan(path)
        records("4")
        with self.assertRaisesRegex(ValueError, "pre-link"):
            self.scan(path)

    def test_records_of_images_without_a_capture_are_named(self):
        image = self.write("one", 0, focused=True)
        path = self.root / "records.json"
        path.write_text(json.dumps([dict(hex_sha256=hex_sha, playlist=self.playlist, object_digests={"obj.o": "c" * 64})
                                    for hex_sha in (image, "e" * 64)]))
        with redirect_stderr(io.StringIO()) as errors:
            self.assertEqual(self.scan(path)["imported"], 1)
        self.assertIn("e" * 64, errors.getvalue())
        self.assertNotIn(image, errors.getvalue())

    def test_incomplete_pair_and_mixed_capture_fail(self):
        self.write("pair", 0)
        with self.assertRaisesRegex(ValueError, "paired sweeps"):
            self.scan()
        self.write("pair", 1, source="b")
        with self.assertRaisesRegex(ValueError, "mixed capture"):
            self.scan()
        self.assertFalse(list(experiments.captures(self.db)))

    def test_changed_receipt_is_revalidated(self):
        self.write("run", 0, focused=True)
        self.scan()
        (self.root / "run/profile.run.log").write_text("invalid receipt")
        with self.assertRaisesRegex(ValueError, "receipt"):
            self.scan()

    def test_reimport_refreshes_receipt_digest(self):
        self.write("run", 0, focused=True)
        self.scan()
        moved = (self.root / "run").rename(self.root / "moved")
        receipt = moved / "profile.run.log"
        receipt.write_text(receipt.read_text().replace("location=usb", "location=usb2"))
        self.assertEqual(self.scan()["reused"], 1)
        capture, = experiments.captures(self.db)
        self.assertEqual(capture["receipt_sha256"], experiments.qp.digest(receipt))
        self.assertEqual(Path(capture["log_path"]), moved / "profile.log")

    def test_missing_frame_rolls_back_import(self):
        self.write("a", 0, focused=True)
        self.write("b", 0, focused=True, frame=4)
        with self.assertRaisesRegex(ValueError, "frame"):
            self.scan()
        self.assertFalse(list(experiments.captures(self.db)))

    def test_changed_elf_invalidates_cached_placement(self):
        self.write("run", 0, focused=True)
        self.scan()
        (self.root / "run/profile_image/firmware.elf").write_bytes(b"other")
        self.audit.side_effect = ValueError("wrong ELF")
        with self.assertRaisesRegex(ValueError, "wrong ELF"):
            self.scan()
        self.assertEqual(self.audit.call_count, 2)

    def test_edited_placement_code_recomputes_the_stored_placement(self):
        self.write("run", 0, focused=True)
        self.scan()
        moved = dict(self.spans, section=(12, 8))
        self.audit.return_value = moved
        self.assertEqual(self.scan()["reused"], 1)
        self.assertEqual(next(experiments.captures(self.db))["placement"], self.spans)
        with patch.object(experiments.lc, "code_digest", return_value="edited"):
            self.write("repeat", 1, focused=True)
            self.assertEqual(self.scan()["reused"], 1)
            self.assertEqual([row["placement"] for row in experiments.captures(self.db)], [moved, moved])
            calls = self.audit.call_count
            self.assertEqual(self.scan()["reused"], 2)
            self.assertEqual(self.audit.call_count, calls)
            self.audit.return_value = self.spans
            self.write("third", 0, focused=True, source="b")
            with self.assertRaisesRegex(ValueError, "inconsistent placement"):
                self.scan()

    def test_archive_without_code_digests_is_upgraded(self):
        self.write("run", 0, focused=True)
        self.scan()
        with closing(sqlite3.connect(self.db)) as db, db:
            db.execute("ALTER TABLE image DROP COLUMN code")
            db.execute("ALTER TABLE capture DROP COLUMN parser")
            db.execute("PRAGMA user_version = 1")
        moved = dict(self.spans, section=(12, 8))
        self.audit.return_value = moved
        for _ in range(2):
            self.assertEqual(self.scan()["reused"], 1)
            self.assertEqual(self.audit.call_count, 2)
        self.assertEqual(next(experiments.captures(self.db))["placement"], moved)

    def test_capture_of_another_parser_is_read_again(self):
        self.write("run", 0, focused=True)
        self.write("other", 1, focused=True, firmware="two")
        totals = self.scan()["totals"]
        parsed = list(experiments.captures(self.db))
        for name, outdate in (("edited", ("UPDATE capture SET parser='old'",)),
                              ("unversioned", ("ALTER TABLE capture DROP COLUMN parser", "PRAGMA user_version = 2"))):
            with self.subTest(name):
                with closing(sqlite3.connect(self.db)) as db, db:
                    for statement in (*outdate, "UPDATE frame SET us=1", "UPDATE slot SET spills=9"):
                        db.execute(statement)
                summary = self.scan()
                self.assertEqual((summary["reused"], summary["totals"]), (2, totals))
                rows = list(experiments.captures(self.db))
                self.assertEqual([dict(row, id=0) for row in rows], [dict(row, id=0) for row in parsed])
                calls = self.audit.call_count
                self.scan()
                self.assertEqual(self.audit.call_count, calls)

    def test_roster_change_revalidates_and_reuses_archived_sweep(self):
        for index in range(2):
            self.write("pair", index)
        expected = self.scan()["totals"]
        with patch.object(experiments.hl, "roster", return_value=[*self.playlist, "C"]):
            summary = self.scan()
            self.assertEqual(summary["totals"], expected)
            self.assertEqual(summary["reused"], 2)
            self.assertEqual(self.audit.call_count, 2)
            self.assertEqual(self.scan()["reused"], 2)
            self.assertEqual(self.audit.call_count, 2)


if __name__ == "__main__":
    unittest.main()
