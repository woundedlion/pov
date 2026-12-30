# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Tests for the content-addressed caches of the flash layout tools."""

from __future__ import annotations

from dataclasses import dataclass
import io
import json
import os
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))

import armv7m_trace as at  # noqa: E402
from fixtures import TempDirCase, make_trace  # noqa: E402
import flash_layout as fl  # noqa: E402
import hot_layout as hl  # noqa: E402
import layout_audit  # noqa: E402
import layout_cache as lc  # noqa: E402
import layout_compact as compact  # noqa: E402
import layout_records as lr  # noqa: E402
import layout_trace_expand as expand  # noqa: E402


@dataclass(frozen=True)
class _Workload:
    frame_range: tuple[int, int]


def _trace_payload(**changes) -> dict:
    return make_trace("w", (lr.ByteRun("section", 0, 2),), anchor_us=None).to_dict() | changes


class LayoutCacheTests(TempDirCase):
    def test_interrupted_atomic_writes_preserve_the_file_and_remove_temporaries(self) -> None:
        for write in (lc.write_json_atomic, at.write_trace_json, expand._write, layout_audit.write):
            path = self.root / write.__module__ / "checkpoint.json"
            write(path, {"step": 1})
            for operation in ("fsync", "replace"):
                with (self.subTest(module=write.__module__, operation=operation),
                      patch.object(lc.os, operation, side_effect=KeyboardInterrupt)):
                    with self.assertRaises(KeyboardInterrupt):
                        write(path, {"step": 2})
                    self.assertEqual(json.loads(path.read_bytes()), {"step": 1})
                    self.assertEqual(list(path.parent.iterdir()), [path])

    def test_json_inputs_may_start_with_a_byte_order_mark(self) -> None:
        path = self.root / "input.json"
        path.write_text('{"name": "\u00b5s"}', encoding="utf-8-sig")
        for read in (lc.read_json, fl.load_json, at.read_trace_json, hl._read_recipe):
            with self.subTest(module=read.__module__):
                self.assertEqual(read(path), {"name": "\u00b5s"})
        path.write_text('{"schema": 1, "playlist": [], "inputs": {}, "veneers": {}, "gates": {}, "regions": {}}',
                        encoding="utf-8-sig")
        command = ["layout_audit.py", "compare", str(path), str(path), "--output", str(self.root / "drift.json")]
        with patch.object(sys, "argv", command):
            self.assertEqual(layout_audit.main(), 0)

    def test_truncated_gzip_is_an_input_error(self) -> None:
        path = self.root / "trace.json.gz"
        at.write_trace_json(path, _trace_payload())
        path.write_bytes(path.read_bytes()[:-1])
        with self.assertRaisesRegex(ValueError, r"trace\.json\.gz: damaged gzip file"):
            lc.read_json_object(path)
        with patch.object(sys, "stderr", io.StringIO()) as errors:
            self.assertEqual(fl.main(["trace", "--input", str(path), "--output", str(self.root / "out.json")]), 2)
        self.assertIn(f"flash_layout trace failed: {path}: damaged gzip file", errors.getvalue())

    def test_interrupted_trace_conversion_removes_its_temporary(self) -> None:
        window = {"frame": 2, "runs": [{"selector": "section", "offset": 0, "length": 2}]}
        for name, windows, patched, error in (
            ("interrupted", [window], {"side_effect": KeyboardInterrupt}, KeyboardInterrupt),
            ("malformed", [window, {"frame": 3, "runs": [dict(window["runs"][0], offset=-1)]}], {}, ValueError),
        ):
            source, cache_dir = self.root / f"{name}.json", self.root / name
            at.write_trace_json(source, _trace_payload(windows=windows))
            with self.subTest(name), patch.object(compact.os, "replace", **patched) as publish:
                with self.assertRaises(error):
                    compact.ensure_compact_trace(source, cache_dir)
                self.assertEqual(publish.called, name == "interrupted")
                self.assertEqual(list(cache_dir.iterdir()), [])

    def test_compact_trace_names_the_overflowing_run(self) -> None:
        for field in ("offset", "repeat"):
            with self.subTest(field=field):
                source = self.root / f"{field}.json"
                run = {"selector": "section", "offset": 0, "length": 2}
                run[field] = 2**32
                at.write_trace_json(source, _trace_payload(windows=[{"frame": 2, "runs": [run]}]))
                with self.assertRaises(ValueError) as error:
                    compact.ensure_compact_trace(source)
                self.assertIn(str(source), str(error.exception))
                self.assertIn("section", str(error.exception))
                self.assertIn(f"{field}={2**32}", str(error.exception))

    def test_compact_trace_follows_an_edit_with_a_restored_modification_time(self) -> None:
        source, cache = self.root / "trace.json", self.root / "compact"
        at.write_trace_json(source, _trace_payload())
        self.assertEqual(compact.ensure_compact_trace(source, cache).windows[0].frame, 2)
        before = source.stat()
        source.write_bytes(source.read_bytes().replace(b'"frame":2', b'"frame":3'))
        os.utime(source, ns=(before.st_atime_ns, before.st_mtime_ns))
        after = source.stat()
        self.assertEqual((after.st_size, after.st_mtime_ns), (before.st_size, before.st_mtime_ns))
        self.assertEqual(compact.ensure_compact_trace(source, cache).windows[0].frame, 3)

    def test_truncated_compact_runs_are_rebuilt(self) -> None:
        source = self.root / "trace.json"
        at.write_trace_json(source, _trace_payload())
        runs_path = compact.ensure_compact_trace(source).runs_bin_path
        original = runs_path.read_bytes()
        runs_path.write_bytes(original[:-1])
        restored = compact.ensure_compact_trace(source)
        self.assertEqual(restored.runs_bin_path.read_bytes(), original)

    def test_damaged_compact_metadata_is_refused(self) -> None:
        source, cache = self.root / "trace.json", self.root / "compact"
        at.write_trace_json(source, _trace_payload())
        compact.ensure_compact_trace(source, cache)
        path, = cache.glob("*.meta.json")
        stored = json.loads(path.read_bytes())
        for key in ("windows", "selectors", "edges", "unknowns"):
            path.write_text(json.dumps({k: v for k, v in stored.items() if k != key}), encoding="utf-8")
            with self.subTest(key), self.assertRaisesRegex(ValueError, f"meta.json: missing key '{key}'"):
                compact.ensure_compact_trace(source, cache)

    def test_compact_and_full_loaders_read_the_same_header(self) -> None:
        fields = ("workload_id", "evidence_level", "trace_source", "device_validated", "has_device_observation",
                  "control_flow_matched", "render_output_matched", "simulator_self_check_only", "unknowns")
        unvalidated = _trace_payload(device_validated=False)
        del unvalidated["control_flow_matched"], unvalidated["render_output_matched"]
        for name, payload in (("full", _trace_payload()), ("no-flags", unvalidated),
                              ("host", _trace_payload(trace_source="host_build"))):
            source = self.root / f"{name}.json"
            at.write_trace_json(source, payload)
            with self.subTest(name):
                record = lr.TraceRecord.from_dict(payload)
                meta = compact.ensure_compact_trace(source, self.root / "compact")
                self.assertEqual([getattr(meta, f) for f in fields], [getattr(record, f) for f in fields])
                self.assertEqual(record.device_validated, name == "full")
                self.assertEqual(record.control_flow_matched, name != "no-flags")

    def test_both_loaders_reject_the_same_invalid_traces(self) -> None:
        unmatched = _trace_payload()
        del unmatched["control_flow_matched"]
        cases = {"unmatched": (unmatched, ValueError),
                 "lossy": (_trace_payload(lost_events={"dropped": 1}), ValueError),
                 "repeated": (_trace_payload(windows=_trace_payload()["windows"] * 2), ValueError)}
        for field in ("trace_source", "evidence_level"):
            payload = _trace_payload()
            del payload[field]
            cases[field] = (payload, KeyError)
        for name, (payload, error) in cases.items():
            source = self.root / f"{name}.json"
            at.write_trace_json(source, payload)
            with self.subTest(name):
                with self.assertRaises(error):
                    lr.TraceRecord.from_dict(payload)
                with self.assertRaises(error):
                    compact.ensure_compact_trace(source, self.root / "compact")

    def test_digest_ignores_mapping_and_set_order(self) -> None:
        a = {"b": [1, 2], "a": {"y": frozenset({3, 1}), "x": 0.5}, ("k", 1): "tuple-key"}
        b = {("k", 1): "tuple-key", "a": {"x": 0.5, "y": frozenset({1, 3})}, "b": [1, 2]}
        self.assertEqual(lc.digest(a), lc.digest(b))
        self.assertNotEqual(lc.digest({"b": [2, 1]}), lc.digest({"b": [1, 2]}))

    def test_digest_covers_dataclass_fields(self) -> None:
        self.assertEqual(lc.digest(_Workload((2, 9))), lc.digest(_Workload((2, 9))))
        self.assertNotEqual(lc.digest(_Workload((2, 9))), lc.digest(_Workload((2, 10))))

    def test_put_then_get_returns_payload_and_files(self) -> None:
        cache = lc.StageCache(self.root / "cache")
        src = self.root / "trace.json.gz"
        src.write_bytes(b"trace-bytes")
        key = cache.key("traces", {"effect": "ForkFest"})
        self.assertIsNone(cache.get("traces", key))
        cache.put("traces", key, {"floor": 1.5}, files={"trace.json.gz": src})
        self.assertEqual(cache.get("traces", key), {"floor": 1.5})
        self.assertEqual((cache.entry_dir("traces", key) / "trace.json.gz").read_bytes(), b"trace-bytes")
        self.assertEqual(cache.summary(), "cache: traces=1hit/1miss")

    def test_existing_entry_is_kept_unless_replaced(self) -> None:
        cache = lc.StageCache(self.root / "cache")
        key = cache.key("search", {"seeds": [1]})
        cache.put("search", key, {"decision": "first"})
        cache.put("search", key, {"decision": "second"})
        self.assertEqual(cache.get("search", key), {"decision": "first"})
        cache.put("search", key, {"decision": "third"}, replace=True)
        self.assertEqual(cache.get("search", key), {"decision": "third"})

    def test_put_accepts_a_concurrent_publish_only_when_reuse_is_allowed(self) -> None:
        rename = os.replace
        for replace, bypass in ((False, False), (True, False), (False, True)):
            with self.subTest(replace=replace, bypass=bypass):
                root = self.root / f"cache-{replace}-{bypass}"
                cache = lc.StageCache(root, bypass=("search",) if bypass else ())
                key = cache.key("search", {})
                entry = cache.entry_dir("search", key)
                peer = lc.StageCache(self.root / "peer")
                peer.put("search", key, {"score": 1})

                def publish_first(src, dst):
                    rename(peer.entry_dir("search", key), dst)
                    rename(src, dst)

                with patch.object(lc.os, "replace", side_effect=publish_first):
                    if replace or bypass:
                        with self.assertRaises(OSError):
                            cache.put("search", key, {"score": 2}, replace=replace)
                    else:
                        cache.put("search", key, {"score": 2})
                self.assertEqual(lc.StageCache(root).get("search", key), {"score": 1})
                self.assertEqual(list(entry.parent.iterdir()), [entry])

    def test_put_refills_incomplete_entry(self) -> None:
        cache = lc.StageCache(self.root / "cache")
        key = cache.key("relink", {"recipe": {}})
        entry = cache.entry_dir("relink", key)
        entry.mkdir(parents=True)
        (entry / "stale.elf").write_bytes(b"stale")
        self.assertIsNone(cache.get("relink", key))
        cache.put("relink", key, {"hex": "new"})
        self.assertEqual(cache.get("relink", key), {"hex": "new"})
        self.assertFalse((entry / "stale.elf").exists())

    def test_failed_replacement_restores_entry(self) -> None:
        cache = lc.StageCache(self.root / "cache")
        key = cache.key("search", {})
        entry = cache.entry_dir("search", key)
        cache.put("search", key, {"score": 1})
        rename = lc.os.replace
        locked = True

        def interrupt(src, dst):
            nonlocal locked
            if dst == entry and locked:
                locked = False
                raise PermissionError("locked")
            rename(src, dst)

        with patch.object(lc.os, "replace", side_effect=interrupt):
            with self.assertRaisesRegex(PermissionError, "locked"):
                cache.put("search", key, {"score": 2}, replace=True)
        self.assertEqual(cache.get("search", key), {"score": 1})
        self.assertEqual(list(entry.parent.iterdir()), [entry])

    def test_bypassed_stage_misses_and_overwrites(self) -> None:
        root = self.root / "cache"
        warm = lc.StageCache(root)
        key = warm.key("relink", {"recipe": {}})
        warm.put("relink", key, {"hex": "old"})
        rebuild = lc.StageCache(root, bypass=("relink",))
        self.assertIsNone(rebuild.get("relink", key))
        rebuild.put("relink", key, {"hex": "new"})
        self.assertEqual(lc.StageCache(root).get("relink", key), {"hex": "new"})

    def test_get_rejects_entries_older_than_max_age(self) -> None:
        cache = lc.StageCache(self.root / "cache")
        key = cache.key("captures", {"hex": "h"})
        cache.put("captures", key, {"runs": []})
        entry_json = cache.entry_dir("captures", key) / "entry.json"
        body = json.loads(entry_json.read_text(encoding="utf-8"))
        body["created"] -= 3600.0
        entry_json.write_text(json.dumps(body), encoding="utf-8")
        self.assertIsNone(cache.get("captures", key, max_age_s=60.0))
        self.assertEqual(cache.get("captures", key, max_age_s=7200.0), {"runs": []})

    def test_code_digest_tracks_file_content(self) -> None:
        tool = self.root / "tool.py"
        with patch.object(lc, "TOOLS_DIR", self.root):
            tool.write_bytes(b"version = 1")
            original = lc.code_digest((tool.name,))
            tool.write_bytes(b"version = 2")
            self.assertNotEqual(lc.code_digest((tool.name,)), original)
            tool.write_bytes(b"version = 1")
            self.assertEqual(lc.code_digest((tool.name,)), original)
            self.assertNotEqual(lc.code_digest((tool.name, "missing.py")), original)


if __name__ == "__main__":
    unittest.main()
