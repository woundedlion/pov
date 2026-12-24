# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Behavioral tests for the `layout_pipeline` content-addressed stage cache."""

from __future__ import annotations

from dataclasses import dataclass
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))

import armv7m_trace as at  # noqa: E402
import layout_cache as lc  # noqa: E402
import layout_compact as compact  # noqa: E402
import layout_trace_expand as expand  # noqa: E402


@dataclass(frozen=True)
class _Workload:
    workload_id: str
    frame_range: tuple[int, int]


class LayoutCacheTests(unittest.TestCase):
    def setUp(self) -> None:
        fixture = tempfile.TemporaryDirectory()
        self.addCleanup(fixture.cleanup)
        self.tmp = Path(fixture.name)

    def test_interrupted_atomic_writes_preserve_the_file_and_remove_temporaries(self) -> None:
        for write in (lc.write_json_atomic, at.write_trace_json, expand._write):
            path = self.tmp / write.__module__ / "checkpoint.json"
            write(path, {"step": 1})
            for operation in ("fsync", "replace"):
                with (self.subTest(module=write.__module__, operation=operation),
                      patch.object(lc.os, operation, side_effect=KeyboardInterrupt)):
                    with self.assertRaises(KeyboardInterrupt):
                        write(path, {"step": 2})
                    self.assertEqual(json.loads(path.read_bytes()), {"step": 1})
                    self.assertEqual(list(path.parent.iterdir()), [path])

    def test_interrupted_trace_conversion_removes_its_temporary(self) -> None:
        window = {"frame": 2, "runs": [["section", 0, 2]]}
        for name, windows, patched, error in (
            ("interrupted", [window], {"side_effect": KeyboardInterrupt}, KeyboardInterrupt),
            ("malformed", [window, {"frame": 3, "runs": [["section", -1, 2]]}], {}, OverflowError),
        ):
            source, cache_dir = self.tmp / f"{name}.json", self.tmp / name
            at.write_trace_json(source, {"workload_id": "w", "windows": windows})
            with self.subTest(name), patch.object(compact.os, "replace", **patched) as publish:
                with self.assertRaises(error):
                    compact.ensure_compact_trace(source, cache_dir)
                self.assertEqual(publish.called, name == "interrupted")
                self.assertEqual(list(cache_dir.iterdir()), [])

    def test_digest_ignores_mapping_and_set_order(self) -> None:
        a = {"b": [1, 2], "a": {"y": frozenset({3, 1}), "x": 0.5}, ("k", 1): "tuple-key"}
        b = {("k", 1): "tuple-key", "a": {"x": 0.5, "y": frozenset({1, 3})}, "b": [1, 2]}
        self.assertEqual(lc.digest(a), lc.digest(b))
        self.assertNotEqual(lc.digest({"b": [2, 1]}), lc.digest({"b": [1, 2]}))

    def test_digest_covers_dataclass_fields(self) -> None:
        self.assertEqual(lc.digest(_Workload("w", (2, 9))), lc.digest(_Workload("w", (2, 9))))
        self.assertNotEqual(lc.digest(_Workload("w", (2, 9))), lc.digest(_Workload("w", (2, 10))))

    def test_put_then_get_returns_payload_and_files(self) -> None:
        cache = lc.StageCache(self.tmp / "cache")
        src = self.tmp / "trace.json.gz"
        src.write_bytes(b"trace-bytes")
        key = cache.key("traces", {"effect": "ForkFest"})
        self.assertIsNone(cache.get("traces", key))
        cache.put("traces", key, {"floor": 1.5}, files={"trace.json.gz": src})
        self.assertEqual(cache.get("traces", key), {"floor": 1.5})
        self.assertEqual((cache.entry_dir("traces", key) / "trace.json.gz").read_bytes(), b"trace-bytes")
        self.assertEqual(cache.summary(), "cache: traces=1hit/1miss")

    def test_existing_entry_is_kept_unless_replaced(self) -> None:
        cache = lc.StageCache(self.tmp / "cache")
        key = cache.key("search", {"seeds": [1]})
        cache.put("search", key, {"decision": "first"})
        cache.put("search", key, {"decision": "second"})
        self.assertEqual(cache.get("search", key), {"decision": "first"})
        cache.put("search", key, {"decision": "third"}, replace=True)
        self.assertEqual(cache.get("search", key), {"decision": "third"})

    def test_put_refills_incomplete_entry(self) -> None:
        cache = lc.StageCache(self.tmp / "cache")
        key = cache.key("relink", {"recipe": {}})
        entry = cache.entry_dir("relink", key)
        entry.mkdir(parents=True)
        (entry / "stale.elf").write_bytes(b"stale")
        self.assertIsNone(cache.get("relink", key))
        cache.put("relink", key, {"hex": "new"})
        self.assertEqual(cache.get("relink", key), {"hex": "new"})
        self.assertFalse((entry / "stale.elf").exists())

    def test_failed_replacement_restores_entry(self) -> None:
        cache = lc.StageCache(self.tmp / "cache")
        key = cache.key("search", {})
        entry = cache.put("search", key, {"score": 1})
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
        root = self.tmp / "cache"
        warm = lc.StageCache(root)
        key = warm.key("relink", {"recipe": {}})
        warm.put("relink", key, {"hex": "old"})
        rebuild = lc.StageCache(root, bypass=("relink",))
        self.assertIsNone(rebuild.get("relink", key))
        rebuild.put("relink", key, {"hex": "new"})
        self.assertEqual(lc.StageCache(root).get("relink", key), {"hex": "new"})

    def test_get_rejects_entries_older_than_max_age(self) -> None:
        cache = lc.StageCache(self.tmp / "cache")
        key = cache.key("captures", {"hex": "h"})
        cache.put("captures", key, {"runs": []})
        entry_json = cache.entry_dir("captures", key) / "entry.json"
        body = json.loads(entry_json.read_text(encoding="utf-8"))
        body["created"] -= 3600.0
        entry_json.write_text(json.dumps(body), encoding="utf-8")
        self.assertIsNone(cache.get("captures", key, max_age_s=60.0))
        self.assertEqual(cache.get("captures", key, max_age_s=7200.0), {"runs": []})

    def test_code_digest_tracks_file_content(self) -> None:
        tool = self.tmp / "tool.py"
        with patch.object(lc, "TOOLS_DIR", self.tmp):
            tool.write_bytes(b"version = 1")
            original = lc.code_digest((tool.name,))
            tool.write_bytes(b"version = 2")
            self.assertNotEqual(lc.code_digest((tool.name,)), original)
            tool.write_bytes(b"version = 1")
            self.assertEqual(lc.code_digest((tool.name,)), original)
            self.assertNotEqual(lc.code_digest((tool.name, "missing.py")), original)


if __name__ == "__main__":
    unittest.main()
