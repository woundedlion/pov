# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Tests for authored preset timings."""

from __future__ import annotations

from contextlib import redirect_stderr
import io
from pathlib import Path
import struct
import sys
import tempfile
import unittest
from unittest.mock import patch

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
import hot_layout as hl  # noqa: E402
import layout_coverage as cov  # noqa: E402
from test_armv7m_trace import _build_minimal_elf32  # noqa: E402


class AuthoredTimingTests(unittest.TestCase):
    def test_timing_tables_must_exist_and_match_the_preset_count(self) -> None:
        blob = _build_minimal_elf32([
            (".timing.Fixed", 0, struct.pack("<I", 0)),
            (".timing.Dynamic", 0, struct.pack("<I", 0xFFFFFFFF)),
            (".timing.Show", 0, struct.pack("<5I", 2, 60, 5, 120, 0)),
            (".timing.Short", 0, struct.pack("<I", 1)),
        ])
        self.assertEqual(cov._decode_timings(blob, ["Show", "Fixed", "Dynamic"]),
                         {"Show": [(60, 5), (120, 0)], "Fixed": [], "Dynamic": None})
        with self.assertRaisesRegex(ValueError, "Missing: missing timing section"):
            cov._decode_timings(blob, ["Missing"])
        with self.assertRaisesRegex(ValueError, "Short: invalid timing table"):
            cov._decode_timings(blob, ["Short"])

    def test_missing_preset_schedule_warns_and_exports_slot(self):
        import qualify_phantasm as qp

        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            output = root / "phases.csv"
            names = ["Fixed", "Dynamic"]
            boards = []
            for i, name in enumerate(names):
                (root / f"full-sweep-{i}.log").write_text("build idx=0\nbuild idx=1\n")
                boards.append({"slots": [{"effect": name, "frames": 8}]})
            errors = io.StringIO()
            with patch.object(sys, "argv", ["export", "--profile", temp, "--output", str(output)]), \
                    patch.object(hl, "phantasm_playlist", return_value=names), \
                    patch.object(qp, "digest", return_value="image"), \
                    patch.object(qp, "certificate", return_value={"boards": boards}), \
                    patch.object(cov, "authored_timings", return_value={"Fixed": [], "Dynamic": None}), \
                    redirect_stderr(errors):
                cov.main()
            self.assertIn("Dynamic: no static preset schedule", errors.getvalue())
            self.assertNotIn("Fixed", errors.getvalue())
            self.assertEqual(cov.read_phases(output, "image")["Dynamic"], [cov.Phase(None, "slot", 2, 9)])


if __name__ == "__main__":
    unittest.main()
