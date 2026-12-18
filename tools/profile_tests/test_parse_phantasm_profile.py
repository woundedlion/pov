# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Checks that a full-image sweep ranks complete, comparable slots."""

from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import parse_phantasm_profile as profile


class FullPlaylistReportTests(unittest.TestCase):
    def setUp(self):
        fixture = tempfile.TemporaryDirectory()
        self.addCleanup(fixture.cleanup)
        self.directory = Path(fixture.name)

    def make_log(self, index, following, render, image='b'):
        path = self.directory / f'capture-{index}.log'
        path.write_text(
            f'profile selected index={index} segment=0 role=standalone rows=2 rpm=480\n'
            f'build idx={index} build=73000 window=74000 budget=250000\n'
            f'ft {render} 2\n'
            f'build idx={following} build=5000 window=8000 budget=250000\n'
            f'profile provenance: source_sha={"a" * 40}\n'
            f'profile provenance: phantasm_hex_sha256={image * 64}\n',
            encoding='utf-8',
        )
        return path

    def test_orders_by_live_peak_and_excludes_build_time(self):
        first = self.make_log(0, 1, 50000)
        second = self.make_log(1, 0, 63500)
        _, slots = profile.compare(['A', 'B'], [first, second], {'A': {}, 'B': {}})
        self.assertEqual([(slot.effect, slot.peak, slot.spills) for slot in slots],
                         [('B', 63500, 1), ('A', 50000, 0)])

    def test_rejects_a_different_firmware(self):
        first = self.make_log(0, 1, 50000)
        second = self.make_log(1, 0, 63500, image='c')
        with self.assertRaisesRegex(ValueError, 'firmware hashes differ'):
            profile.compare(['A', 'B'], [first, second], {'A': {}, 'B': {}})
