# Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
# Licensed under the PolyForm Noncommercial License 1.0.0
"""Checks that a full-image sweep ranks complete, comparable slots."""

import csv
from pathlib import Path
import subprocess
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

    def make_log(self, index, following, render, image='b', frame=2, dirty=False,
                 segment=0, role='standalone'):
        path = self.directory / f'capture-{index}.log'
        path.write_text(
            f'profile selected index={index} segment={segment} role={role} rows=2 rpm=480\n'
            f'build idx={index} build=73000 window=74000 budget=250000\n'
            f'ft {render} {frame}\n'
            f'build idx={following} build=5000 window=8000 budget=250000\n'
            f'profile provenance: source_sha={"a" * 40}\n'
            f'profile provenance: phantasm_hex_sha256={image * 64}\n'
            + ('profile provenance: source_dirty=1\n' if dirty else ''),
            encoding='utf-8',
        )
        return path

    def test_orders_by_live_peak_and_excludes_build_time(self):
        first = self.make_log(0, 1, 50000)
        second = self.make_log(1, 0, 63500)
        _, slots = profile.compare(['A', 'B'], [first, second])
        self.assertEqual([(slot.effect, slot.peak, slot.spills) for slot in slots],
                         [('B', 63500, 1), ('A', 50000, 0)])

    def run_report(self, previous, output, *logs, check=True):
        playlist = self.directory / 'playlist.def'
        playlist.write_text('show(A, 1)\nshow(B, 1)\n', encoding='utf-8')
        return subprocess.run(
            [sys.executable, profile.__file__, '--playlist', str(playlist),
             '--previous', str(previous), '--csv', str(output),
             '--markdown', str(output.with_suffix('.md')), *map(str, logs)],
            check=check, capture_output=True, text=True)

    def test_full_sweep_csv_can_be_the_baseline(self):
        previous = self.directory / 'sweep.csv'
        previous.write_text(
            'Effect,Board,Peak ms,Peak frame,Spills,Draws\nA,COM4,48.5,7,0,10\nB,COM3,65.1,5,3,20\n',
            encoding='utf-8')
        output = self.directory / 'report.csv'
        first = self.make_log(0, 1, 50000)
        second = self.make_log(1, 0, 63500)
        second.write_text(second.read_text(encoding='utf-8').replace(
            'ft 63500 2', 'ft 50000 2\nft 63500 3\nft 63500 4\nft 55000 5'), encoding='utf-8')
        self.run_report(previous, output, first, second)
        with output.open(encoding='utf-8', newline='') as stream:
            rows = list(csv.DictReader(stream))
        self.assertEqual([(r['Effect'], r['Peak frame']) for r in rows], [('B', '3'), ('A', '2')])
        self.assertEqual([(r['Effect'], r['Delta ms'], r['Previous spills/live']) for r in rows],
                         [('B', '-1.600', '3/20'), ('A', '+1.500', '0/10')])

    def test_playlist_changes_only_affect_baseline_columns(self):
        previous = self.directory / 'sweep.csv'
        previous.write_text('Effect,Peak ms,Spills,Draws\nA,48.5,0,1\nC,65.1,1,2\n', encoding='utf-8')
        output = self.directory / 'report.csv'
        self.run_report(previous, output, self.make_log(0, 1, 50000), self.make_log(1, 0, 63500))
        with output.open(encoding='utf-8', newline='') as stream:
            rows = list(csv.DictReader(stream))
        self.assertEqual([(r['Effect'], r['New peak ms'], r['Delta ms'], r['Previous peak ms'],
                           r['Previous spills/live']) for r in rows],
                         [('B', '63.500', 'n/a', 'n/a', 'n/a'), ('A', '50.000', '+1.500', '48.500', '0/1')])
        markdown = output.with_suffix('.md').read_text(encoding='utf-8')
        self.assertIn('| B | 63.500 | 2 | n/a | n/a | 1/1 | n/a |', markdown)

    def test_report_csv_can_be_the_next_baseline(self):
        previous = self.directory / 'sweep.csv'
        previous.write_text(
            'Effect,Peak ms,Spills,Draws\nA,48.5,0,1\nB,65.1,1,2\n',
            encoding='utf-8')
        first = self.directory / 'first.csv'
        self.run_report(previous, first, self.make_log(0, 1, 50000, dirty=True),
                        self.make_log(1, 0, 63500, dirty=True))
        markdown = first.with_suffix('.md').read_text(encoding='utf-8')
        self.assertIn('with uncommitted changes', markdown)
        self.assertIn('segment 0 (standalone)', markdown)
        second = self.directory / 'second.csv'
        logs = (self.make_log(0, 1, 50000), self.make_log(1, 0, 63500, frame=4))
        self.run_report(previous, first, *logs)
        markdown = first.with_suffix('.md').read_text(encoding='utf-8')
        self.assertIn('Warning: B is missing 2 scheduled frame(s).', markdown)
        self.assertNotIn('Warning: A', markdown)
        self.run_report(first, second, *logs)
        with second.open(encoding='utf-8', newline='') as stream:
            rows = list(csv.DictReader(stream))
        self.assertEqual([(r['Effect'], r['Previous peak ms'], r['Delta ms'], r['Previous spills/live'])
                          for r in rows], [('B', '63.500', '+0.000', '1/1'), ('A', '50.000', '+0.000', '0/1')])

    def test_bad_input_is_a_usage_error(self):
        logs = self.make_log(0, 1, 50000), self.make_log(1, 0, 63500)
        other = self.directory / 'other.log'
        other.write_text(logs[1].read_text(encoding='utf-8').replace('b' * 64, 'c' * 64), encoding='utf-8')
        columns = 'Effect,Peak ms,Spills,Draws\n'
        for name, text, captures, message in (
                ('missing capture', columns + 'A,1,0,1\nB,1,0,1\n', logs[:1], "Missing ['B']"),
                ('firmware', columns + 'A,1,0,1\nB,1,0,1\n', (logs[0], other), 'firmware hashes differ'),
                ('no previous', None, logs, 'previous.csv'),
                ('no log', columns + 'A,1,0,1\nB,1,0,1\n', (self.directory / 'gone.log',), 'gone.log'),
                ('no effect', 'Name,Peak ms,Spills,Draws\nA,1,0,1\n', logs, 'missing column Effect'),
                ('no peak', 'Effect,Spills,Draws\nA,0,1\n', logs, 'missing a peak column'),
                ('no spills', 'Effect,Peak ms,Draws\nA,1,1\n', logs, 'missing column Spills'),
                ('bad peak', columns + 'A,fast,0,1\n', logs, 'previous.csv:2: malformed row')):
            with self.subTest(name=name):
                previous = self.directory / 'previous.csv'
                previous.unlink(missing_ok=True)
                if text is not None:
                    previous.write_text(text, encoding='utf-8')
                result = self.run_report(previous, self.directory / 'report.csv', *captures, check=False)
                self.assertEqual(result.returncode, 2, result.stderr)
                self.assertNotIn('Traceback', result.stderr)
                self.assertIn(message, result.stderr)
                self.assertFalse((self.directory / 'report.csv').exists())

    def test_rejects_a_malformed_final_draw(self):
        log = self.make_log(0, 1, 41000)
        log.write_text(log.read_text(encoding='utf-8').replace(
            'ft 41000 2', 'ft 41000 2\nft 42000 3\nft 61000 ?'), encoding='utf-8')
        with self.assertRaisesRegex(ValueError, 'malformed draw'):
            profile.capture(log, ['A', 'B'])

    def test_rejects_a_different_firmware(self):
        first = self.make_log(0, 1, 50000)
        second = self.make_log(1, 0, 63500, image='c')
        with self.assertRaisesRegex(ValueError, 'firmware hashes differ'):
            profile.compare(['A', 'B'], [first, second])

    def test_rejects_mixed_segments_and_timing_roles(self):
        first = self.make_log(0, 1, 50000)
        for changed in ({'segment': 2}, {'role': 'synchronized'}):
            with self.subTest(changed=changed):
                second = self.make_log(1, 0, 63500, **changed)
                with self.assertRaisesRegex(ValueError, 'segments or timing roles differ'):
                    profile.compare(['A', 'B'], [first, second])


if __name__ == "__main__":
    unittest.main()
