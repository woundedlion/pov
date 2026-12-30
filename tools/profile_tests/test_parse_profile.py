#!/usr/bin/env python3
"""Host tests for the profile log parser (tools/parse_profile.py).

Run:  python -m unittest discover -s tools/profile_tests
"""

import contextlib
import io
import re
import sys
import tempfile
import unittest
from unittest import mock
from pathlib import Path

TOOLS = Path(__file__).resolve().parent.parent
REPO = TOOLS.parent
sys.path.insert(0, str(TOOLS))

import parse_profile as pp   # noqa: E402
import teensy_memory  # noqa: E402

W = pp.DISPLAY_WINDOW_US     # 62_500 us = one display window at 480 RPM


def parse_log(text):
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / "capture.log"
        path.write_text(text, encoding="utf-8")
        return pp.parse_capture(path)


def _window(renders=(), wall_sum=None, frames=None):
    """A Window carrying per-frame renders (us), or only a wall sum.

    Counters carry an fx_buffer_wait scope, so render_is_wall() is false.
    """
    n = frames if frames is not None else len(renders)
    w = pp.Window("Fx", 288, 144, 1, n, 1)
    w.frame_rows = [(i + 1, r + 1_000, r, None)
                    for i, r in enumerate(renders)]
    w.counters = {"fx_buffer_wait": {"us": 1_000 * n, "calls": n,
                                     "cyc": 0, "tags": ()}}
    if wall_sum is not None:
        w.wall = (0, 0, 0, wall_sum)
    return w


class PresetAttribution(unittest.TestCase):
    def test_islamic_stars_labels_seed_mesh_counts(self):
        log = _synth_log([("solid", 6, [1000] * 4), ("recipe", 8, [2000] * 4)])
        windows, _ = parse_log(log.replace("F=8, I=1)", "F=8, I=1) seed"))
        rows = pp.clean_hold_rows(windows, "frame", None)
        self.assertEqual({row[0][1]: row[-1] for row in rows}, {
            "solid": "V=1 E=1 F=6 I=1",
            "recipe": "V=1 E=1 F=8 I=1 seed",
        })

    def test_short_frame_telemetry_reports_derived_spills(self):
        window = _window([60_000], wall_sum=187_500, frames=2)
        window.render = (60_000, 60_000)
        with contextlib.redirect_stdout(io.StringIO()) as output:
            self.assertEqual(pp.cmd_windows([window], "fx_buffer_wait"), 0)
        self.assertIn("1 window(s) had incomplete frame telemetry", output.getvalue())
        self.assertIn("spilled 1/2 frames (wall-derived upper bound)", output.getvalue())
        with contextlib.redirect_stdout(io.StringIO()) as output:
            self.assertEqual(pp.cmd_buckets([window], "fx_buffer_wait", None), 0)
        self.assertIn("Preset attribution is by window", output.getvalue())

    def test_windows_header_matches_the_frame_range_and_counter_columns(self):
        window = _window([1000], wall_sum=62_500)
        with contextlib.redirect_stdout(io.StringIO()) as output:
            self.assertEqual(pp.cmd_windows([window], "fx_buffer_wait"), 0)
        header, row = output.getvalue().splitlines()[:2]
        self.assertEqual(header[:13].strip(), "# window")
        self.assertEqual(row[:13].strip(), "1-1")
        self.assertEqual(header[13:].split(), [
            "fx_buffer_wait", "ms/f", "calls/f", "wall_ms", "peak_ms", "spill", "marker"])
        self.assertEqual(header.index("marker"), row.rindex("-"))

    def test_windows_refuses_an_unknown_scope(self):
        with mock.patch.object(sys, "argv",
                               ["parse_profile", "capture", "windows", "--scope", "typo"]), \
                mock.patch.object(pp, "parse_capture", return_value=([_window([1000])], "Fx")), \
                contextlib.redirect_stderr(io.StringIO()) as error:
            self.assertEqual(pp.main(), 2)
        self.assertIn("no window carries the counter 'typo'", error.getvalue())

    def test_buckets_require_a_peak_or_mean_render(self):
        window = _window(frames=1, wall_sum=3000)
        window.counters.update(frame={"us": 3000, "calls": 1},
                               shader={"us": 1500, "calls": 1})
        with contextlib.redirect_stdout(io.StringIO()) as output:
            self.assertEqual(pp.cmd_buckets([window], "shader", None), 0)
        self.assertIn("2.00~", output.getvalue())
        del window.counters["fx_buffer_wait"]
        with contextlib.redirect_stderr(io.StringIO()) as error:
            self.assertEqual(pp.cmd_buckets([window], "shader", None), 2)
        self.assertIn("no measurable render peaks", error.getvalue())

    def test_gate_is_required_per_preset(self):
        a, b = _window([1000]), _window([1000])
        for window, name in [(a, "A"), (b, "B")]:
            window.marker = {"key": "shape", "name": name}
            window.frame_rows = [(1, 2000, 1000, window.marker)]
            window.render = (1000, 1000)
            window.counters["shader"] = {"us": 500, "calls": 1}
        a.counters["draw"] = {"us": 900, "calls": 1}
        with contextlib.redirect_stdout(io.StringIO()) as output:
            self.assertEqual(pp.cmd_presets([a, b], "shader", "draw"), 0)
        self.assertIn(" A ", output.getvalue())
        self.assertNotIn(" B ", output.getvalue())
        with contextlib.redirect_stdout(io.StringIO()) as output:
            self.assertEqual(pp.cmd_buckets([a, b], "shader", "draw"), 0)
        self.assertRegex(output.getvalue(), r" B +green .*n/a")
        del a.counters["shader"]
        for command in (pp.cmd_presets, pp.cmd_buckets):
            with contextlib.redirect_stderr(io.StringIO()) as error:
                self.assertEqual(command([a, b], "shader", "draw"), 2)
            self.assertIn("no eligible", error.getvalue())

    def test_requested_gate_must_exist_for_presets_and_buckets(self):
        for command in (pp.cmd_presets, pp.cmd_buckets):
            for gate, expected in ((None, 0), ("fx_buffer_wait", 0), ("typo_gate", 2)):
                with self.subTest(command=command.__name__, gate=gate), \
                        contextlib.redirect_stdout(io.StringIO()) as output, \
                        contextlib.redirect_stderr(io.StringIO()) as error:
                    window = _window([1000])
                    window.render = (1000, 1000)
                    self.assertEqual(command([window], "fx_buffer_wait", gate), expected)
                    if expected:
                        self.assertIn(gate, error.getvalue())
                        self.assertEqual(output.getvalue(), "")
                    else:
                        self.assertEqual(error.getvalue(), "")

    def test_presets_refuses_an_absent_scope_and_accepts_a_present_scope(self):
        for scope, expected in [('fx_buffer_wait', 0), ('fx_buffer_wiat', 2)]:
            with self.subTest(scope=scope), \
                    contextlib.redirect_stdout(io.StringIO()) as output, \
                    contextlib.redirect_stderr(io.StringIO()) as error:
                self.assertEqual(pp.cmd_presets([_window([1000])], scope, None), expected)
                if expected:
                    self.assertIn(scope, error.getvalue())
                    self.assertEqual(output.getvalue(), '')
                else:
                    self.assertEqual(error.getvalue(), '')
                    self.assertIn(scope, output.getvalue())

    def test_initial_indexed_preset_joins_its_cycle(self):
        for indices, expected, holds in [([2, 1], "1", 2), ([1, 0], "0", 2), ([1], "2", 1)]:
            windows = [_window([1000]) for _ in range(len(indices) + 1)]
            for window, index in zip(windows[1:], indices):
                window.marker = {"key": "preset", "idx": index,
                                 "name": str(index), "total": 2}
                window.marker_events = [window.marker]
            self.assertEqual(pp.initial_preset_key(windows), ("preset", expected))
            rows = pp.clean_hold_rows(windows, "fx_buffer_wait", None)
            self.assertEqual(len(rows), 2)
            self.assertEqual(next(row[1] for row in rows if row[0] == ("preset", expected)), holds)

    def test_epoch_reset_clears_streamed_frame_owners(self):
        lines = []
        for start in (1, 5, 1):
            if start == 5:
                lines.append("Preset: 1/2")
            lines.extend(f"f {frame} w=60000 r=55000"
                         for frame in range(start, start + 4))
            lines.append(f"=== profile Fx [288x144] frames {start}-{start + 3} "
                         "window=250000 us ===")
        windows, _ = parse_log("\n".join(lines))
        self.assertTrue(all(row[3] is not None for row in windows[1].frame_rows))
        self.assertEqual([row[3] for row in windows[2].frame_rows], [None] * 4)

    def test_epoch_reset_keeps_a_marker_before_the_first_new_frame(self):
        windows, _ = parse_log(
            "Preset: 0/3\n"
            "f 1 w=100 r=90\n"
            "=== profile Fx [288x144] frames 1-1 window=100 us ===\n"
            "f 2 w=100 r=90\n"
            "Preset: 1/3\n"
            "f 1 w=101 r=91\n"
            "f 2 w=102 r=92\n"
            "=== profile Fx [288x144] frames 1-2 window=100 us ===\n")
        self.assertEqual(windows[1].marker["name"], "1")
        self.assertEqual([(row[0], row[2], row[3]["name"]) for row in windows[1].frame_rows],
                         [(1, 91, "1"), (2, 92, "1")])

    def test_first_new_epoch_dump_keeps_a_marker_seen_mid_window(self):
        windows, _ = parse_log(
            "f 1 w=100 r=90\n"
            "f 2 w=100 r=90\n"
            "=== profile Fx [288x144] frames 1-2 window=100 us ===\n"
            "f 1 w=101 r=91\n"
            "Preset: 2/3\n"
            "f 2 w=101 r=91\n"
            "=== profile Fx [288x144] frames 1-2 window=100 us ===\n"
            "f 3 w=101 r=91\n"
            "=== profile Fx [288x144] frames 3-3 window=100 us ===\n")
        self.assertEqual(windows[1].frame_rows[1][3]["name"], "2")
        self.assertEqual(windows[2].marker["name"], "2")
        self.assertEqual(windows[2].frame_rows[0][3]["name"], "2")


class SpilledFrames(unittest.TestCase):
    def test_frame_under_one_window_does_not_spill(self):
        self.assertEqual(pp.spilled_frames(_window([W - 1, 1, W // 2])), 0)

    def test_frame_over_one_window_spills(self):
        self.assertEqual(pp.spilled_frames(_window([W + 1])), 1)

    def test_frame_at_exactly_one_window_does_not_spill(self):
        # It still makes its flip, so the boundary is exclusive.
        self.assertEqual(pp.spilled_frames(_window([W])), 0)

    def test_heavy_frame_counts_once_not_per_missed_flip(self):
        # 3.2 windows: 3 missed flips, but one spilled frame.
        self.assertEqual(pp.spilled_frames(_window([W * 3 + W // 5])), 1)

    def test_never_exceeds_frame_count(self):
        renders = [W * 4] * 10
        w = _window(renders)
        self.assertEqual(pp.spilled_frames(w), 10)
        self.assertLessEqual(pp.spilled_frames(w), w.frames)

    def test_wall_fallback_is_bounded_by_frame_count(self):
        # No per-frame rows: 10 frames whose wall sum spans 40 windows. The
        # extra-window estimate (30) exceeds the frames, so it clamps.
        w = _window(wall_sum=40 * W, frames=10)
        self.assertEqual(pp.spilled_frames(w), 10)

    def test_wall_fallback_counts_extra_windows(self):
        # 10 frames, 13 windows of wall: 3 frames took a second window.
        w = _window(wall_sum=13 * W, frames=10)
        self.assertEqual(pp.spilled_frames(w), 3)

    def test_no_wall_and_no_rows_bounds_spills_by_frame_count(self):
        self.assertEqual(pp.spilled_frames(_window(frames=4)), 4)

    def test_lost_wall_and_frame_row_cannot_show_green(self):
        window = _window([60_000], frames=2)
        window.render = (60_000, 60_000)
        with contextlib.redirect_stdout(io.StringIO()) as output:
            self.assertEqual(pp.cmd_windows([window], "fx_buffer_wait"), 0)
        self.assertIn("n/a", output.getvalue().splitlines()[1])
        self.assertIn("spilled 2/2 frames (upper bound)", output.getvalue())
        with contextlib.redirect_stdout(io.StringIO()) as output:
            self.assertEqual(pp.cmd_buckets([window], "fx_buffer_wait", None), 0)
        self.assertIn("red=1", output.getvalue())


class ShortFrameRows(unittest.TestCase):
    """A window whose per-frame rows do not cover its header frame range.

    The rows are the spill numerator and the header range is its denominator.
    """

    LOG = "\n".join([
        "f 1 w=60000 r=55000",
        "f 2 w=60000 r=55000",
        "f 3 w=200000 r=190000",
        "f 4 w=60000 r=55000",
        "=== profile Fx [288x144] frames 1-4 window=250000 us ===",
        "frame wall us: min=60000 avg=95000 max=200000 sum=380000 (4 frames)",
        "frame render us: avg=88750 max=190000",
        "frame             380000 us (100%)  4 calls  228000000 cyc",
        "  fx_buffer_wait   20000 us (5%)  4 calls  12000000 cyc",
    ]) + "\n"

    def _parse(self, drop=None):
        text = "\n".join(line for line in self.LOG.splitlines()
                         if line != drop) + "\n"
        return parse_log(text)

    def test_complete_rows_count_the_spill(self):
        self.assertEqual(pp.spilled_frames(self._parse()[0][0]), 1)

    def test_a_lost_spilling_row_does_not_read_as_zero_spills(self):
        window = self._parse(drop="f 3 w=200000 r=190000")[0][0]
        self.assertEqual(len(window.frame_rows), 3)
        self.assertEqual(window.frames, 4)
        # The wall sum still shows six windows consumed by four frames.
        self.assertEqual(pp.spilled_frames(window), 2)

    def test_overlapping_window_ranges_fail_even_with_increasing_starts(self):
        windows, effect = self._parse()
        following = self._parse()[0][0]
        for first, verdict in ((3, "FAIL"), (6, "PASS")):
            following.f_start, following.f_end = first, first + 3
            with contextlib.redirect_stdout(io.StringIO()) as out:
                pp.cmd_validate([*windows, following], effect, "frame")
            self.assertIn(f"[{verdict}] frame numbers monotonic", out.getvalue())

    def test_validate_fails_a_short_window(self):
        windows, effect = self._parse(drop="f 3 w=200000 r=190000")
        with contextlib.redirect_stdout(io.StringIO()) as out:
            ok = pp.cmd_validate(windows, effect, "frame")
        self.assertFalse(ok)
        self.assertIn("[FAIL] per-frame rows cover every frame", out.getvalue())

    def test_empty_middle_window_fails_frame_coverage(self):
        windows, effect = self._parse()
        middle = self._parse()[0][0]
        last = self._parse()[0][0]
        middle.f_start, middle.f_end, middle.frame_rows = 5, 8, []
        last.f_start, last.f_end = 9, 12
        with contextlib.redirect_stdout(io.StringIO()) as out:
            pp.cmd_validate([windows[0], middle, last], effect, "frame")
        self.assertIn("[FAIL] per-frame rows cover every frame", out.getvalue())
        self.assertIn("first 5-8", out.getvalue())

    def test_a_capture_without_per_frame_rows_is_not_faulted(self):
        windows, effect = self._parse()
        for window in windows:
            window.frame_rows = []
        with contextlib.redirect_stdout(io.StringIO()) as out:
            pp.cmd_validate(windows, effect, "frame")
        self.assertIn("[PASS] per-frame rows cover every frame", out.getvalue())


class RenderIsWall(unittest.TestCase):
    """An effect with no *_buffer_wait scope: Profile.ino's wall-minus-wait
    degenerates to wall, so nothing derived from it may be called render."""

    def _w(self, walls, wait_scope):
        n = len(walls)
        w = pp.Window("Fx", 288, 144, 1, n, 1)
        # No wait scope => render == wall on every frame (the degenerate case).
        w.frame_rows = [(i + 1, x, x if not wait_scope else x - 10_000, None)
                        for i, x in enumerate(walls)]
        w.render = (sum(walls) // n, max(walls))
        w.wall = (min(walls), sum(walls) // n, max(walls), sum(walls))
        w.counters = {"frame": {"us": sum(walls), "calls": n, "cyc": 0, "tags": ()}}
        if wait_scope:
            w.counters["fx_buffer_wait"] = {"us": 10_000 * n, "calls": n,
                                            "cyc": 0, "tags": ()}
        return w

    def test_detects_missing_wait_scope(self):
        self.assertTrue(self._w([125_000] * 4, wait_scope=False).render_is_wall())

    def test_wait_scope_present_is_not_wall(self):
        self.assertFalse(self._w([125_000] * 4, wait_scope=True).render_is_wall())

    def test_saturated_window_with_a_wait_scope_is_not_wall(self):
        # Every frame consumed its whole display window, so the wait floors to
        # 0 us and render == wall on every row. The scope is present and the
        # renders are exact: this must not degrade the whole capture.
        w = self._w([125_000] * 4, wait_scope=True)
        w.frame_rows = [(n, x, x, owner) for n, x, _, owner in w.frame_rows]
        self.assertFalse(w.render_is_wall())
        peak, exact = w.peak_render_ms()
        self.assertTrue(exact)
        self.assertAlmostEqual(peak, 125.0)

    def test_peak_is_not_reported_as_render(self):
        # Wall time across display windows does not establish a peak render time.
        peak, exact = self._w([125_000] * 4, wait_scope=False).peak_render_ms()
        self.assertIsNone(peak)
        self.assertFalse(exact)

    def test_render_ms_unknown_without_wait_scope(self):
        self.assertIsNone(self._w([125_000] * 4, wait_scope=False).render_ms())

    def test_render_ms_known_with_wait_scope(self):
        self.assertAlmostEqual(
            self._w([125_000] * 4, wait_scope=True).render_ms(), 115.0)

    def test_spill_uses_wall_formula_when_render_is_wall(self):
        # 4 frames, 8 windows of wall => 4 frames each took a second window.
        self.assertEqual(pp.spilled_frames(self._w([125_000] * 4, wait_scope=False)), 4)

    def test_jitter_above_boundary_is_not_a_spill(self):
        # Wall quantizes to whole windows; 63 ms is one window plus jitter.
        w = self._w([63_000] * 8, wait_scope=False)
        self.assertEqual(pp.spilled_frames(w), 0)

    def test_windows_labels_spill_upper_bound_without_wait_scope(self):
        window = self._w([125_000] * 4, wait_scope=False)
        with contextlib.redirect_stdout(io.StringIO()) as output:
            self.assertEqual(pp.cmd_windows([window], "frame"), 0)
        self.assertIn("peak render n/a, spilled 4/4 frames (wall-derived upper bound)",
                      output.getvalue())

    def test_frames_marks_wall_capture_spills_unavailable(self):
        for wait_scope, expected in ((False, "n/a"), (True, "1")):
            with self.subTest(wait_scope=wait_scope):
                window = self._w([125_000], wait_scope=wait_scope)
                with mock.patch.object(sys, "argv", ["parse_profile", "capture", "frames"]), \
                        mock.patch.object(pp, "parse_capture", return_value=([window], "Fx")), \
                        contextlib.redirect_stdout(io.StringIO()) as output:
                    self.assertEqual(pp.main(), 0)
                self.assertEqual(output.getvalue().splitlines()[1].split()[-1], expected)


def _synth_log(shapes, per_window=4):
    """A capture where each shape advances mid-window.

    `shapes` is [(name, F, [render_us, ...])]. As on the device, each marker
    precedes its shape's first frame row.
    """
    lines = ["profile harness: effect=Fx segments=4 rpm=480 f_cpu=600000000"]
    rows, n = [], 0
    for name, F, renders in shapes:
        lines.append(f"Spawning Shape: {name} (V=1, E=1, F={F}, I=1)")
        for r in renders:
            n += 1
            lines.append(f"f {n} w={r + 5_000} r={r}")
            rows.append(r)
            if len(rows) == per_window:
                s, e = n - per_window + 1, n
                lines.append(f"=== profile Fx [288x144] frames {s}-{e} "
                             f"window=1000000 us ===")
                lines.append(f"frame wall us: min=0 avg=0 max=0 sum=0 "
                             f"({per_window} frames)")
                lines.append(f"frame render us: avg={sum(rows)//len(rows)} "
                             f"max={max(rows)}")
                lines.append(f"frame                  1 us (100%)  "
                             f"{per_window} calls  1 cyc")
                rows = []
    return "\n".join(lines) + "\n"


class StraddleWindowAttribution(unittest.TestCase):
    """A window spanning a shape advance attributes each frame to its own shape."""

    def _buckets(self, shapes):
        windows, _ = parse_log(_synth_log(shapes))
        out = {}
        for w in windows:
            for f in w.frame_rows:
                out.setdefault(f[3]["name"], []).append(f[2])
        return out

    def test_cheap_shape_after_expensive_keeps_its_own_peak(self):
        # 6 frames each, windows of 4 => the window at frames 5-8 straddles.
        got = self._buckets([("expensive", 1082, [100_000] * 6),
                             ("cheap", 182, [50_000] * 6)])
        self.assertEqual(max(got["cheap"]), 50_000)
        self.assertEqual(max(got["expensive"]), 100_000)

    def test_every_frame_is_attributed_exactly_once(self):
        # 6/6/4 frames over windows of 4: frames 5-8 straddle a->b. The total
        # is whole windows, since a trailing partial window never dumps.
        shapes = [("a", 74, list(range(10_000, 10_006))),
                  ("b", 182, list(range(20_000, 20_006))),
                  ("c", 542, list(range(30_000, 30_004)))]
        got = self._buckets(shapes)
        self.assertEqual(got, {name: renders for name, _, renders in shapes})

    def test_first_frame_of_a_shape_belongs_to_that_shape(self):
        # The advance frame pays the new shape's rebuild and draws nothing;
        # it is the incoming shape's cost, not the outgoing one's.
        got = self._buckets([("first", 74, [10_000] * 4),
                             ("second", 182, [5_000] + [40_000] * 5)])
        self.assertIn(5_000, got["second"])
        self.assertNotIn(5_000, got["first"])

    def test_clean_hold_skips_a_window_two_shapes_share(self):
        # 6 frames each over windows of 4: the window at frames 5-8 holds two
        # frames of "cheap" and two of "expensive" at an equal draw-call count.
        windows, _ = parse_log(_synth_log(
            [("cheap", 182, [10_000] * 6), ("expensive", 1082, [90_000] * 6)]))
        rows = {row[0][1]: row for row in pp.clean_hold_rows(windows, "frame", None)}
        self.assertEqual(rows["cheap"][1], 2)
        self.assertEqual(rows["cheap"][2], 1)

    def test_straddling_fallback_is_excluded_from_clean_hold_ordering(self):
        window = _window([20_000, 20_000, 60_000, 60_000])
        window.render = (40_000, 60_000)
        cheap = {"key": "preset", "name": "cheap"}
        expensive = {"key": "preset", "name": "expensive"}
        window.marker = cheap
        window.frame_rows = [
            (number, wall, render, cheap if number <= 2 else expensive)
            for number, wall, render, _ in window.frame_rows]
        window.counters["shader"] = {"us": 140_000, "calls": 4}
        windows = [window]
        self.assertEqual(pp.clean_hold_rows(windows, "shader", None)[0][2:4],
                         (0, 35.0))
        with contextlib.redirect_stdout(io.StringIO()) as output:
            self.assertEqual(pp.cmd_buckets(windows, "shader", None), 0)
        self.assertIn("35.00~", output.getvalue())


class ScanMetricsLines(unittest.TestCase):
    """The HS_SCAN_METRICS 'scan totals' window line (Profile.ino)."""

    SCAN = ("scan totals: tested=800 culled=200 lut=300 convex=200 "
            "sector=80 walk=20 cand=64 backstop=0")

    def _log(self, scan_line=SCAN, shade_calls=32):
        lines = [
            "=== profile Fx [288x144] frames 1-4 window=1000000 us ===",
            "frame wall us: min=0 avg=0 max=0 sum=0 (4 frames)",
            "frame render us: avg=0 max=0",
            "frame                  1 us (100%)  4 calls  1 cyc",
            f"  raster_shade         1 us (100%)  {shade_calls} calls  1 cyc",
        ]
        if scan_line:
            lines.append(scan_line)
        return "\n".join(lines) + "\n"

    def _parse(self, **kw):
        windows, _ = parse_log(self._log(**kw))
        return windows

    def test_totals_are_parsed(self):
        w = self._parse()[0]
        self.assertEqual(w.scan["tested"], 800)
        self.assertEqual(w.scan["culled"], 200)
        self.assertEqual(w.scan["walk"], 20)
        self.assertEqual(w.scan["cand"], 64)

    def test_absent_line_leaves_scan_none(self):
        self.assertIsNone(self._parse(scan_line=None)[0].scan)

    def test_scan_line_is_not_read_as_a_counter(self):
        # 'scan totals:' must not fall through to COUNTER_RE and invent a scope.
        w = self._parse()[0]
        self.assertEqual(set(w.counters), {"frame", "raster_shade"})

    def test_row_reports_per_frame_and_path_split(self):
        w = self._parse()[0]
        row = pp._metrics_row(w.scan, w.frames, 32).split()
        # 800/4 probes, 200/4 culled; 600 served splits 50/33.3/13.3/3.3.
        self.assertEqual(row[0], "200")
        self.assertEqual(row[1], "50")
        self.assertEqual(row[2], "50.0")
        self.assertEqual(row[3], "33.3")
        self.assertEqual(row[4], "13.3")
        self.assertEqual(row[5], "3.3")

    def test_probes_per_shade_uses_the_raster_shade_call_count(self):
        output = io.StringIO()
        with contextlib.redirect_stdout(output):
            self.assertEqual(pp.cmd_metrics(self._parse(shade_calls=40)), 0)
        lines = output.getvalue().splitlines()
        self.assertEqual(lines[1].split()[-2], "20.00")
        self.assertEqual(lines[2].split()[-3], "20.00")

    def test_metrics_warns_once_for_nonzero_backstop_total(self):
        for counts, expected in (((0, 0), ""), ((2, 3), "5 plot backstop trips\n")):
            with self.subTest(counts=counts):
                windows = [self._parse(scan_line=self.SCAN.replace("backstop=0", f"backstop={n}"))[0]
                           for n in counts]
                errors = io.StringIO()
                with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(errors):
                    self.assertEqual(pp.cmd_metrics(windows), 0)
                self.assertEqual(errors.getvalue(), expected)

    def test_zero_shade_events_do_not_divide_by_zero(self):
        w = self._parse()[0]
        self.assertEqual(pp._metrics_row(w.scan, w.frames, 0).split()[-1], "nan")

    def test_missing_deep_scope_reports_unavailable_shade_columns(self):
        windows = self._parse()
        del windows[0].counters["raster_shade"]
        output, errors = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(output), contextlib.redirect_stderr(errors):
            self.assertEqual(pp.cmd_metrics(windows), 0)
        lines = output.getvalue().splitlines()
        self.assertEqual(lines[1].split()[8:10], ["n/a", "n/a"])
        self.assertEqual(lines[2].split()[9:11], ["n/a", "n/a"])
        self.assertIn("HS_PROFILE_DEEP=1", errors.getvalue())

    def test_mixed_deep_windows_do_not_publish_partial_aggregate_shades(self):
        windows = self._parse() + self._parse()
        del windows[1].counters["raster_shade"]
        output = io.StringIO()
        with contextlib.redirect_stdout(output), contextlib.redirect_stderr(io.StringIO()):
            self.assertEqual(pp.cmd_metrics(windows), 0)
        self.assertEqual(output.getvalue().splitlines()[-1].split()[9:11], ["n/a", "n/a"])

    def test_metrics_command_reports_missing_instrumentation(self):
        self.assertEqual(pp.cmd_metrics(self._parse(scan_line=None)), 2)


class ProbeBreakdownLines(unittest.TestCase):
    """The HS_PROBE_BREAKDOWN 'probe cycles'/'probe counts' lines."""

    # 100 probes; tick = 100 read gaps at 10 cyc => read = 10 cyc/read.
    CYC = ("probe cycles: point=1500 project=3000 lut=0 convex=500 "
           "sector=2000 exact=4000 pack=1200 alpha=400 tick=1000")
    CNT = ("probe counts: probe=100 cull_r=6 lut=0 convex=20 "
           "sector=30 exact=40 alpha=50")

    def _log(self, cyc=CYC, cnt=CNT):
        lines = [
            "=== profile Fx [288x144] frames 1-4 window=1000000 us ===",
            "frame wall us: min=0 avg=0 max=0 sum=0 (4 frames)",
            "frame render us: avg=0 max=0",
            "frame                  1 us (100%)  4 calls  1 cyc",
        ]
        lines += [x for x in (cyc, cnt) if x]
        return "\n".join(lines) + "\n"

    def _parse(self, **kw):
        windows, _ = parse_log(self._log(**kw))
        return windows

    def test_both_lines_merge_into_one_dict(self):
        w = self._parse()[0]
        self.assertEqual(w.probe["exact"], 4000)
        self.assertEqual(w.probe["n_exact"], 40)
        self.assertEqual(w.probe["tick"], 1000)

    def test_absent_lines_leave_probe_none(self):
        self.assertIsNone(self._parse(cyc=None, cnt=None)[0].probe)

    def test_probe_lines_are_not_read_as_counters(self):
        self.assertEqual(set(self._parse()[0].counters), {"frame"})

    def test_command_reports_net_of_the_measured_read_cost(self):
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            self.assertEqual(pp.cmd_probe(self._parse()), 0)
        out = buf.getvalue()
        # tick 1000 over 100 reads = 10.0 cyc per counter read.
        self.assertIn("counter read=10.0 cyc", out)
        # exact: 4000/40 = 100.0 cyc/event, 90.0 net, 40/100 probes => 36.0.
        row = next(l for l in out.splitlines() if l.startswith("exact"))
        self.assertEqual(row.split()[1:5], ["40", "100.0", "90.0", "36.0"])
        project = next(l for l in out.splitlines() if l.startswith("project"))
        self.assertEqual(project.split()[1:5], ["94", "31.9", "21.9", "20.6"])
        pack = next(l for l in out.splitlines() if l.startswith("pack"))
        self.assertEqual(pack.split()[1:5], ["90", "13.3", "3.3", "3.0"])

    def test_printed_cyc_per_probe_column_sums_to_the_printed_total(self):
        # alpha runs 50 times at 2.0 cyc/event, below the 10.0 cyc read cost,
        # so its net per probe is negative.
        cyc = self.CYC.replace("alpha=400", "alpha=100")
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            self.assertEqual(pp.cmd_probe(self._parse(cyc=cyc)), 0)
        rows = [l.split() for l in buf.getvalue().splitlines()
                if l and not l.startswith("#")][1:]
        column = sum(float(r[4]) for r in rows)
        printed = float(next(l for l in buf.getvalue().splitlines()
                             if l.startswith("# total")).split()[2])
        self.assertLess(min(float(r[4]) for r in rows), 0.0)
        self.assertAlmostEqual(column, printed, places=1)

    def test_command_exits_2_without_the_flag(self):
        with contextlib.redirect_stderr(io.StringIO()) as err:
            self.assertEqual(pp.cmd_probe(self._parse(cyc=None, cnt=None)), 2)
        self.assertIn("HS_PROBE_BREAKDOWN", err.getvalue())


class PlotCountLines(unittest.TestCase):
    """The HS_PLOT_COUNTS count-only workload line."""

    PLOT = ("plot counts: r=8,e=40,p=16,g=12,d=2,o=6,t=40,c=4,"
            "s=200,y=160,u=240,a=80,n=320,h=120,x=120,k=11,b=1")

    def _log(self, plot_line=PLOT):
        lines = [
            "=== profile Fx [288x144] frames 1-4 window=1000000 us ===",
            "frame wall us: min=0 avg=0 max=0 sum=0 (4 frames)",
            "frame render us: avg=0 max=0",
            "frame                  1 us (100%)  4 calls  1 cyc",
        ]
        if plot_line:
            lines.append(plot_line)
        return "\n".join(lines) + "\n"

    def _parse(self, **kw):
        windows, _ = parse_log(self._log(**kw))
        return windows

    def test_counts_are_parsed(self):
        p = self._parse()[0].plot
        self.assertEqual(p["rings"], 8)
        self.assertEqual(p["planar_unprojects"], 240)
        self.assertEqual(p["steps_peak"], 11)

    def test_absent_line_leaves_plot_none(self):
        self.assertIsNone(self._parse(plot_line=None)[0].plot)

    def test_plot_line_is_not_read_as_a_counter(self):
        self.assertEqual(set(self._parse()[0].counters), {"frame"})

    def test_row_reports_per_frame_and_per_edge_counts(self):
        row = pp._plot_row(self._parse()[0].plot, 4).split()
        self.assertEqual(row[:2], ["2.0", "10.0"])
        self.assertEqual(row[8:13], ["5.0", "4.0", "6.0", "2.0", "8.0"])
        self.assertEqual(row[-4:], ["30.0", "30.0", "11.0", "1.0"])

    def test_command_reports_missing_instrumentation(self):
        self.assertEqual(pp.cmd_plot(self._parse(plot_line=None)), 2)

    def test_aggregate_uses_peak_cache_depth(self):
        windows = self._parse()
        second = self._parse()[0]
        second.plot["steps_peak"] = 7
        with contextlib.redirect_stdout(io.StringIO()) as out:
            self.assertEqual(pp.cmd_plot(windows + [second]), 0)
        aggregate = out.getvalue().splitlines()[-1]
        self.assertTrue(aggregate.endswith("11.0      2.0  8 frames"))


class MindSplatterInstrumentationLines(unittest.TestCase):
    """Dedicated MindSplatter count and short-batch stall lines."""

    LOG = "\n".join([
        "=== profile MindSplatter [288x144] frames 1-4 window=1000000 us ===",
        "frame wall us: min=0 avg=0 max=0 sum=0 (4 frames)",
        "frame render us: avg=0 max=0",
        "frame                  1 us (100%)  4 calls  1 cyc",
        "plot render counts particles: resident=400 live=360 full=200 partial=160 draining=40",
        "plot render counts gate: cart_lat=10 cart_mer=20 cart_fallback=30 row=4 col=5 edge=6 visible=7 exact=8",
        "plot render counts render: dot=90 long=10 adaptive=50 shader=100 pal_end=2 pal_lerp=98 hole_early=70",
        "plot render counts aa: tap0=1 tap1=2 tap2=3 tap3=4 tap4=90 interior=90 boundary=10 integer=37",
        "plot stall: stage=history_vertex batches=20 cyc=2000 cpi=200 lsu=100 exc=2",
        "plot stall: stage=aa_weights batches=100 cyc=4000 cpi=300 lsu=50 exc=1",
    ]) + "\n"

    def _parse(self):
        return parse_log(self.LOG)[0]

    def test_count_sections_merge_and_do_not_become_cycle_counters(self):
        window = self._parse()[0]
        self.assertEqual(window.msp_counts["resident"], 400)
        self.assertEqual(window.msp_counts["exact_fallback"], 8)
        self.assertEqual(window.msp_counts["tap4"], 90)
        self.assertEqual(window.msp_counts["integer"], 37)
        self.assertEqual(set(window.counters), {"frame"})

    def test_count_command_rejects_truncated_aa_counts(self):
        self.LOG = self.LOG.replace(" integer=37", "")
        with contextlib.redirect_stderr(io.StringIO()) as errors:
            self.assertEqual(pp.cmd_msp_counts(self._parse()), 2)
        self.assertIn("missing aa", errors.getvalue())

    def test_aliased_stalls_are_retained_and_reported(self):
        self.LOG += ("plot stall aliased: stage=history_vertex intervals=3/20 ran 256+ cycles; "
                     "cpi/lsu/exc understated\n")
        windows = self._parse()
        self.assertTrue(windows[0].msp_stalls["history_vertex"]["wrapped"])
        output = io.StringIO()
        with contextlib.redirect_stdout(output):
            self.assertEqual(pp.cmd_msp_stalls(windows), 0)
        self.assertIn("aliased: stall counts understated", output.getvalue())

    def test_stall_stages_parse(self):
        window = self._parse()[0]
        self.assertEqual(window.msp_stalls["history_vertex"]["cyc"], 2000)
        self.assertEqual(window.msp_stalls["aa_weights"]["batches"], 100)

    def test_commands_accept_instrumented_capture(self):
        windows = self._parse()
        output = io.StringIO()
        with contextlib.redirect_stdout(output):
            self.assertEqual(pp.cmd_msp_counts(windows), 0)
            self.assertEqual(pp.cmd_msp_stalls(windows), 0)
        rows = [line.split() for line in output.getvalue().splitlines()]
        self.assertIn(["frames=4", "windows=1"], rows)
        self.assertIn(["resident", "400", "100.00"], rows)
        self.assertIn(["exact_fallback", "8", "2.00"], rows)
        self.assertIn(["history_vertex", "20", "100.0", "10.00", "5.00", "0.10"], rows)
        self.assertIn(["aa_weights", "100", "40.0", "3.00", "0.50", "0.01"], rows)

    def test_count_command_rejects_a_window_missing_any_count_group(self):
        complete = self.LOG
        for group in ("particles", "gate", "render", "aa"):
            with self.subTest(group=group):
                partial = complete.replace("frames 1-4", "frames 5-8")
                partial = "\n".join(line for line in partial.splitlines()
                                    if not line.startswith(f"plot render counts {group}:"))
                self.LOG = complete + partial + "\n"
                with contextlib.redirect_stdout(io.StringIO()) as output, \
                        contextlib.redirect_stderr(io.StringIO()) as errors:
                    self.assertEqual(pp.cmd_msp_counts(self._parse()), 2)
                self.assertEqual(output.getvalue(), "")
                self.assertIn(f"frames 5-8: missing {group}", errors.getvalue())

    def test_commands_reject_capture_without_instrumentation(self):
        self.LOG = "\n".join(line for line in self.LOG.splitlines()
                             if not line.startswith(("plot render counts", "plot stall")))
        windows = self._parse()
        with contextlib.redirect_stderr(io.StringIO()):
            self.assertEqual(pp.cmd_msp_counts(windows), 2)
            self.assertEqual(pp.cmd_msp_stalls(windows), 2)


class ValidateRequiresData(unittest.TestCase):
    """`validate` is the mandatory pre-trust step: it must not certify nothing."""

    HEADERS = "\n".join(
        f"=== profile Fx [288x144] frames {1 + 10 * i}-{10 + 10 * i} "
        f"window=62500 us ===" for i in range(3))

    @staticmethod
    def _measurable(cyc, wall_sum):
        return "\n".join([
            "=== profile Fx [288x144] frames 1-10 window=62500 us ===",
            f"frame wall us: min=100 avg=100 max=100 sum={wall_sum} (10 frames)",
            f"frame                 {wall_sum} us (100%)   10 calls   {cyc} cyc",
            "=== profile Fx [288x144] frames 11-20 window=62500 us ===",
            f"frame wall us: min=100 avg=100 max=100 sum={wall_sum} (10 frames)",
            f"frame                 {wall_sum} us (100%)   10 calls   {cyc} cyc",
            "=== profile Fx [288x144] frames 21-30 window=62500 us ===",
            f"frame wall us: min=100 avg=100 max=100 sum={wall_sum} (10 frames)",
            f"frame                 {wall_sum} us (100%)   10 calls   {cyc} cyc",
        ])

    def _validate(self, text, scope="frame"):
        windows, effect = parse_log(text)
        with contextlib.redirect_stdout(io.StringIO()) as out:
            ok = pp.cmd_validate(windows, effect, scope)
        return ok, out.getvalue()

    def test_bare_headers_are_not_valid(self):
        ok, out = self._validate(self.HEADERS)
        self.assertFalse(ok)
        self.assertIn("INVALID", out)

    def test_measurable_capture_is_valid(self):
        # 600_000 cyc / 600 == 1000 us, matching the wall sum exactly.
        ok, out = self._validate(self._measurable(600_000, 1000))
        self.assertTrue(ok)
        self.assertIn("\nVALID: ", out)

    def test_named_shape_cycles_require_progression_and_return(self):
        formats = ["Spawning Shape: {} (V=1, E=1, F=1, I=1)",
                   "Loading shape: '{}' "]
        cases = [(["A", None, None], False),
                 (["A", "A", "A"], False),
                 (["A", "B", "B"], False),
                 (["A", "B", "A"], True)]
        windows = self._measurable(600_000, 1000).splitlines()
        for marker_format in formats:
            for names, expected in cases:
                with self.subTest(marker_format=marker_format, names=names):
                    lines = []
                    for index, name in enumerate(names):
                        if name is not None:
                            lines.append(marker_format.format(name))
                        lines.extend(windows[index * 3:index * 3 + 3])
                    ok, _ = self._validate("\n".join(lines))
                    self.assertEqual(ok, expected)

    def test_hankin_cycle_requires_return_after_visiting_every_solid(self):
        for names, expected in [("ABA", False), ("ABAC", False), ("ABACA", True)]:
            with self.subTest(names=names):
                markers = [f"Loading shape: '{name}' (3 solids)" for name in names]
                text = "\n".join([*markers, self._measurable(600_000, 1000)])
                self.assertEqual(self._validate(text)[0], expected)

    def test_marker_events_between_windows_are_not_lost(self):
        windows = self._measurable(600_000, 1000).splitlines()
        text = "\n".join([
            "Loading shape: 'A'", *windows[:3],
            "Loading shape: 'B'", "Loading shape: 'A'", *windows[3:]])
        ok, _ = self._validate(text)
        self.assertTrue(ok)

    def test_indexed_cycles_and_fixed_presets_keep_their_validation(self):
        windows = self._measurable(600_000, 1000).splitlines()
        for label in ("Preset", "Mode"):
            with self.subTest(label=label):
                first = f"{label}: 1/2"
                text = "\n".join([first, *windows[:3], f"{label}: 2/2", first, *windows[3:]])
                self.assertTrue(self._validate(text)[0])
                self.assertFalse(self._validate("\n".join([first, *windows]))[0])
        fixed = "Profile preset: 1/2\n" + "\n".join(windows)
        self.assertTrue(self._validate(fixed)[0])

    def test_profile_selection_reports_distinct_presets_after_resume(self):
        windows = self._measurable(600_000, 1000).splitlines()
        fixed = ["Preset: 1/6", "Profile preset: 3/6", *windows[:3], "Preset: 4/6"]
        ok, report = self._validate("\n".join([*fixed, *windows[3:]]))
        self.assertTrue(ok)
        self.assertIn("fixed profile preset 3/6", report)

        resumed = [*fixed, *windows[3:6], "Preset: 5/6", *windows[6:]]
        ok, report = self._validate("\n".join(resumed))
        self.assertTrue(ok)
        self.assertIn("resumed from profile preset 3/6, 2 presets seen, cycle not checked", report)

    def test_cycle_requires_complete_indices_and_consistent_totals(self):
        windows = self._measurable(600_000, 1000).splitlines()
        for markers, expected in [(("0/2", "1/2", "0/2"), True),
                                  (("1/2", "3/2", "1/2"), False),
                                  (("1/2", "2/3", "1/2"), False),
                                  (("1/0", "2/0", "1/0"), False)]:
            with self.subTest(markers=markers):
                lines = []
                for i, marker in enumerate(markers):
                    lines.append(f"Preset: {marker}")
                    lines.extend(windows[3 * i:3 * i + 3])
                self.assertEqual(self._validate("\n".join(lines))[0], expected)

    def test_ppm_drift_is_still_caught(self):
        ok, _ = self._validate(self._measurable(700_000, 1000))
        self.assertFalse(ok)

    def test_five_ppm_boundary(self):
        ok, _ = self._validate(self._measurable(600_002_999, 1_000_000))
        self.assertTrue(ok)
        ok, _ = self._validate(self._measurable(600_003_001, 1_000_000))
        self.assertFalse(ok)

    def test_scope_selects_the_window_to_validate(self):
        text = "\n".join([
            "=== profile Fx [288x144] frames 1-10 window=62500 us ===",
            "frame wall us: min=100 avg=100 max=100 sum=2000 (10 frames)",
            "frame                 2000 us (100%)   10 calls   1200000 cyc",
            "xx_render              100 us (5%)     10 calls   60000 cyc",
            "=== profile Fx [288x144] frames 11-20 window=62500 us ===",
            "frame wall us: min=100 avg=100 max=100 sum=1000 (10 frames)",
            "frame                 1000 us (100%)   10 calls   700000 cyc",
            "xx_render              900 us (90%)    10 calls   540000 cyc",
            "=== profile Fx [288x144] frames 21-30 window=62500 us ===",
            "frame wall us: min=100 avg=100 max=100 sum=1500 (10 frames)",
            "frame                 1500 us (100%)   10 calls   900000 cyc",
            "xx_render              200 us (13%)    10 calls   120000 cyc",
        ])
        ok, out = self._validate(text, "xx_render")
        self.assertFalse(ok)
        self.assertIn("frames 11-20", out)


class ValidateCaptureIdentity(unittest.TestCase):
    """Every window of one capture names one effect at one resolution.

    A peer flashing mid-capture splices its board's serial into ours.
    """

    WINDOW = "\n".join([
        "=== profile {name} [{w}x{h}] frames {start}-{end} window=62500 us ===",
        "frame wall us: min=100 avg=100 max=100 sum=1000 (10 frames)",
        "frame                 1000 us (100%)   10 calls   600000 cyc",
    ])

    def _validate(self, headers):
        text = "\n".join(
            self.WINDOW.format(name=name, w=w, h=h,
                               start=1 + 10 * i, end=10 + 10 * i)
            for i, (name, w, h) in enumerate(headers)) + "\n"
        windows, effect = parse_log(text)
        with contextlib.redirect_stdout(io.StringIO()) as out:
            ok = pp.cmd_validate(windows, effect, "frame")
        return ok, out.getvalue()

    def test_one_effect_at_one_resolution_passes(self):
        ok, report = self._validate([("Fx", 288, 144)] * 3)
        self.assertTrue(ok, report)

    def test_a_foreign_effect_name_fails(self):
        ok, report = self._validate(
            [("Fx", 288, 144), ("Other", 288, 144), ("Fx", 288, 144)])
        self.assertFalse(ok)
        self.assertIn("[FAIL] every window names one effect", report)
        self.assertIn("Other 288x144", report)

    def test_a_changed_resolution_fails(self):
        ok, report = self._validate(
            [("Fx", 288, 144), ("Fx", 96, 20), ("Fx", 288, 144)])
        self.assertFalse(ok)
        self.assertIn("[FAIL] every window names one effect", report)
        self.assertIn("Fx 96x20", report)


class FramesMode(unittest.TestCase):
    """frame_rows carry a fourth preset-owner field; `frames` must unpack it.

    The spill column counts frames, like spilled_frames: a 190 ms frame misses
    three flips but is one spilled frame.
    """

    LOG = "\n".join([
        "f 1 w=70000 r=64000",
        "f 2 w=60000 r=55000",
        "f 3 w=200000 r=190000",
        "=== profile Fx [288x144] frames 1-3 window=62500 us ===",
        "frame wall us: min=60000 avg=110000 max=200000 sum=330000 (3 frames)",
        "frame                 330000 us (100%)   3 calls   198000000 cyc",
        "  fx_buffer_wait       21000 us (6%)     3 calls    12600000 cyc",
    ])

    def test_frames_mode_rejects_missing_per_frame_rows(self):
        with mock.patch.object(sys, "argv", ["parse_profile", "capture", "frames"]), \
                mock.patch.object(pp, "parse_capture", return_value=([_window(frames=3)], "Fx")), \
                contextlib.redirect_stdout(io.StringIO()) as output, \
                contextlib.redirect_stderr(io.StringIO()) as error:
            self.assertEqual(pp.main(), 2)
        self.assertEqual(output.getvalue(), "")
        self.assertIn("no per-frame rows in this capture", error.getvalue())

    def test_frames_mode_prints_a_row_per_frame(self):
        with tempfile.TemporaryDirectory() as d:
            log = Path(d) / "prof.log"
            log.write_text(self.LOG, encoding="utf-8")
            with mock.patch.object(sys, "argv", ["parse_profile.py", str(log), "frames"]), \
                    contextlib.redirect_stdout(io.StringIO()) as out:
                self.assertEqual(pp.main(), 0)
        rows = [l for l in out.getvalue().splitlines() if not l.startswith("#")]
        self.assertEqual(len(rows), 3)
        self.assertEqual(rows[0].split(), ["1", "70000", "64000", "1"])
        self.assertEqual(rows[1].split(), ["2", "60000", "55000", "0"])
        self.assertEqual(rows[2].split(), ["3", "200000", "190000", "1"])
        self.assertEqual(sum(int(r.split()[3]) for r in rows),
                         pp.spilled_frames(_window([64000, 55000, 190000])))


class TruncatedTrailingWindow(unittest.TestCase):
    """A capture cut mid-dump leaves a header whose stats never arrived.

    It must not be read as a window.
    """

    def _log(self, windows=3, truncated=False):
        lines = []
        n = 0
        for _ in range(windows):
            for _ in range(4):
                n += 1
                lines.append(f"f {n} w=55000 r=50000")
            lines.append(f"=== profile Fx [288x144] frames {n - 3}-{n} "
                         f"window=250000 us ===")
            lines.append("frame wall us: min=55000 avg=55000 max=55000 "
                         "sum=220000 (4 frames)")
            lines.append("frame render us: avg=50000 max=50000")
            lines.append("frame             220000 us (100%)  4 calls  1 cyc")
            lines.append("  fx_buffer_wait   20000 us (9%)  4 calls  1 cyc")
        if truncated:
            for _ in range(4):
                n += 1
                lines.append(f"f {n} w=55000 r=50000")
            lines.append(f"=== profile Fx [288x144] frames {n - 3}-{n} "
                         f"window=250000 us ===")
            lines.append("frame wall us: min=55000 avg=550")  # cut mid-line
        return "\n".join(lines) + "\n"

    def _parse(self, **kw):
        with contextlib.redirect_stderr(io.StringIO()) as err:
            windows, _ = parse_log(self._log(**kw))
        return windows, err.getvalue()

    def _windows_view(self, **kw):
        windows, _ = self._parse(**kw)
        with contextlib.redirect_stdout(io.StringIO()) as out:
            pp.cmd_windows(windows, "frame")
        return out.getvalue()

    def test_the_cut_window_is_dropped_and_reported(self):
        windows, err = self._parse(truncated=True)
        self.assertEqual(len(windows), 3)
        self.assertIn("13-16", err)

    def test_a_complete_capture_keeps_every_window(self):
        windows, err = self._parse()
        self.assertEqual(len(windows), 3)
        self.assertEqual(err, "")

    def test_a_cut_counter_dump_lacks_the_isr_window_marker(self):
        counters = "  fx_buffer_wait   20000 us (9%)  4 calls  1 cyc\n"
        text = self._log().replace(counters, counters + "ISR window=250000 us\n", 2)
        text = text.removesuffix(counters) + "ISR window=25\n"
        with contextlib.redirect_stderr(io.StringIO()) as error:
            windows, _ = parse_log(text)
        self.assertEqual(len(windows), 2)
        self.assertIn("9-12", error.getvalue())

    def test_the_run_stays_exact_and_the_denominator_is_measured_frames(self):
        self.assertEqual(self._windows_view(truncated=True),
                         self._windows_view())
        self.assertIn("peak frame render", self._windows_view(truncated=True))
        self.assertIn("spilled 0/12 frames", self._windows_view(truncated=True))

    def test_a_capture_that_never_dumps_counters_keeps_its_last_window(self):
        # Only a window that differs from its peers is a cut dump; a build
        # whose windows all carry no counter tree is not truncated.
        with contextlib.redirect_stderr(io.StringIO()) as err:
            parsed, _ = parse_log("\n".join(
                f"=== profile Fx [288x144] frames {i * 4 + 1}-{i * 4 + 4} "
                f"window=250000 us ===" for i in range(3)) + "\n")
        self.assertEqual(len(parsed), 3)
        self.assertEqual(err.getvalue(), "")


class HeaderFrameRange(unittest.TestCase):
    """`frames` divides every per-frame figure, so the range must be forward."""

    def _parse(self, f_start, f_end):
        text = "\n".join([
            f"=== profile Fx [288x144] frames {f_start}-{f_end} "
            "window=62500 us ===",
            "frame wall us: min=100 avg=100 max=100 sum=1000 (10 frames)",
            "frame                 1000 us (100%)  10 calls  600000 cyc",
        ]) + "\n"
        return parse_log(text)

    def test_a_forward_range_parses(self):
        self.assertEqual(self._parse(1, 10)[0][0].frames, 10)

    def test_a_single_frame_window_parses(self):
        self.assertEqual(self._parse(7, 7)[0][0].frames, 1)

    def test_a_zero_length_range_is_rejected(self):
        with self.assertRaises(ValueError):
            self._parse(8, 7)

    def test_an_inverted_range_is_rejected(self):
        with self.assertRaises(ValueError):
            self._parse(20, 11)

    def test_main_reports_the_bad_range_instead_of_raising(self):
        with tempfile.TemporaryDirectory() as directory:
            log = Path(directory) / "capture.log"
            log.write_text(
                "=== profile Fx [288x144] frames 20-11 window=62500 us ===\n",
                encoding="utf-8")
            with mock.patch.object(sys, "argv", ["parse_profile.py", str(log), "windows"]), \
                    contextlib.redirect_stderr(io.StringIO()) as err:
                self.assertEqual(pp.main(), 2)
        self.assertIn("20-11", err.getvalue())


class BucketOrdering(unittest.TestCase):
    """A preset's clean-hold scope time cannot exceed its own peak render.

    The bucket holds every frame the preset was on screen for, transitions
    included, so it is a superset of the frames the clean holds average over.
    """

    def _run(self, render_us, shader_us_per_frame, frames=4, scope="shader"):
        lines = ["Spawning Shape: solid (V=1, E=1, F=74, I=1)"]
        for n in range(1, frames + 1):
            lines.append(f"f {n} w={render_us + 5_000} r={render_us}")
        lines.append(f"=== profile Fx [288x144] frames 1-{frames} "
                     f"window=1000000 us ===")
        lines.append(f"frame wall us: min=0 avg=0 max=0 sum=0 ({frames} frames)")
        lines.append(f"frame render us: avg={render_us} max={render_us}")
        lines.append(f"frame            {(render_us + 5_000) * frames} us (100%)  "
                     f"{frames} calls  1 cyc")
        lines.append(f"  shader         {shader_us_per_frame * frames} us (50%)  "
                     f"{frames} calls  1 cyc")
        lines.append(f"  fx_buffer_wait {5_000 * frames} us (10%)  "
                     f"{frames} calls  1 cyc")
        windows, _ = parse_log("\n".join(lines) + "\n")
        with contextlib.redirect_stderr(io.StringIO()) as err:
            with contextlib.redirect_stdout(io.StringIO()) as out:
                status = pp.cmd_buckets(windows, scope, None)
        return status, out.getvalue(), err.getvalue()

    def test_a_clean_hold_above_its_peak_render_fails(self):
        status, _, err = self._run(34_940, 39_650)
        self.assertEqual(status, 1)
        self.assertIn("exceeds peak render", err)
        self.assertIn("39.65", err)
        self.assertIn("34.94", err)

    def test_an_ordered_capture_passes_and_reports_both(self):
        status, out, err = self._run(49_520, 43_470)
        self.assertEqual(status, 0)
        self.assertEqual(err, "")
        row = [l for l in out.splitlines() if not l.startswith("#")][0]
        self.assertIn("49.52", row)
        self.assertIn("43.47", row)

    def test_fixed_selection_and_choreography_use_the_same_preset(self):
        lines = []
        holds = [
            ("Profile preset: 3/6", 20_000, 15_000),
            ("Preset: 3/6", 40_000, 35_000),
            ("Preset: 4/6", 25_000, 19_000),
        ]
        for frame, (marker, render, shader) in enumerate(holds, 1):
            lines.extend([
                marker,
                f"f {frame} w={render + 1_000} r={render}",
                f"=== profile Fx [288x144] frames {frame}-{frame} window=62500 us ===",
                f"frame render us: avg={render} max={render}",
                f"  shader {shader} us (50%)  1 calls  1 cyc",
                "  fx_buffer_wait 1000 us (10%)  1 calls  1 cyc",
            ])
        windows, _ = parse_log("\n".join(lines))
        rows = pp.clean_hold_rows(windows, "shader", None)
        self.assertEqual(rows, [(("preset", "4"), 2, 1, 19.0, 1.0, ""),
                                (("preset", "3"), 1, 1, 35.0, 1.0, "")])

        with contextlib.redirect_stdout(io.StringIO()) as out:
            self.assertEqual(pp.cmd_windows(windows, "shader"), 0)
        markers = [line.split()[-1] for line in out.getvalue().splitlines()
                   if not line.startswith("#")]
        self.assertEqual(markers, ["4", "3", "4"])

        with contextlib.redirect_stderr(io.StringIO()) as err, \
                contextlib.redirect_stdout(io.StringIO()) as out:
            self.assertEqual(pp.cmd_buckets(windows, "shader", None), 0)
        self.assertEqual(err.getvalue(), "")
        rows = [line.split() for line in out.getvalue().splitlines()
                if not line.startswith("#")]
        self.assertEqual(rows, [["3", "green", "40.00", "0/1", "35.00"],
                                ["4", "green", "25.00", "0/2", "19.00"]])

    def test_a_scope_no_window_carries_is_not_a_pass(self):
        # A misspelled --scope leaves the guard nothing to compare.
        status, _, err = self._run(34_940, 39_650, scope="shadre")
        self.assertEqual(status, 2)
        self.assertIn("shadre", err)

    def test_wall_and_wait_scopes_are_not_bounded_by_render(self):
        for scope in ("frame", "fx_buffer_wait"):
            with self.subTest(scope=scope):
                status, _, err = self._run(1_000, 500, scope=scope)
                self.assertEqual(status, 0)
                self.assertEqual(err, "")


class TaggedCounterRows(unittest.TestCase):
    """Rows tagged MIXED-PARENT / DUPLICATE-NAME.

    Firmware emits the tags in core/platform/cycle_counting.h.
    The tag follows the cycle count on the row it annotates.
    """

    LOG = "\n".join([
        "=== profile Fx [288x144] frames 1-4 window=62500 us ===",
        "frame wall us: min=250 avg=250 max=250 sum=1000 (4 frames)",
        "frame                 1000 us (100%)  4 calls  600000 cyc",
        "  scan_mesh_raster     400 us (40%)  8 calls  240000 cyc  MIXED-PARENT",
        "  is_mesh_transform    100 us (10%)  4 calls  60000 cyc  DUPLICATE-NAME",
        "  both_tags             50 us (5%)  4 calls  30000 cyc  "
        "MIXED-PARENT  DUPLICATE-NAME",
        "  plain                 10 us (1%)  4 calls  6000 cyc",
    ]) + "\n"

    def _parse(self, text=None):
        return parse_log(text or self.LOG)

    def _validate(self, scope, text=None):
        windows, effect = self._parse(text)
        with contextlib.redirect_stdout(io.StringIO()) as out:
            pp.cmd_validate(windows, effect, scope)
        return out.getvalue()

    def test_tagged_rows_are_parsed(self):
        window = self._parse()[0][0]
        self.assertEqual(
            set(window.counters),
            {"frame", "scan_mesh_raster", "is_mesh_transform", "both_tags",
             "plain"})
        self.assertEqual(window.counters["scan_mesh_raster"]["us"], 400)
        self.assertEqual(window.counters["scan_mesh_raster"]["calls"], 8)
        self.assertEqual(window.counters["scan_mesh_raster"]["cyc"], 240000)

    def test_tags_are_recorded(self):
        counters = self._parse()[0][0].counters
        self.assertEqual(counters["scan_mesh_raster"]["tags"],
                         ("MIXED-PARENT",))
        self.assertEqual(counters["is_mesh_transform"]["tags"],
                         ("DUPLICATE-NAME",))
        self.assertEqual(counters["both_tags"]["tags"],
                         ("MIXED-PARENT", "DUPLICATE-NAME"))
        self.assertEqual(counters["plain"]["tags"], ())

    def test_a_tagged_scope_is_visible_to_validate(self):
        report = self._validate("scan_mesh_raster")
        self.assertIn("[PASS] scope 'scan_mesh_raster'", report)
        self.assertIn("both_tags, is_mesh_transform, scan_mesh_raster", report)

    def test_an_untagged_capture_names_no_tags(self):
        text = "\n".join(line for line in self.LOG.splitlines()
                         if not line.rstrip().endswith(("MIXED-PARENT",
                                                        "DUPLICATE-NAME")))
        self.assertNotIn("MIXED-PARENT", self._validate("plain", text + "\n"))


class CleanHoldSelection(unittest.TestCase):
    def test_initial_preset_omits_startup_when_a_steady_hold_exists(self):
        startup = pp.Window("Fx", 288, 144, 1, 16, 1)
        startup.counters["shader"] = {"us": 16 * 100_000, "calls": 16}
        steady = pp.Window("Fx", 288, 144, 17, 32, 1)
        steady.counters["shader"] = {"us": 16 * 20_000, "calls": 16}

        rows = pp.clean_hold_rows([startup, steady], "shader", None)

        self.assertEqual(rows, [(("start", "0"), 2, 1, 20.0, 1.0, "")])
        self.assertEqual(pp.clean_hold_rows([startup], "shader", None),
                         [(("start", "0"), 1, 1, 100.0, 1.0, "")])

    def test_transition_window_with_one_missing_call_is_excluded(self):
        marker = {"key": "preset", "idx": 12, "total": 17, "name": "12"}
        held = pp.Window("Fx", 288, 144, 1, 16, 1)
        held.marker = marker
        held.counters["shader"] = {
            "us": 16 * 50_000, "calls": 16, "cyc": 0, "tags": ()}
        transition = pp.Window("Fx", 288, 144, 17, 32, 1)
        transition.marker = marker
        transition.counters["shader"] = {
            "us": 15 * 100_000, "calls": 15, "cyc": 0, "tags": ()}

        rows = pp.clean_hold_rows([held, transition], "shader", None)

        self.assertEqual(rows, [(("preset", "12"), 2, 1, 50.0, 1.0, "")])


class FirmwareConstants(unittest.TestCase):
    def test_display_window_is_one_show_frame(self):
        effects = (REPO / "targets" / "effects.h").read_text(encoding="utf-8")
        fps = re.search(r"constexpr int HS_SHOW_FRAMES_PER_SECOND = (\d+);", effects)
        self.assertIsNotNone(fps, "HS_SHOW_FRAMES_PER_SECOND not found in targets/effects.h")
        self.assertEqual(pp.DISPLAY_WINDOW_US * int(fps[1]), 1_000_000)

    def test_cpu_clock_is_the_device_clock(self):
        ini = (REPO / "platformio.ini").read_text(encoding="utf-8")
        f_cpu = re.search(r"^board_build\.f_cpu = (\d+)L", ini, re.M)
        self.assertIsNotNone(f_cpu, "board_build.f_cpu not found in platformio.ini")
        self.assertEqual(teensy_memory.CPU_HZ, int(f_cpu[1]))


if __name__ == "__main__":
    unittest.main()
