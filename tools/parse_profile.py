"""Parse an on-device HS_PROFILE capture log into per-window and per-preset views.

Reads a `profile`/`profile_o3` capture (tools/profile_capture.py). Modes:

  windows    per-window per-frame cost for one scope; footer = peak render + spilled
  presets    per-preset table from each preset's clean-hold (modal call count) windows
  buckets    per-preset cadence buckets; a preset owns frames from its marker to the next, including its incoming transition
  metrics    scan-probe counts and path split (-D HS_SCAN_METRICS; counts only)
  probe      per-probe stage cycle split (-D HS_PROBE_BREAKDOWN; ratios only)
  plot       per-window Plot workload (-D HS_PLOT_COUNTS; counts only)
  msp-counts MindSplatter particle/gate/raster counts from a dedicated count image
  msp-stalls MindSplatter short-batch CYCCNT/CPICNT/LSUCNT/EXCCNT attribution
  validate   sanity-check markers, cycle wrap, frame monotonicity, root vs wall
  frames     individual frame records

Counter lines are WINDOW TOTALS since the previous dump; per-frame = total /
window frames. A display window is 62.5 ms at 480 RPM.

Preset markers are 1-based except the zero-based Profile marker:
  Profile preset: <i>/<N>    Profile target
  Preset: <i>/<N>            ChoreographedEffect + DreamBalls + DisplacementField
  Shape: <i>/<N>             Archived shape markers
  Mode: <i>/<N>              SphericalHarmonics
  Spawning Shape: <name> ... IslamicStars (V/E/F/I count the seed for recipe shapes)
  Loading shape: '<name>' (<N> solids)    HankinSolids
"""

import argparse
import re
import sys
from collections import Counter

from teensy_memory import CPU_CYCLES_PER_US

DISPLAY_WINDOW_US = 62_500  # half-revolution at 480 RPM

HEADER_RE = re.compile(
    r"=== profile (\S+) \[(\d+)x(\d+)\] frames (\d+)-(\d+) window=(\d+) us ===")
WALL_RE = re.compile(
    r"frame wall us: min=(\d+) avg=(\d+) max=(\d+) sum=(\d+) \((\d+) frames\)")
RENDER_RE = re.compile(r"frame render us: avg=(\d+) max=(\d+)")
FRAME_RE = re.compile(r"^f (\d+) w=(\d+) r=(\d+)$")
# The firmware appends a tag to a row whose cycles are not an exclusive cost.
COUNTER_RE = re.compile(
    r"^(\s*)(\S+)\s+(\d+) us \((\d+)%\)\s+(\d+) calls\s+(\d+) cyc"
    r"((?:\s+(?:MIXED-PARENT|DUPLICATE-NAME))*)\s*$")
# HS_SCAN_METRICS window totals (Profile.ino dump_scan_totals).
SCAN_RE = re.compile(
    r"^scan totals: tested=(\d+) culled=(\d+) lut=(\d+) convex=(\d+) "
    r"sector=(\d+) walk=(\d+) cand=(\d+) backstop=(\d+)\s*$")
SCAN_FIELDS = ("tested", "culled", "lut", "convex", "sector", "walk",
               "cand", "backstop")
# HS_PROBE_BREAKDOWN window totals (Profile.ino dump_probe_breakdown).
PROBE_CYC_RE = re.compile(
    r"^probe cycles: point=(\d+) project=(\d+) lut=(\d+) convex=(\d+) "
    r"sector=(\d+) exact=(\d+) pack=(\d+) alpha=(\d+) tick=(\d+)\s*$")
PROBE_CYC_FIELDS = ("point", "project", "lut", "convex", "sector", "exact",
                    "pack", "alpha", "tick")
PROBE_CNT_RE = re.compile(
    r"^probe counts: probe=(\d+)(?: cull_cos=\d+)? cull_r=(\d+) lut=(\d+) "
    r"convex=(\d+) sector=(\d+) exact=(\d+) alpha=(\d+)\s*$")
PROBE_CNT_FIELDS = ("n_probe", "n_cull_r", "n_lut", "n_convex",
                    "n_sector", "n_exact", "n_alpha")
PLOT_RE = re.compile(
    r"^plot counts: r=(\d+),e=(\d+),p=(\d+),g=(\d+),d=(\d+),o=(\d+),"
    r"t=(\d+),c=(\d+),s=(\d+),y=(\d+),u=(\d+),a=(\d+),n=(\d+),"
    r"h=(\d+),x=(\d+),k=(\d+),b=(\d+)\s*$")
PLOT_FIELDS = ("rings", "edges", "planar", "geodesic", "degenerate",
               "one_dot", "cull_tests", "culled", "sim_samples",
               "replay_samples", "planar_unprojects", "planar_arc_samples",
               "normalizations", "shader_calls", "plotted_samples",
               "steps_peak", "backstops")
MSP_PARTICLE_RE = re.compile(
    r"^(?:msp|plot render) counts particles: resident=(\d+) live=(\d+) full=(\d+) "
    r"partial=(\d+) draining=(\d+)\s*$")
MSP_PARTICLE_FIELDS = ("resident", "live", "full", "partial", "draining")
MSP_GATE_RE = re.compile(
    r"^(?:msp|plot render) counts gate: cart_lat=(\d+) cart_mer=(\d+) cart_fallback=(\d+) "
    r"row=(\d+) col=(\d+) edge=(\d+) visible=(\d+) exact=(\d+)\s*$")
MSP_GATE_FIELDS = ("cart_lat", "cart_mer", "cart_fallback", "row", "col",
                   "edge_reject", "visible", "exact_fallback")
MSP_RENDER_RE = re.compile(
    r"^(?:msp|plot render) counts render: dot=(\d+) long=(\d+) adaptive=(\d+) shader=(\d+) "
    r"pal_end=(\d+) pal_lerp=(\d+) hole_early=(\d+)\s*$")
MSP_RENDER_FIELDS = ("one_dot", "long", "adaptive", "shader", "pal_end",
                     "pal_lerp", "hole_early")
MSP_AA_RE = re.compile(
    r"^(?:msp|plot render) counts aa: tap0=(\d+) tap1=(\d+) tap2=(\d+) tap3=(\d+) "
    r"tap4=(\d+) interior=(\d+) boundary=(\d+)(?: integer=(\d+))?\s*$")
MSP_AA_FIELDS = ("tap0", "tap1", "tap2", "tap3", "tap4", "interior",
                 "boundary", "integer")
MSP_COUNT_GROUPS = (
    ("particles", MSP_PARTICLE_RE, MSP_PARTICLE_FIELDS),
    ("gate", MSP_GATE_RE, MSP_GATE_FIELDS),
    ("render", MSP_RENDER_RE, MSP_RENDER_FIELDS),
    ("aa", MSP_AA_RE, MSP_AA_FIELDS),
)
MSP_STALL_RE = re.compile(
    r"^(?:msp|plot) stall: stage=(\S+) batches=(\d+) cyc=(\d+) cpi=(\d+) lsu=(\d+) "
    r"exc=(\d+)\s*$")

MSP_STALL_ALIASED_RE = re.compile(r"^(?:msp|plot) stall aliased: stage=(\S+)\b")

# Preset/shape/mode advance markers. `key` groups them; `idx`/`total`/`name`
# are pulled when present.
MARKER_RES = [
    ("profile_preset", re.compile(r"^Profile preset: (\d+)/(\d+)")),
    ("preset", re.compile(r"^Preset: (\d+)/(\d+)")),
    ("shape", re.compile(r"^Shape: (\d+)/(\d+)")),
    ("mode", re.compile(r"^Mode: (\d+)/(\d+)")),
    ("islamic", re.compile(
        r"^Spawning Shape: (\S+) \(V=(\d+), E=(\d+), F=(\d+), I=(\d+)\)( seed)?")),
    ("hankin", re.compile(r"^Loading shape: '([^']*)'(?: \((\d+) solids\))?")),
]


class Window:
    """One readout window: header stats plus its counter tree (label -> node)."""

    def __init__(self, effect, w, h, f_start, f_end, window_us):
        self.effect = effect
        self.w, self.h = w, h
        self.f_start, self.f_end = f_start, f_end
        self.window_us = window_us
        self.frames = f_end - f_start + 1
        self.wall = None  # (min, avg, max, sum)
        self.render = None  # (avg, max) per-frame render us (wall - sync wait)
        # per-frame (n, wall_us, render_us, owner_marker), when logged. The
        # owner is stamped per FRAME: a window straddling a preset advance
        # holds frames of both.
        self.frame_rows = []
        self.counters = {}  # label -> dict(us, calls, cyc, tags)
        self.counter_rows = []  # Preserve indentation and repeated names for the scope tree.
        self.marker = None  # active preset marker at this window
        self.marker_events = []  # emitted records, never inherited attribution
        self.has_isr_window = False
        self.scan = None  # HS_SCAN_METRICS window totals, when the build has them
        self.probe = None  # HS_PROBE_BREAKDOWN window buckets + counts
        self.plot = None  # HS_PLOT_COUNTS window workload
        self.msp_counts = None  # dedicated MindSplatter count image
        self.msp_stalls = {}  # stage -> short-batch DWT totals

    def per_frame_ms(self, label):
        n = self.counters.get(label)
        return None if not n else n["us"] / self.frames / 1000.0

    def calls_per_frame(self, label):
        n = self.counters.get(label)
        return None if not n else n["calls"] / self.frames

    def render_ms(self):
        """Per-frame render (frame minus the display-sync wait), averaged.

        None when the effect opens no *_buffer_wait scope: the sync idle is
        then indistinguishable from work, and root/frames would be wall. Read
        such an effect through its own render scope (--scope <xx>_render).
        """
        root = self.counters.get("frame")
        if not root:
            return None
        wait = next((n["us"] for label, n in self.counters.items()
                     if label.endswith("buffer_wait")), None)
        if wait is None:
            return None
        return (root["us"] - wait) / self.frames / 1000.0

    def render_is_wall(self):
        """The telemetry's render is really wall: no *_buffer_wait scope.

        Read from the counter tree: a saturated window legitimately carries
        render == wall.
        """
        return not any(label.endswith("buffer_wait") for label in self.counters)

    def peak_render_ms(self):
        """(ms, exact) worst frame's render.

        Exact from the per-frame telemetry when the capture has it and it is
        not wall; otherwise a placeholder: this window's MEAN render, which
        understates the peak.
        """
        if self.render and not self.render_is_wall():
            return (self.render[1] / 1000.0, True)
        r = self.render_ms()
        return (None, False) if r is None else (r, False)


class _CaptureParser:
    """State for streamed frames, window dumps and preset markers."""

    def __init__(self, path):
        self.path = path
        self.windows = []
        self.cur = None
        self.active_marker = None    # in force for the window being dumped
        self.deferred_marker = None  # seen mid-window; applies from the next boundary
        self.frame_owner = None      # preset owning the frames streaming right now
        self.effect = None
        self.pending_frames = []
        self.last_frame = None
        self.pending_markers = []
        self.marker_since_frame = None
        self.restarted_in_frame_stream = False

    def _read_frame(self, m):
        frame = int(m.group(1))
        if self.last_frame is not None and frame <= self.last_frame:
            self.frame_owner = self.active_marker = self.marker_since_frame
            self.deferred_marker = None
            self.pending_frames.clear()
            self.restarted_in_frame_stream = True
        self.marker_since_frame = None
        self.last_frame = frame
        # A marker logged since the last frame line names the preset the
        # advance switched TO; this frame is its first (on an effect that
        # rebuilds on advance, the one that pays the rebuild).
        if self.deferred_marker is not None:
            self.frame_owner = self.deferred_marker
        self.pending_frames.append(
            tuple(int(m.group(i)) for i in (1, 2, 3)) + (self.frame_owner,))

    def _start_window(self, m):
        f_start, f_end = int(m.group(4)), int(m.group(5))
        # frames = f_end - f_start + 1 divides every per-frame figure.
        if f_end < f_start:
            raise ValueError(
                f"{self.path}: window header frames {f_start}-{f_end} ends "
                f"before it starts")
        self.effect = self.effect or m.group(1)
        nw = Window(m.group(1), int(m.group(2)), int(m.group(3)),
                    f_start, f_end, int(m.group(6)))
        # Frame numbers restarting = the effect was rebuilt (epoch);
        # the old marker no longer applies.
        if self.cur and nw.f_start <= self.cur.f_start and not self.restarted_in_frame_stream:
            self.active_marker = self.deferred_marker = self.frame_owner = None
        self.restarted_in_frame_stream = False
        self.cur = nw
        self.cur.marker = self.active_marker
        self.cur.marker_events = self.pending_markers
        self.pending_markers = []
        if self.deferred_marker is not None:
            self.active_marker, self.deferred_marker = self.deferred_marker, None
        # The per-frame lines stream before their window's dump.
        self.cur.frame_rows = [f for f in self.pending_frames
                          if nw.f_start <= f[0] <= nw.f_end]
        self.pending_frames = []
        self.windows.append(self.cur)

    def _read_window_data(self, line):
        m = WALL_RE.search(line)
        if m and self.cur:
            self.cur.wall = tuple(int(m.group(i)) for i in range(1, 5))
            return True
        m = RENDER_RE.search(line)
        if m and self.cur:
            self.cur.render = (int(m.group(1)), int(m.group(2)))
            return True
        m = SCAN_RE.match(line)
        if m and self.cur:
            self.cur.scan = dict(zip(SCAN_FIELDS,
                                (int(g) for g in m.groups())))
            return True
        m = PROBE_CYC_RE.match(line)
        if m and self.cur:
            self.cur.probe = dict(self.cur.probe or {})
            self.cur.probe.update(zip(PROBE_CYC_FIELDS,
                                 (int(g) for g in m.groups())))
            return True
        m = PROBE_CNT_RE.match(line)
        if m and self.cur:
            self.cur.probe = dict(self.cur.probe or {})
            self.cur.probe.update(zip(PROBE_CNT_FIELDS,
                                 (int(g) for g in m.groups())))
            return True
        m = PLOT_RE.match(line)
        if m and self.cur:
            self.cur.plot = dict(zip(PLOT_FIELDS,
                                (int(g) for g in m.groups())))
            return True
        for _, regex, fields in MSP_COUNT_GROUPS:
            m = regex.match(line)
            if m and self.cur:
                if self.cur.msp_counts is None:
                    self.cur.msp_counts = {}
                self.cur.msp_counts.update(zip(fields,
                    (int(g) if g is not None else 0 for g in m.groups())))
                return True
        m = MSP_STALL_RE.match(line)
        if m and self.cur:
            self.cur.msp_stalls.setdefault(m.group(1), {}).update(dict(
                zip(("batches", "cyc", "cpi", "lsu", "exc"),
                    (int(g) for g in m.groups()[1:]))))
            return True
        m = MSP_STALL_ALIASED_RE.match(line)
        if m and self.cur:
            self.cur.msp_stalls.setdefault(m.group(1), {})["wrapped"] = True
            return True
        if self.cur and re.fullmatch(r"ISR window=\d+ us", line):
            self.cur.has_isr_window = True
            return True
        m = COUNTER_RE.match(line)
        if m and self.cur:
            label = m.group(2)
            self.cur.counters[label] = dict(
                us=int(m.group(3)),
                calls=int(m.group(5)), cyc=int(m.group(6)),
                tags=tuple(m.group(7).split()))
            self.cur.counter_rows.append((len(m.group(1)), label, self.cur.counters[label]))
            return True
        return False

    def _read_marker(self, line):
        for key, rgx in MARKER_RES:
            mm = rgx.match(line.strip())
            if not mm:
                continue
            mk = _marker(key, mm)
            self.marker_since_frame = mk
            if self.cur is None:
                self.pending_markers.append(mk)
            else:
                self.cur.marker_events.append(mk)
            self.deferred_marker = mk
            if not self.pending_frames:
                # Between windows: no outgoing frames to protect.
                self.active_marker = mk
            break

    def finish(self):
        if len(self.windows) > 1 and (
                (not self.windows[-1].has_isr_window and
                 any(w.has_isr_window for w in self.windows[:-1])) or
                (not self.windows[-1].counters and any(w.counters for w in self.windows[:-1]))):
            cut = self.windows.pop()
            print(f"{self.path}: dropped the trailing window (frames {cut.f_start}-"
                  f"{cut.f_end}): its dump was cut off", file=sys.stderr)
        return self.windows, self.effect

    def read_line(self, line):
        m = FRAME_RE.match(line)
        if m:
            self._read_frame(m)
            return
        m = HEADER_RE.search(line)
        if m:
            self._start_window(m)
            return
        if not self._read_window_data(line):
            self._read_marker(line)


def parse_capture(path):
    """Return windows and the effect name, attaching markers to trailing windows.

    A marker logged mid-window takes effect at the next window boundary; one
    logged between windows applies immediately.
    """
    parser = _CaptureParser(path)
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            parser.read_line(line.rstrip("\n"))
    return parser.finish()


def _marker(key, mm):
    if key in ("profile_preset", "preset", "shape", "mode"):
        return dict(key=key, idx=int(mm.group(1)), total=int(mm.group(2)),
                    name=str(int(mm.group(1))))
    if key == "islamic":
        return dict(key=key, name=mm.group(1), V=int(mm.group(2)),
                    E=int(mm.group(3)), F=int(mm.group(4)), I=int(mm.group(5)),
                    seed=bool(mm.group(6)))
    marker = dict(key=key, name=mm.group(1))
    if mm.group(2):
        marker["total"] = int(mm.group(2))
    return marker


def dominant_scope(windows):
    """Label of the costliest non-root, non-buffer_wait scope across the run."""
    tot = Counter()
    for w in windows:
        for label, n in w.counters.items():
            if label == "frame" or label.endswith("buffer_wait"):
                continue
            tot[label] += n["us"]
    return tot.most_common(1)[0][0] if tot else "frame"


def frame_rows_complete(w):
    """Every frame of the window's header range arrived as a per-frame row."""
    return len(w.frame_rows) == w.frames


def spilled_frames(w):
    """Frames that took >1 display window, or an upper bound without render rows.

    Counts FRAMES, not missed flips: a 180 ms frame misses two flips but is one
    spilled frame.
    """
    if frame_rows_complete(w) and not w.render_is_wall():
        # Renders start flip-aligned (the buffer_free gate opens at a flip),
        # so a frame spills exactly when its render exceeds one window.
        return sum(1 for f in w.frame_rows if f[2] > DISPLAY_WINDOW_US)
    if not w.wall:
        return w.frames
    # Without per-frame rows, the wall sum's extra windows (missed flips)
    # upper-bound spilled frames.
    extra = max(0, round(w.wall[3] / DISPLAY_WINDOW_US) - w.frames)
    return min(extra, w.frames)


def cmd_windows(windows, scope):
    if not any(scope in window.counters for window in windows):
        print(f"no window carries the counter '{scope}'", file=sys.stderr)
        return 2
    print(f"# window  frames        {scope} ms/f  calls/f  wall_ms  "
          f"peak_ms  spill  marker")
    # peak_ms is the worst frame's RENDER: exact from the per-frame telemetry,
    # else '~' = the worst window's MEAN render as a placeholder.
    agg_spill, agg_frames = 0, 0
    worst_peak = 0.0
    worst_peak_w = None
    exact_run = all(w.render and not w.render_is_wall() for w in windows)
    short_windows = sum(not frame_rows_complete(w) for w in windows) if exact_run else 0
    for w in windows:
        pf = w.per_frame_ms(scope)
        cf = w.calls_per_frame(scope)
        wall_s = f"{w.wall[3] / w.frames / 1000.0:7.2f}" if w.wall else "    n/a"
        peak, exact = w.peak_render_ms()
        spill = spilled_frames(w)
        pf_s = f"{pf:8.2f}" if pf is not None else "     n/a"
        cf_s = f"{cf:7.1f}" if cf is not None else "    n/a"
        peak_s = ("    n/a " if peak is None
                  else f"{peak:7.2f}" + (" " if exact else "~"))
        print(f"{w.f_start:6d}-{w.f_end:<6d} {pf_s}  {cf_s}  {wall_s}  "
              f"{peak_s}{spill:5d}  {_marker_label(w.marker)}")
        if peak is not None and peak > worst_peak:
            worst_peak, worst_peak_w = peak, w
        agg_spill += spill
        agg_frames += w.frames
    if short_windows:
        print(f"#   {short_windows} window(s) had incomplete frame telemetry. "
              "Their spill counts are upper bounds.")
    spill_summary = f"spilled {agg_spill}/{agg_frames} frames"
    if not exact_run or short_windows:
        spill_summary += " (wall-derived upper bound)" if all(w.wall for w in windows) else " (upper bound)"
    if worst_peak_w is None:
        print(f"# aggregate: peak render n/a, {spill_summary}")
        return 0
    kind = ("peak frame render" if exact_run else
            "peak WINDOW MEAN render (~placeholder, no per-frame telemetry)")
    print(f"# aggregate: {kind} {worst_peak:.2f} ms "
          f"(frames {worst_peak_w.f_start}-{worst_peak_w.f_end}), {spill_summary}")
    return 0


def marker_group_key(marker, initial=None):
    """Canonical preset identity, with choreography's one-based numbering."""
    if marker is None:
        return initial
    if marker["key"] == "profile_preset":
        return ("preset", str(marker["idx"] + 1))
    return (marker["key"], marker.get("name"))


def _marker_label(marker):
    return marker_group_key(marker)[1] if marker else "-"


def initial_preset_key(windows):
    """Infer the preset preceding the capture's first indexed advance."""
    markers = [m for w in windows for m in w.marker_events if "idx" in m]
    if not markers:
        markers = [w.marker for w in windows if w.marker and "idx" in w.marker]
    if not markers:
        return ("start", "0")
    first = markers[0]
    if first["key"] == "profile_preset":
        return marker_group_key(first)
    total = first.get("total")
    if not total:
        return (first["key"], str(first["idx"] - 1))
    base = 0 if any(m["key"] == first["key"] and m["idx"] == 0 for m in markers) else 1
    return (first["key"], str((first["idx"] - base - 1) % total + base))


def straddles_advance(w):
    """The window holds frames of two presets, so its counters mix them.

    The modal draw-call gate cannot see this when both presets draw alike,
    as a fade does: only the per-frame owners tell the halves apart.
    """
    return len({marker_group_key(f[3]) for f in w.frame_rows}) > 1


def clean_hold_rows(windows, scope, gate):
    """Per-preset clean-hold rows: (key, holds, clean, ms, calls/f, meta)."""
    gate = gate or scope
    initial_key = initial_preset_key(windows)
    first = min((w.f_start for w in windows), default=None)
    groups = {}
    for w in windows:
        key = marker_group_key(w.marker, initial_key)
        groups.setdefault(key, []).append(w)

    rows = []
    for key, ws in groups.items():
        clean = [w for w in ws if not straddles_advance(w)]
        selected = clean or ws
        gate_counts = [w.counters[gate]["calls"] for w in selected
                       if gate in w.counters]
        if not gate_counts:
            continue
        modal = Counter(gate_counts).most_common(1)[0][0]
        selected = [w for w in selected
                    if gate in w.counters
                    and w.counters[gate]["calls"] == modal]
        steady = [w for w in selected
                  if w.f_start != first and not straddles_advance(w)]
        selected = steady or selected
        vals = [(w.per_frame_ms(scope), w) for w in selected
                if w.per_frame_ms(scope) is not None]
        if not vals:
            continue
        best_ms, best_w = max(vals, key=lambda t: t[0])
        cf = best_w.calls_per_frame(scope)
        meta = ""
        mk = best_w.marker
        if mk and mk["key"] == "islamic":
            meta = f"V={mk['V']} E={mk['E']} F={mk['F']} I={mk['I']}"
            if mk["seed"]:
                meta += " seed"
        rows.append((key, len(ws), len(selected) if clean else 0,
                     best_ms, cf, meta))
    return rows


def gate_available(windows, gate):
    """Report whether an explicitly requested clean-hold gate exists."""
    if gate and not any(gate in window.counters for window in windows):
        print(f"no window carries the gate counter '{gate}'", file=sys.stderr)
        return False
    return True


def cmd_presets(windows, scope, gate):
    """One row per preset, read from its modal-call-count (clean-hold) windows."""
    if not any(scope in window.counters for window in windows):
        print(f"no window carries the counter '{scope}': nothing for the "
              "preset table to read", file=sys.stderr)
        return 2
    if not gate_available(windows, gate):
        return 2
    rows = clean_hold_rows(windows, scope, gate)
    if gate and not rows:
        print(f"no eligible '{scope}' timings with gate '{gate}'", file=sys.stderr)
        return 2
    print(f"# preset   holds  clean  {scope} ms/f  calls/f  meta")
    for (_, name), holds, clean, ms, cf, meta in sorted(
            rows, key=lambda r: -r[3]):
        print(f"{name:>8}  {holds:5d}  {clean:5d}  {ms:8.2f}  {cf:7.1f}  {meta}")
    return 0


def cmd_buckets(windows, scope, gate):
    """Per-preset cadence buckets: green = no spilled frame, red = any.

    A preset owns the FRAMES its marker was in force for, transitions included
    (window-level without per-frame telemetry). A clean-hold scope time above
    its peak render fails the run.
    """
    # A scope no window carries yields no clean-hold rows for the ordering
    # guard to compare.
    if not any(scope in w.counters for w in windows):
        print(f"no window carries the counter '{scope}': nothing for the "
              f"ordering guard to read", file=sys.stderr)
        return 2
    if not gate_available(windows, gate):
        return 2
    initial_key = initial_preset_key(windows)

    exact_run = all(w.render and not w.render_is_wall() for w in windows)
    short_windows = sum(not frame_rows_complete(w) for w in windows) if exact_run else 0
    have_frames = exact_run and not short_windows

    groups = {}
    if have_frames:
        for w in windows:
            for f in w.frame_rows:
                groups.setdefault(marker_group_key(f[3], initial_key), []).append(f)
    else:
        for w in windows:
            groups.setdefault(marker_group_key(w.marker, initial_key), []).append(w)

    rows = []
    for key, items in groups.items():
        if have_frames:
            peak = max(f[2] for f in items) / 1000.0
            spill = sum(1 for f in items if f[2] > DISPLAY_WINDOW_US)
            frames = len(items)
        else:
            peaks = [p for p, _ in (w.peak_render_ms() for w in items)
                     if p is not None]
            if not peaks:
                continue
            peak = max(peaks)
            spill = sum(spilled_frames(w) for w in items)
            frames = sum(w.frames for w in items)
        colour = "green" if spill == 0 else "red"
        rows.append((key, colour, peak, spill, frames))

    if not rows:
        print("no measurable render peaks for cadence buckets", file=sys.stderr)
        return 2

    holds = {key: (count, ms) for key, _, count, ms, _, _ in
             clean_hold_rows(windows, scope, gate)}
    if gate and not any(row[0] in holds for row in rows):
        print(f"no eligible '{scope}' timings with gate '{gate}'", file=sys.stderr)
        return 2
    mark = "" if exact_run else "~"
    print(f"# preset  cadence  peak_render_ms{mark}  spilled/frames  "
          f"clean {scope} ms/f")
    for key, colour, peak, spill, frames in sorted(
            rows, key=lambda r: (-r[3], -r[2])):
        name = key[1]
        count, held = holds.get(key, (0, None))
        held_s = ("    n/a" if held is None else
                  f"{held:7.2f}" if count else f"{held:7.2f}~")
        print(f"{name:>8}  {colour:>7}  {peak:11.2f}{mark}  "
              f"{spill:5d}/{frames}  {held_s}")
    print("# buckets: " + " ".join(
        f"{c}={sum(1 for r in rows if r[1] == c)}"
        for c in ("green", "red")))
    for c in ("green", "red"):
        sel = [r for r in rows if r[1] == c]
        if not sel:
            continue
        print(f"#   {c}: {len(sel)} presets, peak render "
              f"{min(r[2] for r in sel):.1f}-{max(r[2] for r in sel):.1f} "
              f"ms{mark}, spilled {sum(r[3] for r in sel)}")
    if not exact_run:
        print("#   ~ = window-mean placeholder (understates the true peak); "
              "spilled is an upper bound. Re-capture for exact peaks.")
    if short_windows:
        print(f"#   {short_windows} window(s) had incomplete frame telemetry. "
              "Preset attribution is by window and spill counts for those "
              "windows are upper bounds.")
    if any(count == 0 for count, _ in holds.values()):
        print("#   ~ after a scope time = window shared by multiple presets.")
    # 0.01 ms absorbs the printed rounding, nothing more.
    render_scope = scope != "frame" and not scope.endswith("buffer_wait")
    inverted = [(key[1], peak, holds[key][1]) for key, _, peak, _, _ in rows
                if render_scope
                if key in holds and holds[key][0] and
                holds[key][1] > peak + 0.01]
    for name, peak, held in inverted:
        print(f"preset {name}: clean-hold {scope} {held:.2f} ms/f exceeds peak "
              f"render {peak:.2f} ms, which its own frames are a subset of",
              file=sys.stderr)
    if inverted:
        print(f"# ORDERING FAILED for {len(inverted)} preset(s)", file=sys.stderr)
        return 1
    return 0


def cmd_metrics(windows):
    """Per-window scan-probe counts and the Face::distance path split.

    Probes are Face::distance calls. A radial cull or plane-box reject counts
    as culled. lut/convex/sector/walk partition the survivors. `cand`
    counts pixels passing d < pixel_width, `shade` those surviving the alpha
    test (raster_shade calls; needs HS_PROFILE_DEEP=1, else n/a).
    """
    have = [w for w in windows if w.scan]
    if not have:
        print("no 'scan totals' lines: rebuild with -D HS_SCAN_METRICS",
              file=sys.stderr)
        return 2
    if any("raster_shade" not in w.counters for w in have):
        print("raster_shade unavailable: rebuild with HS_PROFILE_DEEP=1 "
              "as well as -D HS_SCAN_METRICS", file=sys.stderr)
    print(f"{'# window':<13} " + " ".join(
        f"{h:>{w}}" for h, w in zip(METRICS_COLS, METRICS_WIDTHS))
        + "  marker")
    agg = Counter()
    agg_frames = 0
    agg_shade = 0
    for w in have:
        s = w.scan
        shade = w.counters.get("raster_shade", {}).get("calls")
        for k in SCAN_FIELDS:
            agg[k] += s[k]
        agg_frames += w.frames
        if shade is None:
            agg_shade = None
        elif agg_shade is not None:
            agg_shade += shade
        print(f"{w.f_start:6d}-{w.f_end:<6d} " + _metrics_row(s, w.frames, shade)
              + f"  {_marker_label(w.marker)}")
    print(f"{'# aggregate':<13} " + _metrics_row(agg, agg_frames, agg_shade)
          + f"  {agg_frames} frames")
    if agg["backstop"]:
        print(f"{agg['backstop']} plot capacity backstop trips", file=sys.stderr)
    return 0


METRICS_COLS = ("probes/f", "culled/f", "lut%", "convex%", "sector%", "walk%",
                "cand/f", "shade/f", "probes/shade")
METRICS_WIDTHS = (9, 9, 7, 8, 8, 7, 7, 8, 13)


def _metrics_row(s, frames, shade):
    """One formatted metrics row: per-frame counts plus the path split."""
    served = s["lut"] + s["convex"] + s["sector"] + s["walk"]

    def pct(v):
        return 100.0 * v / served if served else 0.0

    vals = (s["tested"] / frames, s["culled"] / frames, pct(s["lut"]),
            pct(s["convex"]), pct(s["sector"]), pct(s["walk"]),
            s["cand"] / frames, shade / frames if shade is not None else None,
            None if shade is None else s["tested"] / shade if shade else float("nan"))
    prec = (0, 0, 1, 1, 1, 1, 0, 0, 2)
    return " ".join(f"{'n/a':>{w}}" if v is None else f"{v:{w}.{p}f}"
                    for v, w, p in zip(vals, METRICS_WIDTHS, prec))


PROBE_STAGES = (("point", "n_probe"), ("project", "n_project"),
                ("lut", "n_lut"), ("convex", "n_convex"),
                ("sector", "n_sector"), ("exact", "n_exact"),
                ("pack", "n_pack"), ("alpha", "n_alpha"))


def cmd_probe(windows):
    """Per-probe stage cycle split from an HS_PROBE_BREAKDOWN capture.

    Per stage: mean cycles per event of its own denominator, the same less the
    measured counter-read cost (read = tick / probes; each stage carries
    one read), and its share of the per-probe total. Ratios are meaningful;
    absolute times are not. Project excludes radial culls; pack counts the
    lut, convex, sector and exact paths that reach it. A convex, sector or exact
    probe includes the class-LUT fetch that refused it.
    """
    have = [w for w in windows if w.probe and "n_probe" in w.probe
            and "point" in w.probe]
    if not have:
        print("no 'probe cycles'/'probe counts' lines: rebuild with "
              "-D HS_PROBE_BREAKDOWN", file=sys.stderr)
        return 2
    agg = Counter()
    for w in have:
        agg.update(w.probe)
    probes = agg["n_probe"]
    if not probes:
        print("probe count is zero", file=sys.stderr)
        return 2
    read = agg["tick"] / probes
    agg["n_project"] = probes - agg["n_cull_r"]
    agg["n_pack"] = sum(agg[key] for key in ("n_lut", "n_convex", "n_sector", "n_exact"))
    print(f"probes={probes}  windows={len(have)}  "
          f"counter read={read:.1f} cyc (measured)")
    print(f"{'# stage':<10} {'events':>10} {'cyc/event':>10} "
          f"{'net':>9} {'cyc/probe':>10} {'share':>7}")
    net_per_probe = {}
    for stage, den_key in PROBE_STAGES:
        den = agg[den_key]
        if not den:
            continue
        mean = agg[stage] / den
        net = mean - read
        net_per_probe[stage] = net * den / probes
    # Every printed stage is summed, negatives included, so the column adds up.
    total = sum(net_per_probe.values())
    for stage, den_key in PROBE_STAGES:
        if stage not in net_per_probe:
            continue
        den = agg[den_key]
        mean = agg[stage] / den
        per_probe = net_per_probe[stage]
        share = 100.0 * per_probe / total if total else 0.0
        print(f"{stage:<10} {den:10d} {mean:10.1f} {mean - read:9.1f} "
              f"{per_probe:10.1f} {share:6.1f}%")
    print(f"{'# total':<10} {'':>10} {'':>10} {'':>9} {total:10.1f} "
          f"{100.0:6.1f}%")
    return 0


PLOT_COLS = ("paths/f", "edges/f", "plan/f", "geo/f", "deg/f", "dot/f",
             "cull/f", "reject/f", "sim/e", "replay/e", "unproj/e",
             "arc/e", "norm/e", "shader/f", "plot/f", "peak", "back")


def _plot_row(p, frames):
    edges = p["edges"]
    per_frame = (p["rings"] / frames, edges / frames, p["planar"] / frames,
                 p["geodesic"] / frames, p["degenerate"] / frames,
                 p["one_dot"] / frames, p["cull_tests"] / frames,
                 p["culled"] / frames)
    per_edge = tuple(p[k] / edges if edges else 0.0 for k in
                     ("sim_samples", "replay_samples", "planar_unprojects",
                      "planar_arc_samples", "normalizations"))
    tail = (p["shader_calls"] / frames, p["plotted_samples"] / frames,
            p["steps_peak"], p["backstops"])
    return " ".join(f"{v:8.1f}" for v in per_frame + per_edge + tail)


def cmd_plot(windows):
    """Per-window count-only Plot rasterizer workload attribution."""
    have = [w for w in windows if w.plot]
    if not have:
        print("no 'plot counts' lines: rebuild with -D HS_PLOT_COUNTS",
              file=sys.stderr)
        return 2
    print(f"{'# window':<13} " + " ".join(f"{h:>8}" for h in PLOT_COLS)
          + "  marker")
    agg = Counter()
    agg_frames = 0
    peak = 0
    for w in have:
        agg.update(w.plot)
        agg_frames += w.frames
        peak = max(peak, w.plot["steps_peak"])
        print(f"{w.f_start:6d}-{w.f_end:<6d} " +
              _plot_row(w.plot, w.frames) + f"  {_marker_label(w.marker)}")
    agg["steps_peak"] = peak
    print(f"{'# aggregate':<13} " + _plot_row(agg, agg_frames) +
          f"  {agg_frames} frames")
    return 0


def cmd_msp_counts(windows):
    """Aggregate a plot-render count capture."""
    have = [w for w in windows if w.msp_counts]
    if not have:
        print("no plot-render count lines: use HS_PROFILE_MINDSPLATTER=counts",
              file=sys.stderr)
        return 2
    incomplete = []
    for w in have:
        missing = [name for name, _, fields in MSP_COUNT_GROUPS
                   if fields[0] not in w.msp_counts]
        if missing:
            incomplete.append(f"frames {w.f_start}-{w.f_end}: missing {', '.join(missing)}")
    if incomplete:
        print("incomplete plot-render count windows:", file=sys.stderr)
        for window in incomplete:
            print(f"  {window}", file=sys.stderr)
        return 2
    agg = Counter()
    frames = 0
    for w in have:
        agg.update(w.msp_counts)
        frames += w.frames
    print(f"frames={frames} windows={len(have)}")
    print(f"{'# counter':<24} {'total':>12} {'per-frame':>12}")
    for _, _, fields in MSP_COUNT_GROUPS:
        for field in fields:
            print(f"{field:<24} {agg[field]:12d} {agg[field] / frames:12.2f}")
    return 0


def cmd_msp_stalls(windows):
    """Aggregate plot short-batch DWT cycle/stall attribution."""
    have = [w for w in windows if w.msp_stalls]
    if not have:
        print("no plot stall lines: use HS_PROFILE_MINDSPLATTER=stalls",
              file=sys.stderr)
        return 2
    stages = {}
    for w in have:
        for stage, values in w.msp_stalls.items():
            stages.setdefault(stage, Counter()).update(values)
    print(f"{'# stage':<22} {'batches':>10} {'cyc/batch':>10} "
          f"{'cpi/batch':>10} {'lsu/batch':>10} {'exc/batch':>10}")
    for stage, values in stages.items():
        batches = values["batches"]
        divisor = batches or 1
        print(f"{stage:<22} {batches:10d} {values['cyc'] / divisor:10.1f} "
              f"{values['cpi'] / divisor:10.2f} "
              f"{values['lsu'] / divisor:10.2f} "
              f"{values['exc'] / divisor:10.2f}"
              + ("  [aliased: stall counts understated]" if values["wrapped"] else ""))
    return 0


def cmd_validate(windows, effect, scope):
    ok = True

    def check(cond, msg):
        nonlocal ok
        ok = ok and cond
        print(f"  [{'PASS' if cond else 'FAIL'}] {msg}")

    print(f"effect={effect}  windows={len(windows)}")
    check(len(windows) >= 3, f"captured >=3 windows ({len(windows)})")

    # One capture is one effect at one resolution. A second name or geometry
    # is a peer board's serial spliced into this log.
    configs = sorted({(w.effect, w.w, w.h) for w in windows})
    check(len(configs) == 1,
          "every window names one effect and resolution ("
          + ", ".join(f"{name} {w}x{h}" for name, w, h in configs) + ")")

    # Single instance: frame numbers strictly increase (no mid-capture teardown).
    resets = sum(1 for a, b in zip(windows, windows[1:])
                 if b.f_start <= a.f_end)
    check(resets == 0,
          f"frame numbers monotonic (no epoch reset) ({resets} resets)")

    # Preset markers: only cycling effects emit them. When present, require the
    # cycle to wrap back to its first index; when absent, this is a non-cycling
    # capture and the wrap checks do not apply.
    marks = [marker for w in windows for marker in w.marker_events]
    idxs = [m["idx"] for m in marks if "idx" in m]
    names = [m["name"] for m in marks]
    if not marks:
        print("  [INFO] no preset markers - non-cycling capture")
    selected = [m for m in marks if m["key"] == "profile_preset"]
    if selected:
        choices = {(m["idx"], m.get("total")) for m in selected}
        index, total = selected[0]["idx"], selected[0].get("total")
        check(len(choices) == 1 and total is not None and index < total,
              f"fixed profile preset {index}/{total}")
    elif idxs:
        peak = max(idxs)
        wrapped = any(idxs[i] < idxs[i - 1] for i in range(1, len(idxs)))
        check(wrapped, f"cycle returns to its first index (peak idx {peak}, "
                       f"{len(set(idxs))} distinct)")
        totals = {m.get("total") for m in marks if "idx" in m}
        total = next(iter(totals))
        consistent = len(totals) == 1 and total is not None and total > 0
        check(consistent, "indexed presets report a consistent positive total")
        if consistent:
            base = min(idxs)
            distinct = len(set(idxs))
            check(base in (0, 1) and peak == base + total - 1 and distinct == total,
                  f"all {total} presets visited ({distinct} distinct, indices {base}-{peak})")
    elif names:
        totals = {m["total"] for m in marks if "total" in m}
        seen = {names[0]}
        wrapped = False
        for name in names[1:]:
            seen.add(name)
            if name == names[0] and len(seen) > 1 and (not totals or totals == {len(seen)}):
                wrapped = True
        if totals:
            check(totals == {len(seen)}, f"all reported solids visited ({len(seen)} distinct)")
        check(wrapped,
              f"shape markers advance and return to the first (cycle closed): {len(seen)} distinct")

    # Per-frame render telemetry is only render if the effect opened a
    # *_buffer_wait scope for Profile.ino to subtract; without one it is wall.
    have_render = [w for w in windows if w.render or w.frame_rows]
    wall_render = [w for w in have_render if w.render_is_wall()]
    check(not wall_render,
          f"per-frame render is render, not wall ({len(wall_render)} of "
          f"{len(have_render)} windows have render == wall"
          + (": the effect opens no *_buffer_wait scope)" if wall_render
             else ")"))

    # A window short of its header range has lost rows to the serial link.
    rowed = windows if any(w.frame_rows for w in windows) else []
    short = [w for w in rowed if not frame_rows_complete(w)]
    check(not short,
          "per-frame rows cover every frame of their window "
          f"({len(short)} of {len(rowed)} windows are short"
          + (f", first {short[0].f_start}-{short[0].f_end})" if short else ")"))

    # MIXED-PARENT cycles include entries made from callers other than the
    # parent the row prints under; a DUPLICATE-NAME row accounts for only one
    # of several counters sharing its name. Neither total is an exclusive phase
    # cost.
    tagged = sorted({label for w in windows for label, node in w.counters.items()
                     if node.get("tags")})
    if tagged:
        print("  [INFO] not exclusive costs (MIXED-PARENT/DUPLICATE-NAME): "
              + ", ".join(tagged))

    # Exactness: root cycles converted to us vs wall sum, richest window.
    # Without this check a capture holding no counters at all is VALID.
    scoped = [w for w in windows if scope in w.counters]
    check(bool(scoped), f"scope '{scope}' appears in at least one window")
    candidates = scoped or windows
    w = max(candidates, key=lambda w: (w.per_frame_ms(scope) or 0))
    root = w.counters.get("frame")
    have = bool(root) and bool(w.wall) and w.wall[3] > 0
    check(have, "richest window carries a root 'frame' counter and a wall sum"
                + ("" if have else " — nothing in this capture is measurable"))
    if have:
        model_us = root["cyc"] / float(CPU_CYCLES_PER_US)
        ppm = abs(model_us - w.wall[3]) / w.wall[3] * 1e6
        check(ppm <= 5,
              f"root cyc/{CPU_CYCLES_PER_US} vs wall sum within 5 ppm "
              f"({ppm:.1f} ppm, frames {w.f_start}-{w.f_end})")

    print(f"\n{'VALID' if ok else 'INVALID'}: {effect}")
    return ok


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("log")
    ap.add_argument("mode", choices=["windows", "presets", "buckets",
                                     "validate", "frames", "metrics",
                                     "probe", "plot", "msp-counts",
                                     "msp-stalls"])
    ap.add_argument("--scope", help="counter label to read (default: costliest scope)")
    ap.add_argument("--gate", help="call-count scope gating clean holds "
                                    "(default: --scope)")
    args = ap.parse_args()

    try:
        windows, effect = parse_capture(args.log)
    except OSError as exc:
        print(f"cannot read {args.log}: {exc}", file=sys.stderr)
        return 2
    except ValueError as exc:
        print(str(exc), file=sys.stderr)
        return 2
    if not windows:
        print(f"no windows parsed from {args.log}", file=sys.stderr)
        return 2
    scope = args.scope or dominant_scope(windows)

    if args.mode == "windows":
        return cmd_windows(windows, scope)
    elif args.mode == "frames":
        if not any(w.frame_rows for w in windows):
            print("no per-frame rows in this capture", file=sys.stderr)
            return 2
        print("# frame  wall_us  render_us  spill")
        for w in windows:
            render_is_wall = w.render_is_wall()
            for n, wall, render, _owner in w.frame_rows:
                spill = "n/a" if render_is_wall else str(int(render > DISPLAY_WINDOW_US))
                print(f"{n:7d} {wall:8d} {render:9d} {spill:>5}")
    elif args.mode == "presets":
        return cmd_presets(windows, scope, args.gate)
    elif args.mode == "buckets":
        return cmd_buckets(windows, scope, args.gate)
    elif args.mode == "metrics":
        return cmd_metrics(windows)
    elif args.mode == "probe":
        return cmd_probe(windows)
    elif args.mode == "plot":
        return cmd_plot(windows)
    elif args.mode == "msp-counts":
        return cmd_msp_counts(windows)
    elif args.mode == "msp-stalls":
        return cmd_msp_stalls(windows)
    else:
        return 0 if cmd_validate(windows, effect, scope) else 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
