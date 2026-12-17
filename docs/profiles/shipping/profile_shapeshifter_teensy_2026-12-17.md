# ShapeShifter on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

Point-in-time snapshot of the 269-second Phantasm slot. This replaces the December 16 shipping report. The local capture is `build/prof/20261217-review/shapeshifter_ship.log`.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz on COM3, serial 6362410, flywheel and DMA interrupts enabled |
| Image | Shipping `profile` environment, GCC 15.2.1, newlib-nano, `-Os` with selective `-O3` for contour and polar stroke rendering |
| Driver | `POVSegmented<288, 4, 480>`, synchronized segment 0 master |
| Effect | ShapeShifter at 288×144 in a single-entry playlist |
| Method | `HS_PROFILE` with 16 frames per counter dump, 275 s requested, authored timing and preset order |
| Reproduce | `HS_PROFILE_TREE=<checkout> HS_TEENSY_PORT=COM3 bash tools/profile_one.sh ShapeShifter profile 275 16` |

The clean capture revision `c074d2e163084fb0cbd8fc95235176e794ae9466` and landed revision `e5c2b9f59432b8dd9daa03a340e1acd0aaf186b8` share Git tree `ee3d73e8aa7b27aa53c975e97e97b5ba425158a0`. Use the landed revision for reproduction.

Raw log mtime 2026-12-17 01:15 America/Los_Angeles. SHA-256 digests follow.

| Artifact | SHA-256 |
|---|---|
| Raw capture | `241b1976423349350b099d5f28153690f17f6ca358ad8af150bd5fcb130d38dc` |
| Profile ELF | `28c774a2fe75dd42552d486b01b5ad694008853e7ef87a5cdec71afffbb74b7b` |
| Phantasm ELF | `410a032aad2bec5c94bd6ab8cfc27e3ce2127d2074bee0ac68a51ed03cac5368` |

| Image | FLASH code / data / headers / free (B) | RAM1 variables / code / padding / free (B) | RAM2 variables / free (B) |
|---|---|---|---|
| Profile | 195304 / 153288 / 8784 / 1674240 | 314048 / 40200 / 25336 / 144704 | 520064 / 4224 |
| Phantasm | 1337008 / 450832 / 8248 / 235528 | 313760 / 179224 / 17384 / 13920 | 520064 / 4224 |

**Exactness cross-check.** In frames 3553–3568, the root counter recorded 532,460,989 cycles. At 600 MHz that gives 887,434.98 µs against 887,433 µs of wall time (+2.23 ppm). The capture passed `tools/parse_profile.py validate`.

## Frame cadence

**Peak live render was 58.058 ms** at frame 3552 in preset 8. **0/4290 live frames spilled (0.00%)** across all nine presets and their transitions. At 480 RPM the 62.5 ms deadline left 4.442 ms of headroom. The driver renders one 10,368-pixel quadrant at 16 fps. Render time excludes display synchronization idle.

Setup frame 1 took 79.817 ms render and 79.820 ms wall. Live render averaged 36.197 ms. The highest complete live window mean was 55.463 ms in frames 3553–3568.

The scheduled 2,152 revolutions take 269 s. The 273 complete dumps span 273.422303 s on the ISR clock. This single-effect harness records no playlist handoff. In the window crossing the cutoff, subtracting later draws from the end bounds each completion from above. Adding elapsed draws to the previous snapshot bounds it from below. Both bounds allow 1 µs per draw for rounding.

Frames 2–4291 are confirmed live. Frames 4292–4304 have uncertain membership (peak 35.700 ms, zero spills). The ranking excludes those frames and all later padding. Including the uncertain frames would leave the peak and spill count unchanged. Counter analysis uses complete dumps through frame 4288.

README cells: peak 🟢 58.058 (9), spilled 🟢 0/4290 (0.00%).

README setup frame 1: 79.817 ms.

### Comparison with the review baseline

On COM3, the earlier capture at `62f28fd0e` recorded 80.302 ms setup, a 61.013 ms live peak and zero spills in 4,290 live frames. The peak fell by 2.955 ms. Preset 9 had the largest increase at 0.960 ms. The per-preset deltas below use that same-board baseline (`build/prof/20261217-review/shapeshifter_base.log`). The previous published result of 58.750 ms came from COM4 on December 16.

The star sampler now computes vertex positions and chart coordinates together. The polar walker fills shallow crossings that fall between radial samples. The still-chord regression probe went from 66 missed columns to zero. The timing comparison includes all changes between the two builds.

## Phase-by-phase readout

Nine presets fade through black over 16 frames. Indentation shows nested counters. Each row gives mean time and millions of cycles per frame, share of the root, and where shown calls per frame and time per call.

### Entry and setup (frames 1–16)

```text
frame                       44.114 ms 26.469M 100.0%
  pov_preserve_half          0.130 ms  0.078M   0.3% ×0.9375 138.65 µs
  ss_draw_all               43.730 ms 26.238M  99.1% ×1 43730.05 µs
    ss_surface_knots         5.527 ms  3.316M  12.5% ×155.75 35.49 µs
      ss_surface_mask        3.831 ms  2.299M   8.7% ×20.25 189.19 µs
  ss_timeline_step           0.082 ms  0.049M   0.2% ×1 82.05 µs
  ss_buffer_wait             0.142 ms  0.085M   0.3%
    canvas_clear             0.099 ms  0.060M   0.2% ×1 99.44 µs
    canvas_buffer_wait       0.003 ms  0.002M   0.0% ×1 2.70 µs
```

Wall time ranged from 40.164 to 79.820 ms and averaged 44.114 ms. Render averaged 44.112 ms. The first draw includes setup. The following 15 draws count toward live cadence.

### Radial surface in preset 1 (frames 81–96)

```text
frame                       48.418 ms 29.051M 100.0%
  pov_preserve_half          0.135 ms  0.081M   0.3% ×1 135.16 µs
  ss_draw_all               48.046 ms 28.828M  99.2% ×1 48046.46 µs
    ss_surface_knots         7.551 ms  4.530M  15.6% ×217 34.80 µs
      ss_surface_mask        5.215 ms  3.129M  10.8% ×26.5 196.78 µs
  ss_timeline_step           0.077 ms  0.046M   0.2% ×1 77.46 µs
  ss_buffer_wait             0.129 ms  0.077M   0.3%
    canvas_clear             0.092 ms  0.055M   0.2% ×1 92.05 µs
    canvas_buffer_wait       0.003 ms  0.002M   0.0% ×1 2.75 µs
```

Wall time ranged from 44.714 to 54.119 ms and averaged 48.418 ms. Render averaged 48.416 ms. The surface prepares knots and masks at column time. This is the most expensive complete hold window for the surface.

### Peak frame in preset 8 (frames 3537–3552)

```text
frame                       53.755 ms 32.253M 100.0%
  pov_preserve_half          0.137 ms  0.082M   0.3% ×1 136.76 µs
  ss_draw_all               53.408 ms 32.045M  99.4% ×1 53408.28 µs
  ss_timeline_step           0.078 ms  0.047M   0.1% ×1 77.83 µs
  ss_buffer_wait             0.117 ms  0.070M   0.2%
    canvas_clear             0.088 ms  0.053M   0.2% ×1 87.79 µs
    canvas_buffer_wait       0.002 ms  0.001M   0.0% ×1 1.95 µs
```

Wall time ranged from 51.568 to 58.059 ms and averaged 53.755 ms. Render averaged 53.753 ms. The final frame sets the live peak. The following window has the highest mean.

### Sustained contour cost in preset 8 (frames 3553–3568)

```text
frame                       55.465 ms 33.279M 100.0%
  pov_preserve_half          0.137 ms  0.082M   0.2% ×1 137.14 µs
  ss_draw_all               55.114 ms 33.068M  99.4% ×1 55113.62 µs
  ss_timeline_step           0.081 ms  0.049M   0.1% ×1 81.39 µs
  ss_buffer_wait             0.118 ms  0.071M   0.2%
    canvas_clear             0.089 ms  0.053M   0.2% ×1 88.65 µs
    canvas_buffer_wait       0.002 ms  0.001M   0.0% ×1 1.95 µs
```

Wall time ranged from 50.699 to 58.046 ms and averaged 55.465 ms. Render averaged 55.463 ms. The spherical polygon stack has 144 contours. Drawing dominates this window.

### Planar star in preset 3 (frames 1377–1392)

```text
frame                       24.437 ms 14.662M 100.0%
  pov_preserve_half          0.141 ms  0.084M   0.6% ×1 140.52 µs
  ss_draw_all               24.032 ms 14.419M  98.3% ×1 24032.17 µs
  ss_timeline_step           0.109 ms  0.065M   0.4% ×1 109.01 µs
  ss_buffer_wait             0.122 ms  0.073M   0.5%
    canvas_clear             0.091 ms  0.054M   0.4% ×1 90.81 µs
    canvas_buffer_wait       0.002 ms  0.001M   0.0% ×1 2.43 µs
```

Wall time ranged from 22.788 to 25.855 ms and averaged 24.437 ms. Render averaged 24.435 ms. Preset 3 has the lowest maximum hold cost of the nine presets.

### Transition from preset 7 to preset 8 (frames 3345–3360)

```text
frame                       44.492 ms 26.695M 100.0%
  pov_preserve_half          0.140 ms  0.084M   0.3% ×1 140.01 µs
  ss_draw_all               44.135 ms 26.481M  99.2% ×1 44135.05 µs
  ss_timeline_step           0.087 ms  0.052M   0.2% ×1 86.65 µs
  ss_buffer_wait             0.117 ms  0.070M   0.3%
    canvas_clear             0.088 ms  0.053M   0.2% ×1 87.96 µs
    canvas_buffer_wait       0.002 ms  0.001M   0.0% ×1 2.02 µs
```

Wall time ranged from 0.439 to 53.280 ms and averaged 44.492 ms. Render averaged 44.490 ms. The fade passes through black. Both sides of the ownership change count toward live cadence.

### Per-preset table

Hold windows exclude nine frames at each end of the marked run to clear the fade. Each row uses the complete, single-owner hold window with the highest mean `ss_draw_all` cost. The draw and render columns are means for that window. Peak, change in peak, fps and spills cover every confirmed live frame for that owner, including transitions. Peaks span 29.200–58.058 ms.

| Preset | Shape · count · sides (authored) | Windows | Frames | Blends/f | Draw ms | Render ms | Peak ms | Peak frame | Δ peak ms | fps | Spilled |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 | spherical polygon · 144 · 3.195 | 28 | 3553–3568 | — | 55.114 | 55.463 | 58.058 | 3552 | -2.955 | 16 | 0/479 |
| 7 | spherical polygon · 144 · 4.001 | 28 | 3137–3152 | — | 52.595 | 52.940 | 55.186 | 3143 | -3.616 | 16 | 0/479 |
| 1 | planar star · 288 · 7.745 | 27 | 81–96 | — | 48.046 | 48.416 | 54.151 | 436 | -0.445 | 16 | 0/470 |
| 6 | spherical polygon · 128 · 5.561 | 28 | 2721–2736 | — | 44.874 | 45.218 | 46.571 | 2736 | -3.784 | 16 | 0/479 |
| 4 | flower · 70 · 3 | 28 | 1809–1824 | — | 41.159 | 41.556 | 42.839 | 1845 | +0.034 | 16 | 0/479 |
| 9 | flower · 72 · 3 | 27 | 4097–4112 | — | 33.996 | 34.383 | 35.427 | 3833 | +0.960 | 16 | 0/467 |
| 5 | planar star · 72 · 4.417 | 28 | 2193–2208 | — | 30.273 | 30.661 | 36.327 | 2114 | +0.544 | 16 | 0/479 |
| 2 | spherical polygon · 74.645 · 3 | 28 | 625–640 | — | 26.067 | 26.416 | 30.596 | 666 | -1.380 | 16 | 0/479 |
| 3 | planar star · 43.328 · 6.562 | 28 | 1377–1392 | — | 24.032 | 24.435 | 29.200 | 1150 | +0.534 | 16 | 0/479 |

### Per-pixel figures

In frames 3537–3552, `ss_draw_all` averaged 3090.8 cycles per quadrant pixel. This normalizes by area. The capture has no `filter_blend` counter, so blended pixels per frame, cycles per blend and scan cycles per blended pixel are unavailable.

## Column-ISR / DMA marshaling cost

The first 268 complete dumps cover 268.407210 s on the ISR clock. Means use logged total microseconds divided by calls.

```text
Counter             Calls/s   Min/mean/max µs        CPU
isr_wake            18433.2   0.551/1.757/30.156    3.24%
  isr_pack           2299.7   4.535/6.721/21.451    1.55%
  isr_dma_submit     2299.7   0.575/0.934/13.233    0.21%
```

The inclusive wake interrupt takes 3.24% of CPU time. Packing and submission run inside wake. Submission starts the asynchronous transfer of a 600-byte strobed column at 24 MHz with a 230 µs wire budget. DMA completion and other interrupts lack separate counters.

At that wake share, about 60.48 ms per display interval remains for other work. Measured render already includes interrupts. All live phases meet the deadline without a speedup.

## Summary ranking

The largest foreground costs within the peak frame’s window (3537–3552) are listed below. Nested scopes overlap.

1. `ss_draw_all` took 53.408 ms per frame (99.36%).
2. `pov_preserve_half` took 0.137 ms per frame (0.25%).
3. `canvas_clear` took 0.088 ms per frame (0.16%).

## Caveats

- CYCCNT runs during interrupts, so the foreground timings include ISR time.
- A blend counter can attach to its first active parent and disappear under an inactive branch. An absent count does not imply zero blends. No extra per-pixel probes were enabled.
- The selective optimization settings match the shipping configuration. The contour stacks inline the planar chart sampler on Teensy.
- The capture uses the authored dwell lengths and ordering. The single-effect harness excludes work from neighboring effects.

## Harness

`targets/Profile/Profile.ino` selects `HS_PROFILE_TARGET=ShapeShifter` and `HS_PROFILE_WINDOW=16`. Run `just profile ShapeShifter` for a standard capture or use the command in Setup for this acquisition length.
