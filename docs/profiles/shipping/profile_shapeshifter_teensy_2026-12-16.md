# ShapeShifter on-device profile — Teensy 4.0, segmented mode (2026-12-16, **selective -O3**)

Point-in-time snapshot of the 269-second Phantasm slot. Replaces `profile_shapeshifter_teensy_2026-12-16.md`. The local raw capture is `build/prof/20261216-review/shapeshifter_ship.log`.

## Setup

| Item | Configuration |
|:---|:---|
| Hardware | Teensy 4.0 on COM4 (serial 6362390), 600 MHz |
| Image | Shipping `profile` environment, `-Os` with selective `HS_O3`, newlib-nano |
| Driver | `POVSegmented<288,4,480>`, synchronized segment 0 master, flywheel and DMA interrupts enabled |
| Effect | ShapeShifter at 288×144 in a single-entry playlist |
| Method | `HS_PROFILE` cycle counters, 16 frames per dump, 272 s acquisition request |
| Reproduce | `HS_PROFILE_TREE=<checkout> HS_TEENSY_PORT=COM4 bash tools/profile_one.sh ShapeShifter profile 272 16` |

Raw log mtime 2026-12-16 07:48, America/Los_Angeles. The capture used a clean checkout of `6cbc45730dfcadf793eef463be1c261a095ad0e8` with `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `f7b6b704b0f7dc38e07950c28809cc65a2b82bd79d78f4083b8e589b70949534`.

The capture and landed revision have identical Git trees. Their profile and Phantasm ELFs have the same respective hashes. For reproduction, use the landed source. The measured Intel HEX matches `dee4430d0f19315ede63deb023070c2cc75fcfb1` at SHA-256 `a9181bee5b08d944fff2234ffa698c17c44ded5a14871abcf4dd940e87b292ec`.

Capture profile ELF SHA-256 `8ee5bc990c7e247a8f2c52794457fa6fb0fea711a7bab364c3b19e796048cda5`. Capture Phantasm ELF SHA-256 `d974b8b906248da47c13c5d84b47819540d3440114143fe6b32240bfc56d67ad`.

Profile image size (bytes) · `FLASH: code:193904, data:153288, headers:9160 free:1675264 / RAM1: variables:314048, code:40200, padding:25336 free:144704 / RAM2: variables:520064 free:4224`.

Shipping Phantasm image size (bytes) · `FLASH: code:1346496, data:449736, headers:9056 free:226328 / RAM1: variables:313760, code:176120, padding:20488 free:13920 / RAM2: variables:520064 free:4224`.

**Exactness cross-check.** In frames 3553–3568, the root counter measured 539,349,219 cycles. At 600 MHz this gives 898,915.36 µs against the wall sum of 898,916 µs (-0.71 ppm). The capture passed `tools/parse_profile.py validate`.

## Frame cadence

**Live peak 58.750 ms** at frame 3558 in preset 8. **0/4,290 live frames spilled**. At 480 RPM the half-turn deadline is 62.5 ms, leaving 3.750 ms at the peak. All live phases fit 16 fps. The driver covers one 10,368-pixel quadrant. The buffer wait is synchronization idle and is excluded from render.

Setup frame 1 took 80.798 ms render and 80.801 ms wall. The live mean was 36.192 ms. The highest mean across complete live windows was 56.181 ms.

The shipping ELF assigns 2,152 revolutions (269 s). The 270 complete raw dumps cover 270.420329 s, including 1.420329 s beyond the slot. The elapsed clock starts at effect construction. Each ISR snapshot interval includes the preceding dump overhead. In the dump crossing the deadline, subtracting subsequent draws from its end gives an upper bound on each completion time. Summing draws forward from the previous snapshot gives a lower bound. Both bounds allow 1 µs per draw for clock rounding. The single-effect harness does not record a live playlist handoff.

Frames 2–4291 are confirmed live. Frames 4292–4304 have uncertain membership (34.637 ms peak, zero spills). Frames 4305–4320 fall after the cutoff. The ranked count excludes all uncertain frames and later padding. Including those frames would leave the peak and spill count unchanged. Counter analysis uses the first 268 complete dumps through frame 4288. The final 8 undumped rows are outside the slot.

README cells: peak 🟢 58.750 (9), spilled 🟢 0/4290 (0.00%).

README setup frame 1: 80.798 ms.

The December 13 report recorded a live peak of 58.226 ms and setup of 78.899 ms. This capture changed those values by +0.524 ms and +1.899 ms respectively. The comparison spans source revisions and can include board variation.

### Regression and recovery

The December 13 profile at `641194f1d` preceded the regression. The first measured regression was `fc57a58f5`, which changed how the shared column preparation code was compiled. The fix keeps that code intact and inlines `sample_chart_positions` in the contour stacks.

On COM3, the pre-fix build `fc5f940bf` peaked at 65.881 ms with 38 live spills. Inlining the chart sampler in `6578dbba1` brought the peak to 59.776 ms with zero spills. With the remaining review fixes it reached 58.756 ms on COM3. On COM4 the sampler alone peaked at 59.853 ms, then the final version reached 58.750 ms. All nine preset peaks fell on both boards in this last step. Setup increased by 0.407 ms on COM3 and 0.200 ms on COM4.

The cache keeps separate times for the two hemispheres. In a focused geometry check, all 16 sequences matched byte for byte. Frozen sampling rebuilt the knots twice per frame instead of 288 times. Timed sampling still built all 288 sets. At zero opacity the effect still prepares the palette and skips drawing. Positive opacity can produce visible pole caps, even at very low values.

| Board | Build | Setup ms | Peak ms | Live spills | Local log |
|:---|---:|---:|---:|---:|---:|
| COM3 | `fc5f940bf` | 79.775 | 65.881 | 38/4291 | `ShapeShifter-subset.log` |
| COM3 | Sampler | 80.421 | 59.776 | 0/4290 | `ShapeShifter-local.log` |
| COM3 | Final | 80.828 | 58.756 | 0/4290 | `ShapeShifter-side.log` |
| COM4 | Sampler | 80.598 | 59.853 | 0/4290 | `ShapeShifter-approved.log` |
| COM4 | Final | 80.798 | 58.750 | 0/4290 | `ShapeShifter-timesFull.log` |

| Preset | COM3 before ms | COM3 sampler ms | COM3 final ms | COM4 sampler ms | COM4 final ms |
|:---|---:|---:|---:|---:|---:|
| 1 | 56.036 | 55.319 | 54.989 | 55.271 | 55.113 |
| 2 | 34.434 | 31.338 | 30.717 | 31.220 | 30.698 |
| 3 | 30.844 | 28.793 | 28.708 | 28.766 | 28.761 |
| 4 | 44.001 | 43.013 | 42.924 | 43.149 | 42.918 |
| 5 | 38.659 | 35.896 | 35.636 | 35.765 | 35.463 |
| 6 | 53.152 | 47.917 | 47.269 | 47.937 | 47.182 |
| 7 | 62.821 | 57.172 | 55.984 | 57.149 | 55.941 |
| 8 | 65.881 | 59.776 | 58.756 | 59.853 | 58.750 |
| 9 | 36.797 | 35.122 | 34.579 | 35.095 | 34.494 |

## Phase-by-phase readout

Nine presets fade through black over 16 frames. Preset 1 uses the radial surface. The other presets draw contour stacks. The trees follow the logged nesting. Columns give time per draw, cycles per draw (k = thousand, M = million), share of the root, calls per draw and time per call. Parent counters include their children.

### Entry and setup (frames 1–16)

```text
frame                         44.970ms 26.98M 100.0%
  pov_preserve_half           129.34µs  77.6k   0.3% ×0.94 138µs
  ss_draw_all                 44.611ms 26.77M  99.2%
    ss_surface_knots           5.655ms  3.39M  12.6%
      ss_surface_mask          3.943ms  2.37M   8.8% ×20.25 195µs
  ss_timeline_step             62.00µs  37.2k   0.1% ×1 62µs
  ss_buffer_wait              138.01µs  82.8k   0.3%
    canvas_clear              106.46µs  63.9k   0.2% ×1 106µs
    canvas_buffer_wait          2.38µs   1.4k   0.0% ×1 2.38µs
```

Wall min/mean/max was 40.905 / 44.970 / 80.801 ms. Render averaged 44.968 ms, with 44.611 ms in `ss_draw_all`. Only the first draw is setup. The other draws in this dump count toward the live result.

### Live peak in preset 8 (frames 3553–3568)

```text
frame                         56.182ms 33.71M 100.0%
  pov_preserve_half           135.44µs  81.3k   0.2% ×1 135µs
  ss_draw_all                 55.849ms 33.51M  99.4% ×1 5.58e+04µs
  ss_timeline_step             67.05µs  40.2k   0.1% ×1 67.1µs
  ss_buffer_wait              114.26µs  68.6k   0.2%
    canvas_clear               86.12µs  51.7k   0.2% ×1 86.1µs
    canvas_buffer_wait          1.08µs    647   0.0% ×1 1.08µs
```

Wall min/mean/max was 51.401 / 56.182 / 58.751 ms. Render averaged 56.181 ms, with 55.849 ms in `ss_draw_all`. The peak draw ran 2.569 ms above this window’s mean. The 144-contour spherical polygon sets the live limit. Preset 7 is the next most expensive.

### Radial surface in preset 1 (frames 81–96)

```text
frame                         49.282ms 29.57M 100.0%
  pov_preserve_half           136.66µs  82.0k   0.3% ×1 137µs
  ss_draw_all                 48.934ms 29.36M  99.3%
    ss_surface_knots           7.659ms  4.60M  15.5%
      ss_surface_mask          5.293ms  3.18M  10.7% ×26.5 200µs
  ss_timeline_step             52.61µs  31.6k   0.1% ×1 52.6µs
  ss_buffer_wait              129.59µs  77.8k   0.3%
    canvas_clear               98.73µs  59.2k   0.2% ×1 98.7µs
    canvas_buffer_wait          2.15µs   1.3k   0.0% ×1 2.15µs
```

Wall min/mean/max was 45.618 / 49.282 / 54.888 ms. Render averaged 49.280 ms, with 48.934 ms in `ss_draw_all`. The knot and mask work inside the draw took 7.659 ms per frame. Preset 8 bypassed that work but spent more time drawing contours.

### Preset 3, lowest maximum hold cost (frames 1377–1392)

```text
frame                         24.452ms 14.67M 100.0%
  pov_preserve_half           141.34µs  84.8k   0.6% ×1 141µs
  ss_draw_all                 24.043ms 14.43M  98.3% ×1 2.4e+04µs
  ss_timeline_step            106.69µs  64.0k   0.4% ×1 107µs
  ss_buffer_wait              128.10µs  76.9k   0.5%
    canvas_clear               97.50µs  58.5k   0.4% ×1 97.5µs
    canvas_buffer_wait          2.10µs   1.3k   0.0% ×1 2.1µs
```

Wall min/mean/max was 22.839 / 24.452 / 26.195 ms. Render averaged 24.450 ms, with 24.043 ms in `ss_draw_all`. This mean is 31.731 ms below the mean in the peak frame’s dump.

### Transition from preset 7 to preset 8 (frames 3345–3360)

```text
frame                         44.941ms 26.96M 100.0%
  pov_preserve_half           138.04µs  82.8k   0.3% ×1 138µs
  ss_draw_all                 44.595ms 26.76M  99.2% ×1 4.46e+04µs
  ss_timeline_step             78.28µs  47.0k   0.2% ×1 78.3µs
  ss_buffer_wait              114.12µs  68.5k   0.3%
    canvas_clear               85.94µs  51.6k   0.2% ×1 85.9µs
    canvas_buffer_wait          1.08µs    646   0.0% ×1 1.08µs
```

Wall min/mean/max was 0.415 / 44.941 / 53.724 ms. Render averaged 44.940 ms, with 44.595 ms in `ss_draw_all`. This dump spans an ownership change and contributes to the live result only.

### Per-preset table

The table omits nine frames at each end of a marked run to clear both halves of the fade. Each row uses the most expensive complete, single-owner window by `ss_draw_all`. Scope and render are window means per frame. Peaks, cadence and spill counts include all confirmed live frames under the serial marker, including transitions. The 9 owner peaks range from 28.761 to 58.750 ms.

| Owner | Shape · count · sides (authored) | Windows | Frames | Blends/f | `ss_draw_all` ms | Render ms | Peak ms | Peak frame | fps | Spilled |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 | spherical polygon · 144 · 3.195 | 28 | 3553–3568 | — | 55.849 | 56.181 | 58.750 | 3558 | 16 | 0/479 |
| 7 | spherical polygon · 144 · 4.001 | 28 | 3137–3152 | — | 53.342 | 53.674 | 55.941 | 3143 | 16 | 0/479 |
| 1 | planar star · 288 · 7.745 | 27 | 81–96 | — | 48.934 | 49.280 | 55.113 | 404 | 16 | 0/470 |
| 6 | spherical polygon · 128 · 5.561 | 28 | 2721–2736 | — | 45.662 | 45.999 | 47.182 | 2736 | 16 | 0/479 |
| 4 | flower · 70 · 3 | 28 | 1809–1824 | — | 41.178 | 41.573 | 42.918 | 1648 | 16 | 0/479 |
| 9 | flower · 72 · 3 | 27 | 4097–4112 | — | 33.102 | 33.505 | 34.494 | 3848 | 16 | 0/467 |
| 5 | planar star · 72 · 4.417 | 28 | 2177–2192 | — | 30.107 | 30.497 | 35.463 | 2116 | 16 | 0/479 |
| 2 | spherical polygon · 74.645 · 3 | 28 | 625–640 | — | 26.294 | 26.630 | 30.698 | 654 | 16 | 0/479 |
| 3 | planar star · 43.328 · 6.562 | 28 | 1377–1392 | — | 24.043 | 24.450 | 28.761 | 1150 | 16 | 0/479 |

### Per-pixel figures

The peak frame’s window (3553–3568) averaged 3232.0 cycles in `ss_draw_all` per quadrant pixel. This normalizes by image area. No `filter_blend` count was emitted, so blended pixels per frame, cycles per blend and scan cycles per blended pixel are unavailable.

## Column-ISR / DMA marshaling cost

The 268 complete dumps cover 268.406387 s on the ISR clock. Rates and CPU shares use that interval. Means use the logged total microseconds and call counts.

```text
Counter             Calls/s   Min/mean/max µs          CPU
isr_wake            18433.2   0.545/1.730/30.450       3.19%
  isr_pack           2299.7   4.535/6.721/22.820       1.55%
  isr_dma_submit     2299.7   0.575/0.932/11.775       0.21%
```

The inclusive flywheel interrupt uses 3.19% of the CPU. Packing (1.55%) and DMA submission (0.21%) run inside it. Submission starts an asynchronous transfer with a 230 µs wire budget for a 600-byte strobed column at 24 MHz. DMA completion and other interrupts have no separate counters.

At that average wake share, about 60.51 ms remains for other work per display interval. The measured render times already include interrupts. Every live phase meets 62.5 ms without a speedup.

## Summary ranking

The largest inclusive costs in the peak frame’s window (3553–3568) are listed below. Nested rows overlap.

1. `ss_draw_all` took 55.849 ms per frame (99.41%).
2. `pov_preserve_half` took 0.135 ms per frame (0.24%).
3. `canvas_clear` took 0.086 ms per frame (0.15%).

## Caveats

- CYCCNT runs during interrupts, so foreground timings include ISR time.
- A blend counter can attach to its first active parent and disappear under an inactive branch. An absent count does not imply zero blends. No extra per-pixel probes were enabled.
- The radial surface updates its masks and knots at column time. The contour path includes the inlined chart sampler and shared Plot kernels.
- Timing follows the authored schedule with no dwell compression or forced order. All live transitions remain in the frame counts.

## Harness

`targets/Profile/Profile.ino` selects `HS_PROFILE_TARGET=ShapeShifter` and `HS_PROFILE_WINDOW=16`. `just profile ShapeShifter` starts a standard capture. Use the Setup command for the acquisition length and window used here.
