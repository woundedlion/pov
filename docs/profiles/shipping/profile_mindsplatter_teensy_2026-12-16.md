# MindSplatter on-device profile — Teensy 4.0, segmented mode (2026-12-16, **selective -O3**)

This capture measures shared `PointRoute::plot_pieces` with flash-resident shader callbacks. It replaces the 2026-12-13 11:16 shipping measurement. The peak changed by **+1.086 ms** relative to the matched pre-consolidation build `0552d9c73` (46.244 ms). The two runs used the same board and slot. The difference reflects the whole build, including code placement.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM4 at 600 MHz with live flywheel and DMA interrupts |
| Image | `profile`, GCC 15.2.1, newlib-nano, `-Os` with selective `-O3` including particle simulation and timed trail drawing |
| Driver | `POVSegmented<288, 4, 480>`, segment 0 master |
| Effect | MindSplatter, 288×144, single-entry playlist, clean source `69cca8f808a931bda1b2853113004db5e65f47b5` |
| Method | `HS_PROFILE`, 16 frames per readout, 85 s acquisition, default epoch and authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM4 bash tools/profile_one.sh MindSplatter profile 85 16` |

Raw capture `build/prof/point-route-1216/flash_MindSplatter.log`. Raw log mtime 2026-12-16 12:20, America/Los_Angeles.
The matching baseline capture was `build/prof/point-route-1216/base2_MindSplatter.log`.

| Artifact | SHA-256 |
|---|---|
| Raw log | `a5b7cb25e227b4e56154959bd2989a46ca4e108e0c3dfcd0ee82c0035b956b87` |
| Baseline log | `fc39477d93bb1358f23d8e5238215e8d8e84b50d765399fef8eb6739fdd35222` |
| Profile ELF | `b3227d2146199a2dfd87f5d74e906538fd15cb1a60c110108c9961e6851b766b` |
| Phantasm ELF | `56c20ea427aa28dc148072c6e09ab9f85da8b9ca4a44a8252d52c8ed9ae16d5d` |

Profile image size in bytes · `FLASH: code:151960, data:201928, headers:8608, free:1669120 / RAM1: variables:314016, code:40152, padding:25384, free:144736 / RAM2: variables:520064, free:4224`.

Shipping Phantasm image size in bytes · `FLASH: code:1343168, data:451752, headers:8320, free:228376 / RAM1: variables:313760, code:176696, padding:19912, free:13920 / RAM2: variables:520064, free:4224`.

**Clock check.** In frames 993–1,008, the root measured 400,711,510 cycles at 600 MHz against a wall sum of 667,853 µs. The absolute difference was 0.72 ppm, within the 5 ppm limit.

## Frame cadence

**Live peak 47.330 ms at frame 1,003** with 15.170 ms of margin. Render time averaged 22.071 ms and reached a minimum of 0.793 ms. All 1,263 confirmed live draws fit the 62.5 ms display window at 16 fps. The driver renders one 10,368-pixel quadrant. Render time excludes the synchronization wait in `canvas_buffer_wait`.

Setup frame 1 took 0.631 ms to render (-0.017 ms against the matched baseline) and 0.632 ms of wall time. It ran before publication and is excluded from live measurements.

The show lasts **80 s** (640 revolutions). The playlist uses the authored cycle length rounded up to whole seconds by `hs_cycle_seconds()`. The 83 complete raw readouts span 83.398680 s. Successive ISR intervals include time spent printing the previous readout. The snapshots around the deadline occurred at 79.396400 and 80.398654 s. Summing wall times forward from the earlier snapshot and subtracting later draws from the next snapshot bounds each completion, allowing 1 µs of rounding per draw.

- Confirmed live frames 2–1,264 determine the peak and spill fraction.
- Frames 1,265–1,280 have uncertain membership. Their peak was 27.048 ms with no spills. Including them would leave the peak unchanged.
- The remaining 57 frames through 1,337 fall outside the slot. The standalone harness does not measure the playlist handoff.

Across 78 complete live windows (frames 17–1,264), `msp_draw_particles` averaged 19.359 ms per frame and reached 38.352 ms in frames 993–1,008. The highest window mean render was 41.741 ms in frames 993–1,008.

README cells: peak 🟢 47.330 (8), spilled 🟢 0/1263 (0.00%).

README setup frame 1: 0.631 ms.

## Phase-by-phase readout

The first preset has an extended 160-frame dwell. Subsequent dwells use 112 frames, with a 48-frame linear blend at each departure. Counter trees show per-frame time, millions of cycles, percentage of root wall cycles and calls per frame. Child scopes are included in their parents.

### Live peak window (frames 993–1,008)

```
frame                      41.741 ms  25.0445 Mcyc  100.0%  ×1
  pov_preserve_half         0.138 ms   0.0829 Mcyc    0.3%  ×1
  msp_draw_particles       38.352 ms  23.0111 Mcyc   91.9%  ×1
  msp_particle_step         2.939 ms   1.7635 Mcyc    7.0%  ×1
  msp_timeline_step         0.133 ms   0.0800 Mcyc    0.3%  ×1
  canvas_clear              0.093 ms   0.0556 Mcyc    0.2%  ×1
  canvas_buffer_wait        0.000 ms   0.0001 Mcyc    0.0%  ×1
```

Wall time ranged from 37.460 to 47.330 ms and averaged 41.741 ms. Mean render time was 41.741 ms. The first ten draws finish the departure from preset 6. Frame 1,003 begins the hold for preset 7 and sets the show peak. The preset table excludes this mixed window from the hold averages.

### Highest mean within a departure (frames 961–976)

```
frame                      33.967 ms  20.3804 Mcyc  100.0%  ×1
  pov_preserve_half         0.138 ms   0.0830 Mcyc    0.4%  ×1
  msp_draw_particles       25.772 ms  15.4631 Mcyc   75.9%  ×1
  msp_particle_step         7.745 ms   4.6471 Mcyc   22.8%  ×1
  msp_timeline_step         0.146 ms   0.0878 Mcyc    0.4%  ×1
  canvas_clear              0.092 ms   0.0554 Mcyc    0.3%  ×1
  canvas_buffer_wait        0.000 ms   0.0001 Mcyc    0.0%  ×1
```

Wall time ranged from 31.416 to 36.381 ms and averaged 33.967 ms. Mean render time was 33.967 ms. This window lies entirely inside the departure from 6 to 7. Particle drawing gets more expensive toward the end of the transition.

### Highest mean within a hold (frames 913–928)

```
frame                      38.238 ms  22.9427 Mcyc  100.0%  ×1
  pov_preserve_half         0.140 ms   0.0839 Mcyc    0.4%  ×1
  msp_draw_particles       30.114 ms  18.0682 Mcyc   78.8%  ×1
  msp_particle_step         7.714 ms   4.6282 Mcyc   20.2%  ×1
  msp_timeline_step         0.104 ms   0.0625 Mcyc    0.3%  ×1
  canvas_clear              0.090 ms   0.0543 Mcyc    0.2%  ×1
  canvas_buffer_wait        0.000 ms   0.0001 Mcyc    0.0%  ×1
```

Wall time ranged from 34.720 to 43.087 ms and averaged 38.238 ms. Mean render time was 38.238 ms. This is a clean window in preset 6. Preset 7 sets the overall peak on its first hold draw, before its first complete hold window.

### Per-preset table

All 8 holds and their in-slot departures ran at 16 fps. The marker draw starts the outgoing blend and the completion draw starts the next hold. The last hold ends at the confirmed cutoff. No later wrap contributes to the ranking.

Rows rank by mean `msp_draw_particles` cost over 50 complete windows within single holds. Render means use those same windows. Each peak uses all confirmed draws in its phase, including those in mixed windows. The spill denominator combines each hold and its following departure.

| # | Base mesh | Complete hold frames (windows) | Blended px/f | Scope ms | Render ms | Hold peak ms (frame) | Departure peak ms (frame) | Spilled | fps |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| 6 | Dodecahedron | 849–944 (6) | — | 27.611 | 34.721 | 43.087 (928) | 43.522 (1,001) | 0/159 | 16 |
| 7 | Cube | 1,009–1,104 (6) | — | 23.435 | 26.163 | 47.330 (1,003) | 27.919 (1,127) | 0/159 | 16 |
| 4 | Octahedron | 529–624 (6) | — | 21.301 | 24.260 | 46.048 (619) | 28.329 (639) | 0/159 | 16 |
| 8 | Cube | 1,169–1,264 (6) | — | 19.741 | 22.197 | 26.397 (1,245) | Outside slot | 0/103 | 16 |
| 3 | Cube | 369–464 (6) | — | 18.319 | 20.723 | 24.642 (369) | 33.132 (525) | 0/159 | 16 |
| 2 | Cube | 209–304 (6) | — | 16.714 | 19.316 | 35.804 (213) | 26.789 (333) | 0/159 | 16 |
| 5 | Tetrahedron | 689–784 (6) | — | 12.575 | 14.293 | 18.935 (794) | 28.390 (842) | 0/159 | 16 |
| 1 | Cube | 17–144 (8) | — | 8.031 | 9.566 | 19.260 (151) | 45.228 (198) | 0/206 | 16 |

Preset 6 leads the clean hold averages. Preset 7 reaches 47.330 ms before its first complete window. The departure from preset 1 reaches 45.228 ms, more than twice that hold’s peak.

### Per-pixel figures

The standard counters do not count every blended pixel. The nominal quadrant area includes untouched pixels and cannot measure overdraw. Coverage, cycles per blend and scan cycles per blended pixel are unavailable.

## Column-ISR / DMA marshaling cost

The 78 complete live readouts cover 78.021020 s of elapsed time between ISR snapshots. The table gives calls per frame, per-call minimum, mean and maximum in microseconds, and the share of elapsed time.

```
isr_wake          1152.38/frame   0.502 / 1.550 / 25.952 us   2.86%
  isr_pack         144.04/frame   4.535 / 6.113 / 20.620 us   1.41%
  isr_dma_submit   144.04/frame   0.593 / 0.943 / 12.637 us   0.22%
```

Packing took 6.113 µs per column and DMA submission took 0.943 µs. Both run inside the wake handler. The asynchronous 600-byte strobed transfer has a 230 µs wire budget at 24 MHz.

The inclusive wake share leaves about 60.71 ms of foreground time per display window. The measured render times already include interrupt interference. Every phase met the deadline without a speedup. DMA completion and other interrupts have no separate counters.

## Summary ranking

Largest individual stages by mean cost over complete live windows, as a percentage of root wall cycles.

1. `msp_draw_particles` averaged 19.359 ms per frame (86.72%).
2. `msp_particle_step` averaged 2.519 ms per frame (11.28%).
3. `pov_preserve_half` averaged 0.138 ms per frame (0.62%).

The 6 to 7 departure peaked at 43.522 ms, up 1.284 ms from the matched baseline. The overall peak rose by 1.086 ms.

## Caveats

- The free-running cycle counter includes interrupts in the active scope. Nested scope costs overlap.
- A generic blend counter can inherit its first caller as a parent. Missing counts do not imply zero blends. No extra per-pixel probes were enabled.
- These are standalone selective-O3 measurements on one segment. Global-O3 reports and host simulations have different builds or workloads.

## Harness

`targets/Profile/Profile.ino` records frame and interrupt telemetry. Run the locked wrapper from Setup at the recorded commit. Validate the untouched capture with `python tools/parse_profile.py <log> validate` and apply the elapsed-time cutoff before computing any live totals.
