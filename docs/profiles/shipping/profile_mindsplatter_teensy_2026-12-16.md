# MindSplatter on-device profile — Teensy 4.0, segmented mode (2026-12-16, **selective -O3**)

This capture measures clip-independent trail batching with the 1,536-vertex chunk. It replaces the 12:20 shipping measurement. A 400-frame native replay matched the full render exactly on all four boards, and each board averaged 3.15–3.70 populated flushes per frame, down from 8.79–10.79 with the 224-vertex chunk.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM4 at 600 MHz with live flywheel and DMA interrupts |
| Image | `profile`, GCC 15.2.1, newlib-nano, `-Os` with selective `-O3` including particle simulation and timed trail drawing |
| Driver | `POVSegmented<288, 4, 480>`, segment 0 master |
| Effect | MindSplatter, 288×144, single-entry playlist, clean source `3682f0efa2314412fc436a4d31745c433b37b4c9` |
| Method | `HS_PROFILE`, 16 frames per readout, 85 s acquisition, default epoch and authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM4 bash tools/profile_one.sh MindSplatter profile 85 16` |

Raw capture `build/prof/shared-column-trail-1216/optimized-MindSplatter.log`. Raw log mtime 2026-12-16 17:16, America/Los_Angeles. The 224-vertex comparison is `build/prof/shared-column-trail-1216/candidate-MindSplatter.log` at `21d48693b`. The previous shipping capture is `build/prof/point-route-1216/flash_MindSplatter.log` at `69cca8f80`.

| Artifact | SHA-256 |
|---|---|
| Raw log | `ab488bcb3e2b57cebdf10479a0f72bfbde5438dce5298ca7b5f3ee5573816e4f` |
| 224-vertex comparison log | `1b11589537676be578c6581831a8b82d6e3851f918c0a069e86bfc04bcfa7e0d` |
| Previous shipping log | `a5b7cb25e227b4e56154959bd2989a46ca4e108e0c3dfcd0ee82c0035b956b87` |
| Profile ELF | `38c5ded41e9eab66d8ba738cfb1b9830a9844dba94e338316c79e54dcfed67e3` |
| Phantasm ELF | `5dcce2514c9cf740eb0ed6786dc2b5eec07451dec8b9add0bfd13e64614d805c` |

Profile image size in bytes · `FLASH: code:152024, data:201928, headers:8544, free:1669120 / RAM1: variables:314016, code:40152, padding:25384, free:144736 / RAM2: variables:520064, free:4224`.

Shipping Phantasm image size in bytes · `FLASH: code:1343368, data:451752, headers:9152, free:227344 / RAM1: variables:313760, code:176696, padding:19912, free:13920 / RAM2: variables:520064, free:4224`.

**Clock check.** In frames 993–1,008, the root measured 414,246,304 cycles at 600 MHz against a wall sum of 690,408 µs. The absolute difference was 3.63 ppm, within the 5 ppm limit.

## Frame cadence

**Live peak 48.744 ms at frame 1,003** with 13.756 ms of margin. Render time averaged 22.829 ms and reached a minimum of 0.739 ms. All 1,263 confirmed live draws fit the 62.5 ms display window at 16 fps. The driver renders one 10,368-pixel quadrant.

Setup frame 1 took 0.628 ms both to render and in wall time. It ran before publication and is excluded from the live figures.

The show lasts **80 s**. The playlist uses the authored cycle length rounded up to whole seconds by `hs_cycle_seconds()`. The 83 complete raw readouts span 83.379689 s. The ISR snapshots bracketing the deadline occurred at 79.397301 and 80.399714 s. Summing wall times from both snapshots bounds each draw's completion, allowing 1 µs of rounding per draw.

- Confirmed live frames 2–1,264 determine the peak and spill fraction.
- Frames 1,265–1,280 have uncertain membership. Their peak was 28.310 ms with zero spills. Including them leaves the peak unchanged.
- The 57 remaining logged frames through 1,337 are outside the slot. The standalone harness does not measure the playlist handoff.

Across 78 complete live windows (frames 17–1,264), `msp_draw_particles` averaged 20.122 ms per frame. Its highest window mean was 39.754 ms in frames 993–1,008, where mean render was 43.151 ms.

README cells: peak 🟢 48.744 (8), spilled 🟢 0/1263 (0.00%).

README setup frame 1: 0.628 ms.

## Phase-by-phase readout

The first preset has an extended 160-frame dwell. Subsequent dwells use 112 frames, with a 48-frame linear blend at each departure. Counter trees show per-frame time, millions of cycles, percentage of root wall cycles and calls per frame. Child scopes are included in their parents.

### Live peak window (frames 993–1,008)

```
frame                      43.151 ms  25.8904 Mcyc  100.0%  ×1
  pov_preserve_half         0.138 ms   0.0829 Mcyc    0.3%  ×1
  msp_draw_particles       39.754 ms  23.8526 Mcyc   92.1%  ×1
  msp_particle_step         2.938 ms   1.7626 Mcyc    6.8%  ×1
  msp_timeline_step         0.140 ms   0.0837 Mcyc    0.3%  ×1
  canvas_clear              0.092 ms   0.0551 Mcyc    0.2%  ×1
  canvas_buffer_wait        0.000 ms   0.0001 Mcyc    0.0%  ×1
```

Wall time ranged from 38.844 to 48.744 ms and averaged 43.150 ms. Mean render time was 43.151 ms. The first ten draws finish the departure from preset 6. Frame 1,003 begins the hold for preset 7 and sets the show peak. The per-preset hold averages exclude this mixed window.

### Highest mean within a departure (frames 961–976)

```
frame                      34.970 ms  20.9819 Mcyc  100.0%  ×1
  pov_preserve_half         0.136 ms   0.0816 Mcyc    0.4%  ×1
  msp_draw_particles       26.769 ms  16.0614 Mcyc   76.5%  ×1
  msp_particle_step         7.744 ms   4.6465 Mcyc   22.1%  ×1
  msp_timeline_step         0.155 ms   0.0930 Mcyc    0.4%  ×1
  canvas_clear              0.091 ms   0.0547 Mcyc    0.3%  ×1
  canvas_buffer_wait        0.000 ms   0.0001 Mcyc    0.0%  ×1
```

Wall time ranged from 32.391 to 37.526 ms and averaged 34.969 ms. Mean render time was 34.970 ms. This window lies entirely inside the departure from preset 6 to 7.

### Highest mean within a hold (frames 913–928)

```
frame                      39.592 ms  23.7554 Mcyc  100.0%  ×1
  pov_preserve_half         0.140 ms   0.0838 Mcyc    0.4%  ×1
  msp_draw_particles       31.460 ms  18.8763 Mcyc   79.5%  ×1
  msp_particle_step         7.715 ms   4.6287 Mcyc   19.5%  ×1
  msp_timeline_step         0.112 ms   0.0670 Mcyc    0.3%  ×1
  canvas_clear              0.092 ms   0.0551 Mcyc    0.2%  ×1
  canvas_buffer_wait        0.000 ms   0.0001 Mcyc    0.0%  ×1
```

Wall time ranged from 36.053 to 45.055 ms and averaged 39.592 ms. Mean render time was 39.592 ms. This is a clean window in preset 6, which also leads the average trail rendering cost across its hold.

### Per-preset table

All eight holds and their confirmed departures ran at 16 fps. The marker draw starts the outgoing blend, and the completion draw starts the next hold. The marker for the 8 to 1 transition is outside the confirmed interval.

Rows rank by mean `msp_draw_particles` cost over 50 complete windows within single holds. Render means use the same windows. Each peak uses all confirmed draws in its phase, including those in mixed windows. The spill denominator combines each hold and its confirmed following departure.

| # | Base mesh | Complete hold frames (windows) | Blended px/f | Scope ms | Render ms | Hold peak ms (frame) | Departure peak ms (frame) | Spilled | fps |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| 6 | Dodecahedron | 849–944 (6) | — | 28.790 | 35.906 | 45.055 (928) | 44.755 (1,001) | 0/159 | 16 |
| 7 | Cube | 1,009–1,104 (6) | — | 24.360 | 27.093 | 48.744 (1,003) | 29.269 (1,127) | 0/159 | 16 |
| 4 | Octahedron | 529–624 (6) | — | 22.126 | 25.095 | 47.492 (619) | 29.170 (639) | 0/159 | 16 |
| 8 | Cube | 1,169–1,264 (6) | — | 20.574 | 23.032 | 27.374 (1,245) | Outside confirmed slot | 0/103 | 16 |
| 3 | Cube | 369–464 (6) | — | 19.029 | 21.429 | 25.423 (369) | 34.197 (525) | 0/159 | 16 |
| 2 | Cube | 209–304 (6) | — | 17.471 | 20.081 | 37.638 (213) | 27.816 (331) | 0/159 | 16 |
| 5 | Tetrahedron | 689–784 (6) | — | 12.964 | 14.684 | 19.889 (794) | 29.458 (842) | 0/159 | 16 |
| 1 | Cube | 17–144 (8) | — | 8.158 | 9.690 | 20.035 (151) | 47.162 (198) | 0/206 | 16 |

### Per-pixel figures

The standard counters provide no coverage, cycles per blend or scan cycles per blended pixel. The nominal quadrant area includes untouched pixels.

## Column-ISR / DMA marshaling cost

The 78 complete live readouts cover 78.021853 s between ISR snapshots. The table gives calls per frame, per-call minimum, mean and maximum in microseconds, and share of elapsed time.

```
isr_wake          1152.40/frame   0.540 / 1.555 / 28.218 us   2.87%
  isr_pack         144.04/frame   4.535 / 6.117 / 20.273 us   1.41%
  isr_dma_submit   144.04/frame   0.605 / 0.946 / 14.345 us   0.22%
```

Packing took 6.117 µs per column and DMA submission took 0.946 µs, both inside the wake handler. The asynchronous 600-byte strobed transfer has a 230 µs wire budget at 24 MHz. The inclusive wake share leaves about 60.71 ms of foreground time per display window. The measured render times already include interrupt interference.

## Summary ranking

1. `msp_draw_particles` averaged 20.122 ms per frame (87.15% of root wall cycles).
2. `msp_particle_step` averaged 2.519 ms per frame (10.91%).
3. `pov_preserve_half` averaged 0.138 ms per frame (0.60%).

Across the common 1,263 live frames, peak render measured 47.330 ms before clip-independent batching, 50.561 ms with 224 vertices, and 48.744 ms with 1,536 vertices. The larger chunk recovered 1.817 ms of peak render time, leaving a 1.414 ms increase against previous shipping. Mean render across the same frames was 22.071, 23.783 and 22.829 ms respectively. All three captures met every deadline in the comparison.

Across the first 399 live frames, the peak was 45.228, 50.440 and 47.162 ms respectively. The larger chunk reduced the increase against previous shipping from 5.212 to 1.934 ms. Its larger scratch split fits the existing arena budget at the same particle capacity.

## Caveats

- The free-running cycle counter includes interrupts in the active scope. Nested scope costs overlap. DMA completion and other interrupts have no separate counters.
- A generic blend counter can inherit its first caller as a parent. No extra per-pixel probes were enabled.
- These measurements use standalone selective-O3 firmware and one segment.
- A separate 1,264-frame native replay found two color differences on one row of board 0 after frame 400. The point renderer's latitude cull discards a moving sample whose two anti-alias taps reach that row. The prior shipping revision reproduces the same two-pixel cull discrepancy.

## Harness

`targets/Profile/Profile.ino` records frame and interrupt telemetry. Use the locked wrapper from Setup at the recorded commit. Run `python tools/parse_profile.py <log> validate` on the untouched capture before applying the elapsed-time cutoff.
