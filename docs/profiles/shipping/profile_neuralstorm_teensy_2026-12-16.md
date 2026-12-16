# NeuralStorm on-device profile — Teensy 4.0, segmented mode (2026-12-16, **selective -O3**)

This capture measures shared `PointRoute::plot_pieces` with flash-resident shader callbacks. It replaces the 2026-12-16 11:41 shipping measurement. The peak changed by **-0.222 ms** relative to the matched pre-consolidation build `0552d9c73` (14.277 ms). The two runs used the same board and slot. The difference reflects the whole build, including code placement.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM3 at 600 MHz with live flywheel and DMA interrupts |
| Image | `profile`, GCC 15.2.1, newlib-nano, `-Os` with selective `-O3` including field updates and timed point trails |
| Driver | `POVSegmented<288, 4, 480>`, segment 0 master |
| Effect | NeuralStorm, 288×144, single-entry playlist, clean source `69cca8f808a931bda1b2853113004db5e65f47b5` |
| Method | `HS_PROFILE`, 16 frames per readout, 76 s acquisition, default epoch and authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM3 bash tools/profile_one.sh NeuralStorm profile 76 16` |

Raw capture `build/prof/point-route-1216/flash4_NeuralStorm.log`. Raw log mtime 2026-12-16 12:28, America/Los_Angeles.
The matching baseline capture was `build/prof/neuralstorm_size_retry_ship.log`.

| Artifact | SHA-256 |
|---|---|
| Raw log | `24472a90317a82af27205fc82055f5ae918df29267fd4cfbe9c2bbe0f90f4ae4` |
| Baseline log | `8871daedd087e19bb1069ff8f366f3bf6fd35d2ab58d3431a15ddb54b1459bd1` |
| Profile ELF | `af1cc53c24e2070c839c0f5f0f21dab7a376f4f0805e906af695c56b5145062f` |
| Phantasm ELF | `56c20ea427aa28dc148072c6e09ab9f85da8b9ca4a44a8252d52c8ed9ae16d5d` |

Profile image size in bytes · `FLASH: code:63664, data:250100, headers:8796, free:1709056 / RAM1: variables:313184, code:15944, padding:16824, free:178336 / RAM2: variables:520064, free:4224`.

Shipping Phantasm image size in bytes · `FLASH: code:1343168, data:451752, headers:8320, free:228376 / RAM1: variables:313760, code:176696, padding:19912, free:13920 / RAM2: variables:520064, free:4224`.

**Clock check.** In frames 801–816, the root measured 130,576,519 cycles at 600 MHz against a wall sum of 217,628 µs. The absolute difference was 2.15 ppm, within the 5 ppm limit.

## Frame cadence

**Live peak 14.055 ms at frame 805** with 48.445 ms of margin. Render time averaged 10.648 ms and reached a minimum of 6.630 ms. All 1,135 confirmed live draws fit the 62.5 ms display window at 16 fps. The driver renders one 10,368-pixel quadrant. Render time excludes the synchronization wait in `canvas_buffer_wait`.

Setup frame 1 took 9.653 ms to render (-0.045 ms against the matched baseline) and 9.656 ms of wall time. It ran before publication and is excluded from live measurements.

The show lasts **72 s** (576 revolutions). The playlist uses the authored cycle length rounded up to whole seconds by `hs_cycle_seconds()`. The 74 complete raw readouts span 74.385286 s. Successive ISR intervals include time spent printing the previous readout. The snapshots around the deadline occurred at 71.384352 and 72.383956 s. Summing wall times forward from the earlier snapshot and subtracting later draws from the next snapshot bounds each completion, allowing 1 µs of rounding per draw.

- Confirmed live frames 2–1,136 determine the peak and spill fraction.
- Frames 1,137–1,152 have uncertain membership. Their peak was 10.723 ms with no spills. Including them would leave the peak unchanged.
- The remaining 41 frames through 1,193 fall outside the slot. The standalone harness does not measure the playlist handoff.

Across 70 complete live windows (frames 17–1,136), `ns_trails` averaged 5.913 ms per frame and reached 7.690 ms in frames 801–816. The highest window mean render was 13.601 ms in frames 801–816.

README cells: peak 🟢 14.055 (4), spilled 🟢 0/1135 (0.00%).

README setup frame 1: 9.653 ms.

## Phase-by-phase readout

The four presets blend over 64 frames at each departure. Counter trees show per-frame time, millions of cycles, percentage of root wall cycles and calls per frame. Child scopes are included in their parents.

### Live peak window (frames 801–816)

```
frame                      13.602 ms   8.1610 Mcyc  100.0%  ×1
  pov_preserve_half         0.144 ms   0.0861 Mcyc    1.1%  ×1
  ns_render                 7.721 ms   4.6324 Mcyc   56.8%  ×1
    ns_trails               7.690 ms   4.6137 Mcyc   56.5%  ×1
  ns_advance                5.637 ms   3.3820 Mcyc   41.4%  ×1
    ns_deposit              0.388 ms   0.2327 Mcyc    2.9%  ×1
    ns_integrate            1.876 ms   1.1256 Mcyc   13.8%  ×1
    ns_steer                2.520 ms   1.5119 Mcyc   18.5%  ×1
    ns_population           0.010 ms   0.0062 Mcyc    0.1%  ×1
    ns_field                0.811 ms   0.4865 Mcyc    6.0%  ×1
  ns_timeline_step          0.005 ms   0.0031 Mcyc    0.0%  ×1
  canvas_clear              0.087 ms   0.0523 Mcyc    0.6%  ×1
  canvas_buffer_wait        0.001 ms   0.0007 Mcyc    0.0%  ×1
```

Wall time ranged from 13.207 to 14.056 ms and averaged 13.602 ms. Mean render time was 13.601 ms. Mycelium has the largest population. Steering and integration together cost more than five times as much as the field update here.

### Highest mean within a departure (frames 849–864)

```
frame                      12.689 ms   7.6134 Mcyc  100.0%  ×1
  pov_preserve_half         0.142 ms   0.0850 Mcyc    1.1%  ×1
  ns_render                 7.011 ms   4.2066 Mcyc   55.3%  ×1
    ns_trails               6.978 ms   4.1866 Mcyc   55.0%  ×1
  ns_advance                5.367 ms   3.2200 Mcyc   42.3%  ×1
    ns_deposit              0.371 ms   0.2223 Mcyc    2.9%  ×1
    ns_integrate            1.791 ms   1.0748 Mcyc   14.1%  ×1
    ns_steer                2.402 ms   1.4414 Mcyc   18.9%  ×1
    ns_population           0.002 ms   0.0012 Mcyc    0.0%  ×1
    ns_field                0.769 ms   0.4613 Mcyc    6.1%  ×1
  ns_timeline_step          0.046 ms   0.0275 Mcyc    0.4%  ×1
  canvas_clear              0.086 ms   0.0517 Mcyc    0.7%  ×1
  canvas_buffer_wait        0.001 ms   0.0007 Mcyc    0.0%  ×1
```

Wall time ranged from 12.267 to 13.116 ms and averaged 12.689 ms. Mean render time was 12.688 ms. This window lies entirely inside the transition from Mycelium to Bioluminescence. The trail pass averages 0.712 ms less than in the Mycelium peak window as the population falls.

### Per-preset table

All 4 holds and their in-slot departures ran at 16 fps. The marker draw starts the outgoing blend and the completion draw starts the next hold. The last hold ends at the confirmed cutoff. No later wrap contributes to the ranking.

Rows rank by mean `ns_trails` cost over 55 complete windows within single holds. Render means use those same windows. Each peak uses all confirmed draws in its phase, including those in mixed windows. The spill denominator combines each hold and its following departure.

| # | Preset | Walkers | Complete hold frames (windows) | Blended px/f | Scope ms | Render ms | Hold peak ms (frame) | Departure peak ms (frame) | Spilled | fps |
|---|---|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 3 | Mycelium | 1,920 | 609–832 (14) | — | 7.423 | 13.357 | 14.055 (805) | 13.467 (846) | 0/303 | 16 |
| 1 | Neural Storm | 1,536 | 17–224 (13) | — | 6.837 | 11.867 | 13.623 (205) | 12.488 (246) | 0/302 | 16 |
| 4 | Bioluminescence | 1,376 | 913–1,136 (14) | — | 5.514 | 10.002 | 11.016 (1,022) | Outside slot | 0/227 | 16 |
| 2 | Synapse | 920 | 305–528 (14) | — | 4.002 | 7.407 | 8.497 (529) | 13.248 (606) | 0/303 | 16 |

The lightest hold, Synapse, peaked at 8.497 ms. Its departure toward Mycelium reached 13.248 ms. The highest departure peak was 13.467 ms on the frame that armed the transition to Bioluminescence.

### Per-pixel figures

The standard counters do not count every blended pixel. The nominal quadrant area includes untouched pixels and cannot measure overdraw. Coverage, cycles per blend and scan cycles per blended pixel are unavailable.

## Column-ISR / DMA marshaling cost

The 70 complete live readouts cover 69.998129 s of elapsed time between ISR snapshots. The table gives calls per frame, per-call minimum, mean and maximum in microseconds, and the share of elapsed time.

```
isr_wake          1152.04/frame   0.463 / 1.474 / 22.677 us   2.72%
  isr_pack         144.00/frame   4.535 / 5.500 /  8.970 us   1.27%
  isr_dma_submit   144.00/frame   0.590 / 0.934 / 11.817 us   0.22%
```

Packing took 5.500 µs per column and DMA submission took 0.934 µs. Both run inside the wake handler. The asynchronous 600-byte strobed transfer has a 230 µs wire budget at 24 MHz.

The inclusive wake share leaves about 60.80 ms of foreground time per display window. The measured render times already include interrupt interference. Every phase met the deadline without a speedup. DMA completion and other interrupts have no separate counters.

## Summary ranking

Largest individual stages by mean cost over complete live windows, as a percentage of root wall cycles.

1. `ns_trails` averaged 5.913 ms per frame (55.58%).
2. `ns_steer` averaged 1.891 ms per frame (17.77%).
3. `ns_integrate` averaged 1.404 ms per frame (13.20%).
4. `ns_field` averaged 0.814 ms per frame (7.65%).

The ranking breaks down the parent scopes `ns_render` and `ns_advance` into their component stages. Trail drawing accounted for more than half the measured wall cycles.

## Caveats

- The free-running cycle counter includes interrupts in the active scope. Nested scope costs overlap.
- A generic blend counter can inherit its first caller as a parent. Missing counts do not imply zero blends. No extra per-pixel probes were enabled.
- These are standalone selective-O3 measurements on one segment. Global-O3 reports and host simulations have different builds or workloads.

## Harness

`targets/Profile/Profile.ino` records frame and interrupt telemetry. Run the locked wrapper from Setup at the recorded commit. Validate the untouched capture with `python tools/parse_profile.py <log> validate` and apply the elapsed-time cutoff before computing any live totals.
