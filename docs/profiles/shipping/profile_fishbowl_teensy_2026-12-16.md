# Fishbowl on-device profile — Teensy 4.0, segmented mode (2026-12-16, **selective -O3**)

This capture measures shared `PointRoute::plot_pieces` with flash-resident shader callbacks. It replaces the 2026-12-13 12:19 shipping measurement. The peak changed by **+0.147 ms** relative to the matched pre-consolidation build `0552d9c73` (27.343 ms). The two runs used the same board and slot. The difference reflects the whole build, including code placement.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM3 at 600 MHz with live flywheel and DMA interrupts |
| Image | `profile`, GCC 15.2.1, newlib-nano, `-Os` with selective `-O3` including vertex generation and timed multiline rendering |
| Driver | `POVSegmented<288, 4, 480>`, segment 0 master |
| Effect | Fishbowl, 288×144, single-entry playlist, clean source `69cca8f808a931bda1b2853113004db5e65f47b5` |
| Method | `HS_PROFILE`, 32 frames per readout, 64 s acquisition, default epoch and authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM3 bash tools/profile_one.sh Fishbowl profile 64 32` |

Raw capture `build/prof/point-route-1216/flash_Fishbowl.log`. Raw log mtime 2026-12-16 12:23, America/Los_Angeles.
The matching baseline capture was `build/prof/point-route-1216/base_Fishbowl.log`.

| Artifact | SHA-256 |
|---|---|
| Raw log | `f7d224b134461af22af3491aa584545c06d3bcedc867a7e459928ef80e844669` |
| Baseline log | `bb1fd563735ae214840b62c334bfc55b5fb729fae0b9ff458d023891a17f1f2c` |
| Profile ELF | `efc4e3ccb30610c0d7a2d57b51913ef96578d3ad06ae1f4ab6e56da647b73633` |
| Phantasm ELF | `56c20ea427aa28dc148072c6e09ab9f85da8b9ca4a44a8252d52c8ed9ae16d5d` |

Profile image size in bytes · `FLASH: code:142504, data:148676, headers:8852, free:1731584 / RAM1: variables:314080, code:40760, padding:24776, free:144672 / RAM2: variables:520064, free:4224`.

Shipping Phantasm image size in bytes · `FLASH: code:1343168, data:451752, headers:8320, free:228376 / RAM1: variables:313760, code:176696, padding:19912, free:13920 / RAM2: variables:520064, free:4224`.

**Clock check.** In frames 353–384, the root measured 439,178,484 cycles at 600 MHz against a wall sum of 731,964 µs. The absolute difference was 0.19 ppm, within the 5 ppm limit.

## Frame cadence

**Live peak 27.490 ms at frame 215** with 35.010 ms of margin. Render time averaged 21.484 ms and reached a minimum of 1.390 ms. All 941 confirmed live draws fit the 62.5 ms display window at 16 fps. The driver renders one 10,368-pixel quadrant. Render time excludes the synchronization wait in `canvas_buffer_wait`.

Setup frame 1 took 1.622 ms to render (-0.041 ms against the matched baseline) and 1.623 ms of wall time. It ran before publication and is excluded from live measurements.

The show lasts **60 s** (480 revolutions). The playlist assigns this slot explicitly. The 31 complete raw readouts span 62.396310 s. Successive ISR intervals include time spent printing the previous readout. The snapshots around the deadline occurred at 58.394867 and 60.395100 s. Summing wall times forward from the earlier snapshot and subtracting later draws from the next snapshot bounds each completion, allowing 1 µs of rounding per draw.

- Confirmed live frames 2–942 determine the peak and spill fraction.
- Frames 943–960 have uncertain membership. Their peak was 25.025 ms with no spills. Including them would leave the peak unchanged.
- The remaining 41 frames through 1,001 fall outside the slot. The standalone harness does not measure the playlist handoff.

Across 28 complete live windows (frames 33–928), `fish_build_vertices` averaged 12.322 ms per frame and reached 12.760 ms in frames 353–384. The highest window mean render was 24.174 ms in frames 193–224.

README cells: peak 🟢 27.490, spilled 🟢 0/941 (0.00%).

README setup frame 1: 1.622 ms.

## Phase-by-phase readout

Each draw updates the noise field, builds vertices and draws the resulting lines. Counter trees show per-frame time, millions of cycles, percentage of root wall cycles and calls per frame. Child scopes are included in their parents.

### Live peak window (frames 193–224)

```
frame                      24.177 ms  14.5060 Mcyc  100.0%  ×1
  pov_preserve_half         0.139 ms   0.0834 Mcyc    0.6%  ×1
  fish_multiline_draw      10.311 ms   6.1865 Mcyc   42.6%  ×1
  fish_build_vertices      12.716 ms   7.6298 Mcyc   52.6%  ×1
  fish_noise_prepare        0.013 ms   0.0077 Mcyc    0.1%  ×1
  fish_timeline_step        0.230 ms   0.1379 Mcyc    1.0%  ×1
    animation_noise_clock   0.000 ms   0.0001 Mcyc    0.0%  ×1
  canvas_clear              0.091 ms   0.0548 Mcyc    0.4%  ×1
  canvas_buffer_wait        0.003 ms   0.0019 Mcyc    0.0%  ×1
```

Wall time ranged from 21.720 to 27.492 ms and averaged 24.177 ms. Mean render time was 24.174 ms. The multiline pass explains most of the extra render time compared with frames 353–384. The two windows have nearly equal vertex costs.

### Highest mean for `fish_build_vertices` (frames 353–384)

```
frame                      22.874 ms  13.7243 Mcyc  100.0%  ×1
  pov_preserve_half         0.140 ms   0.0842 Mcyc    0.6%  ×1
  fish_multiline_draw       8.959 ms   5.3757 Mcyc   39.2%  ×1
  fish_build_vertices      12.760 ms   7.6562 Mcyc   55.8%  ×1
  fish_noise_prepare        0.013 ms   0.0081 Mcyc    0.1%  ×1
  fish_timeline_step        0.227 ms   0.1364 Mcyc    1.0%  ×1
    animation_noise_clock   0.000 ms   0.0001 Mcyc    0.0%  ×1
  canvas_clear              0.092 ms   0.0551 Mcyc    0.4%  ×1
  canvas_buffer_wait        0.003 ms   0.0015 Mcyc    0.0%  ×1
```

Wall time ranged from 21.691 to 24.783 ms and averaged 22.874 ms. Mean render time was 22.872 ms. Vertex construction reaches its highest window mean here. Lower drawing cost keeps the total below the earlier peak window.

### Per-pixel figures

The standard counters do not count every blended pixel. The nominal quadrant area includes untouched pixels and cannot measure overdraw. Coverage, cycles per blend and scan cycles per blended pixel are unavailable.

## Column-ISR / DMA marshaling cost

The 28 complete live readouts cover 56.013430 s of elapsed time between ISR snapshots. The table gives calls per frame, per-call minimum, mean and maximum in microseconds, and the share of elapsed time.

```
isr_wake          1152.34/frame   0.507 / 1.444 / 25.417 us   2.66%
  isr_pack         144.03/frame   4.535 / 5.210 /  8.230 us   1.20%
  isr_dma_submit   144.03/frame   0.592 / 0.937 / 13.032 us   0.22%
```

Packing took 5.210 µs per column and DMA submission took 0.937 µs. Both run inside the wake handler. The asynchronous 600-byte strobed transfer has a 230 µs wire budget at 24 MHz.

The inclusive wake share leaves about 60.84 ms of foreground time per display window. The measured render times already include interrupt interference. Every phase met the deadline without a speedup. DMA completion and other interrupts have no separate counters.

## Summary ranking

Largest individual stages by mean cost over complete live windows, as a percentage of root wall cycles.

1. `fish_build_vertices` averaged 12.322 ms per frame (55.88%).
2. `fish_multiline_draw` averaged 8.598 ms per frame (38.99%).
3. `fish_timeline_step` averaged 0.226 ms per frame (1.02%).

## Caveats

- The free-running cycle counter includes interrupts in the active scope. Nested scope costs overlap.
- A generic blend counter can inherit its first caller as a parent. Missing counts do not imply zero blends. No extra per-pixel probes were enabled.
- These are standalone selective-O3 measurements on one segment. Global-O3 reports and host simulations have different builds or workloads.

## Harness

`targets/Profile/Profile.ino` records frame and interrupt telemetry. Run the locked wrapper from Setup at the recorded commit. Validate the untouched capture with `python tools/parse_profile.py <log> validate` and apply the elapsed-time cutoff before computing any live totals.
