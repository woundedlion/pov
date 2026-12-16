# Galaxies on-device profile — Teensy 4.0, segmented mode (2026-12-16, **selective -O3**)

This capture measures shared `PointRoute::plot_pieces` with flash-resident shader callbacks. It replaces the 2026-12-16 07:42 shipping measurement. The peak changed by **+0.186 ms** relative to the matched pre-consolidation build `0552d9c73` (43.717 ms). The two runs used the same board and slot. The difference reflects the whole build, including code placement.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM4 at 600 MHz with live flywheel and DMA interrupts |
| Image | `profile`, GCC 15.2.1, newlib-nano, `-Os` with selective `-O3` including particle integration and column-timed point rendering |
| Driver | `POVSegmented<288, 4, 480>`, segment 0 master |
| Effect | Galaxies, 288×144, single-entry playlist, clean source `69cca8f808a931bda1b2853113004db5e65f47b5` |
| Method | `HS_PROFILE`, 16 frames per readout, 64 s acquisition, default epoch and authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM4 bash tools/profile_one.sh Galaxies profile 64 16` |

Raw capture `build/prof/point-route-1216/flash_Galaxies.log`. Raw log mtime 2026-12-16 12:22, America/Los_Angeles.
The matching baseline capture was `build/prof/point-route-1216/base_Galaxies.log`.

| Artifact | SHA-256 |
|---|---|
| Raw log | `342e94ada64feee1fe5620bada729589ba1ed0445c37ddb3d020fd8cf371a8d3` |
| Baseline log | `23209ce5b2b5a60b28466265ae1dae4f29961385cf7b8566a2ff20033fda18b7` |
| Profile ELF | `1818cbdc7c61ba0f84250ac09609b81781647f313ebb284319834fd1782b1923` |
| Phantasm ELF | `56c20ea427aa28dc148072c6e09ab9f85da8b9ca4a44a8252d52c8ed9ae16d5d` |

Profile image size in bytes · `FLASH: code:87072, data:149620, headers:9068, free:1785856 / RAM1: variables:313984, code:23448, padding:9320, free:177536 / RAM2: variables:520064, free:4224`.

Shipping Phantasm image size in bytes · `FLASH: code:1343168, data:451752, headers:8320, free:228376 / RAM1: variables:313760, code:176696, padding:19912, free:13920 / RAM2: variables:520064, free:4224`.

**Clock check.** In frames 865–880, the root measured 415,375,569 cycles at 600 MHz against a wall sum of 692,294 µs. The absolute difference was 2.00 ppm, within the 5 ppm limit.

## Frame cadence

**Live peak 43.903 ms at frame 881** with 18.597 ms of margin. Render time averaged 24.946 ms and reached a minimum of 1.158 ms. All 949 confirmed live draws fit the 62.5 ms display window at 16 fps. The driver renders one 10,368-pixel quadrant. Render time excludes the synchronization wait in `canvas_buffer_wait`.

Setup frame 1 took 1.419 ms to render (-0.041 ms against the matched baseline) and 1.419 ms of wall time. It ran before publication and is excluded from live measurements.

The show lasts **60 s** (480 revolutions). The playlist assigns this slot explicitly. The 62 complete raw readouts span 62.415795 s. Successive ISR intervals include time spent printing the previous readout. The snapshots around the deadline occurred at 59.415717 and 60.415812 s. Summing wall times forward from the earlier snapshot and subtracting later draws from the next snapshot bounds each completion, allowing 1 µs of rounding per draw.

- Confirmed live frames 2–950 determine the peak and spill fraction.
- Frames 951–957 have uncertain membership. Their peak was 43.576 ms with no spills. Including them would leave the peak unchanged.
- The remaining 43 frames through 1,000 fall outside the slot. The standalone harness does not measure the playlist handoff.

Across 58 complete live windows (frames 17–944), `gx_particle_step` averaged 15.859 ms per frame and reached 26.932 ms in frames 865–880. The highest window mean render was 43.268 ms in frames 865–880.

README cells: peak 🟢 43.903, spilled 🟢 0/949 (0.00%).

README setup frame 1: 1.419 ms.

## Phase-by-phase readout

Every draw evolves the particle system and projects the particles. The most expensive windows occur late in the slot. Counter trees show per-frame time, millions of cycles, percentage of root wall cycles and calls per frame. Child scopes are included in their parents.

### Live peak window (frames 881–896)

```
frame                      42.718 ms  25.6310 Mcyc  100.0%  ×1
  pov_preserve_half         0.145 ms   0.0867 Mcyc    0.3%  ×1
  gx_draw_particles        15.470 ms   9.2821 Mcyc   36.2%  ×1
  gx_particle_step         26.920 ms  16.1518 Mcyc   63.0%  ×1
  gx_timeline_step          0.061 ms   0.0366 Mcyc    0.1%  ×1
  canvas_clear              0.087 ms   0.0523 Mcyc    0.2%  ×1
  canvas_buffer_wait        0.000 ms   0.0001 Mcyc    0.0%  ×1
```

Wall time ranged from 41.662 to 43.903 ms and averaged 42.718 ms. Mean render time was 42.718 ms. Frame 881 opens this window and sets the live peak. The particle step consumes most of the time in both windows.

### Highest mean for `gx_particle_step` (frames 865–880)

```
frame                      43.268 ms  25.9610 Mcyc  100.0%  ×1
  pov_preserve_half         0.146 ms   0.0875 Mcyc    0.3%  ×1
  gx_draw_particles        16.004 ms   9.6022 Mcyc   37.0%  ×1
  gx_particle_step         26.932 ms  16.1595 Mcyc   62.2%  ×1
  gx_timeline_step          0.062 ms   0.0373 Mcyc    0.1%  ×1
  canvas_clear              0.087 ms   0.0524 Mcyc    0.2%  ×1
  canvas_buffer_wait        0.000 ms   0.0001 Mcyc    0.0%  ×1
```

Wall time ranged from 42.719 to 43.888 ms and averaged 43.268 ms. Mean render time was 43.268 ms. The mean render time is highest just before the peak frame. Drawing accounts for most of the change between the two windows while simulation cost stays nearly flat.

### Per-pixel figures

The standard counters do not count every blended pixel. The nominal quadrant area includes untouched pixels and cannot measure overdraw. Coverage, cycles per blend and scan cycles per blended pixel are unavailable.

## Column-ISR / DMA marshaling cost

The 58 complete live readouts cover 58.039898 s of elapsed time between ISR snapshots. The table gives calls per frame, per-call minimum, mean and maximum in microseconds, and the share of elapsed time.

```
isr_wake          1152.87/frame   0.455 / 1.520 / 26.638 us   2.80%
  isr_pack         144.10/frame   4.535 / 5.832 / 18.148 us   1.34%
  isr_dma_submit   144.10/frame   0.578 / 0.939 / 12.307 us   0.22%
```

Packing took 5.832 µs per column and DMA submission took 0.939 µs. Both run inside the wake handler. The asynchronous 600-byte strobed transfer has a 230 µs wire budget at 24 MHz.

The inclusive wake share leaves about 60.75 ms of foreground time per display window. The measured render times already include interrupt interference. Every phase met the deadline without a speedup. DMA completion and other interrupts have no separate counters.

## Summary ranking

Largest individual stages by mean cost over complete live windows, as a percentage of root wall cycles.

1. `gx_particle_step` averaged 15.859 ms per frame (62.90%).
2. `gx_draw_particles` averaged 9.023 ms per frame (35.79%).
3. `pov_preserve_half` averaged 0.145 ms per frame (0.58%).

## Caveats

- The free-running cycle counter includes interrupts in the active scope. Nested scope costs overlap.
- A generic blend counter can inherit its first caller as a parent. Missing counts do not imply zero blends. No extra per-pixel probes were enabled.
- These are standalone selective-O3 measurements on one segment. Global-O3 reports and host simulations have different builds or workloads.

## Harness

`targets/Profile/Profile.ino` records frame and interrupt telemetry. Run the locked wrapper from Setup at the recorded commit. Validate the untouched capture with `python tools/parse_profile.py <log> validate` and apply the elapsed-time cutoff before computing any live totals.
