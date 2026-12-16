# ForkFest on-device profile — Teensy 4.0, segmented mode (2026-12-16, **selective -O3**)

This capture measures shared `PointRoute::plot_pieces` with flash-resident shader callbacks. It replaces the 2026-12-16 07:47 shipping measurement. The peak changed by **-7.023 ms** relative to the matched pre-consolidation build `0552d9c73` (42.851 ms). The two runs used the same board and slot. The difference reflects the whole build, including code placement.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM3 at 600 MHz with live flywheel and DMA interrupts |
| Image | `profile`, GCC 15.2.1, newlib-nano, `-Os` with selective `-O3` including forest traversal and column-timed branch rendering |
| Driver | `POVSegmented<288, 4, 480>`, segment 0 master |
| Effect | ForkFest, 288×144, single-entry playlist, clean source `69cca8f808a931bda1b2853113004db5e65f47b5` |
| Method | `HS_PROFILE`, 16 frames per readout, 64 s acquisition, default epoch and authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM3 bash tools/profile_one.sh ForkFest profile 64 16` |

Raw capture `build/prof/point-route-1216/flash_ForkFest.log`. Raw log mtime 2026-12-16 12:21, America/Los_Angeles.
The matching baseline capture was `build/prof/point-route-1216/base_ForkFest.log`.

| Artifact | SHA-256 |
|---|---|
| Raw log | `99d23689bc4e62595d7400ecd3134f27000ae4456e215ab640a17e82067db5fa` |
| Baseline log | `5341693e6474ea800630f82350b4f806d7c3ebe4be3ef5fa7762fa7717c17d59` |
| Profile ELF | `928ede135ce8244490bdf2c00f6044ab0334716c9b1aa4cd015cb71fe1749f88` |
| Phantasm ELF | `56c20ea427aa28dc148072c6e09ab9f85da8b9ca4a44a8252d52c8ed9ae16d5d` |

Profile image size in bytes · `FLASH: code:236408, data:158176, headers:8872, free:1628160 / RAM1: variables:313952, code:41272, padding:24264, free:144800 / RAM2: variables:520064, free:4224`.

Shipping Phantasm image size in bytes · `FLASH: code:1343168, data:451752, headers:8320, free:228376 / RAM1: variables:313760, code:176696, padding:19912, free:13920 / RAM2: variables:520064, free:4224`.

**Clock check.** In frames 609–624, the root measured 276,176,354 cycles at 600 MHz against a wall sum of 460,294 µs. The absolute difference was 0.17 ppm, within the 5 ppm limit.

## Frame cadence

**Live peak 35.828 ms at frame 871** with 26.672 ms of margin. Render time averaged 22.005 ms and reached a minimum of 1.309 ms. All 943 confirmed live draws fit the 62.5 ms display window at 16 fps. The driver renders one 10,368-pixel quadrant. Render time excludes the synchronization wait in `canvas_buffer_wait`.

Setup frame 1 took 1.380 ms to render (-0.078 ms against the matched baseline) and 1.384 ms of wall time. It ran before publication and is excluded from live measurements.

The show lasts **60 s** (480 revolutions). The playlist assigns this slot explicitly. The 62 complete raw readouts span 62.397013 s. Successive ISR intervals include time spent printing the previous readout. The snapshots around the deadline occurred at 59.398433 and 60.391671 s. Summing wall times forward from the earlier snapshot and subtracting later draws from the next snapshot bounds each completion, allowing 1 µs of rounding per draw.

- Confirmed live frames 2–944 determine the peak and spill fraction.
- Frames 945–960 have uncertain membership. Their peak was 32.303 ms with no spills. Including them would leave the peak unchanged.
- The remaining 47 frames through 1,007 fall outside the slot. The standalone harness does not measure the playlist handoff.

Across 58 complete live windows (frames 17–944), `ff_render` averaged 12.265 ms per frame and reached 16.688 ms in frames 609–624. The highest window mean render was 28.766 ms in frames 609–624.

README cells: peak 🟢 35.828, spilled 🟢 0/943 (0.00%).

README setup frame 1: 1.380 ms.

## Phase-by-phase readout

The forest advances and renders on every draw. Both phases grow more expensive as more branches become active. Counter trees show per-frame time, millions of cycles, percentage of root wall cycles and calls per frame. Child scopes are included in their parents.

### Live peak window (frames 865–880)

```
frame                      28.629 ms  17.1776 Mcyc  100.0%  ×1
  pov_preserve_half         0.138 ms   0.0828 Mcyc    0.5%  ×1
  ff_render                15.649 ms   9.3893 Mcyc   54.7%  ×1
  ff_advance               12.665 ms   7.5988 Mcyc   44.2%  ×1
  canvas_clear              0.099 ms   0.0593 Mcyc    0.3%  ×1
  canvas_buffer_wait        0.002 ms   0.0013 Mcyc    0.0%  ×1
```

Wall time ranged from 23.882 to 35.830 ms and averaged 28.629 ms. Mean render time was 28.628 ms. Frame 871 sets the peak. Advancing the forest takes a larger share of this window than it does in the earlier window below.

### Highest mean for `ff_render` (frames 609–624)

```
frame                      28.768 ms  17.2610 Mcyc  100.0%  ×1
  pov_preserve_half         0.139 ms   0.0832 Mcyc    0.5%  ×1
  ff_render                16.688 ms  10.0129 Mcyc   58.0%  ×1
  ff_advance               11.765 ms   7.0590 Mcyc   40.9%  ×1
  canvas_clear              0.098 ms   0.0590 Mcyc    0.3%  ×1
  canvas_buffer_wait        0.002 ms   0.0013 Mcyc    0.0%  ×1
```

Wall time ranged from 22.632 to 35.692 ms and averaged 28.768 ms. Mean render time was 28.766 ms. The earlier window has the highest mean render time. Branch drawing is more expensive here even though the most expensive individual frame occurs later.

### Per-pixel figures

The standard counters do not count every blended pixel. The nominal quadrant area includes untouched pixels and cannot measure overdraw. Coverage, cycles per blend and scan cycles per blended pixel are unavailable.

## Column-ISR / DMA marshaling cost

The 58 complete live readouts cover 58.018884 s of elapsed time between ISR snapshots. The table gives calls per frame, per-call minimum, mean and maximum in microseconds, and the share of elapsed time.

```
isr_wake          1152.45/frame   0.488 / 1.474 / 27.818 us   2.72%
  isr_pack         144.05/frame   4.535 / 5.447 / 15.058 us   1.25%
  isr_dma_submit   144.05/frame   0.590 / 0.940 / 13.085 us   0.22%
```

Packing took 5.447 µs per column and DMA submission took 0.940 µs. Both run inside the wake handler. The asynchronous 600-byte strobed transfer has a 230 µs wire budget at 24 MHz.

The inclusive wake share leaves about 60.80 ms of foreground time per display window. The measured render times already include interrupt interference. Every phase met the deadline without a speedup. DMA completion and other interrupts have no separate counters.

## Summary ranking

Largest individual stages by mean cost over complete live windows, as a percentage of root wall cycles.

1. `ff_render` averaged 12.265 ms per frame (55.00%).
2. `ff_advance` averaged 9.718 ms per frame (43.59%).
3. `pov_preserve_half` averaged 0.138 ms per frame (0.62%).

The matched baseline spent 13.182 ms per frame in `ff_advance` and 12.221 ms in `ff_render`. The mean improvement came from advancing the forest. The timing does not isolate the cost of a shader callback.

## Caveats

- The free-running cycle counter includes interrupts in the active scope. Nested scope costs overlap.
- A generic blend counter can inherit its first caller as a parent. Missing counts do not imply zero blends. No extra per-pixel probes were enabled.
- These are standalone selective-O3 measurements on one segment. Global-O3 reports and host simulations have different builds or workloads.

## Harness

`targets/Profile/Profile.ino` records frame and interrupt telemetry. Run the locked wrapper from Setup at the recorded commit. Validate the untouched capture with `python tools/parse_profile.py <log> validate` and apply the elapsed-time cutoff before computing any live totals.
