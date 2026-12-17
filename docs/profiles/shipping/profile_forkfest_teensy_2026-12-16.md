# ForkFest on-device profile — Teensy 4.0, segmented mode (2026-12-16, **selective -O3**)

Point-in-time snapshot for clip-independent column batching. ForkFest reserves branch-trail batches from the source chains before clipping, which keeps the order of overlapping blends consistent across segments. This replaces the 2026-12-16 12:21 shipping measurement.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM3 at 600 MHz with live flywheel and DMA interrupts |
| Image | `profile`, GCC 15.2.1, newlib-nano, `-Os` with selective `-O3` including forest traversal and column-timed branch rendering |
| Driver | `POVSegmented<288, 4, 480>`, segment 0 master |
| Effect | ForkFest, 288×144, single-entry playlist, clean source `21d48693b761b9db6a8b58cdc19f12b076f69730` |
| Method | `HS_PROFILE`, 32 frames per readout, 64 s acquisition, default epoch and authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM3 bash tools/profile_one.sh ForkFest profile 64 32` |

Raw capture `build/prof/shared-column-trail-1216/report-ForkFest.log`. Raw log mtime 2026-12-16 17:18, America/Los_Angeles.
Comparison capture `build/prof/point-route-1216/flash_ForkFest.log` at `69cca8f808a931bda1b2853113004db5e65f47b5`.

| Artifact | SHA-256 |
|---|---|
| Raw log | `4ea7397bd8ece759666022b6589cdf9f0f794e1e75ba9e5df8bdf30bac8cf6ad` |
| Baseline log | `99d23689bc4e62595d7400ecd3134f27000ae4456e215ab640a17e82067db5fa` |
| Profile ELF | `69a78b4fd24ff8f67e00f16a1ee3608ed8a4b62dd4272a808a8d2c9f93ce0c94` |
| Phantasm ELF | `726cbf4c90ace17b36e58240c4765c3271fbc7b52640f2569b8dbd729db41efb` |

Profile image size in bytes · `FLASH: code:236392, data:158176, headers:8888, free:1628160 / RAM1: variables:313952, code:41272, padding:24264, free:144800 / RAM2: variables:520064, free:4224`.

Shipping Phantasm image size in bytes · `FLASH: code:1343336, data:451752, headers:9184, free:227344 / RAM1: variables:313760, code:176696, padding:19912, free:13920 / RAM2: variables:520064, free:4224`.

**Clock check.** In frames 609–640, the root measured 517,321,671 cycles at 600 MHz against a wall sum of 862,201 µs. The absolute difference was 2.07 ppm, within the 5 ppm limit.

## Frame cadence

**Live peak 37.896 ms at frame 611** with 24.604 ms of margin. Render time averaged 22.856 ms and reached a minimum of 1.248 ms. The live spill count was 0/943 (0.00%). At 480 RPM the display window is 62.5 ms, or 16 fps. The driver renders one 10,368-pixel quadrant. Render time excludes the synchronization wait in `canvas_buffer_wait`.

Setup frame 1 took 1.369 ms to render and 1.372 ms of wall time. It ran before publication and is excluded from live measurements.

The playlist assigns a **60 s** show slot (480 revolutions). The elapsed ISR snapshots on either side of the deadline occurred at 58.396232 and 60.392478 s. Per-frame wall times bound draw completions between those snapshots. Live metrics cover frames 2–944, whose completion is confirmed within the slot.

Frames 945–960 have uncertain membership at the elapsed-time boundary. Their peak was 34.215 ms with 0 spills. The 41 subsequent raw frames through frame 1001 fall outside the slot. The standalone harness does not measure the playlist handoff.

Across 28 complete live windows (frames 33–928), `ff_render` averaged 13.135 ms per frame and reached 16.282 ms per frame in frames 609–640. The highest window mean render was 27.052 ms in frames 33–64.

Over the common opening interval of frames 2–400, the live peak changed from **35.431 to 37.148 ms** (+1.717 ms). The peak across each capture’s confirmed live draws moved from 35.828 to 37.896 ms (+2.068 ms).

README cells: peak 🟢 37.896, spilled 🟢 0/943 (0.00%).

README setup frame 1: 1.369 ms.

## Phase-by-phase readout

The forest advances and renders on every draw. Both phases grow more expensive as more branches become active. Counter trees show per-frame time, millions of cycles, percentage of root wall cycles and calls per frame. Child scopes are included in their parents.

### Live peak window (frames 609–640)

```
frame                       26.944 ms   16.1663 Mcyc  100.0%  ×1
  pov_preserve_half          0.137 ms    0.0824 Mcyc    0.5%  ×1
  ff_render                 16.282 ms    9.7693 Mcyc   60.4%  ×1
  ff_advance                10.347 ms    6.2083 Mcyc   38.4%  ×1
  canvas_clear               0.100 ms    0.0597 Mcyc    0.4%  ×1
  canvas_buffer_wait         0.002 ms    0.0014 Mcyc    0.0%  ×1
```

Wall time ranged from 20.292 to 37.898 ms and averaged 26.943 ms. Mean render time was 26.942 ms. Frame 611 sets the live peak.

### Comparison window (frames 33–64)

```
frame                       27.054 ms   16.2325 Mcyc  100.0%  ×1
  pov_preserve_half          0.136 ms    0.0819 Mcyc    0.5%  ×1
  ff_render                 15.702 ms    9.4211 Mcyc   58.0%  ×1
  ff_advance                11.039 ms    6.6233 Mcyc   40.8%  ×1
  canvas_clear               0.099 ms    0.0597 Mcyc    0.4%  ×1
  canvas_buffer_wait         0.002 ms    0.0014 Mcyc    0.0%  ×1
```

Wall time ranged from 17.985 to 37.150 ms and averaged 27.054 ms. Mean render time was 27.052 ms. The `ff_render` scope averaged 15.702 ms per frame here and 16.282 ms in the live peak window.

### Per-pixel figures

The standard counters do not count every blended pixel. The nominal quadrant area includes untouched pixels and cannot measure overdraw. Coverage, cycles per blend and scan cycles per blended pixel are unavailable.

## Column-ISR / DMA marshaling cost

The 28 complete live readouts cover 56.000351 s between ISR snapshots. The table gives calls per frame, per-call minimum, mean and maximum in microseconds, and share of elapsed time.

```
isr_wake          1152.08/frame   0.488 /  1.484 / 26.631 us   2.74%
  isr_pack         144.00/frame   4.535 /  5.448 / 15.698 us   1.26%
  isr_dma_submit   144.00/frame   0.591 /  0.939 / 12.136 us   0.22%
```

Packing took 5.448 µs per column and DMA submission took 0.939 µs. Both run inside the wake handler. The asynchronous 600-byte strobed transfer has a 230 µs wire budget at 24 MHz.

The inclusive wake share leaves about 60.79 ms of foreground time per display window. The measured render times already include interrupt interference. All measured phases met the deadline. DMA completion and other interrupts have no separate counters.

## Summary ranking

Largest individual stages by mean cost over complete live windows, as a percentage of root wall cycles.

1. `ff_render` averaged 13.135 ms per frame (56.41%).
2. `ff_advance` averaged 9.836 ms per frame (42.24%).
3. `pov_preserve_half` averaged 0.138 ms per frame (0.59%).

Across matched frames 33–64, `ff_render` moved from 14.470 to 15.702 ms/frame and `ff_advance` moved from 11.003 to 11.039 ms/frame. This window includes the highest render in the first 400 frames of both captures.

## Caveats

- The free-running cycle counter includes interrupts in the active scope. Nested scope costs overlap.
- A generic blend counter can inherit its first caller as a parent. Missing counts do not imply zero blends. No extra per-pixel probes were enabled.
- The capture uses the clean shipping selective-O3 configuration on one segment and the default show timing. Host simulations and global-O3 reports use different builds or workloads.

## Harness

`targets/Profile/Profile.ino` records frame and interrupt telemetry. Run the locked wrapper from Setup at the recorded commit. Validate the untouched capture with `python tools/parse_profile.py <log> validate` and apply the show cutoff before computing live totals.
