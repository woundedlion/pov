# Fishbowl on-device profile — Teensy 4.0, segmented mode (2026-12-16, **selective -O3**)

Point-in-time snapshot for clip-independent column batching. Fishbowl reserves each group of up to 255 trail edges before clipping. The prior build used groups of 128. This replaces the 2026-12-16 12:23 shipping measurement.

A separate 960-frame Daydream engine replay at Phantasm resolution with POV fidelity enabled matched the full render pixel for pixel across all four segmented windows.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM3 at 600 MHz with live flywheel and DMA interrupts |
| Image | `profile`, GCC 15.2.1, newlib-nano, `-Os` with selective `-O3` including vertex generation and timed multiline rendering |
| Driver | `POVSegmented<288, 4, 480>`, segment 0 master |
| Effect | Fishbowl, 288×144, single-entry playlist, clean source `21d48693b761b9db6a8b58cdc19f12b076f69730` |
| Method | `HS_PROFILE`, 32 frames per readout, 64 s acquisition, default epoch and authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM3 bash tools/profile_one.sh Fishbowl profile 64 32` |

Raw capture `build/prof/shared-column-trail-1216/report-Fishbowl.log`. Raw log mtime 2026-12-16 17:17, America/Los_Angeles.
Comparison capture `build/prof/shared-column-trail-1216/base-Fishbowl.log` at `5a23869f7b423c14681663a720f51dbb6ba91ff9`.

| Artifact | SHA-256 |
|---|---|
| Raw log | `20f8fe54ce16fa2399707e8fc95448d5be3dfe079f5f37420246bc5e8402498b` |
| Baseline log | `3636cf08493baf5d573a482118c96b8df00b9f7ffa84323394733d0e621ebec8` |
| Profile ELF | `b3707ffc7651297efe077a95b95fbde2eb2828b5708201658233aebdd9bb3d03` |
| Phantasm ELF | `726cbf4c90ace17b36e58240c4765c3271fbc7b52640f2569b8dbd729db41efb` |

Profile image size in bytes · `FLASH: code:142664, data:148676, headers:8692, free:1731584 / RAM1: variables:314080, code:40760, padding:24776, free:144672 / RAM2: variables:520064, free:4224`.

Shipping Phantasm image size in bytes · `FLASH: code:1343336, data:451752, headers:9184, free:227344 / RAM1: variables:313760, code:176696, padding:19912, free:13920 / RAM2: variables:520064, free:4224`.

**Clock check.** In frames 481–512, the root measured 441,029,093 cycles at 600 MHz against a wall sum of 735,050 µs. The absolute difference was 2.06 ppm, within the 5 ppm limit.

## Frame cadence

**Live peak 28.100 ms at frame 215** with 34.400 ms of margin. Render time averaged 21.744 ms and reached a minimum of 1.422 ms. The live spill count was 0/942 (0.00%). At 480 RPM the display window is 62.5 ms, or 16 fps. The driver renders one 10,368-pixel quadrant. Render time excludes the synchronization wait in `canvas_buffer_wait`.

Setup frame 1 took 1.661 ms to render and 1.662 ms of wall time. It ran before publication and is excluded from live measurements.

The playlist assigns a **60 s** show slot (480 revolutions). The elapsed ISR snapshots on either side of the deadline occurred at 58.395204 and 60.395677 s. Per-frame wall times bound draw completions between those snapshots. Live metrics cover frames 2–943, whose completion is confirmed within the slot.

Frames 944–960 have uncertain membership at the elapsed-time boundary. Their peak was 25.388 ms with 0 spills. The 41 subsequent raw frames through frame 1001 fall outside the slot. The standalone harness does not measure the playlist handoff.

Across 28 complete live windows (frames 33–928), `fish_build_vertices` averaged 12.326 ms per frame and reached 12.765 ms per frame in frames 481–512. The highest window mean render was 24.509 ms in frames 193–224.

Over the common opening interval of frames 2–400, the live peak changed from **28.604 to 28.100 ms** (-0.504 ms). The baseline capture is shorter than the 60-second slot, so the comparison uses the common opening interval.

README cells: peak 🟢 28.100, spilled 🟢 0/942 (0.00%).

README setup frame 1: 1.661 ms.

## Phase-by-phase readout

The trail fills before its mature motion. Each draw updates the noise field, builds vertices and draws the resulting lines. Counter trees show per-frame time, millions of cycles, percentage of root wall cycles and calls per frame. Child scopes are included in their parents.

### Live peak window (frames 193–224)

```
frame                       24.511 ms   14.7067 Mcyc  100.0%  ×1
  pov_preserve_half          0.139 ms    0.0833 Mcyc    0.6%  ×1
  fish_multiline_draw       10.620 ms    6.3720 Mcyc   43.3%  ×1
  fish_build_vertices       12.716 ms    7.6296 Mcyc   51.9%  ×1
  fish_noise_prepare         0.013 ms    0.0079 Mcyc    0.1%  ×1
  fish_timeline_step         0.237 ms    0.1422 Mcyc    1.0%  ×1
    animation_noise_clock    0.000 ms    0.0001 Mcyc    0.0%  ×1
  canvas_clear               0.095 ms    0.0568 Mcyc    0.4%  ×1
  canvas_buffer_wait         0.002 ms    0.0013 Mcyc    0.0%  ×1
```

Wall time ranged from 21.816 to 28.102 ms and averaged 24.511 ms. Mean render time was 24.509 ms. Frame 215 sets the live peak.

### Highest mean for `fish_build_vertices` (frames 481–512)

```
frame                       22.970 ms   13.7822 Mcyc  100.0%  ×1
  pov_preserve_half          0.140 ms    0.0839 Mcyc    0.6%  ×1
  fish_multiline_draw        9.035 ms    5.4207 Mcyc   39.3%  ×1
  fish_build_vertices       12.765 ms    7.6588 Mcyc   55.6%  ×1
  fish_noise_prepare         0.014 ms    0.0086 Mcyc    0.1%  ×1
  fish_timeline_step         0.233 ms    0.1395 Mcyc    1.0%  ×1
    animation_noise_clock    0.000 ms    0.0001 Mcyc    0.0%  ×1
  canvas_clear               0.093 ms    0.0559 Mcyc    0.4%  ×1
  canvas_buffer_wait         0.002 ms    0.0014 Mcyc    0.0%  ×1
```

Wall time ranged from 21.508 to 24.355 ms and averaged 22.970 ms. Mean render time was 22.968 ms. The `fish_build_vertices` scope averaged 12.765 ms per frame here and 12.716 ms in the live peak window.

### Per-pixel figures

The standard counters do not count every blended pixel. The nominal quadrant area includes untouched pixels and cannot measure overdraw. Coverage, cycles per blend and scan cycles per blended pixel are unavailable.

## Column-ISR / DMA marshaling cost

The 28 complete live readouts cover 56.013551 s between ISR snapshots. The table gives calls per frame, per-call minimum, mean and maximum in microseconds, and share of elapsed time.

```
isr_wake          1152.34/frame   0.496 /  1.442 / 27.316 us   2.66%
  isr_pack         144.03/frame   4.535 /  5.211 / 12.385 us   1.20%
  isr_dma_submit   144.03/frame   0.576 /  0.935 / 13.238 us   0.22%
```

Packing took 5.211 µs per column and DMA submission took 0.935 µs. Both run inside the wake handler. The asynchronous 600-byte strobed transfer has a 230 µs wire budget at 24 MHz.

The inclusive wake share leaves about 60.84 ms of foreground time per display window. The measured render times already include interrupt interference. All measured phases met the deadline. DMA completion and other interrupts have no separate counters.

## Summary ranking

Largest individual stages by mean cost over complete live windows, as a percentage of root wall cycles.

1. `fish_build_vertices` averaged 12.326 ms per frame (55.24%).
2. `fish_multiline_draw` averaged 8.834 ms per frame (39.59%).
3. `fish_timeline_step` averaged 0.236 ms per frame (1.06%).

The vertex pass is the largest cost in the complete live windows. The table separates it from the multiline draw, which includes the column batches.

## Caveats

- The free-running cycle counter includes interrupts in the active scope. Nested scope costs overlap.
- A generic blend counter can inherit its first caller as a parent. Missing counts do not imply zero blends. No extra per-pixel probes were enabled.
- The capture uses the clean shipping selective-O3 configuration on one segment and the default show timing. Host simulations and global-O3 reports use different builds or workloads.

## Harness

`targets/Profile/Profile.ino` records frame and interrupt telemetry. Run the locked wrapper from Setup at the recorded commit. Validate the untouched capture with `python tools/parse_profile.py <log> validate` and apply the show cutoff before computing live totals.
