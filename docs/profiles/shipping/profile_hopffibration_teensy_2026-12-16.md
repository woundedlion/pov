# HopfFibration on-device profile — Teensy 4.0, segmented mode (2026-12-16, **selective -O3**)

This capture measures shared `PointRoute::plot_pieces` with flash-resident shader callbacks. It replaces the 2026-12-13 11:42 shipping measurement. The peak changed by **+1.335 ms** relative to the matched pre-consolidation build `0552d9c73` (50.152 ms). The two runs used the same board and slot. The difference reflects the whole build, including code placement.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM4 at 600 MHz with live flywheel and DMA interrupts |
| Image | `profile`, GCC 15.2.1, newlib-nano, `-Os` with selective `-O3` including fiber projection and column-timed trails |
| Driver | `POVSegmented<288, 4, 480>`, segment 0 master |
| Effect | HopfFibration, 288×144, single-entry playlist, clean source `69cca8f808a931bda1b2853113004db5e65f47b5` |
| Method | `HS_PROFILE`, 32 frames per readout, 64 s acquisition, default epoch and authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM4 bash tools/profile_one.sh HopfFibration profile 64 32` |

Raw capture `build/prof/point-route-1216/flash_HopfFibration.log`. Raw log mtime 2026-12-16 12:17, America/Los_Angeles.
The matching baseline capture was `build/prof/point-route-1216/base_HopfFibration.log`.

| Artifact | SHA-256 |
|---|---|
| Raw log | `a9c686da211f664466a20e9464b9be5fc0163f77bc690d04e9fc2a7819d11b52` |
| Baseline log | `3756f651cf7a35bb7c690ff354b8d6faaee8fd62f236d4f0b7742254806a5fb1` |
| Profile ELF | `994c36388709c8425bc85788047fde1d8aa80b45f0097c93b76ef93a4a1f88fe` |
| Phantasm ELF | `56c20ea427aa28dc148072c6e09ab9f85da8b9ca4a44a8252d52c8ed9ae16d5d` |

Profile image size in bytes · `FLASH: code:132528, data:145976, headers:8216, free:1744896 / RAM1: variables:312992, code:34264, padding:31272, free:145760 / RAM2: variables:520064, free:4224`.

Shipping Phantasm image size in bytes · `FLASH: code:1343168, data:451752, headers:8320, free:228376 / RAM1: variables:313760, code:176696, padding:19912, free:13920 / RAM2: variables:520064, free:4224`.

**Clock check.** In frames 193–224, the root measured 834,456,857 cycles at 600 MHz against a wall sum of 1,390,762 µs. The absolute difference was 0.41 ppm, within the 5 ppm limit.

## Frame cadence

**Live peak 51.487 ms at frame 824** with 11.013 ms of margin. Render time averaged 24.353 ms and reached a minimum of 1.698 ms. All 945 confirmed live draws fit the 62.5 ms display window at 16 fps. The driver renders one 10,368-pixel quadrant. Render time excludes the synchronization wait in `canvas_buffer_wait`.

Setup frame 1 took 0.691 ms to render (-0.002 ms against the matched baseline) and 0.694 ms of wall time. It ran before publication and is excluded from live measurements.

The show lasts **60 s** (480 revolutions). The playlist assigns this slot explicitly. The 31 complete raw readouts span 62.399440 s. Successive ISR intervals include time spent printing the previous readout. The snapshots around the deadline occurred at 58.383490 and 60.396805 s. Summing wall times forward from the earlier snapshot and subtracting later draws from the next snapshot bounds each completion, allowing 1 µs of rounding per draw.

- Confirmed live frames 2–946 determine the peak and spill fraction.
- Frames 947–960 have uncertain membership. Their peak was 38.080 ms with no spills. Including them would leave the peak unchanged.
- The remaining 41 frames through 1,001 fall outside the slot. The standalone harness does not measure the playlist handoff.

Across 28 complete live windows (frames 33–928), `hf_render_trails` averaged 24.293 ms per frame and reached 42.903 ms in frames 193–224. The highest window mean render was 43.461 ms in frames 193–224.

README cells: peak 🟢 51.487, spilled 🟢 0/945 (0.00%).

README setup frame 1: 0.691 ms.

## Phase-by-phase readout

Each draw records a point on every fiber and draws up to 40 samples of its history. The first 40 draws fill the trails. Counter trees show per-frame time, millions of cycles, percentage of root wall cycles and calls per frame. Child scopes are included in their parents.

### Live peak window (frames 801–832)

```
frame                      37.100 ms  22.2600 Mcyc  100.0%  ×1
  pov_preserve_half         0.136 ms   0.0818 Mcyc    0.4%  ×1
  hf_render_trails         36.541 ms  21.9246 Mcyc   98.5%  ×1
  hf_project_record         0.191 ms   0.1147 Mcyc    0.5%  ×1
  hf_advance_tumble         0.012 ms   0.0074 Mcyc    0.0%  ×1
  hf_timeline_step          0.091 ms   0.0544 Mcyc    0.2%  ×1
  canvas_clear              0.095 ms   0.0568 Mcyc    0.3%  ×1
  canvas_buffer_wait        0.000 ms   0.0001 Mcyc    0.0%  ×1
```

Wall time ranged from 11.630 to 51.487 ms and averaged 37.100 ms. Mean render time was 37.100 ms. The peak occurs well after the trail histories fill. The cost of projecting and recording the heads remains small compared with drawing the trails.

### Highest mean for `hf_render_trails` (frames 193–224)

```
frame                      43.461 ms  26.0768 Mcyc  100.0%  ×1
  pov_preserve_half         0.140 ms   0.0837 Mcyc    0.3%  ×1
  hf_render_trails         42.903 ms  25.7417 Mcyc   98.7%  ×1
  hf_project_record         0.190 ms   0.1137 Mcyc    0.4%  ×1
  hf_advance_tumble         0.012 ms   0.0070 Mcyc    0.0%  ×1
  hf_timeline_step          0.093 ms   0.0555 Mcyc    0.2%  ×1
  canvas_clear              0.093 ms   0.0555 Mcyc    0.2%  ×1
  canvas_buffer_wait        0.000 ms   0.0001 Mcyc    0.0%  ×1
```

Wall time ranged from 30.765 to 50.502 ms and averaged 43.461 ms. Mean render time was 43.461 ms. Drawing the trails costs more per frame on average here than in the window containing frame 824. The sustained high cost and the single slowest frame occur at different times.

### Per-pixel figures

The standard counters do not count every blended pixel. The nominal quadrant area includes untouched pixels and cannot measure overdraw. Coverage, cycles per blend and scan cycles per blended pixel are unavailable.

## Column-ISR / DMA marshaling cost

The 28 complete live readouts cover 55.987453 s of elapsed time between ISR snapshots. The table gives calls per frame, per-call minimum, mean and maximum in microseconds, and the share of elapsed time.

```
isr_wake          1151.82/frame   0.478 / 1.561 / 25.292 us   2.88%
  isr_pack         143.97/frame   4.535 / 6.155 /  9.860 us   1.42%
  isr_dma_submit   143.97/frame   0.590 / 0.932 / 12.022 us   0.21%
```

Packing took 6.155 µs per column and DMA submission took 0.932 µs. Both run inside the wake handler. The asynchronous 600-byte strobed transfer has a 230 µs wire budget at 24 MHz.

The inclusive wake share leaves about 60.70 ms of foreground time per display window. The measured render times already include interrupt interference. Every phase met the deadline without a speedup. DMA completion and other interrupts have no separate counters.

## Summary ranking

Largest individual stages by mean cost over complete live windows, as a percentage of root wall cycles.

1. `hf_render_trails` averaged 24.293 ms per frame (97.84%).
2. `hf_project_record` averaged 0.182 ms per frame (0.73%).
3. `pov_preserve_half` averaged 0.142 ms per frame (0.57%).

## Caveats

- The free-running cycle counter includes interrupts in the active scope. Nested scope costs overlap.
- A generic blend counter can inherit its first caller as a parent. Missing counts do not imply zero blends. No extra per-pixel probes were enabled.
- These are standalone selective-O3 measurements on one segment. Global-O3 reports and host simulations have different builds or workloads.

## Harness

`targets/Profile/Profile.ino` records frame and interrupt telemetry. Run the locked wrapper from Setup at the recorded commit. Validate the untouched capture with `python tools/parse_profile.py <log> validate` and apply the elapsed-time cutoff before computing any live totals.
