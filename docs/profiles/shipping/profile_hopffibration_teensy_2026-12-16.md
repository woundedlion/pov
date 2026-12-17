# HopfFibration on-device profile — Teensy 4.0, segmented mode (2026-12-16, **selective -O3**)

This capture measures clip-independent column batch reservations. Each fiber reserves its source vertices before clip rejection, so segment visibility cannot change the order of overlapping blends. This evening capture replaces the 12:17 shipping measurement.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM4 at 600 MHz with live flywheel and DMA interrupts |
| Image | `profile`, GCC 15.2.1, newlib-nano, `-Os` with selective `-O3` including fiber projection and column-timed trails |
| Driver | `POVSegmented<288, 4, 480>`, segment 0 master |
| Effect | HopfFibration, 288×144, single-entry playlist, clean source `21d48693b761b9db6a8b58cdc19f12b076f69730` |
| Method | `HS_PROFILE`, 32 frames per readout, 64 s acquisition, default epoch and authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM4 bash tools/profile_one.sh HopfFibration profile 64 32` |

Raw capture `build/prof/shared-column-trail-1216/candidate-HopfFibration.log`. Raw log mtime 2026-12-16 16:58, America/Los_Angeles. The previous shipping capture is `build/prof/point-route-1216/flash_HopfFibration.log`.

| Artifact | SHA-256 |
|---|---|
| Raw log | `ddeb1e1a85316ece980e7089acd6af51d7d1c2f32c434a4a7822f73424799c15` |
| Previous shipping log | `a9c686da211f664466a20e9464b9be5fc0163f77bc690d04e9fc2a7819d11b52` |
| Profile ELF | `94ce16e6d3f2084e06197d5e58b300890a03a3a675d379503a8259df77f74824` |
| Phantasm ELF | `726cbf4c90ace17b36e58240c4765c3271fbc7b52640f2569b8dbd729db41efb` |

Profile image size in bytes · `FLASH: code:132496, data:145976, headers:8248, free:1744896 / RAM1: variables:312992, code:34264, padding:31272, free:145760 / RAM2: variables:520064, free:4224`.

Shipping Phantasm image size in bytes · `FLASH: code:1343336, data:451752, headers:9184, free:227344 / RAM1: variables:313760, code:176696, padding:19912, free:13920 / RAM2: variables:520064, free:4224`.

**Clock check.** In frames 193–224, the root measured 864,245,628 cycles at 600 MHz against a wall sum of 1,440,407 µs. The absolute difference was 1.65 ppm, within the 5 ppm limit.

## Frame cadence

**Live peak 53.040 ms at frame 824** with 9.460 ms of margin. Render time averaged 25.094 ms and reached a minimum of 1.779 ms. All 945 confirmed live draws fit the 62.5 ms display window at 16 fps. The driver renders one 10,368-pixel quadrant.

Setup frame 1 took 0.688 ms to render and 0.689 ms of wall time. It ran before publication and is excluded from the live figures.

The playlist assigns a **60 s** slot. The 31 complete raw readouts span 62.393909 s. The ISR snapshots bracketing the deadline occurred at 58.383642 and 60.397762 s. Summing wall times from both snapshots bounds each draw's completion, allowing 1 µs of rounding per draw.

- Confirmed live frames 2–946 determine the peak and spill fraction.
- Frames 947–960 have uncertain membership. Their peak was 39.013 ms with zero spills. Including them leaves the peak unchanged.
- The 41 remaining logged frames through 1,001 are outside the slot. The standalone harness does not measure the playlist handoff.

Across 28 complete live windows (frames 33–928), `hf_render_trails` averaged 25.003 ms per frame. Its highest window mean was 44.475 ms in frames 193–224, where mean render was 45.012 ms.

README cells: peak 🟢 53.040, spilled 🟢 0/945 (0.00%).

README setup frame 1: 0.688 ms.

## Phase-by-phase readout

Each draw records a point on every fiber. The first 40 draws fill the trails. Counter trees show per-frame time, millions of cycles, percentage of root wall cycles and calls per frame. Child scopes are included in their parents.

### Live peak window (frames 801–832)

```
frame                      38.403 ms  23.0420 Mcyc  100.0%  ×1
  pov_preserve_half         0.137 ms   0.0822 Mcyc    0.4%  ×1
  hf_render_trails         37.865 ms  22.7193 Mcyc   98.6%  ×1
  hf_project_record         0.182 ms   0.1091 Mcyc    0.5%  ×1
  hf_advance_tumble         0.012 ms   0.0071 Mcyc    0.0%  ×1
  hf_timeline_step          0.081 ms   0.0487 Mcyc    0.2%  ×1
  canvas_clear              0.093 ms   0.0559 Mcyc    0.2%  ×1
  canvas_buffer_wait        0.001 ms   0.0003 Mcyc    0.0%  ×1
```

Wall time ranged from 12.127 to 53.040 ms and averaged 38.403 ms. Mean render time was 38.403 ms. The peak occurs with full trail histories.

### Highest mean for `hf_render_trails` (frames 193–224)

```
frame                      45.013 ms  27.0077 Mcyc  100.0%  ×1
  pov_preserve_half         0.139 ms   0.0837 Mcyc    0.3%  ×1
  hf_render_trails         44.475 ms  26.6852 Mcyc   98.8%  ×1
  hf_project_record         0.179 ms   0.1071 Mcyc    0.4%  ×1
  hf_advance_tumble         0.012 ms   0.0074 Mcyc    0.0%  ×1
  hf_timeline_step          0.083 ms   0.0496 Mcyc    0.2%  ×1
  canvas_clear              0.092 ms   0.0551 Mcyc    0.2%  ×1
  canvas_buffer_wait        0.001 ms   0.0003 Mcyc    0.0%  ×1
```

Wall time ranged from 31.823 to 52.254 ms and averaged 45.012 ms. Mean render time was 45.012 ms. The trail-render mean is 6.610 ms above the window that contains the single slowest frame.

### Per-pixel figures

The standard counters provide no coverage, cycles per blend or scan cycles per blended pixel. The nominal quadrant area includes untouched pixels.

## Column-ISR / DMA marshaling cost

The 28 complete live readouts cover 55.987316 s between ISR snapshots. The table gives calls per frame, per-call minimum, mean and maximum in microseconds, and share of elapsed time.

```
isr_wake          1151.81/frame   0.478 / 1.564 / 28.378 us   2.88%
  isr_pack         143.97/frame   4.535 / 6.160 / 14.780 us   1.42%
  isr_dma_submit   144.00/frame   0.600 / 0.939 / 13.345 us   0.22%
```

Packing took 6.162 µs per column and DMA submission took 0.939 µs, both inside the wake handler. The asynchronous 600-byte strobed transfer has a 230 µs wire budget at 24 MHz. The inclusive wake share leaves about 60.70 ms of foreground time per display window. The measured render times already include interrupt interference.

## Summary ranking

1. `hf_render_trails` averaged 25.003 ms per frame (97.96% of root wall cycles).
2. `hf_project_record` averaged 0.176 ms per frame (0.69%).
3. `pov_preserve_half` averaged 0.141 ms per frame (0.55%).

Over the 945 live frames shared with the previous shipping report, peak render rose from 51.487 to 53.040 ms (+1.553 ms) and mean render rose from 24.353 to 25.035 ms. Both captures met every deadline in that interval. The comparison includes firmware layout differences.

## Caveats

- The free-running cycle counter includes interrupts in the active scope. Nested scope costs overlap. DMA completion and other interrupts have no separate counters.
- A generic blend counter can inherit its first caller as a parent. No extra per-pixel probes were enabled.
- These measurements use standalone selective-O3 firmware and one segment.

## Harness

`targets/Profile/Profile.ino` records frame and interrupt telemetry. Use the locked wrapper from Setup at the recorded commit. Run `python tools/parse_profile.py <log> validate` on the untouched capture before applying the nominal frame cutoff.
