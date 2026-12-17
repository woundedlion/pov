# Fishbowl on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

Point-in-time capture of shared ITCM point projection and splat emission. This replaces the December 16 shipping snapshot.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM3 at 600 MHz with live flywheel and DMA interrupts |
| Image | `profile`, GCC 15.2.1, newlib-nano, `-Os` with selective `-O3` |
| Driver | `POVSegmented<288, 4, 480>`, segment 0 master |
| Effect | Fishbowl, 288×144, single-entry playlist, clean source `2482215961fe1127db66aa2dbe6a8effff6aaefc` |
| Method | `HS_PROFILE`, 32 frames per readout, 64 s acquisition, default epoch and authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM3 bash tools/profile_one.sh Fishbowl profile 64 32` |

Raw capture `build/prof/shared-point-route-1217/fishbowl-ship.log`. Raw log mtime 2026-12-17 09:18, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `9c49e08c2120b9bf13f27388f9018667761edfaefcde7dbcee14028db6f084f2` |
| Profile ELF | `37fbf64708dda1f86decbc637d8f839769baa0e1b37fb71c838ed220b9077760` |
| Phantasm ELF | `6ae0ce0bb2731501987cea45885b84ecf4ef82e650e9d9f82466fcb052546b31` |

Profile image size in bytes · `FLASH: code:141360, data:148676, headers:8972, free:1732608 / RAM1: variables:314080, code:42040, padding:23496, free:144672 / RAM2: variables:520064, free:4224`.

Shipping Phantasm image size in bytes · `FLASH: code:1326456, data:450832, headers:8552, free:245776 / RAM1: variables:313760, code:181256, padding:15352, free:13920 / RAM2: variables:520064, free:4224`.

**Clock check.** In frames 481–512, the root measured 441,546,390 cycles at 600 MHz against a wall sum of 735,911 µs. The absolute difference was 0.48 ppm.

## Frame cadence

**Live peak 27.782 ms at frame 215**. Render averaged 21.815 ms across 942 confirmed live draws. 0 exceeded the 62.5 ms display window. The driver draws one 10,368-pixel quadrant. Render time excludes the display synchronization wait.

Setup frame 1 took 1.558 ms to render and 1.559 ms of wall time. It ran before publication and is excluded from live statistics.

The authored slot lasts **60 s**. The ISR snapshots bracketing its end occurred at 58.395232 s and 60.395356 s. Summing intervening draw wall times bounds frame completion, allowing one microsecond of rounding per draw.

- Confirmed live frames 2–943 determine live statistics.
- Frames 944–960 have uncertain membership. Their peak was 25.300 ms with 0 spills. Including those draws leaves the peak and spill count unchanged.
- 41 further raw draws fall after the slot. The standalone capture measures one effect instance.

README cells: peak 🟢 27.782, spilled 🟢 0/942 (0.00%).

README setup frame 1: 1.558 ms.

## Phase-by-phase readout

Counter trees give average per-frame time, cycles, share of root wall cycles, and calls. Each parent includes its child scopes.

### Live peak window (frames 193–224)

```
frame                      24.410 ms 14.6457 Mcyc 100.0% ×1
  pov_preserve_half         0.140 ms  0.0838 Mcyc   0.6% ×1
  fish_multiline_draw      10.565 ms  6.3390 Mcyc  43.3% ×1
  fish_build_vertices      12.718 ms  7.6310 Mcyc  52.1% ×1
  fish_noise_prepare        0.011 ms  0.0066 Mcyc   0.0% ×1
  fish_timeline_step        0.221 ms  0.1329 Mcyc   0.9% ×1
    animation_noise_clock   0.000 ms  0.0001 Mcyc   0.0% ×1
  canvas_clear              0.091 ms  0.0546 Mcyc   0.4% ×1
  canvas_buffer_wait        0.003 ms  0.0017 Mcyc   0.0% ×1
```

Render ranged from 21.985 to 27.782 ms and averaged 24.408 ms. `fish_build_vertices` averaged 12.718 ms per draw.

### Highest scope mean (frames 481–512)

```
frame                      22.997 ms 13.7983 Mcyc 100.0% ×1
  pov_preserve_half         0.139 ms  0.0836 Mcyc   0.6% ×1
  fish_multiline_draw       9.121 ms  5.4727 Mcyc  39.7% ×1
  fish_build_vertices      12.767 ms  7.6600 Mcyc  55.5% ×1
  fish_noise_prepare        0.011 ms  0.0067 Mcyc   0.0% ×1
  fish_timeline_step        0.211 ms  0.1266 Mcyc   0.9% ×1
    animation_noise_clock   0.000 ms  0.0001 Mcyc   0.0% ×1
  canvas_clear              0.089 ms  0.0537 Mcyc   0.4% ×1
  canvas_buffer_wait        0.003 ms  0.0016 Mcyc   0.0% ×1
```

Render ranged from 21.548 to 24.122 ms and averaged 22.995 ms. `fish_build_vertices` averaged 12.767 ms per draw.

### Per-pixel figures

The capture records draw and interrupt timing. It has no per-pixel blend probe, so coverage and cycles per blend are unavailable.

## Column-ISR / DMA marshaling cost

The 28 complete live readouts cover 56.013869 s between ISR snapshots. Each row gives calls per frame, per-call minimum, mean and maximum, and the share of elapsed time.

```
isr_wake            1152.36/frame  0.490 / 1.451 / 27.070 us   2.68%
  isr_pack           144.04/frame  4.535 / 5.213 / 19.080 us   1.20%
  isr_dma_submit     144.04/frame  0.591 / 0.942 / 12.128 us   0.22%
```

The inclusive wake share leaves 60.83 ms of foreground time per display window. Packing and submission run inside the wake handler. Render timings already include interrupt interference. DMA completion has no separate counter.

## Summary ranking

Largest measured stages over frames 33–928. Nested counters overlap.

1. `fish_build_vertices` averaged 12.325 ms per frame (55.04% of wall cycles).
2. `fish_multiline_draw` averaged 8.962 ms per frame (40.02% of wall cycles).
3. `fish_timeline_step` averaged 0.218 ms per frame (0.97% of wall cycles).
4. `pov_preserve_half` averaged 0.141 ms per frame (0.63% of wall cycles).

## Caveats

- The cycle counter runs during interrupts. The scope tree includes the measured work inside each parent.
- Generic blend counts can appear under the scope that first registered them. This capture used standard counters.
- The profile isolates one effect on one segment under the shipping selective-O3 flags. Historical global-O3 rows cover their own source revisions and workloads.

## Harness

`targets/Profile/Profile.ino` records frame and ISR telemetry. The locked wrapper in Setup builds and verifies the firmware on the named board. Use `python tools/parse_profile.py <log> validate` before applying the authored slot cutoff.
