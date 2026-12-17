# Galaxies on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

Point-in-time capture of shared ITCM point projection and splat emission. This replaces the December 16 shipping snapshot.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM4 at 600 MHz with live flywheel and DMA interrupts |
| Image | `profile`, GCC 15.2.1, newlib-nano, `-Os` with selective `-O3` |
| Driver | `POVSegmented<288, 4, 480>`, segment 0 master |
| Effect | Galaxies, 288×144, single-entry playlist, clean source `2482215961fe1127db66aa2dbe6a8effff6aaefc` |
| Method | `HS_PROFILE`, 16 frames per readout, 64 s acquisition, default epoch and authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM4 bash tools/profile_one.sh Galaxies profile 64 16` |

Raw capture `build/prof/shared-point-route-1217/galaxies-ship.log`. Raw log mtime 2026-12-17 09:17, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `61c882e88bf8c57627c5c91ff311f4c2b91052fe12e97f011e8024821015d2ce` |
| Profile ELF | `fb3a72fc3effee2a673d0c4922fa41772b209304754f872fecc36da32e603a27` |
| Phantasm ELF | `6ae0ce0bb2731501987cea45885b84ecf4ef82e650e9d9f82466fcb052546b31` |

Profile image size in bytes · `FLASH: code:86272, data:149620, headers:8844, free:1786880 / RAM1: variables:313984, code:24696, padding:8072, free:177536 / RAM2: variables:520064, free:4224`.

Shipping Phantasm image size in bytes · `FLASH: code:1326456, data:450832, headers:8552, free:245776 / RAM1: variables:313760, code:181256, padding:15352, free:13920 / RAM2: variables:520064, free:4224`.

**Clock check.** In frames 865–880, the root measured 411,046,692 cycles at 600 MHz against a wall sum of 685,078 µs. The absolute difference was 0.26 ppm.

## Frame cadence

**Live peak 43.458 ms at frame 879**. Render averaged 24.636 ms across 949 confirmed live draws. 0 exceeded the 62.5 ms display window. The driver draws one 10,368-pixel quadrant. Render time excludes the display synchronization wait.

Setup frame 1 took 1.387 ms to render and 1.390 ms of wall time. It ran before publication and is excluded from live statistics.

The authored slot lasts **60 s**. The ISR snapshots bracketing its end occurred at 59.415284 s and 60.415412 s. Summing intervening draw wall times bounds frame completion, allowing one microsecond of rounding per draw.

- Confirmed live frames 2–950 determine live statistics.
- Frames 951–957 have uncertain membership. Their peak was 43.090 ms with 0 spills. Including those draws leaves the peak and spill count unchanged.
- 43 further raw draws fall after the slot. The standalone capture measures one effect instance.

README cells: peak 🟢 43.458, spilled 🟢 0/949 (0.00%).

README setup frame 1: 1.387 ms.

## Phase-by-phase readout

Counter trees give average per-frame time, cycles, share of root wall cycles, and calls. Each parent includes its child scopes.

### Live peak window (frames 865–880)

```
frame                      42.817 ms 25.6904 Mcyc 100.0% ×1
  pov_preserve_half         0.145 ms  0.0871 Mcyc   0.3% ×1
  gx_draw_particles        15.515 ms  9.3088 Mcyc  36.2% ×1
  gx_particle_step         26.973 ms 16.1841 Mcyc  63.0% ×1
  gx_timeline_step          0.056 ms  0.0335 Mcyc   0.1% ×1
  canvas_clear              0.091 ms  0.0544 Mcyc   0.2% ×1
  canvas_buffer_wait        0.001 ms  0.0007 Mcyc   0.0% ×1
```

Render ranged from 42.248 to 43.458 ms and averaged 42.816 ms. `gx_particle_step` averaged 26.973 ms per draw.

### Mid-show draw (frames 481–496)

```
frame                      25.724 ms 15.4346 Mcyc 100.0% ×1
  pov_preserve_half         0.144 ms  0.0867 Mcyc   0.6% ×1
  gx_draw_particles         8.864 ms  5.3186 Mcyc  34.5% ×1
  gx_particle_step         16.549 ms  9.9296 Mcyc  64.3% ×1
  gx_timeline_step          0.046 ms  0.0277 Mcyc   0.2% ×1
  canvas_clear              0.089 ms  0.0535 Mcyc   0.3% ×1
  canvas_buffer_wait        0.002 ms  0.0009 Mcyc   0.0% ×1
```

Render ranged from 24.723 to 27.032 ms and averaged 25.723 ms. `gx_particle_step` averaged 16.549 ms per draw.

### Per-pixel figures

The capture records draw and interrupt timing. It has no per-pixel blend probe, so coverage and cycles per blend are unavailable.

## Column-ISR / DMA marshaling cost

The 58 complete live readouts cover 58.039631 s between ISR snapshots. Each row gives calls per frame, per-call minimum, mean and maximum, and the share of elapsed time.

```
isr_wake            1152.86/frame  0.500 / 1.526 / 27.078 us   2.81%
  isr_pack           144.10/frame  4.535 / 5.829 / 9.605 us   1.34%
  isr_dma_submit     144.10/frame  0.580 / 0.931 / 10.463 us   0.21%
```

The inclusive wake share leaves 60.74 ms of foreground time per display window. Packing and submission run inside the wake handler. Render timings already include interrupt interference. DMA completion has no separate counter.

## Summary ranking

Largest measured stages over frames 17–944. Nested counters overlap.

1. `gx_particle_step` averaged 15.884 ms per frame (63.79% of wall cycles).
2. `gx_draw_particles` averaged 8.699 ms per frame (34.94% of wall cycles).
3. `pov_preserve_half` averaged 0.145 ms per frame (0.58% of wall cycles).
4. `canvas_clear` averaged 0.090 ms per frame (0.36% of wall cycles).

## Caveats

- The cycle counter runs during interrupts. The scope tree includes the measured work inside each parent.
- Generic blend counts can appear under the scope that first registered them. This capture used standard counters.
- The profile isolates one effect on one segment under the shipping selective-O3 flags. Historical global-O3 rows cover their own source revisions and workloads.

## Harness

`targets/Profile/Profile.ino` records frame and ISR telemetry. The locked wrapper in Setup builds and verifies the firmware on the named board. Use `python tools/parse_profile.py <log> validate` before applying the authored slot cutoff.
