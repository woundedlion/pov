# MindSplatter on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

Point-in-time capture of shared ITCM point projection and splat emission. This replaces the December 16 shipping snapshot.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM4 at 600 MHz with live flywheel and DMA interrupts |
| Image | `profile`, GCC 15.2.1, newlib-nano, `-Os` with selective `-O3` |
| Driver | `POVSegmented<288, 4, 480>`, segment 0 master |
| Effect | MindSplatter, 288×144, single-entry playlist, clean source `2482215961fe1127db66aa2dbe6a8effff6aaefc` |
| Method | `HS_PROFILE`, 16 frames per readout, 85 s acquisition, default epoch and authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM4 bash tools/profile_one.sh MindSplatter profile 85 16` |

Raw capture `build/prof/shared-point-route-1217/mindsplatter-ship.log`. Raw log mtime 2026-12-17 09:21, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `e4d770bf71e74236b8672fa61bebfcdf058956da1712b062b125508b664fce14` |
| Profile ELF | `e9aa0dfdad1bcae86f4f391f6d026ac153ab83fb1ffebb2d03bb7275fd629d29` |
| Phantasm ELF | `6ae0ce0bb2731501987cea45885b84ecf4ef82e650e9d9f82466fcb052546b31` |

Profile image size in bytes · `FLASH: code:151472, data:201928, headers:9088, free:1669128 / RAM1: variables:314016, code:41400, padding:24136, free:144736 / RAM2: variables:520064, free:4224`.

Shipping Phantasm image size in bytes · `FLASH: code:1326456, data:450832, headers:8552, free:245776 / RAM1: variables:313760, code:181256, padding:15352, free:13920 / RAM2: variables:520064, free:4224`.

**Clock check.** In frames 993–1,008, the root measured 424,813,812 cycles at 600 MHz against a wall sum of 708,024 µs. The absolute difference was 1.38 ppm.

## Frame cadence

**Live peak 50.131 ms at frame 1,003** during Preset 7. Render averaged 23.135 ms across 1,264 confirmed live draws. 0 exceeded the 62.5 ms display window. The driver draws one 10,368-pixel quadrant. Render time excludes the display synchronization wait.

Setup frame 1 took 0.645 ms to render and 0.645 ms of wall time. It ran before publication and is excluded from live statistics.

The authored slot lasts **80 s**. The ISR snapshots bracketing its end occurred at 79.397668 s and 80.400179 s. Summing intervening draw wall times bounds frame completion, allowing one microsecond of rounding per draw.

- Confirmed live frames 2–1,265 determine live statistics.
- Frames 1,266–1,280 have uncertain membership. Their peak was 28.952 ms with 0 spills. Including those draws leaves the peak and spill count unchanged.
- 57 further raw draws fall after the slot. The standalone capture measures one effect instance.

README cells: peak 🟢 50.131 (8), spilled 🟢 0/1264 (0.00%).

README setup frame 1: 0.645 ms.

## Phase-by-phase readout

Counter trees give average per-frame time, cycles, share of root wall cycles, and calls. Each parent includes its child scopes.

### Live peak window (frames 993–1,008)

```
frame                      44.251 ms 26.5509 Mcyc 100.0% ×1
  pov_preserve_half         0.138 ms  0.0827 Mcyc   0.3% ×1
  msp_draw_particles       40.870 ms 24.5220 Mcyc  92.4% ×1
  msp_particle_step         2.938 ms  1.7630 Mcyc   6.6% ×1
  msp_timeline_step         0.140 ms  0.0841 Mcyc   0.3% ×1
  canvas_clear              0.091 ms  0.0544 Mcyc   0.2% ×1
  canvas_buffer_wait        0.001 ms  0.0006 Mcyc   0.0% ×1
```

Render ranged from 39.778 to 50.131 ms and averaged 44.251 ms. `msp_draw_particles` averaged 40.870 ms per draw.

### Highest render mean during a departure (frames 961–976)

```
frame                      35.480 ms 21.2883 Mcyc 100.0% ×1
  pov_preserve_half         0.138 ms  0.0830 Mcyc   0.4% ×1
  msp_draw_particles       27.303 ms 16.3821 Mcyc  77.0% ×1
  msp_particle_step         7.747 ms  4.6479 Mcyc  21.8% ×1
  msp_timeline_step         0.147 ms  0.0884 Mcyc   0.4% ×1
  canvas_clear              0.090 ms  0.0539 Mcyc   0.3% ×1
  canvas_buffer_wait        0.001 ms  0.0006 Mcyc   0.0% ×1
```

Render ranged from 32.696 to 38.016 ms and averaged 35.480 ms. `msp_draw_particles` averaged 27.303 ms per draw.

### Per-preset table

The table uses complete windows contained within each hold for scope and render means. Each hold peak includes all confirmed hold draws. Each departure peak covers its 48-frame blend, and the spill column combines the hold and its following departure.

| # | Preset | Complete hold frames (windows) | Scope ms | Render ms | Hold peak ms (frame) | Departure peak ms (frame) | Spilled |
|---|---|---:|---:|---:|---:|---:|---:|
| 6 | Preset 6 | 849–944 (6) | 29.360 | 36.453 | 45.682 (928) | 45.884 (1,001) | 0/159 |
| 7 | Preset 7 | 1,009–1,104 (6) | 24.806 | 27.501 | 50.131 (1,003) | 29.127 (1,128) | 0/159 |
| 4 | Preset 4 | 529–624 (6) | 22.382 | 25.315 | 47.017 (619) | 28.645 (639) | 0/159 |
| 8 | Preset 8 | 1,169–1,264 (6) | 20.998 | 23.441 | 28.098 (1,245) | Outside slot | 0/104 |
| 3 | Preset 3 | 369–464 (6) | 19.431 | 21.817 | 25.970 (369) | 34.801 (525) | 0/159 |
| 2 | Preset 2 | 209–304 (6) | 17.608 | 20.170 | 37.627 (213) | 28.284 (331) | 0/159 |
| 5 | Preset 5 | 689–784 (6) | 13.223 | 14.920 | 20.064 (794) | 29.979 (842) | 0/159 |
| 1 | Preset 1 | 17–144 (8) | 8.269 | 9.784 | 20.259 (151) | 46.779 (198) | 0/206 |

### Per-pixel figures

The capture records draw and interrupt timing. It has no per-pixel blend probe, so coverage and cycles per blend are unavailable.

## Column-ISR / DMA marshaling cost

The 78 complete live readouts cover 78.022298 s between ISR snapshots. Each row gives calls per frame, per-call minimum, mean and maximum, and the share of elapsed time.

```
isr_wake            1152.40/frame  0.485 / 1.550 / 26.945 us   2.86%
  isr_pack           144.04/frame  4.535 / 6.116 / 15.525 us   1.41%
  isr_dma_submit     144.04/frame  0.591 / 0.938 / 13.426 us   0.22%
```

The inclusive wake share leaves 60.71 ms of foreground time per display window. Packing and submission run inside the wake handler. Render timings already include interrupt interference. DMA completion has no separate counter.

## Summary ranking

Largest measured stages over frames 17–1,264. Nested counters overlap.

1. `msp_draw_particles` averaged 20.455 ms per frame (87.42% of wall cycles).
2. `msp_particle_step` averaged 2.521 ms per frame (10.77% of wall cycles).
3. `pov_preserve_half` averaged 0.138 ms per frame (0.59% of wall cycles).
4. `msp_timeline_step` averaged 0.120 ms per frame (0.51% of wall cycles).

## Caveats

- The cycle counter runs during interrupts. The scope tree includes the measured work inside each parent.
- Generic blend counts can appear under the scope that first registered them. This capture used standard counters.
- The profile isolates one effect on one segment under the shipping selective-O3 flags. Historical global-O3 rows cover their own source revisions and workloads.

## Harness

`targets/Profile/Profile.ino` records frame and ISR telemetry. The locked wrapper in Setup builds and verifies the firmware on the named board. Use `python tools/parse_profile.py <log> validate` before applying the authored slot cutoff.
