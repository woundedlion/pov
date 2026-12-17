# ForkFest on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

Point-in-time capture of shared ITCM point projection and splat emission. This replaces the December 16 shipping snapshot.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM3 at 600 MHz with live flywheel and DMA interrupts |
| Image | `profile`, GCC 15.2.1, newlib-nano, `-Os` with selective `-O3` |
| Driver | `POVSegmented<288, 4, 480>`, segment 0 master |
| Effect | ForkFest, 288×144, single-entry playlist, clean source `2482215961fe1127db66aa2dbe6a8effff6aaefc` |
| Method | `HS_PROFILE`, 64 frames per readout, 64 s acquisition, default epoch and authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM3 bash tools/profile_one.sh ForkFest profile 64 64` |

Raw capture `build/prof/shared-point-route-1217/forkfest-retry-ship.log`. Raw log mtime 2026-12-17 09:23, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `e3e05b6d7445b72c79a00b36fa57b4144c4d642cd4e52ad33ace050cd184ac17` |
| Profile ELF | `48d827fe753a911b1e6d5075cf95891b1ed33f689163671fe501708772234372` |
| Phantasm ELF | `6ae0ce0bb2731501987cea45885b84ecf4ef82e650e9d9f82466fcb052546b31` |

Profile image size in bytes · `FLASH: code:233048, data:158176, headers:9160, free:1631232 / RAM1: variables:313952, code:42536, padding:23000, free:144800 / RAM2: variables:520064, free:4224`.

Shipping Phantasm image size in bytes · `FLASH: code:1326456, data:450832, headers:8552, free:245776 / RAM1: variables:313760, code:181256, padding:15352, free:13920 / RAM2: variables:520064, free:4224`.

**Clock check.** In frames 449–512, the root measured 1,029,965,839 cycles at 600 MHz against a wall sum of 1,716,612 µs. The absolute difference was 1.32 ppm.

## Frame cadence

**Live peak 40.431 ms at frame 871**. Render averaged 23.780 ms across 944 confirmed live draws. 0 exceeded the 62.5 ms display window. The driver draws one 10,368-pixel quadrant. Render time excludes the display synchronization wait.

Setup frame 1 took 1.342 ms to render and 1.344 ms of wall time. It ran before publication and is excluded from live statistics.

The authored slot lasts **60 s**. The ISR snapshots bracketing its end occurred at 56.396003 s and 60.395074 s. Summing intervening draw wall times bounds frame completion, allowing one microsecond of rounding per draw.

- Confirmed live frames 2–945 determine live statistics.
- Frames 946–960 have uncertain membership. Their peak was 37.910 ms with 0 spills. Including those draws leaves the peak and spill count unchanged.
- 41 further raw draws fall after the slot. The standalone capture measures one effect instance.

README cells: peak 🟢 40.431, spilled 🟢 0/944 (0.00%).

README setup frame 1: 1.342 ms.

## Phase-by-phase readout

Counter trees give average per-frame time, cycles, share of root wall cycles, and calls. Each parent includes its child scopes.

### Live peak window (frames 833–896)

```
frame                      24.648 ms 14.7889 Mcyc 100.0% ×1
  pov_preserve_half         0.137 ms  0.0824 Mcyc   0.6% ×1
  ff_render                13.194 ms  7.9162 Mcyc  53.5% ×1
  ff_advance               11.147 ms  6.6884 Mcyc  45.2% ×1
  canvas_clear              0.099 ms  0.0594 Mcyc   0.4% ×1
  canvas_buffer_wait        0.002 ms  0.0013 Mcyc   0.0% ×1
```

Render ranged from 14.623 to 40.431 ms and averaged 24.646 ms. `ff_render` averaged 13.194 ms per draw.

### Highest scope mean (frames 449–512)

```
frame                      26.822 ms 16.0932 Mcyc 100.0% ×1
  pov_preserve_half         0.138 ms  0.0830 Mcyc   0.5% ×1
  ff_render                15.008 ms  9.0048 Mcyc  56.0% ×1
  ff_advance               11.507 ms  6.9042 Mcyc  42.9% ×1
  canvas_clear              0.099 ms  0.0594 Mcyc   0.4% ×1
  canvas_buffer_wait        0.002 ms  0.0013 Mcyc   0.0% ×1
```

Render ranged from 15.042 to 36.193 ms and averaged 26.820 ms. `ff_render` averaged 15.008 ms per draw.

### Per-pixel figures

The capture records draw and interrupt timing. It has no per-pixel blend probe, so coverage and cycles per blend are unavailable.

## Column-ISR / DMA marshaling cost

The 13 complete live readouts cover 52.003205 s between ISR snapshots. Each row gives calls per frame, per-call minimum, mean and maximum, and the share of elapsed time.

```
isr_wake            1152.14/frame  0.476 / 1.501 / 26.451 us   2.77%
  isr_pack           144.01/frame  4.535 / 5.446 / 14.506 us   1.25%
  isr_dma_submit     144.01/frame  0.603 / 0.947 / 12.843 us   0.22%
```

The inclusive wake share leaves 60.77 ms of foreground time per display window. Packing and submission run inside the wake handler. Render timings already include interrupt interference. DMA completion has no separate counter.

## Summary ranking

Largest measured stages over frames 65–896. Nested counters overlap.

1. `ff_render` averaged 12.776 ms per frame (53.00% of wall cycles).
2. `ff_advance` averaged 11.024 ms per frame (45.73% of wall cycles).
3. `pov_preserve_half` averaged 0.138 ms per frame (0.57% of wall cycles).
4. `canvas_clear` averaged 0.099 ms per frame (0.41% of wall cycles).

## Caveats

- The cycle counter runs during interrupts. The scope tree includes the measured work inside each parent.
- Generic blend counts can appear under the scope that first registered them. This capture used standard counters.
- The profile isolates one effect on one segment under the shipping selective-O3 flags. Historical global-O3 rows cover their own source revisions and workloads.

## Harness

`targets/Profile/Profile.ino` records frame and ISR telemetry. The locked wrapper in Setup builds and verifies the firmware on the named board. Use `python tools/parse_profile.py <log> validate` before applying the authored slot cutoff.
