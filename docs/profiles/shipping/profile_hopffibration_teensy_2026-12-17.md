# HopfFibration on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

Point-in-time capture of shared ITCM point projection and splat emission. This replaces the December 16 shipping snapshot.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM4 at 600 MHz with live flywheel and DMA interrupts |
| Image | `profile`, GCC 15.2.1, newlib-nano, `-Os` with selective `-O3` |
| Driver | `POVSegmented<288, 4, 480>`, segment 0 master |
| Effect | HopfFibration, 288×144, single-entry playlist, clean source `2482215961fe1127db66aa2dbe6a8effff6aaefc` |
| Method | `HS_PROFILE`, 32 frames per readout, 64 s acquisition, default epoch and authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM4 bash tools/profile_one.sh HopfFibration profile 64 32` |

Raw capture `build/prof/shared-point-route-1217/hopffibration-ship.log`. Raw log mtime 2026-12-17 09:19, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `f8a7e2c405fa990ead1f8891fa1355377d62145bdd1dbeb109dcf64cdcba754b` |
| Profile ELF | `a3ed8bcb6ea76911a5e2c125e80f620740aad30ecf02946e66a361d50cf64832` |
| Phantasm ELF | `6ae0ce0bb2731501987cea45885b84ecf4ef82e650e9d9f82466fcb052546b31` |

Profile image size in bytes · `FLASH: code:131704, data:145976, headers:9040, free:1744896 / RAM1: variables:312992, code:35528, padding:30008, free:145760 / RAM2: variables:520064, free:4224`.

Shipping Phantasm image size in bytes · `FLASH: code:1326456, data:450832, headers:8552, free:245776 / RAM1: variables:313760, code:181256, padding:15352, free:13920 / RAM2: variables:520064, free:4224`.

**Clock check.** In frames 193–224, the root measured 849,703,643 cycles at 600 MHz against a wall sum of 1,416,167 µs. The absolute difference was 4.05 ppm.

## Frame cadence

**Live peak 52.365 ms at frame 822**. Render averaged 24.769 ms across 945 confirmed live draws. 0 exceeded the 62.5 ms display window. The driver draws one 10,368-pixel quadrant. Render time excludes the display synchronization wait.

Setup frame 1 took 0.697 ms to render and 0.697 ms of wall time. It ran before publication and is excluded from live statistics.

The authored slot lasts **60 s**. The ISR snapshots bracketing its end occurred at 58.383635 s and 60.397409 s. Summing intervening draw wall times bounds frame completion, allowing one microsecond of rounding per draw.

- Confirmed live frames 2–946 determine live statistics.
- Frames 947–960 have uncertain membership. Their peak was 38.775 ms with 0 spills. Including those draws leaves the peak and spill count unchanged.
- 41 further raw draws fall after the slot. The standalone capture measures one effect instance.

README cells: peak 🟢 52.365, spilled 🟢 0/945 (0.00%).

README setup frame 1: 0.697 ms.

## Phase-by-phase readout

Counter trees give average per-frame time, cycles, share of root wall cycles, and calls. Each parent includes its child scopes.

### Live peak window (frames 801–832)

```
frame                      37.768 ms 22.6606 Mcyc 100.0% ×1
  pov_preserve_half         0.139 ms  0.0833 Mcyc   0.4% ×1
  hf_render_trails         37.242 ms 22.3451 Mcyc  98.6% ×1
  hf_project_record         0.186 ms  0.1115 Mcyc   0.5% ×1
  hf_advance_tumble         0.010 ms  0.0060 Mcyc   0.0% ×1
  hf_timeline_step          0.070 ms  0.0420 Mcyc   0.2% ×1
  canvas_clear              0.094 ms  0.0567 Mcyc   0.3% ×1
  canvas_buffer_wait        0.001 ms  0.0008 Mcyc   0.0% ×1
```

Render ranged from 11.785 to 52.365 ms and averaged 37.766 ms. `hf_render_trails` averaged 37.242 ms per draw.

### Highest scope mean (frames 193–224)

```
frame                      44.255 ms 26.5532 Mcyc 100.0% ×1
  pov_preserve_half         0.139 ms  0.0832 Mcyc   0.3% ×1
  hf_render_trails         43.728 ms 26.2365 Mcyc  98.8% ×1
  hf_project_record         0.189 ms  0.1135 Mcyc   0.4% ×1
  hf_advance_tumble         0.010 ms  0.0059 Mcyc   0.0% ×1
  hf_timeline_step          0.070 ms  0.0418 Mcyc   0.2% ×1
  canvas_clear              0.095 ms  0.0568 Mcyc   0.2% ×1
  canvas_buffer_wait        0.001 ms  0.0008 Mcyc   0.0% ×1
```

Render ranged from 31.063 to 51.569 ms and averaged 44.254 ms. `hf_render_trails` averaged 43.728 ms per draw.

### Per-pixel figures

The capture records draw and interrupt timing. It has no per-pixel blend probe, so coverage and cycles per blend are unavailable.

## Column-ISR / DMA marshaling cost

The 28 complete live readouts cover 55.987114 s between ISR snapshots. Each row gives calls per frame, per-call minimum, mean and maximum, and the share of elapsed time.

```
isr_wake            1151.81/frame  0.565 / 1.579 / 27.571 us   2.91%
  isr_pack           143.97/frame  4.535 / 6.157 / 10.121 us   1.42%
  isr_dma_submit     143.97/frame  0.588 / 0.939 / 9.651 us   0.22%
```

The inclusive wake share leaves 60.68 ms of foreground time per display window. Packing and submission run inside the wake handler. Render timings already include interrupt interference. DMA completion has no separate counter.

## Summary ranking

Largest measured stages over frames 33–928. Nested counters overlap.

1. `hf_render_trails` averaged 24.745 ms per frame (97.99% of wall cycles).
2. `hf_project_record` averaged 0.175 ms per frame (0.69% of wall cycles).
3. `pov_preserve_half` averaged 0.141 ms per frame (0.56% of wall cycles).
4. `canvas_clear` averaged 0.093 ms per frame (0.37% of wall cycles).

## Caveats

- The cycle counter runs during interrupts. The scope tree includes the measured work inside each parent.
- Generic blend counts can appear under the scope that first registered them. This capture used standard counters.
- The profile isolates one effect on one segment under the shipping selective-O3 flags. Historical global-O3 rows cover their own source revisions and workloads.

## Harness

`targets/Profile/Profile.ino` records frame and ISR telemetry. The locked wrapper in Setup builds and verifies the firmware on the named board. Use `python tools/parse_profile.py <log> validate` before applying the authored slot cutoff.
