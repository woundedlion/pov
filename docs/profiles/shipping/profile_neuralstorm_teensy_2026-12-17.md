# NeuralStorm on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

Point-in-time capture of shared ITCM point projection and splat emission. This replaces the December 16 shipping snapshot. Every preset uses 3,603 walkers, Noise Strength 0.1 and Noise Frequency 32. Strands use the full interpolated `BakedPalette` and `DriftModifier`.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM3 at 600 MHz with live flywheel and DMA interrupts |
| Image | `profile`, GCC 15.2.1, newlib-nano, `-Os` with selective `-O3` |
| Driver | `POVSegmented<288, 4, 480>`, segment 0 master |
| Effect | NeuralStorm, 288×144, single-entry playlist, clean source `2482215961fe1127db66aa2dbe6a8effff6aaefc` |
| Method | `HS_PROFILE`, 16 frames per readout, 76 s acquisition, default epoch and authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM3 bash tools/profile_one.sh NeuralStorm profile 76 16` |

Raw capture `build/prof/shared-point-route-1217/neuralstorm-ship.log`. Raw log mtime 2026-12-17 09:17, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `cd56b460e3e679d1594aa143c596cf27af05b13b5591765492aed577aa5f9fa2` |
| Profile ELF | `dedb013c8577cd801779235c62fde395224928efd0b17320f055a644c810917e` |
| Phantasm ELF | `6ae0ce0bb2731501987cea45885b84ecf4ef82e650e9d9f82466fcb052546b31` |

Profile image size in bytes · `FLASH: code:72280, data:251960, headers:8560, free:1698816 / RAM1: variables:314208, code:20792, padding:11976, free:177312 / RAM2: variables:520064, free:4224`.

Shipping Phantasm image size in bytes · `FLASH: code:1326456, data:450832, headers:8552, free:245776 / RAM1: variables:313760, code:181256, padding:15352, free:13920 / RAM2: variables:520064, free:4224`.

**Clock check.** In frames 417–432, the root measured 319,642,444 cycles at 600 MHz against a wall sum of 532,737 µs. The absolute difference was 0.76 ppm.

## Frame cadence

**Live peak 37.236 ms at frame 435** during Synapse. Render averaged 29.448 ms across 1,136 confirmed live draws. 0 exceeded the 62.5 ms display window. The driver draws one 10,368-pixel quadrant. Render time excludes the display synchronization wait.

Setup frame 1 took 23.197 ms to render and 23.199 ms of wall time. It ran before publication and is excluded from live statistics.

The authored slot lasts **72 s**. The ISR snapshots bracketing its end occurred at 71.405877 s and 72.402737 s. Summing intervening draw wall times bounds frame completion, allowing one microsecond of rounding per draw.

- Confirmed live frames 2–1,137 determine live statistics.
- Frames 1,138–1,152 have uncertain membership. Their peak was 31.373 ms with 0 spills. Including those draws leaves the peak and spill count unchanged.
- 41 further raw draws fall after the slot. The standalone capture measures one effect instance.

README cells: peak 🟢 37.236 (4), spilled 🟢 0/1136 (0.00%).

README setup frame 1: 23.197 ms.

## Phase-by-phase readout

Counter trees give average per-frame time, cycles, share of root wall cycles, and calls. Each parent includes its child scopes.

### Live peak window (frames 433–448)

```
frame                      32.184 ms 19.3103 Mcyc 100.0% ×1
  pov_preserve_half         0.145 ms  0.0872 Mcyc   0.5% ×1
  ns_render                21.338 ms 12.8027 Mcyc  66.3% ×1
    ns_trails              20.707 ms 12.4245 Mcyc  64.3% ×1
  ns_advance               10.504 ms  6.3021 Mcyc  32.6% ×1
    ns_deposit              0.741 ms  0.4444 Mcyc   2.3% ×1
    ns_integrate            3.037 ms  1.8220 Mcyc   9.4% ×1
    ns_steer                5.860 ms  3.5161 Mcyc  18.2% ×1
    ns_population           0.002 ms  0.0012 Mcyc   0.0% ×1
    ns_field                0.822 ms  0.4931 Mcyc   2.6% ×1
  ns_timeline_step          0.065 ms  0.0389 Mcyc   0.2% ×1
  canvas_clear              0.096 ms  0.0574 Mcyc   0.3% ×1
  canvas_buffer_wait        0.002 ms  0.0012 Mcyc   0.0% ×1
```

Render ranged from 26.409 to 37.236 ms and averaged 32.182 ms. `ns_trails` averaged 20.707 ms per draw.

### Highest render mean during a departure (frames 545–560)

```
frame                      31.758 ms 19.0548 Mcyc 100.0% ×1
  pov_preserve_half         0.143 ms  0.0857 Mcyc   0.4% ×1
  ns_render                20.371 ms 12.2226 Mcyc  64.1% ×1
    ns_trails              19.747 ms 11.8482 Mcyc  62.2% ×1
  ns_advance               11.011 ms  6.6068 Mcyc  34.7% ×1
    ns_deposit              0.741 ms  0.4446 Mcyc   2.3% ×1
    ns_integrate            3.031 ms  1.8186 Mcyc   9.5% ×1
    ns_steer                5.852 ms  3.5114 Mcyc  18.4% ×1
    ns_population           0.002 ms  0.0014 Mcyc   0.0% ×1
    ns_field                1.343 ms  0.8058 Mcyc   4.2% ×1
  ns_timeline_step          0.099 ms  0.0592 Mcyc   0.3% ×1
  canvas_clear              0.095 ms  0.0568 Mcyc   0.3% ×1
  canvas_buffer_wait        0.002 ms  0.0011 Mcyc   0.0% ×1
```

Render ranged from 28.249 to 35.007 ms and averaged 31.756 ms. `ns_trails` averaged 19.747 ms per draw.

### Per-preset table

The table uses complete windows contained within each hold for scope and render means. Each hold peak includes all confirmed hold draws. Each departure peak covers its 64-frame blend, and the spill column combines the hold and its following departure.

| # | Preset | Complete hold frames (windows) | Scope ms | Render ms | Hold peak ms (frame) | Departure peak ms (frame) | Spilled |
|---|---|---:|---:|---:|---:|---:|---:|
| 2 | Synapse | 305–528 (14) | 18.768 | 30.408 | 37.236 (435) | 35.007 (550) | 0/303 |
| 1 | Neural Storm | 17–224 (13) | 18.512 | 30.249 | 33.936 (58) | 33.933 (301) | 0/302 |
| 4 | Bioluminescence | 913–1,136 (14) | 17.577 | 29.088 | 32.632 (917) | Outside slot | 0/228 |
| 3 | Mycelium | 609–832 (14) | 16.230 | 27.873 | 31.193 (756) | 31.209 (909) | 0/303 |

### Per-pixel figures

The capture records draw and interrupt timing. It has no per-pixel blend probe, so coverage and cycles per blend are unavailable.

## Column-ISR / DMA marshaling cost

The 70 complete live readouts cover 69.999516 s between ISR snapshots. Each row gives calls per frame, per-call minimum, mean and maximum, and the share of elapsed time.

```
isr_wake            1152.07/frame  0.478 / 1.596 / 27.131 us   2.94%
  isr_pack           144.00/frame  4.535 / 5.873 / 9.776 us   1.35%
  isr_dma_submit     144.00/frame  0.581 / 0.937 / 8.236 us   0.22%
```

The inclusive wake share leaves 60.66 ms of foreground time per display window. Packing and submission run inside the wake handler. Render timings already include interrupt interference. DMA completion has no separate counter.

## Summary ranking

Largest measured stages over frames 17–1,136. Nested counters overlap.

1. `ns_trails` averaged 17.798 ms per frame (60.44% of wall cycles).
2. `ns_steer` averaged 5.844 ms per frame (19.84% of wall cycles).
3. `ns_integrate` averaged 3.029 ms per frame (10.29% of wall cycles).
4. `ns_field` averaged 1.021 ms per frame (3.47% of wall cycles).

## Caveats

- The cycle counter runs during interrupts. The scope tree includes the measured work inside each parent.
- Generic blend counts can appear under the scope that first registered them. This capture used standard counters.
- The profile isolates one effect on one segment under the shipping selective-O3 flags. Historical global-O3 rows cover their own source revisions and workloads.

## Harness

`targets/Profile/Profile.ino` records frame and ISR telemetry. The locked wrapper in Setup builds and verifies the firmware on the named board. Use `python tools/parse_profile.py <log> validate` before applying the authored slot cutoff.
