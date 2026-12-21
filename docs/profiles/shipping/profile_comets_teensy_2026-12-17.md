# Comets on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

The shipping capture uses the authored Phantasm slot. It refreshes the earlier capture on this date.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz, COM3, serial 6362410 |
| Image | Shipping `profile`, GCC 15.2.1, newlib-nano, selective `-O3` on `-Os` |
| Driver | `POVSegmented<288, 4, 480>`, 288×144, segment 0 master, live flywheel and DMA interrupts |
| Source | Clean checkout at `f0b5654735a3842a1f811115eca120cf4c6bedce` |
| Method | DWT cycle counters, 16 draws per readout, 123 s capture, authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM3 bash tools/profile_one.sh Comets profile 123 16` |

Raw capture `build/prof/sweep-f0b565473/comets_ship.log`. Raw log mtime 2026-12-17 20:17, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `e693633a1e531191882ea376f508fca0c7ed71d546e3cec03a7cd8d38e25e8b0` |
| Profile ELF | `847308afa12bba7e41add5c40e525e99268df513ce9d218ef9e63907260bfebc` |
| Phantasm ELF | `78d544c8d56f3bd8176f0489aaca26c7b314fa89e607c8a76fead6b3b0cccbda` |

Profile image memory in bytes is `FLASH: code:85256, data:149576, headers:8880   free for files:1787904 / RAM1: variables:313984, code:27400, padding:5368   free for local variables:177536 / RAM2: variables:520064  free for malloc/new:4224`.

Phantasm image memory in bytes is `FLASH: code:1352424, data:455280, headers:8872   free for files:215040 / RAM1: variables:313760, code:186568, padding:10040   free for local variables:13920 / RAM2: variables:520064  free for malloc/new:4224`.

In frames 513–528, the root measured 219,684,074 cycles at 600 MHz against 366,140 µs of measured wall time. The difference was 0.34 ppm.

## Frame cadence

**Live peak 30.304 ms at frame 647** during preset 5. Render averaged 15.280 ms with 0 spills over 1,903 confirmed live draws. A half-revolution at 480 RPM gives a 62.5 ms display window. One display quadrant has 10,368 pixels. Render excludes the display synchronization wait.

Setup draw 1 took 0.839 ms to render and 0.840 ms wall time. Live statistics begin at frame 2.

The linked Phantasm image sets a 120 s slot (960 revolutions). The standalone harness ISR snapshots bracket that elapsed time at 119.390663 s and 120.387923 s from the initial snapshot. Draw wall times and their rounding bound the completed live frames to 2–1,904. The full playlist handoff was outside the standalone measurement. Frames 1,905–1,920 sit inside the completion uncertainty. They peaked at 16.355 ms and had 0 spills. The later acquisition tail is outside the report.

README cells: peak 🟢 30.304 (12), spilled 🟢 0/1903 (0.00%).

README setup frame 1: 0.839 ms.

## Phase-by-phase readout

Nested counter rows give per-draw means and their share of root cycles. Each parent includes its children. The tree lists repeated labels as separate counter instances. Scope means combine instances at the same depth.

### Peak complete live readout (frames 641–656)

```text
frame                             22.295 ms  13.3773 Mcyc 100.0% x1
  pov_preserve_half               137.70 us    82.62 kcyc   0.6% x1
  cm_draw_trail                   19.985 ms  11.9910 Mcyc  89.6% x1
  cm_wipe_rebake                   1.915 ms   1.1493 Mcyc   8.6% x1
  cm_timeline_step                141.74 us    85.05 kcyc   0.6% x1
  canvas_clear                     87.18 us    52.31 kcyc   0.4% x1
  canvas_buffer_wait                1.41 us     0.84 kcyc   0.0% x1
```

Wall min/mean/max was 12.597/22.295/30.305 ms.
Render peaked at 30.304 ms and averaged 22.295 ms.
The `cm_draw_trail` scope averaged 19.985 ms per draw.

### Readout crossing a preset change (frames 625–640)

```text
frame                             20.274 ms  12.1643 Mcyc 100.0% x1
  pov_preserve_half               140.31 us    84.19 kcyc   0.7% x1
  cm_draw_trail                   19.868 ms  11.9211 Mcyc  98.0% x1
  cm_wipe_rebake                    0.11 us     0.07 kcyc   0.0% x1
  cm_timeline_step                141.81 us    85.08 kcyc   0.7% x1
  canvas_clear                     86.87 us    52.12 kcyc   0.4% x1
  canvas_buffer_wait                1.41 us     0.84 kcyc   0.0% x1
```

Wall min/mean/max was 18.181/20.273/23.853 ms.
Render peaked at 23.853 ms and averaged 20.273 ms.
The `cm_draw_trail` scope averaged 19.868 ms per draw.

### Per-preset table

Means use complete single-owner readouts away from the first and last readout of longer ownership intervals. The stream records ownership changes. When it lacks separate transition or construction markers, interior means describe the observed preset or morph and can include residual transition work. Peaks and spills retain every live draw.

| Preset or mode | Windows | V/E/F/I | `cm_draw_trail` ms/frame | Hold peak ms | Live peak ms (frame) | Spilled | Peak fps |
|---|---:|---|---:|---:|---:|---:|---:|
| preset 10 | 7 | — | 18.751 | — | 27.071 (1,488) | 0/160 | 16 |
| preset 4 | 7 | — | 18.404 | — | 26.172 (618) | 0/160 | 16 |
| preset 5 | 7 | — | 17.736 | — | 30.304 (647) | 0/160 | 16 |
| preset 9 | 7 | — | 17.027 | — | 25.728 (1,317) | 0/160 | 16 |
| preset 12 | 7 | — | 16.565 | — | 23.280 (1,761) | 0/145 | 16 |
| preset 11 | 7 | — | 14.926 | — | 27.305 (1,622) | 0/160 | 16 |
| preset 8 | 7 | — | 14.158 | — | 22.378 (1,246) | 0/160 | 16 |
| preset 3 | 7 | — | 12.781 | — | 19.088 (322) | 0/160 | 16 |
| preset 6 | 7 | — | 11.381 | — | 20.928 (820) | 0/160 | 16 |
| preset 2 | 7 | — | 11.141 | — | 25.019 (296) | 0/160 | 16 |
| preset 7 | 7 | — | 10.736 | — | 15.757 (1,097) | 0/160 | 16 |
| preset 1 | 6 | — | 7.532 | — | 14.827 (154) | 0/158 | 16 |

### Per-pixel figures

The counter tree records draw counts and total stage time. Per-pixel coverage and cycles per blend require a dedicated probe.

## Column-ISR / DMA marshaling cost

The complete live windows span 118.013860 s between ISR snapshots. The rows show calls per second, per-call min/mean/max and CPU share.

```text
isr_wake             18433.2/s 0.483 / 1.488 / 27.065 us   2.74%
  isr_pack            2304.0/s 4.535 / 5.449 / 10.396 us   1.26%
  isr_dma_submit      2304.0/s 0.581 / 0.934 / 11.940 us   0.22%
```

The inclusive wake share leaves about 60.79 ms of foreground time per display window. Pack and submit run inside the wake handler. DMA transfers asynchronously. The handler counters cover wake, column packing and submission.

## Summary ranking

1. `cm_draw_trail` averaged 14.456 ms per draw (93.96% of root cycles).
2. `cm_wipe_rebake` averaged 0.537 ms per draw (3.49% of root cycles).
3. `pov_preserve_half` averaged 0.140 ms per draw (0.91% of root cycles).
4. `cm_timeline_step` averaged 0.133 ms per draw (0.87% of root cycles).
5. `canvas_clear` averaged 0.087 ms per draw (0.57% of root cycles).

## Caveats

- The DWT clock continues through interrupts. Render measurements reflect that interference.
- Blend counters can be attributed to their first caller. A per-pixel probe would add instrumentation cost, so this capture used standard counters.
- The `profile` build enables the same tagged selective-O3 regions as the shipping environment. The sweep uses authored dwell and departure timing.

## Harness

`targets/Profile/Profile.ino` emits the per-draw and window readouts. `tools/profile_one.sh` captures the locked board and attests both ELFs. Use `python tools/parse_profile.py build/prof/sweep-f0b565473/comets_ship.log validate` for raw-window diagnostics, then apply the slot cutoff above.
