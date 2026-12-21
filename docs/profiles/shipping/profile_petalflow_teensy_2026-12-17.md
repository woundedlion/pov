# PetalFlow on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

The shipping capture uses the authored Phantasm slot. It refreshes the earlier capture on this date.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz, COM3, serial 6362410 |
| Image | Shipping `profile`, GCC 15.2.1, newlib-nano, selective `-O3` on `-Os` |
| Driver | `POVSegmented<288, 4, 480>`, 288×144, segment 0 master, live flywheel and DMA interrupts |
| Source | Clean checkout at `f0b5654735a3842a1f811115eca120cf4c6bedce` |
| Method | DWT cycle counters, 32 draws per readout, 34 s capture, authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM3 bash tools/profile_one.sh PetalFlow profile 34 32` |

Raw capture `build/prof/sweep-f0b565473/petalflow_ship.log`. Raw log mtime 2026-12-17 19:50, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `820fabacaf3df190445a4792be9d1bf318b82f4c16480a4a7ee6bf51c70f5e93` |
| Profile ELF | `a84e85c4009b40a2df589a92d2d9d173a9f4a90f35d06c54e9ab75f605224eb8` |
| Phantasm ELF | `78d544c8d56f3bd8176f0489aaca26c7b314fa89e607c8a76fead6b3b0cccbda` |

Profile image memory in bytes is `FLASH: code:114800, data:145948, headers:8564   free for files:1762304 / RAM1: variables:312992, code:30712, padding:2056   free for local variables:178528 / RAM2: variables:520064  free for malloc/new:4224`.

Phantasm image memory in bytes is `FLASH: code:1352424, data:455280, headers:8872   free for files:215040 / RAM1: variables:313760, code:186568, padding:10040   free for local variables:13920 / RAM2: variables:520064  free for malloc/new:4224`.

In frames 321–352, the root measured 457,822,691 cycles at 600 MHz against 763,036 µs of measured wall time. The difference was 2.38 ppm.

## Frame cadence

**Live peak 25.803 ms at frame 309**. Render averaged 21.321 ms with 0 spills over 459 confirmed live draws. A half-revolution at 480 RPM gives a 62.5 ms display window. One display quadrant has 10,368 pixels. Render excludes the display synchronization wait.

Setup draw 1 took 20.326 ms to render and 20.329 ms wall time. Live statistics begin at frame 2.

The linked Phantasm image sets a 30 s slot (240 revolutions). The standalone harness ISR snapshots bracket that elapsed time at 28.395428 s and 30.394310 s from the initial snapshot. Draw wall times and their rounding bound the completed live frames to 2–460. The full playlist handoff was outside the standalone measurement. Frames 461–480 sit inside the completion uncertainty. They peaked at 21.964 ms and had 0 spills. The later acquisition tail is outside the report.

README cells: peak 🟢 25.803, spilled 🟢 0/459 (0.00%).

README setup frame 1: 20.326 ms.

## Phase-by-phase readout

Nested counter rows give per-draw means and their share of root cycles. Each parent includes its children. The tree lists repeated labels as separate counter instances. Scope means combine instances at the same depth.

### Peak complete live readout (frames 289–320)

```text
frame                             23.800 ms  14.2800 Mcyc 100.0% x1
  pov_preserve_half               135.76 us    81.46 kcyc   0.6% x1
  pf_draw_rings                   23.504 ms  14.1024 Mcyc  98.8% x1
    pf_ring_scan                  22.515 ms  13.5090 Mcyc  94.6% x23.3
    pf_ring_build                 862.01 us   517.21 kcyc   3.6% x23.3
  pf_timeline_step                 53.73 us    32.24 kcyc   0.2% x1
  canvas_clear                     86.50 us    51.90 kcyc   0.4% x1
  canvas_buffer_wait                2.27 us     1.36 kcyc   0.0% x1
```

Wall min/mean/max was 21.206/23.800/25.803 ms.
Render peaked at 25.803 ms and averaged 23.798 ms.
The `pf_draw_rings` scope averaged 23.504 ms per draw.

### Mid-show readout (frames 225–256)

```text
frame                             21.622 ms  12.9730 Mcyc 100.0% x1
  pov_preserve_half               134.84 us    80.90 kcyc   0.6% x1
  pf_draw_rings                   21.328 ms  12.7965 Mcyc  98.6% x1
    pf_ring_scan                  20.345 ms  12.2068 Mcyc  94.1% x23.3
    pf_ring_build                 859.71 us   515.82 kcyc   4.0% x23.3
  pf_timeline_step                 53.21 us    31.93 kcyc   0.2% x1
  canvas_clear                     86.32 us    51.79 kcyc   0.4% x1
  canvas_buffer_wait                2.33 us     1.40 kcyc   0.0% x1
```

Wall min/mean/max was 18.483/21.621/24.917 ms.
Render peaked at 24.916 ms and averaged 21.620 ms.
The `pf_draw_rings` scope averaged 21.328 ms per draw.

### Per-pixel figures

The counter tree records draw counts and total stage time. Per-pixel coverage and cycles per blend require a dedicated probe.

## Column-ISR / DMA marshaling cost

The complete live windows span 26.003994 s between ISR snapshots. The rows show calls per second, per-call min/mean/max and CPU share.

```text
isr_wake             18433.2/s 0.495 / 1.477 / 25.815 us   2.72%
  isr_pack            2304.0/s 4.618 / 5.463 / 8.541 us   1.26%
  isr_dma_submit      2304.0/s 0.590 / 0.934 / 12.538 us   0.22%
```

The inclusive wake share leaves about 60.80 ms of foreground time per display window. Pack and submit run inside the wake handler. DMA transfers asynchronously. The handler counters cover wake, column packing and submission.

## Summary ranking

1. `pf_draw_rings` averaged 21.182 ms per draw (98.61% of root cycles).
2. `pf_ring_scan` averaged 20.196 ms per draw (94.02% of root cycles).
3. `pf_ring_build` averaged 0.862 ms per draw (4.01% of root cycles).
4. `pov_preserve_half` averaged 0.138 ms per draw (0.64% of root cycles).
5. `canvas_clear` averaged 0.086 ms per draw (0.40% of root cycles).

## Caveats

- The DWT clock continues through interrupts. Render measurements reflect that interference.
- Blend counters can be attributed to their first caller. A per-pixel probe would add instrumentation cost, so this capture used standard counters.
- The `profile` build enables the same tagged selective-O3 regions as the shipping environment. The sweep uses authored dwell and departure timing.

## Harness

`targets/Profile/Profile.ino` emits the per-draw and window readouts. `tools/profile_one.sh` captures the locked board and attests both ELFs. Use `python tools/parse_profile.py build/prof/sweep-f0b565473/petalflow_ship.log validate` for raw-window diagnostics, then apply the slot cutoff above.
