# MindSplatter on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

The shipping capture uses the authored Phantasm slot. It refreshes the earlier capture on this date.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz, COM4, serial 6362390 |
| Image | Shipping `profile`, GCC 15.2.1, newlib-nano, selective `-O3` on `-Os` |
| Driver | `POVSegmented<288, 4, 480>`, 288×144, segment 0 master, live flywheel and DMA interrupts |
| Source | Clean checkout at `f0b5654735a3842a1f811115eca120cf4c6bedce` |
| Method | DWT cycle counters, 16 draws per readout, 83 s capture, authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM4 bash tools/profile_one.sh MindSplatter profile 83 16` |

Raw capture `build/prof/sweep-f0b565473/mindsplatter_ship.log`. Raw log mtime 2026-12-17 20:28, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `3cdd723cd8d2ca9ae5936fe52c1ac77bbf5c0739f96b12472800fff973eff76f` |
| Profile ELF | `4f4fb20f43ba433756bbbe25e7c2258d30f272033367c85d527fefdf7d082795` |
| Phantasm ELF | `78d544c8d56f3bd8176f0489aaca26c7b314fa89e607c8a76fead6b3b0cccbda` |

Profile image memory in bytes is `FLASH: code:151680, data:201996, headers:8796   free for files:1669144 / RAM1: variables:314016, code:41720, padding:23816   free for local variables:144736 / RAM2: variables:520064  free for malloc/new:4224`.

Phantasm image memory in bytes is `FLASH: code:1352424, data:455280, headers:8872   free for files:215040 / RAM1: variables:313760, code:186568, padding:10040   free for local variables:13920 / RAM2: variables:520064  free for malloc/new:4224`.

In frames 993–1,008, the root measured 431,596,778 cycles at 600 MHz against 719,327 µs of measured wall time. The difference was 1.34 ppm.

## Frame cadence

**Live peak 50.714 ms at frame 1,003** during preset 7. Render averaged 23.447 ms with 0 spills over 1,264 confirmed live draws. A half-revolution at 480 RPM gives a 62.5 ms display window. One display quadrant has 10,368 pixels. Render excludes the display synchronization wait.

Setup draw 1 took 0.645 ms to render and 0.645 ms wall time. Live statistics begin at frame 2.

The linked Phantasm image sets a 80 s slot (640 revolutions). The standalone harness ISR snapshots bracket that elapsed time at 79.398054 s and 80.400458 s from the initial snapshot. Draw wall times and their rounding bound the completed live frames to 2–1,265. The full playlist handoff was outside the standalone measurement. Frames 1,266–1,280 sit inside the completion uncertainty. They peaked at 29.334 ms and had 0 spills. The later acquisition tail is outside the report.

README cells: peak 🟢 50.714 (8), spilled 🟢 0/1264 (0.00%).

README setup frame 1: 0.645 ms.

## Phase-by-phase readout

Nested counter rows give per-draw means and their share of root cycles. Each parent includes its children. The tree lists repeated labels as separate counter instances. Scope means combine instances at the same depth.

### Peak complete live readout (frames 993–1,008)

```text
frame                             44.958 ms  26.9748 Mcyc 100.0% x1
  pov_preserve_half               136.75 us    82.05 kcyc   0.3% x1
  msp_draw_particles              41.555 ms  24.9330 Mcyc  92.4% x1
  msp_particle_step                2.941 ms   1.7647 Mcyc   6.5% x1
  msp_timeline_step               147.18 us    88.31 kcyc   0.3% x1
  canvas_clear                     89.19 us    53.52 kcyc   0.2% x1
  canvas_buffer_wait                0.14 us     0.09 kcyc   0.0% x1
```

Wall min/mean/max was 40.578/44.957/50.714 ms.
Render peaked at 50.714 ms and averaged 44.958 ms.
The `msp_draw_particles` scope averaged 41.555 ms per draw.

### Readout crossing a preset change (frames 945–960)

```text
frame                             38.424 ms  23.0541 Mcyc 100.0% x1
  pov_preserve_half               139.03 us    83.42 kcyc   0.4% x1
  msp_draw_particles              30.243 ms  18.1456 Mcyc  78.7% x1
  msp_particle_step                7.759 ms   4.6555 Mcyc  20.2% x1
  msp_timeline_step               131.58 us    78.95 kcyc   0.3% x1
  canvas_clear                     89.69 us    53.82 kcyc   0.2% x1
  canvas_buffer_wait                0.14 us     0.09 kcyc   0.0% x1
```

Wall min/mean/max was 37.322/38.423/41.606 ms.
Render peaked at 41.606 ms and averaged 38.423 ms.
The `msp_draw_particles` scope averaged 30.243 ms per draw.

### Per-preset table

Means use complete single-owner readouts away from the first and last readout of longer ownership intervals. The stream records ownership changes. When it lacks separate transition or construction markers, interior means describe the observed preset or morph and can include residual transition work. Peaks and spills retain every live draw.

| Preset or mode | Windows | V/E/F/I | `msp_draw_particles` ms/frame | Hold peak ms | Live peak ms (frame) | Spilled | Peak fps |
|---|---:|---|---:|---:|---:|---:|---:|
| preset 6 | 6 | — | 29.750 | — | 45.854 (928) | 0/159 | 16 |
| preset 7 | 6 | — | 25.126 | — | 50.714 (1,003) | 0/159 | 16 |
| preset 4 | 6 | — | 22.618 | — | 47.086 (619) | 0/159 | 16 |
| preset 8 | 6 | — | 21.328 | — | 29.353 (1,128) | 0/152 | 16 |
| preset 3 | 6 | — | 19.703 | — | 28.894 (331) | 0/159 | 16 |
| preset 2 | 6 | — | 17.907 | — | 47.404 (194) | 0/159 | 16 |
| preset 5 | 6 | — | 13.365 | — | 29.205 (639) | 0/159 | 16 |
| preset 1 | 8 | — | 8.374 | — | 20.336 (151) | 0/158 | 16 |

### Per-pixel figures

The counter tree records draw counts and total stage time. Per-pixel coverage and cycles per blend require a dedicated probe.

## Column-ISR / DMA marshaling cost

The complete live windows span 78.022709 s between ISR snapshots. The rows show calls per second, per-call min/mean/max and CPU share.

```text
isr_wake             18433.2/s 0.491 / 1.571 / 27.823 us   2.90%
  isr_pack            2304.0/s 4.535 / 6.133 / 9.815 us   1.41%
  isr_dma_submit      2304.0/s 0.581 / 0.938 / 13.251 us   0.22%
```

The inclusive wake share leaves about 60.69 ms of foreground time per display window. Pack and submit run inside the wake handler. DMA transfers asynchronously. The handler counters cover wake, column packing and submission.

## Summary ranking

1. `msp_draw_particles` averaged 20.749 ms per draw (87.50% of root cycles).
2. `msp_particle_step` averaged 2.523 ms per draw (10.64% of root cycles).
3. `pov_preserve_half` averaged 0.138 ms per draw (0.58% of root cycles).
4. `msp_timeline_step` averaged 0.130 ms per draw (0.55% of root cycles).
5. `canvas_clear` averaged 0.089 ms per draw (0.38% of root cycles).

## Caveats

- The DWT clock continues through interrupts. Render measurements reflect that interference.
- Blend counters can be attributed to their first caller. A per-pixel probe would add instrumentation cost, so this capture used standard counters.
- The `profile` build enables the same tagged selective-O3 regions as the shipping environment. The sweep uses authored dwell and departure timing.

## Harness

`targets/Profile/Profile.ino` emits the per-draw and window readouts. `tools/profile_one.sh` captures the locked board and attests both ELFs. Use `python tools/parse_profile.py build/prof/sweep-f0b565473/mindsplatter_ship.log validate` for raw-window diagnostics, then apply the slot cutoff above.
