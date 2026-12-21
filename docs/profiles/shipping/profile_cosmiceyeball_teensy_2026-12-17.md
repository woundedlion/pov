# CosmicEyeball on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

The shipping capture uses the authored Phantasm slot. It refreshes the earlier capture on this date.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz, COM3, serial 6362410 |
| Image | Shipping `profile`, GCC 15.2.1, newlib-nano, selective `-O3` on `-Os` |
| Driver | `POVSegmented<288, 4, 480>`, 288×144, segment 0 master, live flywheel and DMA interrupts |
| Source | Clean checkout at `f0b5654735a3842a1f811115eca120cf4c6bedce` |
| Method | DWT cycle counters, 32 draws per readout, 70 s capture, authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM3 bash tools/profile_one.sh CosmicEyeball profile 70 32` |

Raw capture `build/prof/sweep-f0b565473/cosmiceyeball_com3_retry2_ship.log`. Raw log mtime 2026-12-17 19:47, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `4a608aafd96909f66353abd991843b5fbaef3c763968fc4a5e3a9ae8cb31df82` |
| Profile ELF | `c98dfab6dc979a87000cda4a055992c60b035ef0d79e1473bcb9d5e0abd9e1dd` |
| Phantasm ELF | `78d544c8d56f3bd8176f0489aaca26c7b314fa89e607c8a76fead6b3b0cccbda` |

Profile image memory in bytes is `FLASH: code:106552, data:152924, headers:8812   free for files:1763328 / RAM1: variables:314208, code:30840, padding:1928   free for local variables:177312 / RAM2: variables:520064  free for malloc/new:4224`.

Phantasm image memory in bytes is `FLASH: code:1352424, data:455280, headers:8872   free for files:215040 / RAM1: variables:313760, code:186568, padding:10040   free for local variables:13920 / RAM2: variables:520064  free for malloc/new:4224`.

In frames 385–416, the root measured 484,610,605 cycles at 600 MHz against 807,683 µs of measured wall time. The difference was 1.66 ppm.

## Frame cadence

**Live peak 27.421 ms at frame 371**. Render averaged 25.020 ms with 0 spills over 943 confirmed live draws. A half-revolution at 480 RPM gives a 62.5 ms display window. One display quadrant has 10,368 pixels. Render excludes the display synchronization wait.

Setup draw 1 took 46.504 ms to render and 46.505 ms wall time. Live statistics begin at frame 2.

The linked Phantasm image sets a 60 s slot (480 revolutions). The standalone harness ISR snapshots bracket that elapsed time at 58.400771 s and 60.400403 s from the initial snapshot. Draw wall times and their rounding bound the completed live frames to 2–944. The full playlist handoff was outside the standalone measurement. Frames 945–960 sit inside the completion uncertainty. They peaked at 26.924 ms and had 0 spills. The later acquisition tail is outside the report.

README cells: peak 🟢 27.421, spilled 🟢 0/943 (0.00%).

README setup frame 1: 46.504 ms.

## Phase-by-phase readout

Nested counter rows give per-draw means and their share of root cycles. Each parent includes its children. The tree lists repeated labels as separate counter instances. Scope means combine instances at the same depth.

### Peak complete live readout (frames 353–384)

```text
frame                             25.149 ms  15.0893 Mcyc 100.0% x1
  pov_preserve_half               143.42 us    86.05 kcyc   0.6% x1
  fx_shader_draw                  22.264 ms  13.3581 Mcyc  88.5% x1
    fx_prepare_column             705.32 us   423.19 kcyc   2.8% x144
  fx_palette_base_bake            759.17 us   455.50 kcyc   3.0% x1
    fx_palette_rgb_bake           610.16 us   366.09 kcyc   2.4% x1
  fx_prepare_frame                422.05 us   253.23 kcyc   1.7% x1
  fx_advance                       1.215 ms   729.26 kcyc   4.8% x1
    palette_cycle_step             1.186 ms   711.42 kcyc   4.7% x1
  fx_timeline_step                 67.96 us    40.78 kcyc   0.3% x1
  canvas_clear                     95.25 us    57.15 kcyc   0.4% x1
  canvas_buffer_wait                1.11 us     0.66 kcyc   0.0% x1
```

Wall min/mean/max was 23.103/25.148/27.421 ms.
Render peaked at 27.421 ms and averaged 25.149 ms.
The `fx_shader_draw` scope averaged 22.264 ms per draw.

### Mid-show readout (frames 481–512)

```text
frame                             25.014 ms  15.0082 Mcyc 100.0% x1
  pov_preserve_half               142.09 us    85.26 kcyc   0.6% x1
  fx_shader_draw                  22.194 ms  13.3161 Mcyc  88.7% x1
    fx_prepare_column             708.97 us   425.38 kcyc   2.8% x144
  fx_palette_base_bake            713.50 us   428.10 kcyc   2.9% x1
    fx_palette_rgb_bake           573.04 us   343.83 kcyc   2.3% x1
  fx_prepare_frame                420.14 us   252.09 kcyc   1.7% x1
  fx_advance                       1.200 ms   719.86 kcyc   4.8% x1
    palette_cycle_step             1.172 ms   703.18 kcyc   4.7% x1
  fx_timeline_step                 63.88 us    38.33 kcyc   0.3% x1
  canvas_clear                     94.15 us    56.49 kcyc   0.4% x1
  canvas_buffer_wait                1.09 us     0.65 kcyc   0.0% x1
```

Wall min/mean/max was 23.166/25.013/26.921 ms.
Render peaked at 26.921 ms and averaged 25.013 ms.
The `fx_shader_draw` scope averaged 22.194 ms per draw.

### Per-pixel figures

The counter tree records draw counts and total stage time. Per-pixel coverage and cycles per blend require a dedicated probe.

## Column-ISR / DMA marshaling cost

The complete live windows span 56.003701 s between ISR snapshots. The rows show calls per second, per-call min/mean/max and CPU share.

```text
isr_wake             18433.2/s 0.505 / 1.765 / 29.005 us   3.25%
  isr_pack            2304.0/s 6.830 / 7.740 / 12.520 us   1.78%
  isr_dma_submit      2304.0/s 0.595 / 0.941 / 11.063 us   0.22%
```

The inclusive wake share leaves about 60.47 ms of foreground time per display window. Pack and submit run inside the wake handler. DMA transfers asynchronously. The handler counters cover wake, column packing and submission.

## Summary ranking

1. `fx_shader_draw` averaged 22.141 ms per draw (88.47% of root cycles).
2. `fx_advance` averaged 1.260 ms per draw (5.03% of root cycles).
3. `palette_cycle_step` averaged 1.231 ms per draw (4.92% of root cycles).
4. `fx_palette_base_bake` averaged 0.720 ms per draw (2.88% of root cycles).
5. `fx_prepare_column` averaged 0.713 ms per draw (2.85% of root cycles).

## Caveats

- The DWT clock continues through interrupts. Render measurements reflect that interference.
- Blend counters can be attributed to their first caller. A per-pixel probe would add instrumentation cost, so this capture used standard counters.
- The measured shader route includes the selectively optimized composed shade, frame interval and palette paths. The sweep uses authored dwell and departure timing.

## Harness

`targets/Profile/Profile.ino` emits the per-draw and window readouts. `tools/profile_one.sh` captures the locked board and attests both ELFs. Use `python tools/parse_profile.py build/prof/sweep-f0b565473/cosmiceyeball_com3_retry2_ship.log validate` for raw-window diagnostics, then apply the slot cutoff above.
