# KaleidoscopeHexOil on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

The shipping capture uses the authored Phantasm slot. It replaces the previous canonical capture in `profile_kaleidoscopehexoil_teensy_2026-12-13.md`.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz, COM3, serial 6362410 |
| Image | Shipping `profile`, GCC 15.2.1, newlib-nano, selective `-O3` on `-Os` |
| Driver | `POVSegmented<288, 4, 480>`, 288×144, segment 0 master, live flywheel and DMA interrupts |
| Source | Clean checkout at `f0b5654735a3842a1f811115eca120cf4c6bedce` |
| Method | DWT cycle counters, 16 draws per readout, 108 s capture, authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM3 bash tools/profile_one.sh KaleidoscopeHexOil profile 108 16` |

Raw capture `build/prof/sweep-f0b565473/kaleidoscopehexoil_ship.log`. Raw log mtime 2026-12-17 20:24, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `2f0628400b01a030ab29505d469fabf8e29c11963287a6d7273cc843f7319fe5` |
| Profile ELF | `aeee738c02aa07e206ef8bf9cb2469c607783a84a7c4e4c504a68521f506f062` |
| Phantasm ELF | `78d544c8d56f3bd8176f0489aaca26c7b314fa89e607c8a76fead6b3b0cccbda` |

Profile image memory in bytes is `FLASH: code:112736, data:157476, headers:8316   free for files:1753088 / RAM1: variables:314208, code:30568, padding:2200   free for local variables:177312 / RAM2: variables:520064  free for malloc/new:4224`.

Phantasm image memory in bytes is `FLASH: code:1352424, data:455280, headers:8872   free for files:215040 / RAM1: variables:313760, code:186568, padding:10040   free for local variables:13920 / RAM2: variables:520064  free for malloc/new:4224`.

In frames 849–864, the root measured 430,737,399 cycles at 600 MHz against 717,894 µs of measured wall time. The difference was 2.32 ppm.

## Frame cadence

**Live peak 48.996 ms at frame 880** during kaleidoscope-hex-oil-2. Render averaged 40.885 ms with 0 spills over 1,668 confirmed live draws. A half-revolution at 480 RPM gives a 62.5 ms display window. One display quadrant has 10,368 pixels. Render excludes the display synchronization wait.

Setup draw 1 took 73.393 ms to render and 73.396 ms wall time. Live statistics begin at frame 2.

The linked Phantasm image sets a 105 s slot (840 revolutions). The standalone harness ISR snapshots bracket that elapsed time at 104.413491 s and 105.413990 s from the initial snapshot. Draw wall times and their rounding bound the completed live frames to 2–1,669. The full playlist handoff was outside the standalone measurement. Frames 1,670–1,678 sit inside the completion uncertainty. They peaked at 39.619 ms and had 0 spills. The later acquisition tail is outside the report.

README cells: peak 🟢 48.996 (2), spilled 🟢 0/1668 (0.00%).

README setup frame 1: 73.393 ms.

## Phase-by-phase readout

Nested counter rows give per-draw means and their share of root cycles. Each parent includes its children. The tree lists repeated labels as separate counter instances. Scope means combine instances at the same depth.

### Peak complete live readout (frames 865–880)

```text
frame                             44.725 ms  26.8350 Mcyc 100.0% x1
  pov_preserve_half               137.04 us    82.22 kcyc   0.3% x1
  fx_shader_draw                  40.383 ms  24.2298 Mcyc  90.3% x1
    fx_prepare_column              1.393 ms   835.96 kcyc   3.1% x144
  fx_palette_base_bake             2.318 ms   1.3908 Mcyc   5.2% x1
    fx_palette_rgb_bake            2.178 ms   1.3065 Mcyc   4.9% x1
  fx_prepare_frame                557.31 us   334.38 kcyc   1.2% x1
  fx_advance                      905.43 us   543.26 kcyc   2.0% x1
    palette_cycle_step            847.85 us   508.71 kcyc   1.9% x1
  fx_timeline_step                193.55 us   116.13 kcyc   0.4% x1
  canvas_clear                     92.29 us    55.37 kcyc   0.2% x1
  canvas_buffer_wait                1.20 us     0.72 kcyc   0.0% x1
```

Wall min/mean/max was 40.589/44.725/48.997 ms.
Render peaked at 48.996 ms and averaged 44.724 ms.
The `fx_shader_draw` scope averaged 40.383 ms per draw.

### Readout crossing a preset change (frames 593–608)

```text
frame                             39.091 ms  23.4546 Mcyc 100.0% x1
  pov_preserve_half               140.85 us    84.51 kcyc   0.4% x1
  fx_shader_draw                  36.312 ms  21.7869 Mcyc  92.9% x1
    fx_prepare_column              1.068 ms   640.77 kcyc   2.7% x144
  fx_palette_base_bake            732.36 us   439.42 kcyc   1.9% x1
    fx_palette_rgb_bake           600.03 us   360.02 kcyc   1.5% x1
  fx_prepare_frame                613.10 us   367.86 kcyc   1.6% x1
  fx_advance                      909.90 us   545.94 kcyc   2.3% x1
    palette_cycle_step            849.52 us   509.71 kcyc   2.2% x1
  fx_timeline_step                151.29 us    90.78 kcyc   0.4% x1
  canvas_clear                     92.09 us    55.26 kcyc   0.2% x1
  canvas_buffer_wait                1.40 us     0.84 kcyc   0.0% x1
```

Wall min/mean/max was 37.297/39.090/41.460 ms.
Render peaked at 41.459 ms and averaged 39.090 ms.
The `fx_shader_draw` scope averaged 36.312 ms per draw.

### Per-preset table

Means use complete single-owner readouts away from the first and last readout of longer ownership intervals. The stream records ownership changes. When it lacks separate transition or construction markers, interior means describe the observed preset or morph and can include residual transition work. Peaks and spills retain every live draw.

| Preset or mode | Windows | V/E/F/I | `fx_shader_draw` ms/frame | Hold peak ms | Live peak ms (frame) | Spilled | Peak fps |
|---|---:|---|---:|---:|---:|---:|---:|
| kaleidoscope-hex-oil-2 | 64 | — | 38.006 | — | 48.996 (880) | 0/1070 | 16 |
| kaleidoscope-hex-oil | 34 | — | 37.662 | — | 48.285 (461) | 0/598 | 16 |

### Per-pixel figures

The counter tree records draw counts and total stage time. Per-pixel coverage and cycles per blend require a dedicated probe.

## Column-ISR / DMA marshaling cost

The complete live windows span 103.001949 s between ISR snapshots. The rows show calls per second, per-call min/mean/max and CPU share.

```text
isr_wake             18433.2/s 0.558 / 1.775 / 30.576 us   3.27%
  isr_pack            2304.0/s 4.941 / 7.508 / 13.821 us   1.73%
  isr_dma_submit      2304.0/s 0.580 / 0.935 / 12.058 us   0.22%
```

The inclusive wake share leaves about 60.46 ms of foreground time per display window. Pack and submit run inside the wake handler. DMA transfers asynchronously. The handler counters cover wake, column packing and submission.

## Summary ranking

1. `fx_shader_draw` averaged 37.819 ms per draw (92.44% of root cycles).
2. `fx_palette_base_bake` averaged 1.183 ms per draw (2.89% of root cycles).
3. `fx_palette_rgb_bake` averaged 1.047 ms per draw (2.56% of root cycles).
4. `fx_prepare_column` averaged 0.960 ms per draw (2.35% of root cycles).
5. `fx_advance` averaged 0.885 ms per draw (2.16% of root cycles).

## Caveats

- The DWT clock continues through interrupts. Render measurements reflect that interference.
- Blend counters can be attributed to their first caller. A per-pixel probe would add instrumentation cost, so this capture used standard counters.
- The measured shader route includes the selectively optimized composed shade, frame interval and palette paths. The sweep uses authored dwell and departure timing.

## Harness

`targets/Profile/Profile.ino` emits the per-draw and window readouts. `tools/profile_one.sh` captures the locked board and attests both ELFs. Use `python tools/parse_profile.py build/prof/sweep-f0b565473/kaleidoscopehexoil_ship.log validate` for raw-window diagnostics, then apply the slot cutoff above.
