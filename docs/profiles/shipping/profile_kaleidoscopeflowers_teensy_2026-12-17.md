# KaleidoscopeFlowers on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

The shipping capture uses the authored Phantasm slot. It refreshes the earlier capture on this date.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz, COM3, serial 6362410 |
| Image | Shipping `profile`, GCC 15.2.1, newlib-nano, selective `-O3` on `-Os` |
| Driver | `POVSegmented<288, 4, 480>`, 288×144, segment 0 master, live flywheel and DMA interrupts |
| Source | Clean checkout at `f0b5654735a3842a1f811115eca120cf4c6bedce` |
| Method | DWT cycle counters, 16 draws per readout, 176 s capture, authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM3 bash tools/profile_one.sh KaleidoscopeFlowers profile 176 16` |

Raw capture `build/prof/sweep-f0b565473/kaleidoscopeflowers_ship.log`. Raw log mtime 2026-12-17 20:14, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `7983aca5401b2958feb967ea31d2c2853bdec89ae37785465d75399e6e052928` |
| Profile ELF | `f0e11b2edf42618377625a7994bda9a3790d1c6a29a9076eb6c3036693d641e2` |
| Phantasm ELF | `78d544c8d56f3bd8176f0489aaca26c7b314fa89e607c8a76fead6b3b0cccbda` |

Profile image memory in bytes is `FLASH: code:112232, data:153980, headers:8220   free for files:1757184 / RAM1: variables:314208, code:31848, padding:920   free for local variables:177312 / RAM2: variables:520064  free for malloc/new:4224`.

Phantasm image memory in bytes is `FLASH: code:1352424, data:455280, headers:8872   free for files:215040 / RAM1: variables:313760, code:186568, padding:10040   free for local variables:13920 / RAM2: variables:520064  free for malloc/new:4224`.

In frames 1,953–1,968, the root measured 399,847,738 cycles at 600 MHz against 666,413 µs of measured wall time. The difference was 0.16 ppm.

## Frame cadence

**Live peak 45.324 ms at frame 1,962** during fine-grid. Render averaged 36.511 ms with 0 spills over 2,755 confirmed live draws. A half-revolution at 480 RPM gives a 62.5 ms display window. One display quadrant has 10,368 pixels. Render excludes the display synchronization wait.

Setup draw 1 took 67.339 ms to render and 67.341 ms wall time. Live statistics begin at frame 2.

The linked Phantasm image sets a 173 s slot (1,384 revolutions). The standalone harness ISR snapshots bracket that elapsed time at 172.409669 s and 173.410452 s from the initial snapshot. Draw wall times and their rounding bound the completed live frames to 2–2,756. The full playlist handoff was outside the standalone measurement. Frames 2,757–2,767 sit inside the completion uncertainty. They peaked at 38.185 ms and had 0 spills. The later acquisition tail is outside the report.

README cells: peak 🟢 45.324 (3), spilled 🟢 0/2755 (0.00%).

README setup frame 1: 67.339 ms.

## Phase-by-phase readout

Nested counter rows give per-draw means and their share of root cycles. Each parent includes its children. The tree lists repeated labels as separate counter instances. Scope means combine instances at the same depth.

### Peak complete live readout (frames 1,953–1,968)

```text
frame                             41.651 ms  24.9905 Mcyc 100.0% x1
  pov_preserve_half               139.64 us    83.78 kcyc   0.3% x1
  fx_shader_draw                  36.919 ms  22.1513 Mcyc  88.6% x1
    fx_prepare_column              1.501 ms   900.34 kcyc   3.6% x144
  fx_palette_base_bake             2.355 ms   1.4129 Mcyc   5.7% x1
    fx_palette_rgb_bake            2.224 ms   1.3345 Mcyc   5.3% x1
  fx_prepare_frame                763.59 us   458.15 kcyc   1.8% x1
  fx_advance                      953.92 us   572.35 kcyc   2.3% x1
    palette_cycle_step            887.07 us   532.24 kcyc   2.1% x1
  fx_timeline_step                205.04 us   123.02 kcyc   0.5% x1
  canvas_clear                     89.62 us    53.77 kcyc   0.2% x1
  canvas_buffer_wait                0.26 us     0.16 kcyc   0.0% x1
```

Wall min/mean/max was 38.996/41.650/45.324 ms.
Render peaked at 45.324 ms and averaged 41.651 ms.
The `fx_shader_draw` scope averaged 36.919 ms per draw.

### Readout crossing a preset change (frames 1,665–1,680)

```text
frame                             38.928 ms  23.3571 Mcyc 100.0% x1
  pov_preserve_half               139.40 us    83.64 kcyc   0.4% x1
  fx_shader_draw                  35.070 ms  21.0418 Mcyc  90.1% x1
    fx_prepare_column             729.97 us   437.98 kcyc   1.9% x144
  fx_palette_base_bake             1.531 ms   918.41 kcyc   3.9% x1
    fx_palette_rgb_bake            1.400 ms   840.05 kcyc   3.6% x1
  fx_prepare_frame                765.20 us   459.12 kcyc   2.0% x1
  fx_advance                       1.020 ms   611.81 kcyc   2.6% x1
    palette_cycle_step            959.43 us   575.66 kcyc   2.5% x1
  fx_timeline_step                 91.93 us    55.16 kcyc   0.2% x1
  canvas_clear                     89.33 us    53.60 kcyc   0.2% x1
  canvas_buffer_wait                0.15 us     0.09 kcyc   0.0% x1
```

Wall min/mean/max was 37.094/38.928/40.316 ms.
Render peaked at 40.316 ms and averaged 38.928 ms.
The `fx_shader_draw` scope averaged 35.070 ms per draw.

### Per-preset table

Means use complete single-owner readouts away from the first and last readout of longer ownership intervals. The stream records ownership changes. When it lacks separate transition or construction markers, interior means describe the observed preset or morph and can include residual transition work. Peaks and spills retain every live draw.

| Preset or mode | Windows | V/E/F/I | `fx_shader_draw` ms/frame | Hold peak ms | Live peak ms (frame) | Spilled | Peak fps |
|---|---:|---|---:|---:|---:|---:|---:|
| fine-grid | 65 | — | 33.655 | — | 45.324 (1,962) | 0/1078 | 16 |
| open-grid | 64 | — | 32.860 | — | 42.001 (1,062) | 0/1079 | 16 |
| double-map | 34 | — | 32.721 | — | 41.753 (311) | 0/598 | 16 |

### Per-pixel figures

The counter tree records draw counts and total stage time. Per-pixel coverage and cycles per blend require a dedicated probe.

## Column-ISR / DMA marshaling cost

The complete live windows span 171.003149 s between ISR snapshots. The rows show calls per second, per-call min/mean/max and CPU share.

```text
isr_wake             18433.2/s 0.505 / 1.778 / 30.191 us   3.28%
  isr_pack            2304.0/s 6.688 / 7.641 / 14.581 us   1.76%
  isr_dma_submit      2304.0/s 0.581 / 0.941 / 11.831 us   0.22%
```

The inclusive wake share leaves about 60.45 ms of foreground time per display window. Pack and submit run inside the wake handler. DMA transfers asynchronously. The handler counters cover wake, column packing and submission.

## Summary ranking

1. `fx_shader_draw` averaged 33.183 ms per draw (90.86% of root cycles).
2. `fx_palette_base_bake` averaged 1.194 ms per draw (3.27% of root cycles).
3. `fx_palette_rgb_bake` averaged 1.063 ms per draw (2.91% of root cycles).
4. `fx_advance` averaged 0.943 ms per draw (2.58% of root cycles).
5. `fx_prepare_column` averaged 0.882 ms per draw (2.42% of root cycles).

## Caveats

- The DWT clock continues through interrupts. Render measurements reflect that interference.
- Blend counters can be attributed to their first caller. A per-pixel probe would add instrumentation cost, so this capture used standard counters.
- The measured shader route includes the selectively optimized composed shade, frame interval and palette paths. The sweep uses authored dwell and departure timing.

## Harness

`targets/Profile/Profile.ino` emits the per-draw and window readouts. `tools/profile_one.sh` captures the locked board and attests both ELFs. Use `python tools/parse_profile.py build/prof/sweep-f0b565473/kaleidoscopeflowers_ship.log validate` for raw-window diagnostics, then apply the slot cutoff above.
