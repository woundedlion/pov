# GridSpace on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

The shipping capture uses the authored Phantasm slot. It replaces the previous canonical capture in `profile_gridspace_teensy_2026-12-13.md`.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz, COM3, serial 6362410 |
| Image | Shipping `profile`, GCC 15.2.1, newlib-nano, selective `-O3` on `-Os` |
| Driver | `POVSegmented<288, 4, 480>`, 288×144, segment 0 master, live flywheel and DMA interrupts |
| Source | Clean checkout at `f0b5654735a3842a1f811115eca120cf4c6bedce` |
| Method | DWT cycle counters, 32 draws per readout, 64 s capture, authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM3 bash tools/profile_one.sh GridSpace profile 64 32` |

Raw capture `build/prof/sweep-f0b565473/gridspace_ship.log`. Raw log mtime 2026-12-17 20:42, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `d4da17c760d05485d037f213517a1a9bbc13e24c3a5d8bc2f19d65e781d65df6` |
| Profile ELF | `4a7b889ff8a694bfd9d8a7d0cac9f50534c9ec48f97697bb6b8ea7ff59418b9c` |
| Phantasm ELF | `78d544c8d56f3bd8176f0489aaca26c7b314fa89e607c8a76fead6b3b0cccbda` |

Profile image memory in bytes is `FLASH: code:108864, data:153224, headers:8248   free for files:1761280 / RAM1: variables:314208, code:31080, padding:1688   free for local variables:177312 / RAM2: variables:520064  free for malloc/new:4224`.

Phantasm image memory in bytes is `FLASH: code:1352424, data:455280, headers:8872   free for files:215040 / RAM1: variables:313760, code:186568, padding:10040   free for local variables:13920 / RAM2: variables:520064  free for malloc/new:4224`.

In frames 385–416, the root measured 544,320,854 cycles at 600 MHz against 907,201 µs of measured wall time. The difference was 0.47 ppm.

## Frame cadence

**Live peak 33.352 ms at frame 381**. Render averaged 27.232 ms with 0 spills over 944 confirmed live draws. A half-revolution at 480 RPM gives a 62.5 ms display window. One display quadrant has 10,368 pixels. Render excludes the display synchronization wait.

Setup draw 1 took 48.272 ms to render and 48.275 ms wall time. Live statistics begin at frame 2.

The linked Phantasm image sets a 60 s slot (480 revolutions). The standalone harness ISR snapshots bracket that elapsed time at 58.406309 s and 60.402375 s from the initial snapshot. Draw wall times and their rounding bound the completed live frames to 2–945. The full playlist handoff was outside the standalone measurement. Frames 946–960 sit inside the completion uncertainty. They peaked at 31.936 ms and had 0 spills. The later acquisition tail is outside the report.

README cells: peak 🟢 33.352, spilled 🟢 0/944 (0.00%).

README setup frame 1: 48.272 ms.

## Phase-by-phase readout

Nested counter rows give per-draw means and their share of root cycles. Each parent includes its children. The tree lists repeated labels as separate counter instances. Scope means combine instances at the same depth.

### Peak complete live readout (frames 353–384)

```text
frame                             28.080 ms  16.8483 Mcyc 100.0% x1
  pov_preserve_half               143.76 us    86.26 kcyc   0.5% x1
  fx_shader_draw                  22.167 ms  13.3003 Mcyc  78.9% x1
    fx_prepare_column             540.11 us   324.06 kcyc   1.9% x144
  fx_palette_base_bake             1.321 ms   792.66 kcyc   4.7% x1
    fx_palette_rgb_bake            1.198 ms   718.71 kcyc   4.3% x1
  fx_prepare_frame                 3.043 ms   1.8259 Mcyc  10.8% x1
  fx_advance                       1.072 ms   643.46 kcyc   3.8% x1
    palette_cycle_step             1.018 ms   611.00 kcyc   3.6% x1
  fx_timeline_step                 93.39 us    56.03 kcyc   0.3% x1
  canvas_clear                     95.43 us    57.26 kcyc   0.3% x1
  canvas_buffer_wait                2.24 us     1.35 kcyc   0.0% x1
```

Wall min/mean/max was 25.880/28.080/33.354 ms.
Render peaked at 33.352 ms and averaged 28.079 ms.
The `fx_shader_draw` scope averaged 22.167 ms per draw.

### Mid-show readout (frames 481–512)

```text
frame                             27.003 ms  16.2019 Mcyc 100.0% x1
  pov_preserve_half               144.78 us    86.87 kcyc   0.5% x1
  fx_shader_draw                  21.378 ms  12.8270 Mcyc  79.2% x1
    fx_prepare_column             543.66 us   326.19 kcyc   2.0% x144
  fx_palette_base_bake             1.061 ms   636.65 kcyc   3.9% x1
    fx_palette_rgb_bake           940.92 us   564.55 kcyc   3.5% x1
  fx_prepare_frame                 3.006 ms   1.8034 Mcyc  11.1% x1
  fx_advance                       1.080 ms   647.99 kcyc   4.0% x1
    palette_cycle_step             1.020 ms   612.00 kcyc   3.8% x1
  fx_timeline_step                 91.20 us    54.72 kcyc   0.3% x1
  canvas_clear                     96.27 us    57.76 kcyc   0.4% x1
  canvas_buffer_wait                2.20 us     1.32 kcyc   0.0% x1
```

Wall min/mean/max was 25.265/27.003/28.948 ms.
Render peaked at 28.946 ms and averaged 27.001 ms.
The `fx_shader_draw` scope averaged 21.378 ms per draw.

### Per-pixel figures

The counter tree records draw counts and total stage time. Per-pixel coverage and cycles per blend require a dedicated probe.

## Column-ISR / DMA marshaling cost

The complete live windows span 56.007595 s between ISR snapshots. The rows show calls per second, per-call min/mean/max and CPU share.

```text
isr_wake             18433.2/s 0.496 / 1.718 / 25.931 us   3.17%
  isr_pack            2304.0/s 4.535 / 7.320 / 17.613 us   1.69%
  isr_dma_submit      2304.0/s 0.585 / 0.943 / 10.676 us   0.22%
```

The inclusive wake share leaves about 60.52 ms of foreground time per display window. Pack and submit run inside the wake handler. DMA transfers asynchronously. The handler counters cover wake, column packing and submission.

## Summary ranking

1. `fx_shader_draw` averaged 21.569 ms per draw (79.18% of root cycles).
2. `fx_prepare_frame` averaged 2.987 ms per draw (10.97% of root cycles).
3. `fx_palette_base_bake` averaged 1.125 ms per draw (4.13% of root cycles).
4. `fx_advance` averaged 1.078 ms per draw (3.96% of root cycles).
5. `palette_cycle_step` averaged 1.021 ms per draw (3.75% of root cycles).

## Caveats

- The DWT clock continues through interrupts. Render measurements reflect that interference.
- Blend counters can be attributed to their first caller. A per-pixel probe would add instrumentation cost, so this capture used standard counters.
- The measured shader route includes the selectively optimized composed shade, frame interval and palette paths. The sweep uses authored dwell and departure timing.

## Harness

`targets/Profile/Profile.ino` emits the per-draw and window readouts. `tools/profile_one.sh` captures the locked board and attests both ELFs. Use `python tools/parse_profile.py build/prof/sweep-f0b565473/gridspace_ship.log validate` for raw-window diagnostics, then apply the slot cutoff above.
