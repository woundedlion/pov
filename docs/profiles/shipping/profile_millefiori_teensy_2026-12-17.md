# Millefiori on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

The shipping capture uses the authored Phantasm slot. It replaces the previous canonical capture in `profile_millefiori_teensy_2026-12-13.md`.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz, COM4, serial 6362390 |
| Image | Shipping `profile`, GCC 15.2.1, newlib-nano, selective `-O3` on `-Os` |
| Driver | `POVSegmented<288, 4, 480>`, 288×144, segment 0 master, live flywheel and DMA interrupts |
| Source | Clean checkout at `f0b5654735a3842a1f811115eca120cf4c6bedce` |
| Method | DWT cycle counters, 32 draws per readout, 64 s capture, authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM4 bash tools/profile_one.sh Millefiori profile 64 32` |

Raw capture `build/prof/sweep-f0b565473/millefiori_ship.log`. Raw log mtime 2026-12-17 20:39, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `8541250ad66c842acc0fae9c3e3a393164707893ae825ebfc21e1f94f806800d` |
| Profile ELF | `9386cedd84e0fbcc68500c1a8320236cfd5add57f183ee608aa525859d1bd007` |
| Phantasm ELF | `78d544c8d56f3bd8176f0489aaca26c7b314fa89e607c8a76fead6b3b0cccbda` |

Profile image memory in bytes is `FLASH: code:129296, data:154224, headers:8320   free for files:1739776 / RAM1: variables:314176, code:35704, padding:29832   free for local variables:144576 / RAM2: variables:520064  free for malloc/new:4224`.

Phantasm image memory in bytes is `FLASH: code:1352424, data:455280, headers:8872   free for files:215040 / RAM1: variables:313760, code:186568, padding:10040   free for local variables:13920 / RAM2: variables:520064  free for malloc/new:4224`.

In frames 193–224, the root measured 994,147,107 cycles at 600 MHz against 1,656,914 µs of measured wall time. The difference was 1.30 ppm.

## Frame cadence

**Live peak 53.962 ms at frame 385**. Render averaged 48.713 ms with 0 spills over 950 confirmed live draws. A half-revolution at 480 RPM gives a 62.5 ms display window. One display quadrant has 10,368 pixels. Render excludes the display synchronization wait.

Setup draw 1 took 84.552 ms to render and 84.552 ms wall time. Live statistics begin at frame 2.

The linked Phantasm image sets a 60 s slot (480 revolutions). The standalone harness ISR snapshots bracket that elapsed time at 58.425716 s and 60.427329 s from the initial snapshot. Draw wall times and their rounding bound the completed live frames to 2–951. The full playlist handoff was outside the standalone measurement. Frames 952–958 sit inside the completion uncertainty. They peaked at 53.441 ms and had 0 spills. The later acquisition tail is outside the report.

README cells: peak 🟢 53.962, spilled 🟢 0/950 (0.00%).

README setup frame 1: 84.552 ms.

## Phase-by-phase readout

Nested counter rows give per-draw means and their share of root cycles. Each parent includes its children. The tree lists repeated labels as separate counter instances. Scope means combine instances at the same depth.

### Peak complete live readout (frames 385–416)

```text
frame                             49.059 ms  29.4352 Mcyc 100.0% x1
  pov_preserve_half               138.97 us    83.38 kcyc   0.3% x1
  fx_shader_draw                  46.493 ms  27.8958 Mcyc  94.8% x1
    fx_prepare_column              1.063 ms   638.01 kcyc   2.2% x144
  fx_palette_base_bake            126.87 us    76.12 kcyc   0.3% x1
  fx_prepare_frame                811.93 us   487.16 kcyc   1.7% x1
  fx_advance                       1.070 ms   642.20 kcyc   2.2% x1
    palette_cycle_step             1.009 ms   605.42 kcyc   2.1% x1
  fx_timeline_step                 99.03 us    59.42 kcyc   0.2% x1
  canvas_clear                     99.26 us    59.56 kcyc   0.2% x1
  canvas_buffer_wait                1.98 us     1.19 kcyc   0.0% x1
```

Wall min/mean/max was 45.589/49.058/53.965 ms.
Render peaked at 53.962 ms and averaged 49.057 ms.
The `fx_shader_draw` scope averaged 46.493 ms per draw.

### Mid-show readout (frames 481–512)

```text
frame                             47.454 ms  28.4727 Mcyc 100.0% x1
  pov_preserve_half               137.14 us    82.29 kcyc   0.3% x1
  fx_shader_draw                  45.008 ms  27.0048 Mcyc  94.8% x1
    fx_prepare_column              1.049 ms   629.33 kcyc   2.2% x144
  fx_palette_base_bake            124.11 us    74.47 kcyc   0.3% x1
  fx_prepare_frame                722.77 us   433.66 kcyc   1.5% x1
  fx_advance                       1.046 ms   627.65 kcyc   2.2% x1
    palette_cycle_step            984.09 us   590.45 kcyc   2.1% x1
  fx_timeline_step                 98.75 us    59.25 kcyc   0.2% x1
  canvas_clear                     99.94 us    59.96 kcyc   0.2% x1
  canvas_buffer_wait                1.93 us     1.16 kcyc   0.0% x1
```

Wall min/mean/max was 41.912/47.454/51.883 ms.
Render peaked at 51.882 ms and averaged 47.453 ms.
The `fx_shader_draw` scope averaged 45.008 ms per draw.

### Per-pixel figures

The counter tree records draw counts and total stage time. Per-pixel coverage and cycles per blend require a dedicated probe.

## Column-ISR / DMA marshaling cost

The complete live windows span 56.005814 s between ISR snapshots. The rows show calls per second, per-call min/mean/max and CPU share.

```text
isr_wake             18433.2/s 0.580 / 1.804 / 27.898 us   3.32%
  isr_pack            2304.0/s 6.808 / 7.637 / 11.066 us   1.76%
  isr_dma_submit      2304.0/s 0.580 / 0.938 / 8.193 us   0.22%
```

The inclusive wake share leaves about 60.42 ms of foreground time per display window. Pack and submit run inside the wake handler. DMA transfers asynchronously. The handler counters cover wake, column packing and submission.

## Summary ranking

1. `fx_shader_draw` averaged 46.130 ms per draw (94.67% of root cycles).
2. `fx_prepare_column` averaged 1.062 ms per draw (2.18% of root cycles).
3. `fx_advance` averaged 1.057 ms per draw (2.17% of root cycles).
4. `palette_cycle_step` averaged 0.995 ms per draw (2.04% of root cycles).
5. `fx_prepare_frame` averaged 0.865 ms per draw (1.78% of root cycles).

## Caveats

- The DWT clock continues through interrupts. Render measurements reflect that interference.
- Blend counters can be attributed to their first caller. A per-pixel probe would add instrumentation cost, so this capture used standard counters.
- The measured shader route includes the selectively optimized composed shade, frame interval and palette paths. The sweep uses authored dwell and departure timing.

## Harness

`targets/Profile/Profile.ino` emits the per-draw and window readouts. `tools/profile_one.sh` captures the locked board and attests both ELFs. Use `python tools/parse_profile.py build/prof/sweep-f0b565473/millefiori_ship.log validate` for raw-window diagnostics, then apply the slot cutoff above.
