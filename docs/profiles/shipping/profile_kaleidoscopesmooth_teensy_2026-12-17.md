# KaleidoscopeSmooth on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

The shipping capture uses the authored Phantasm slot. It refreshes the earlier capture on this date.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz, COM3, serial 6362410 |
| Image | Shipping `profile`, GCC 15.2.1, newlib-nano, selective `-O3` on `-Os` |
| Driver | `POVSegmented<288, 4, 480>`, 288×144, segment 0 master, live flywheel and DMA interrupts |
| Source | Clean checkout at `f0b5654735a3842a1f811115eca120cf4c6bedce` |
| Method | DWT cycle counters, 16 draws per readout, 243 s capture, authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM3 bash tools/profile_one.sh KaleidoscopeSmooth profile 243 16` |

Raw capture `build/prof/sweep-f0b565473/kaleidoscopesmooth_ship.log`. Raw log mtime 2026-12-17 20:07, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `199cf8eea5b410f5718fa90fc03ffc5ae7cd471fd854463d2adcd536d03568d5` |
| Profile ELF | `c5aac97237b4371f20fce18fc02af15c7f11d18b7c2abee1c73ee885d237f5a1` |
| Phantasm ELF | `78d544c8d56f3bd8176f0489aaca26c7b314fa89e607c8a76fead6b3b0cccbda` |

Profile image memory in bytes is `FLASH: code:111960, data:153980, headers:8492   free for files:1757184 / RAM1: variables:314208, code:31528, padding:1240   free for local variables:177312 / RAM2: variables:520064  free for malloc/new:4224`.

Phantasm image memory in bytes is `FLASH: code:1352424, data:455280, headers:8872   free for files:215040 / RAM1: variables:313760, code:186568, padding:10040   free for local variables:13920 / RAM2: variables:520064  free for malloc/new:4224`.

In frames 833–848, the root measured 377,558,381 cycles at 600 MHz against 629,264 µs of measured wall time. The difference was 0.05 ppm.

## Frame cadence

**Live peak 42.590 ms at frame 307** during coupled-grid. Render averaged 33.273 ms with 0 spills over 3,826 confirmed live draws. A half-revolution at 480 RPM gives a 62.5 ms display window. One display quadrant has 10,368 pixels. Render excludes the display synchronization wait.

Setup draw 1 took 67.286 ms to render and 67.286 ms wall time. Live statistics begin at frame 2.

The linked Phantasm image sets a 240 s slot (1,920 revolutions). The standalone harness ISR snapshots bracket that elapsed time at 239.403450 s and 240.409779 s from the initial snapshot. Draw wall times and their rounding bound the completed live frames to 2–3,827. The full playlist handoff was outside the standalone measurement. Frames 3,828–3,840 sit inside the completion uncertainty. They peaked at 37.889 ms and had 0 spills. The later acquisition tail is outside the report.

README cells: peak 🟢 42.590 (4), spilled 🟢 0/3826 (0.00%).

README setup frame 1: 67.286 ms.

## Phase-by-phase readout

Nested counter rows give per-draw means and their share of root cycles. Each parent includes its children. The tree lists repeated labels as separate counter instances. Scope means combine instances at the same depth.

### Peak complete live readout (frames 305–320)

```text
frame                             37.533 ms  22.5201 Mcyc 100.0% x1
  pov_preserve_half               142.34 us    85.40 kcyc   0.4% x1
  fx_shader_draw                  32.635 ms  19.5812 Mcyc  87.0% x1
    fx_prepare_column             669.37 us   401.62 kcyc   1.8% x144
  fx_palette_base_bake             2.671 ms   1.6028 Mcyc   7.1% x1
    fx_palette_rgb_bake            2.539 ms   1.5234 Mcyc   6.8% x1
  fx_prepare_frame                755.00 us   453.00 kcyc   2.0% x1
  fx_advance                      934.90 us   560.94 kcyc   2.5% x1
    palette_cycle_step            887.60 us   532.56 kcyc   2.4% x1
  fx_timeline_step                 80.15 us    48.09 kcyc   0.2% x1
  canvas_clear                     90.68 us    54.41 kcyc   0.2% x1
  canvas_buffer_wait                2.16 us     1.30 kcyc   0.0% x1
```

Wall min/mean/max was 33.336/37.533/42.592 ms.
Render peaked at 42.590 ms and averaged 37.532 ms.
The `fx_shader_draw` scope averaged 32.635 ms per draw.

### Readout crossing a preset change (frames 593–608)

```text
frame                             34.962 ms  20.9769 Mcyc 100.0% x1
  pov_preserve_half               144.11 us    86.46 kcyc   0.4% x1
  fx_shader_draw                  32.441 ms  19.4645 Mcyc  92.8% x1
    fx_prepare_column             722.37 us   433.42 kcyc   2.1% x144
  fx_palette_base_bake            574.74 us   344.85 kcyc   1.6% x1
    fx_palette_rgb_bake           446.69 us   268.02 kcyc   1.3% x1
  fx_prepare_frame                479.47 us   287.68 kcyc   1.4% x1
  fx_advance                      893.89 us   536.34 kcyc   2.6% x1
    palette_cycle_step            834.17 us   500.50 kcyc   2.4% x1
  fx_timeline_step                137.18 us    82.31 kcyc   0.4% x1
  canvas_clear                     90.00 us    54.00 kcyc   0.3% x1
  canvas_buffer_wait                1.77 us     1.06 kcyc   0.0% x1
```

Wall min/mean/max was 33.081/34.961/38.197 ms.
Render peaked at 38.195 ms and averaged 34.960 ms.
The `fx_shader_draw` scope averaged 32.441 ms per draw.

### Per-preset table

Means use complete single-owner readouts away from the first and last readout of longer ownership intervals. The stream records ownership changes. When it lacks separate transition or construction markers, interior means describe the observed preset or morph and can include residual transition work. Peaks and spills retain every live draw.

| Preset or mode | Windows | V/E/F/I | `fx_shader_draw` ms/frame | Hold peak ms | Live peak ms (frame) | Spilled | Peak fps |
|---|---:|---|---:|---:|---:|---:|---:|
| coupled-grid | 34 | — | 31.968 | — | 42.590 (307) | 0/598 | 16 |
| direct-grid | 64 | — | 30.808 | — | 41.836 (984) | 0/1079 | 16 |
| double-map | 65 | — | 29.236 | — | 40.479 (1,960) | 0/1079 | 16 |
| stretched-grid | 64 | — | 28.522 | — | 39.316 (3,360) | 0/1070 | 16 |

### Per-pixel figures

The counter tree records draw counts and total stage time. Per-pixel coverage and cycles per blend require a dedicated probe.

## Column-ISR / DMA marshaling cost

The complete live windows span 237.998289 s between ISR snapshots. The rows show calls per second, per-call min/mean/max and CPU share.

```text
isr_wake             18433.2/s 0.500 / 1.768 / 29.896 us   3.26%
  isr_pack            2304.0/s 4.971 / 7.552 / 17.083 us   1.74%
  isr_dma_submit      2304.0/s 0.583 / 0.934 / 11.281 us   0.22%
```

The inclusive wake share leaves about 60.46 ms of foreground time per display window. Pack and submit run inside the wake handler. DMA transfers asynchronously. The handler counters cover wake, column packing and submission.

## Summary ranking

1. `fx_shader_draw` averaged 29.904 ms per draw (89.87% of root cycles).
2. `fx_palette_base_bake` averaged 1.240 ms per draw (3.73% of root cycles).
3. `fx_palette_rgb_bake` averaged 1.108 ms per draw (3.33% of root cycles).
4. `fx_advance` averaged 0.914 ms per draw (2.75% of root cycles).
5. `fx_prepare_column` averaged 0.882 ms per draw (2.65% of root cycles).

## Caveats

- The DWT clock continues through interrupts. Render measurements reflect that interference.
- Blend counters can be attributed to their first caller. A per-pixel probe would add instrumentation cost, so this capture used standard counters.
- The measured shader route includes the selectively optimized composed shade, frame interval and palette paths. The sweep uses authored dwell and departure timing.

## Harness

`targets/Profile/Profile.ino` emits the per-draw and window readouts. `tools/profile_one.sh` captures the locked board and attests both ELFs. Use `python tools/parse_profile.py build/prof/sweep-f0b565473/kaleidoscopesmooth_ship.log validate` for raw-window diagnostics, then apply the slot cutoff above.
