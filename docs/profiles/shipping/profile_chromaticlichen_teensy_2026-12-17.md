# ChromaticLichen on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

The shipping capture uses the authored Phantasm slot. It refreshes the earlier capture on this date.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz, COM4, serial 6362390 |
| Image | Shipping `profile`, GCC 15.2.1, newlib-nano, selective `-O3` on `-Os` |
| Driver | `POVSegmented<288, 4, 480>`, 288×144, segment 0 master, live flywheel and DMA interrupts |
| Source | Clean checkout at `f0b5654735a3842a1f811115eca120cf4c6bedce` |
| Method | DWT cycle counters, 32 draws per readout, 64 s capture, authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM4 bash tools/profile_one.sh ChromaticLichen profile 64 32` |

Raw capture `build/prof/sweep-f0b565473/chromaticlichen_ship.log`. Raw log mtime 2026-12-17 19:39, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `0ee9057669dc20614338a77666e5fc0d712edc5ccae279318f94cf79d16a59ce` |
| Profile ELF | `1fbcc621b4ad3b21d26e0e29a4119968ee4ba528eb7a72b8ddf9030348326f6e` |
| Phantasm ELF | `78d544c8d56f3bd8176f0489aaca26c7b314fa89e607c8a76fead6b3b0cccbda` |

Profile image memory in bytes is `FLASH: code:114968, data:153116, headers:8396   free for files:1755136 / RAM1: variables:314208, code:32888, padding:32648   free for local variables:144544 / RAM2: variables:520064  free for malloc/new:4224`.

Phantasm image memory in bytes is `FLASH: code:1352424, data:455280, headers:8872   free for files:215040 / RAM1: variables:313760, code:186568, padding:10040   free for local variables:13920 / RAM2: variables:520064  free for malloc/new:4224`.

In frames 257–288, the root measured 938,972,566 cycles at 600 MHz against 1,564,955 µs of measured wall time. The difference was 0.46 ppm.

## Frame cadence

**Live peak 51.140 ms at frame 143**. Render averaged 46.290 ms with 0 spills over 949 confirmed live draws. A half-revolution at 480 RPM gives a 62.5 ms display window. One display quadrant has 10,368 pixels. Render excludes the display synchronization wait.

Setup draw 1 took 85.970 ms to render and 85.972 ms wall time. Live statistics begin at frame 2.

The linked Phantasm image sets a 60 s slot (480 revolutions). The standalone harness ISR snapshots bracket that elapsed time at 58.423253 s and 60.421877 s from the initial snapshot. Draw wall times and their rounding bound the completed live frames to 2–950. The full playlist handoff was outside the standalone measurement. Frames 951–960 sit inside the completion uncertainty. They peaked at 48.205 ms and had 0 spills. The later acquisition tail is outside the report.

README cells: peak 🟢 51.140, spilled 🟢 0/949 (0.00%).

README setup frame 1: 85.970 ms.

## Phase-by-phase readout

Nested counter rows give per-draw means and their share of root cycles. Each parent includes its children. The tree lists repeated labels as separate counter instances. Scope means combine instances at the same depth.

### Peak complete live readout (frames 129–160)

```text
frame                             48.438 ms  29.0628 Mcyc 100.0% x1
  pov_preserve_half               138.64 us    83.19 kcyc   0.3% x1
  fx_shader_draw                  41.370 ms  24.8219 Mcyc  85.4% x1
    fx_prepare_column             747.78 us   448.67 kcyc   1.5% x144
  fx_palette_base_bake            118.36 us    71.01 kcyc   0.2% x1
  fx_prepare_frame                 5.485 ms   3.2911 Mcyc  11.3% x1
  fx_advance                       1.007 ms   604.17 kcyc   2.1% x1
    palette_cycle_step            946.68 us   568.01 kcyc   2.0% x1
  fx_timeline_step                105.22 us    63.13 kcyc   0.2% x1
  canvas_clear                     93.02 us    55.81 kcyc   0.2% x1
  canvas_buffer_wait                0.16 us     0.10 kcyc   0.0% x1
```

Wall min/mean/max was 46.103/48.437/51.140 ms.
Render peaked at 51.140 ms and averaged 48.438 ms.
The `fx_shader_draw` scope averaged 41.370 ms per draw.

### Mid-show readout (frames 481–512)

```text
frame                             44.727 ms  26.8359 Mcyc 100.0% x1
  pov_preserve_half               139.70 us    83.82 kcyc   0.3% x1
  fx_shader_draw                  37.902 ms  22.7411 Mcyc  84.7% x1
    fx_prepare_column             743.29 us   445.98 kcyc   1.7% x144
  fx_palette_base_bake            117.90 us    70.74 kcyc   0.3% x1
  fx_prepare_frame                 5.304 ms   3.1825 Mcyc  11.9% x1
  fx_advance                      939.74 us   563.84 kcyc   2.1% x1
    palette_cycle_step            879.57 us   527.74 kcyc   2.0% x1
  fx_timeline_step                104.15 us    62.49 kcyc   0.2% x1
  canvas_clear                     92.38 us    55.43 kcyc   0.2% x1
  canvas_buffer_wait                0.15 us     0.09 kcyc   0.0% x1
```

Wall min/mean/max was 42.873/44.726/46.705 ms.
Render peaked at 46.705 ms and averaged 44.727 ms.
The `fx_shader_draw` scope averaged 37.902 ms per draw.

### Per-pixel figures

The counter tree records draw counts and total stage time. Per-pixel coverage and cycles per blend require a dedicated probe.

## Column-ISR / DMA marshaling cost

The complete live windows span 56.002369 s between ISR snapshots. The rows show calls per second, per-call min/mean/max and CPU share.

```text
isr_wake             18433.2/s 0.498 / 1.767 / 25.570 us   3.26%
  isr_pack            2304.0/s 6.343 / 7.474 / 12.735 us   1.72%
  isr_dma_submit      2304.0/s 0.583 / 0.934 / 11.653 us   0.22%
```

The inclusive wake share leaves about 60.46 ms of foreground time per display window. Pack and submit run inside the wake handler. DMA transfers asynchronously. The handler counters cover wake, column packing and submission.

## Summary ranking

1. `fx_shader_draw` averaged 39.269 ms per draw (85.00% of root cycles).
2. `fx_prepare_frame` averaged 5.412 ms per draw (11.71% of root cycles).
3. `fx_advance` averaged 0.942 ms per draw (2.04% of root cycles).
4. `palette_cycle_step` averaged 0.882 ms per draw (1.91% of root cycles).
5. `fx_prepare_column` averaged 0.748 ms per draw (1.62% of root cycles).

## Caveats

- The DWT clock continues through interrupts. Render measurements reflect that interference.
- Blend counters can be attributed to their first caller. A per-pixel probe would add instrumentation cost, so this capture used standard counters.
- The measured shader route includes the selectively optimized composed shade, frame interval and palette paths. The sweep uses authored dwell and departure timing.

## Harness

`targets/Profile/Profile.ino` emits the per-draw and window readouts. `tools/profile_one.sh` captures the locked board and attests both ELFs. Use `python tools/parse_profile.py build/prof/sweep-f0b565473/chromaticlichen_ship.log validate` for raw-window diagnostics, then apply the slot cutoff above.
