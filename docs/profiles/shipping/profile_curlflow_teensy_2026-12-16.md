# CurlFlow on-device profile — Teensy 4.0, segmented mode (2026-12-16, **selective -O3**)

**49.764 ms peak live render, zero spills in 949 confirmed live frames.** The [global-O3 reference](../O3/profile_curlflow_teensy_2026-12-16.md) uses the same source and board. This is the first CurlFlow capture in this series.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM3 (serial 6362410), Cortex-M7 at 600 MHz, live flywheel and DMA interrupts |
| Image | `profile`, shipping `-Os` with selective `HS_O3` regions, `-ffast-math -fno-finite-math-only`, newlib-nano |
| Driver | `POVSegmented<288, 4, 480>`, segment 0 master, DMA LEDs |
| Effect | CurlFlow at 288×144, single-entry playlist, source `b3d59080388d5498e4cf8545fcc91cbb5ac761d4` |
| Method | `HS_PROFILE`, 32-frame windows, 64 s acquisition. Frame 1 is setup. Frames 2–950 supply live cadence and complete windows 33–928 supply counter averages. |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM3 bash tools/profile_one.sh CurlFlow profile 64 32` |

Captured 2026-12-16 00:40 local time in Los Angeles. Raw log `C:/work/temp/curlflow/curlflow_ship.log` has SHA-256 `18efb0d6525bb4748e696d820bfa36ba327034b3584797f0cf8f53fc9a2fd15e`. Compiler `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`.

**Single-effect image** `FLASH: code:113096, data:153044, headers:8292 free for files:1757184 / RAM1: variables:314176, code:32184, padding:584 free for local variables:177344 / RAM2: variables:520064 free for malloc/new:4224`.

**Shipping Phantasm image** `FLASH: code:1346344, data:449740, headers:9212 free for files:226320 / RAM1: variables:313760, code:176120, padding:20488 free for local variables:13920 / RAM2: variables:520064 free for malloc/new:4224`.

Profile ELF SHA-256 `32366b07c137063b8fccc43fc05dbe07a94c43e626f9a1843e85a7ac97c0a85e`. Phantasm ELF SHA-256 `5a6ac3e48f114bf6745ef42c666d51920f5656f55447d8220fb5e667a84c6af5`.

**Exactness cross-check.** The parser validated 31 windows. At frames 257–288, 917,919,989 root cycles divided by 600 give 1529866.65 µs against 1,529,868 µs measured wall time, a difference of 0.88 ppm.

## Frame cadence

**Live render peaked at 49.764 ms on frame 289.** 949 live draws averaged 45.118 ms of render and 45.120 ms of wall time. All fit the 62.5 ms display window at 16 fps. The worst draw left 12.736 ms of headroom.

Even-numbered live frames peaked at 47.966 ms and odd-numbered live frames at 49.764 ms.

Setup frame 1 rendered in 83.061 ms before publication, priming both arm halves. Each live draw covers a 144×72 quadrant of 10,368 pixels. Render time excludes `canvas_buffer_wait`, the idle wait for the next display flip.

**Show boundary.** `show(CurlFlow, 60)` fixes the slot at 60 seconds. Adding the first elapsed window and subsequent ISR snapshot intervals brackets the end at 58.421907 s (frame 928) and 60.421066 s (frame 960). Summed wall durations from both ends of this window bound frame completion with a 1 ms guard. The cutoff could not be resolved for individual draws 951–960. The analysis excludes frames 951–1000. None of the uncertain draws exceeded the reported peak or the budget. The single-effect run did not measure the full-playlist handoff.

Across 28 complete live windows, `fx_shader_draw` averaged 38.113 ms/frame. Its highest window mean was 40.667 ms/frame at frames 257–288.

README cells: peak 🟢 49.764, spilled 🟢 0/949 (0.00%).

README setup frame 1: 83.061 ms.

## Phase-by-phase readout

CurlFlow uses one continuously animated preset. Its authored 80-frame dwell introduces no change of preset during the 60-second slot.

### Continuous flow (frames 33–928)

```
frame                   45.032 ms  27.019 Mcyc 100.0%
  pov_preserve_half     139.32 us   83.59 kcyc   0.3% x1 139.32 us/call
  fx_shader_draw        38.113 ms  22.868 Mcyc  84.6%
    fx_prepare_column   744.72 us  446.83 kcyc   1.7% x144 5.17 us/call
  fx_palette_base_bake  124.75 us   74.85 kcyc   0.3% x1 124.75 us/call
  fx_prepare_frame       5.441 ms   3.265 Mcyc  12.1% x1 5441.37 us/call
  fx_advance            906.56 us  543.94 kcyc   2.0%
    palette_cycle_step  857.79 us  514.67 kcyc   1.9% x1 857.79 us/call
  fx_timeline_step       83.45 us   50.07 kcyc   0.2% x1 83.45 us/call
  canvas_clear           89.61 us   53.77 kcyc   0.2% x1 89.61 us/call
  canvas_buffer_wait      2.30 us    1.38 kcyc   0.0% x1 2.30 us/call
```

Wall minimum/mean/maximum was 41.890/45.032/49.766 ms. The shader samples curl displacement and a folded gnomonic grid at each column’s display time. Two noise fields control hue and lightness. Column preparation is included in shader draw.

### Per-pixel figures

Shader draw used 2205.6 cycles per output pixel including column setup. The direct shader path does not expose a `filter_blend` count for estimating blended pixels or cycles per blend.

## Column-ISR / DMA marshaling cost

Frames 257–288 span 2,000,307 µs between ISR snapshots. Each row gives calls per frame, minimum/mean/maximum time per call and CPU share.

```
isr_wake           1152.25/frame  0.508/1.745/23.485 us  3.22% CPU
  isr_pack          144.00/frame  6.413/7.318/9.826 us  1.69% CPU
  isr_dma_submit    144.00/frame  0.686/0.941/7.663 us  0.22% CPU
```

- Packing averaged 7.318 µs per column and DMA submission averaged 0.941 µs.
- The asynchronous 600-byte transfer takes 200 µs on a 24 MHz wire and overlaps rendering.
- Inclusive `isr_wake` used 3.22% of CPU, leaving 60.489 ms outside the flywheel ISR per display window. Pack and submit run inside wake. DMA completion and other interrupts have no separate counters. No speedup was needed for 16 fps.

## Summary ranking

1. `fx_shader_draw` averaged 38.113 ms/frame (84.6% of wall time).
2. `fx_prepare_frame` averaged 5.441 ms/frame (12.1% of wall time).
3. `fx_advance` averaged 0.907 ms/frame (2.0% of wall time).

Nested scopes overlap. No corresponding native or WASM timing was recorded for this capture.

## Caveats

- Cycle counts include interrupts. Instrumentation has a cost, particularly in per-pixel scopes.
- `filter_blend` registers under its first parent and can disappear when that parent is inactive.
- Shipping uses selective `HS_O3` regions in the scan and pullback paths. The single-effect image and production roster have different layouts.
- The firmware was built from a clean checkout. The harness used the default epoch and authored timing without dwell compression.

## Harness

`targets/Profile/Profile.ino` used `HS_PROFILE_TARGET=CurlFlow` and `HS_PROFILE_WINDOW=32`. Run `just profile CurlFlow 64` for shipping or use the exact command in Setup.
