# CurlFlow on-device profile — Teensy 4.0, segmented mode (2026-12-16, **-O3**)

**48.767 ms peak live render, zero spills in 949 confirmed live frames.** See the [shipping profile](../shipping/profile_curlflow_teensy_2026-12-16.md) for the selective-O3 build. This is the first CurlFlow capture in this series.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM3 (serial 6362410), Cortex-M7 at 600 MHz, live flywheel and DMA interrupts |
| Image | `profile_o3`, global `-O3`, `-ffast-math -fno-finite-math-only`, newlib-nano |
| Driver | `POVSegmented<288, 4, 480>`, segment 0 master, DMA LEDs |
| Effect | CurlFlow at 288×144, single-entry playlist, source `b3d59080388d5498e4cf8545fcc91cbb5ac761d4` |
| Method | `HS_PROFILE`, 32-frame windows, 64 s acquisition. Frame 1 is setup. Frames 2–950 supply live cadence and complete windows 33–928 supply counter averages. |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM3 bash tools/profile_one.sh CurlFlow profile_o3 64 32` |

Captured 2026-12-16 00:52 local time in Los Angeles. Raw log `C:/work/temp/curlflow/curlflow_o3.log` has SHA-256 `a64fff162155b836536fe8cb02c59f4bcbc6a38f273157762fcab35afa22aab2`. Compiler `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`.

**Single-effect image** `FLASH: code:143456, data:153424, headers:8272 free for files:1726464 / RAM1: variables:314176, code:41304, padding:24232 free for local variables:144576 / RAM2: variables:520064 free for malloc/new:4224`.

**Shipping Phantasm image** `FLASH: code:1346344, data:449740, headers:9212 free for files:226320 / RAM1: variables:313760, code:176120, padding:20488 free for local variables:13920 / RAM2: variables:520064 free for malloc/new:4224`.

Profile ELF SHA-256 `ff0e0424a4ab062bf3fe1da4f4ec41883b0fa8f3a3e4041ad969ca29c7bf59e0`. Phantasm ELF SHA-256 `5a6ac3e48f114bf6745ef42c666d51920f5656f55447d8220fb5e667a84c6af5`.

**Exactness cross-check.** The parser validated 31 windows. At frames 257–288, 901,028,834 root cycles divided by 600 give 1501714.72 µs against 1,501,709 µs measured wall time, a difference of 3.81 ppm.

## Frame cadence

**Live render peaked at 48.767 ms on frame 289.** 949 live draws averaged 44.287 ms of render and 44.287 ms of wall time. All fit the 62.5 ms display window at 16 fps. The worst draw left 13.733 ms of headroom.

Even-numbered live frames peaked at 47.551 ms and odd-numbered live frames at 48.767 ms.

Setup frame 1 rendered in 81.989 ms before publication, priming both arm halves. Each live draw covers a 144×72 quadrant of 10,368 pixels. Render time excludes `canvas_buffer_wait`, the idle wait for the next display flip.

**Show boundary.** `show(CurlFlow, 60)` fixes the slot at 60 seconds. Adding the first elapsed window and subsequent ISR snapshot intervals brackets the end at 58.420590 s (frame 928) and 60.421816 s (frame 960). Summed wall durations from both ends of this window bound frame completion with a 1 ms guard. The cutoff could not be resolved for individual draws 951–960. The analysis excludes frames 951–1000. None of the uncertain draws exceeded the reported peak or the budget. The single-effect run did not measure the full-playlist handoff.

Across 28 complete live windows, `fx_shader_draw` averaged 37.424 ms/frame. Its highest window mean was 40.072 ms/frame at frames 257–288.

README cells: peak 🟢 48.767, spilled 🟢 0/949 (0.00%).

README setup frame 1: 81.989 ms.

## Phase-by-phase readout

CurlFlow uses one continuously animated preset. Its authored 80-frame dwell introduces no change of preset during the 60-second slot.

### Continuous flow (frames 33–928)

```
frame                   44.188 ms  26.513 Mcyc 100.0%
  pov_preserve_half     138.97 us   83.38 kcyc   0.3% x1 138.97 us/call
  fx_shader_draw        37.424 ms  22.455 Mcyc  84.7%
    fx_prepare_column   686.08 us  411.65 kcyc   1.6% x144 4.76 us/call
  fx_palette_base_bake  127.19 us   76.32 kcyc   0.3% x1 127.19 us/call
  fx_prepare_frame       5.213 ms   3.128 Mcyc  11.8% x1 5213.11 us/call
  fx_advance            888.06 us  532.83 kcyc   2.0%
    palette_cycle_step  843.33 us  506.00 kcyc   1.9% x1 843.33 us/call
  fx_timeline_step      141.68 us   85.01 kcyc   0.3% x1 141.68 us/call
  canvas_clear           99.62 us   59.77 kcyc   0.2% x1 99.62 us/call
  canvas_buffer_wait      0.47 us      284 cyc   0.0% x1 0.47 us/call
```

Wall minimum/mean/maximum was 41.093/44.188/48.767 ms. The shader samples curl displacement and a folded gnomonic grid at each column’s display time. Two noise fields control hue and lightness. Column preparation is included in shader draw.

### Per-pixel figures

Shader draw used 2165.8 cycles per output pixel including column setup. The direct shader path does not expose a `filter_blend` count for estimating blended pixels or cycles per blend.

## Column-ISR / DMA marshaling cost

Frames 257–288 span 2,000,322 µs between ISR snapshots. Each row gives calls per frame, minimum/mean/maximum time per call and CPU share.

```
isr_wake           1152.28/frame  0.310/1.483/21.900 us  2.74% CPU
  isr_pack          144.03/frame  6.298/7.198/9.810 us  1.66% CPU
  isr_dma_submit    144.03/frame  0.618/0.908/3.608 us  0.21% CPU
```

- Packing averaged 7.198 µs per column and DMA submission averaged 0.908 µs.
- The asynchronous 600-byte transfer takes 200 µs on a 24 MHz wire and overlaps rendering.
- Inclusive `isr_wake` used 2.74% of CPU, leaving 60.790 ms outside the flywheel ISR per display window. Pack and submit run inside wake. DMA completion and other interrupts have no separate counters. No speedup was needed for 16 fps.

## Summary ranking

1. `fx_shader_draw` averaged 37.424 ms/frame (84.7% of wall time).
2. `fx_prepare_frame` averaged 5.213 ms/frame (11.8% of wall time).
3. `fx_advance` averaged 0.888 ms/frame (2.0% of wall time).

Nested scopes overlap. No corresponding native or WASM timing was recorded for this capture.

## Caveats

- Cycle counts include interrupts. Instrumentation has a cost, particularly in per-pixel scopes.
- `filter_blend` registers under its first parent and can disappear when that parent is inactive.
- Shipping uses selective `HS_O3` regions in the scan and pullback paths. The single-effect image and production roster have different layouts.
- The firmware was built from a clean checkout. The harness used the default epoch and authored timing without dwell compression.

## Harness

`targets/Profile/Profile.ino` used `HS_PROFILE_TARGET=CurlFlow` and `HS_PROFILE_WINDOW=32`. Run `just profile CurlFlow 64` for shipping or use the exact command in Setup.

## Global -O3 vs selective -O3

On the same 60-second slot, global O3 peaked at 48.767 ms against 49.764 ms shipping. Mean render was 44.287 ms against 45.118 ms (1.02×). Global O3 changed FLASH code by +30,360 B and ITCM code by +9,120 B relative to the shipping profile image.
