# KaleidoscopeHexOil on-device profile — Teensy 4.0, segmented mode (2026-12-13, **selective -O3**)

Point-in-time capture of the 105-second Phantasm slot. Raw capture `build/prof/kaleidoscopehexoil_ship.log` (a preserved copy, mtime kept, lives in `build/sweep/logs_laneB/kaleidoscopehexoil_ship.log`). Supersedes `profile_kaleidoscopehexoil_teensy_2026-11-20.md`.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM4, 600 MHz |
| Image | Shipping selective `-O3` regions on the `-Os` base, newlib-nano |
| Driver | `POVSegmented<288,4,480>`, segment 0 master, synchronized, flywheel and DMA interrupts enabled |
| Effect | KaleidoscopeHexOil at source `0728acc4d21424e092f9392a985ff1326277f905` |
| Method | 105 s slot, 108 s acquisition, 16 frames per counter dump |
| Reproduce | `HS_TEENSY_PORT=COM4 bash tools/profile_one.sh KaleidoscopeHexOil profile 108 16` from the captured revision |

Captured 2026-12-13 12:18, America/Los_Angeles. Compiler `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `6e06134194011c7ad5576c1e020df54cc7a9797e81e366a6ee0cba26340e7fa5`.

Profile image size `FLASH: code:108488, data:157000, headers:8944 free for files:1757184 / RAM1: variables:314176, code:28792, padding:3976 free for local variables:177344 / RAM2: variables:520064 free for malloc/new:4224`.

Shipping Phantasm image size `FLASH: code:1313224, data:447164, headers:9068 free for files:262160 / RAM1: variables:313760, code:172952, padding:23656 free for local variables:13920 / RAM2: variables:520064 free for malloc/new:4224`.

Profile ELF SHA-256 `0837dae1b8054c50c19051828b75b08a7768e131bbcd17d2494ea25e166ed2a9`. Shipping Phantasm ELF SHA-256 `657265a47eb24fba8dcb23b76fe9489ec541e98434a15ed429758f196cec059f`.

Exactness cross-check, frames 849–864. The root counter measured 714032.460 µs, compared with 714,031 µs of draw time (2.0 ppm).

## Frame cadence

**Peak confirmed live render 48.834 ms** at frame 854 (kaleidoscope-hex-oil-2). **0/1,668 confirmed live frames spilled** over 62.5 ms. Setup frame 1 took 73.060 ms. Live render averaged 40.573 ms.

Among complete live readouts, the largest window mean was 44.626 ms/frame at frames 849–864. The dominant scope averaged 37.475 ms/frame across those readouts.

The shipping ELF assigns 840 revolutions (105 s). The single-effect harness records elapsed microseconds from its initial ISR snapshot at construction. Consecutive ISR intervals include foreground waits and USB output. Draw durations bound frame completions within the readout that crosses 105 s. Frames 2–1669 are confirmed live. The raw file contains 1,704 frames, including 26 confirmed after the boundary.

Boundary resolution leaves 9 frame(s), 1670–1678, with uncertain membership. Their largest render was 39.522 ms and 0 exceeded the budget. The live denominator lies between 1,668 and 1,677. Ranked cells use confirmed frames. Peak and spill count hold under either cutoff.

The renderer covers one quadrant (10,368 pixels). Half a revolution is 62.5 ms, giving 16 display opportunities per second. Render telemetry subtracts `canvas_buffer_wait` from draw time. The driver also waits between draws.

README cells: peak 🟢 48.834 (2), spilled 🟢 0/1668 (0.00%).

README setup frame 1: 73.060 ms.

Versus 2026-11-20 (COM4, source `6cca5fb7`): peak live render 49.700 to 48.834 ms (-0.866 ms, -1.7%), setup frame 1 71.154 to 73.060 ms (+1.906 ms), mean live render 40.214 to 40.573 ms (+0.9%), dominant-scope mean 37.086 to 37.475 ms (+1.0%). Both captures are on COM4; neither has a spilled frame.

## Phase-by-phase readout

### Entry and setup (frames 1–16)

```
frame                       40.588 ms 24.35 Mcyc 100.0%
  pov_preserve_half         130.44 us  78.3 kcyc   0.3% x0.94 139 us/call
  fx_shader_draw            38.029 ms 22.82 Mcyc  93.7% x1 38029 us/call
    fx_prepare_column       773.75 us 464.3 kcyc   1.9% x144 5.37 us/call
  fx_palette_base_bake      619.56 us 371.8 kcyc   1.5% x1 620 us/call
    fx_palette_rgb_bake     506.88 us 304.1 kcyc   1.2% x1 507 us/call
  fx_prepare_frame          499.81 us 299.9 kcyc   1.2% x1 500 us/call
  fx_advance                982.50 us 589.5 kcyc   2.4% x1 982 us/call
    palette_cycle_step      916.25 us 549.8 kcyc   2.3% x1 916 us/call
  fx_timeline_step           85.50 us  51.3 kcyc   0.2% x1 85.5 us/call
  canvas_clear              103.44 us  62.1 kcyc   0.3% x1 103 us/call
  canvas_buffer_wait          0.88 us    542 cyc   0.0% x1 0.88 us/call
```

Wall min/mean/max was 37.026/40.587/73.063 ms. Render averaged 40.586 ms per frame, including 38.029 ms in `fx_shader_draw`.

This regime leaves 21.914 ms of mean render headroom per display window.

### Window containing the live peak (frames 849–864)

```
frame                       44.627 ms 26.78 Mcyc 100.0%
  pov_preserve_half         136.44 us  81.9 kcyc   0.3% x1 136 us/call
  fx_shader_draw            40.418 ms 24.25 Mcyc  90.6% x1 40418 us/call
    fx_prepare_column        1.446 ms 867.5 kcyc   3.2% x144 10.0 us/call
  fx_palette_base_bake       2.095 ms  1.26 Mcyc   4.7% x1 2095 us/call
    fx_palette_rgb_bake      1.963 ms  1.18 Mcyc   4.4% x1 1963 us/call
  fx_prepare_frame          560.75 us 336.5 kcyc   1.3% x1 561 us/call
  fx_advance                997.38 us 598.5 kcyc   2.2% x1 997 us/call
    palette_cycle_step      924.94 us 555.0 kcyc   2.1% x1 925 us/call
  fx_timeline_step          181.25 us 108.8 kcyc   0.4% x1 181 us/call
  canvas_clear               96.19 us  57.7 kcyc   0.2% x1 96.2 us/call
  canvas_buffer_wait          0.75 us    474 cyc   0.0% x1 0.75 us/call
```

Wall min/mean/max was 40.750/44.626/48.835 ms. Render averaged 44.626 ms per frame, including 40.418 ms in `fx_shader_draw`.

This regime leaves 17.874 ms of mean render headroom per display window.

### Most expensive qualified window of kaleidoscope-hex-oil (frames 465–480)

```
frame                       42.192 ms 25.32 Mcyc 100.0%
  pov_preserve_half         138.50 us  83.1 kcyc   0.3% x1 138 us/call
  fx_shader_draw            38.872 ms 23.32 Mcyc  92.1% x1 38872 us/call
    fx_prepare_column       804.25 us 482.6 kcyc   1.9% x144 5.59 us/call
  fx_palette_base_bake       1.249 ms 749.3 kcyc   3.0% x1 1249 us/call
    fx_palette_rgb_bake      1.125 ms 675.3 kcyc   2.7% x1 1125 us/call
  fx_prepare_frame          623.25 us 374.0 kcyc   1.5% x1 623 us/call
  fx_advance                 1.001 ms 600.4 kcyc   2.4% x1 1001 us/call
    palette_cycle_step      937.44 us 562.5 kcyc   2.2% x1 937 us/call
  fx_timeline_step           84.00 us  50.4 kcyc   0.2% x1 84.0 us/call
  canvas_clear               93.12 us  55.9 kcyc   0.2% x1 93.1 us/call
  canvas_buffer_wait          0.56 us    354 cyc   0.0% x1 0.56 us/call
```

Wall min/mean/max was 40.297/42.192/44.229 ms. Render averaged 42.191 ms per frame, including 38.872 ms in `fx_shader_draw`.

This regime leaves 20.309 ms of mean render headroom per display window.

### Final complete in-show window (frames 1649–1664)

```
frame                       39.645 ms 23.79 Mcyc 100.0%
  pov_preserve_half         139.25 us  83.6 kcyc   0.4% x1 139 us/call
  fx_shader_draw            36.665 ms 22.00 Mcyc  92.5% x1 36665 us/call
    fx_prepare_column       789.75 us 473.9 kcyc   2.0% x144 5.48 us/call
  fx_palette_base_bake       1.012 ms 607.3 kcyc   2.6% x1 1012 us/call
    fx_palette_rgb_bake     891.75 us 535.1 kcyc   2.2% x1 892 us/call
  fx_prepare_frame          535.75 us 321.5 kcyc   1.4% x1 536 us/call
  fx_advance                983.38 us 590.1 kcyc   2.5% x1 983 us/call
    palette_cycle_step      921.12 us 552.7 kcyc   2.3% x1 921 us/call
  fx_timeline_step           88.31 us  53.0 kcyc   0.2% x1 88.3 us/call
  canvas_clear               95.50 us  57.3 kcyc   0.2% x1 95.5 us/call
  canvas_buffer_wait          0.62 us    390 cyc   0.0% x1 0.62 us/call
```

Wall min/mean/max was 39.211/39.645/40.374 ms. Render averaged 39.644 ms per frame, including 36.665 ms in `fx_shader_draw`.

This regime leaves 22.856 ms of mean render headroom per display window.

### Per-preset table

Live peaks and spills include transitions attributed to each serial owner. Each row selects the eligible complete window with the largest dominant-scope cost. Bounds exclude setup and mixed-owner windows. The fps column gives the quantized cadence implied by the worst live render for that owner.

| Preset / shape | Regime | Eligible windows | Frames | V/E/F/I | Blends/frame | Scope ms/frame | Render ms/frame | Live peak ms | fps | Live spilled |
|---|---|--:|---|---|--:|--:|--:|--:|--:|--:|
| kaleidoscope-hex-oil | held preset | 36 | 465–480 | — | — | 38.872 | 42.191 | 48.134 | 16 | 0/598 |
| kaleidoscope-hex-oil-2 | held preset | 66 | 849–864 | — | — | 40.418 | 44.626 | 48.834 | 16 | 0/1070 |

The cycle wraps back to preset 1 at frame 1679, past the confirmed live frames. Per-preset live peaks against 2026-11-20: kaleidoscope-hex-oil 47.737 to 48.134 ms (+0.8%), kaleidoscope-hex-oil-2 49.700 to 48.834 ms (-1.7%).

### Per-pixel figures

The representative window has no complete blend counter for its 10,368 output pixels.

## Column-ISR / DMA marshaling cost

Frames 849–864, measured over the separate 999,705 µs interrupt interval. Each row gives calls per frame, min/mean/max cost per call, and CPU share.

```
isr_wake             1151.7/frame  0.503/1.765/23.356 us  3.25%
  isr_pack            143.9/frame  6.400/7.451/10.130 us  1.71%
  isr_dma_submit      143.9/frame  0.680/0.935/5.448 us  0.21%
```

Inclusive wake time leaves 60.469 ms per display window outside the flywheel ISR. Pack and submit run inside wake. Submission starts asynchronous SPI transfer. The 600-byte strobed column has a 230 µs transfer budget at 24 MHz. DMA completion and other interrupts have no separate timing counter.

## Summary ranking

1. `fx_shader_draw` took 40.418 ms/frame (90.6% of draw time).
2. `fx_palette_base_bake` took 2.095 ms/frame (4.7% of draw time).
3. `fx_palette_rgb_bake` took 1.963 ms/frame (4.4% of draw time).

## Caveats

Foreground scopes include interrupt time and instrumentation overhead. The first caller determines where `filter_blend` appears. Mixed-parent and duplicate-name scope totals can overlap. The image uses shipping selective-O3 and authored preset timing. Captured on board COM4 (serial 6362390) from the clean detached worktree `C:/work/temp/Holosphere-sweep-20261213` at master `0728acc4d` (provenance `source_sha` `0728acc4d21424e092f9392a985ff1326277f905`). Per-window root-versus-wall exactness spans 0.1–7.0 ppm. The single-entry harness measures duration from effect construction. Inter-effect handoff timing requires a playlist capture.

## Harness

`targets/Profile/Profile.ino` uses `HS_PROFILE_TARGET=KaleidoscopeHexOil` and `HS_PROFILE_WINDOW=16`. The measured checkout was clean at `0728acc4d`.
