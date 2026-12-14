# KaleidoscopeMandala on-device profile — Teensy 4.0, segmented mode (2026-12-13, **selective -O3**)

Point-in-time capture of the 105-second Phantasm slot. Raw capture `build/prof/kaleidoscopemandala_ship.log` (a preserved copy, mtime kept, lives in `build/sweep/logs_laneA/kaleidoscopemandala_ship.log`). Supersedes `profile_kaleidoscopemandala_teensy_2026-11-20.md`.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM3, 600 MHz |
| Image | Shipping selective `-O3` regions on the `-Os` base, newlib-nano |
| Driver | `POVSegmented<288,4,480>`, segment 0 master, synchronized, flywheel and DMA interrupts enabled |
| Effect | KaleidoscopeMandala at source `bd07d254722163a127e5cdfc1cd883ea6f28a0f8` |
| Method | 105 s slot, 111 s acquisition, 32 frames per counter dump |
| Reproduce | `HS_TEENSY_PORT=COM3 bash tools/profile_one.sh KaleidoscopeMandala profile 111 32` from the captured revision |

Captured 2026-12-13 11:23, America/Los_Angeles. Compiler `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `8a8fd02be3486356c57988346413033abbeed0635d0179fc6f69623e1e3ea286`.

Profile image size `FLASH: code:108040, data:153868, headers:8428 free for files:1761280 / RAM1: variables:314176, code:29688, padding:3080 free for local variables:177344 / RAM2: variables:520064 free for malloc/new:4224`.

Shipping Phantasm image size `FLASH: code:1313224, data:447164, headers:9068 free for files:262160 / RAM1: variables:313760, code:172952, padding:23656 free for local variables:13920 / RAM2: variables:520064 free for malloc/new:4224`.

Profile ELF SHA-256 `42bdfcad07ba907f6fe43b40236b23ad6e8a28532f5ab94e3aeceb913a97c95b`. Shipping Phantasm ELF SHA-256 `deb585d564bfafb5b0aa756fb1083a0f0c4238ea11abdbce5adc2e35f39a41f1`.

Exactness cross-check, frames 833–864. The root counter measured 1387250.460 µs, compared with 1,387,250 µs of draw time (0.33 ppm).

## Frame cadence

**Peak confirmed live render 47.014 ms** at frame 864 (wave-mirror → cup-hue). **0/1,663 confirmed live frames spilled** over 62.5 ms. Setup frame 1 took 67.390 ms. Live render averaged 38.537 ms.

Among complete live readouts, the largest window mean was 43.350 ms/frame at frames 833–864. The dominant scope averaged 34.334 ms/frame across those readouts.

The shipping ELF assigns 840 revolutions (105 s). The single-effect harness records elapsed microseconds from its initial ISR snapshot at construction. Consecutive ISR intervals include foreground waits and USB output. Draw durations bound frame completions within the readout that crosses 105 s. Frames 2–1664 are confirmed live. The raw file contains 1,720 frames, including 42 confirmed after the boundary.

Boundary resolution leaves 14 frame(s), 1665–1678, with uncertain membership. Their largest render was 41.017 ms and 0 exceeded the budget. The live denominator lies between 1,663 and 1,677. Ranked cells use confirmed frames. Peak and spill count hold under either cutoff.

The renderer covers one quadrant (10,368 pixels). Half a revolution is 62.5 ms, giving 16 display opportunities per second. Render telemetry subtracts `canvas_buffer_wait` from draw time. The driver also waits between draws.

README cells: peak 🟢 47.014 (2), spilled 🟢 0/1663 (0.00%).

README setup frame 1: 67.390 ms.

Versus 2026-11-20 (COM4, source `6cca5fb7`): peak live render 47.556 to 47.014 ms (-0.542 ms, -1.1%), setup frame 1 67.029 to 67.390 ms (+0.361 ms), mean live render 38.560 to 38.537 ms (-0.1%), dominant-scope mean 34.183 to 34.334 ms (+0.4%). The earlier capture was on COM4 and this one on COM3 (boards are interchangeable); neither has a spilled frame.

## Phase-by-phase readout

### Entry and setup (frames 1–32)

```
frame                    35.511 ms 21.31 Mcyc 100.0%
  pov_preserve_half      136.05 us  81.6 kcyc   0.4% x0.97 140 us/call
  fx_shader_draw         32.568 ms 19.54 Mcyc  91.7% x1 32568 us/call
    fx_prepare_column    713.47 us 428.1 kcyc   2.0% x144 4.95 us/call
  fx_palette_base_bake   731.10 us 438.7 kcyc   2.1% x1 731 us/call
    fx_palette_rgb_bake  610.89 us 366.5 kcyc   1.7% x1 611 us/call
  fx_prepare_frame       671.04 us 402.6 kcyc   1.9% x1 671 us/call
  fx_advance              1.054 ms 632.7 kcyc   3.0% x1 1054 us/call
    palette_cycle_step    1.011 ms 606.6 kcyc   2.8% x1 1011 us/call
  fx_timeline_step        71.03 us  42.6 kcyc   0.2% x1 71.0 us/call
  canvas_clear            96.28 us  57.8 kcyc   0.3% x1 96.3 us/call
  canvas_buffer_wait       1.76 us   1.1 kcyc   0.0% x1 1.76 us/call
```

Wall min/mean/max was 32.271/35.511/67.391 ms. Render averaged 35.509 ms per frame, including 32.568 ms in `fx_shader_draw`.

This regime leaves 26.991 ms of mean render headroom per display window.

### Window containing the live peak (frames 833–864)

```
frame                    43.352 ms 26.01 Mcyc 100.0%
  pov_preserve_half      139.09 us  83.5 kcyc   0.3% x1 139 us/call
  fx_shader_draw         36.190 ms 21.71 Mcyc  83.5% x1 36190 us/call
    fx_prepare_column     1.073 ms 643.9 kcyc   2.5% x144 7.45 us/call
  fx_palette_base_bake    2.478 ms  1.49 Mcyc   5.7% x1 2478 us/call
    fx_palette_rgb_bake   2.345 ms  1.41 Mcyc   5.4% x1 2345 us/call
  fx_prepare_frame        3.071 ms  1.84 Mcyc   7.1% x1 3071 us/call
  fx_advance              1.051 ms 630.4 kcyc   2.4% x1 1051 us/call
    palette_cycle_step    1.003 ms 601.7 kcyc   2.3% x1 1003 us/call
  fx_timeline_step       187.72 us 112.6 kcyc   0.4% x1 188 us/call
  canvas_clear            92.14 us  55.3 kcyc   0.2% x1 92.1 us/call
  canvas_buffer_wait       1.85 us   1.1 kcyc   0.0% x1 1.85 us/call
```

Wall min/mean/max was 39.887/43.351/47.015 ms. Render averaged 43.350 ms per frame, including 36.190 ms in `fx_shader_draw`.

This regime leaves 19.150 ms of mean render headroom per display window.

### Most expensive qualified preset window (frames 545–576)

```
frame                    39.177 ms 23.51 Mcyc 100.0%
  pov_preserve_half      138.96 us  83.4 kcyc   0.4% x1 139 us/call
  fx_shader_draw         35.754 ms 21.45 Mcyc  91.3% x1 35754 us/call
    fx_prepare_column    739.94 us 444.0 kcyc   1.9% x144 5.14 us/call
  fx_palette_base_bake    1.188 ms 713.0 kcyc   3.0% x1 1188 us/call
    fx_palette_rgb_bake   1.069 ms 641.2 kcyc   2.7% x1 1069 us/call
  fx_prepare_frame       707.12 us 424.3 kcyc   1.8% x1 707 us/call
  fx_advance              1.047 ms 628.3 kcyc   2.7% x1 1047 us/call
    palette_cycle_step    1.005 ms 602.9 kcyc   2.6% x1 1005 us/call
  fx_timeline_step        72.15 us  43.3 kcyc   0.2% x1 72.2 us/call
  canvas_clear            91.25 us  54.8 kcyc   0.2% x1 91.3 us/call
  canvas_buffer_wait       1.77 us   1.1 kcyc   0.0% x1 1.77 us/call
```

Wall min/mean/max was 36.755/39.177/41.577 ms. Render averaged 39.175 ms per frame, including 35.754 ms in `fx_shader_draw`.

This regime leaves 23.325 ms of mean render headroom per display window.

### Final complete in-show window (frames 1633–1664)

```
frame                    39.446 ms 23.67 Mcyc 100.0%
  pov_preserve_half      140.95 us  84.6 kcyc   0.4% x1 141 us/call
  fx_shader_draw         35.954 ms 21.57 Mcyc  91.1% x1 35954 us/call
    fx_prepare_column    718.71 us 431.2 kcyc   1.8% x144 4.99 us/call
  fx_palette_base_bake    1.326 ms 795.4 kcyc   3.4% x1 1326 us/call
    fx_palette_rgb_bake   1.205 ms 722.9 kcyc   3.1% x1 1205 us/call
  fx_prepare_frame       628.85 us 377.3 kcyc   1.6% x1 629 us/call
  fx_advance              1.053 ms 631.6 kcyc   2.7% x1 1053 us/call
    palette_cycle_step    1.010 ms 605.9 kcyc   2.6% x1 1010 us/call
  fx_timeline_step        72.17 us  43.3 kcyc   0.2% x1 72.2 us/call
  canvas_clear            92.05 us  55.2 kcyc   0.2% x1 92.1 us/call
  canvas_buffer_wait       1.84 us   1.1 kcyc   0.0% x1 1.84 us/call
```

Wall min/mean/max was 37.327/39.446/41.338 ms. Render averaged 39.444 ms per frame, including 35.954 ms in `fx_shader_draw`.

This regime leaves 23.056 ms of mean render headroom per display window.

### Per-preset table

Live peaks and spills include transitions attributed to each serial owner. Each row selects the eligible complete window with the largest dominant-scope cost. Bounds exclude setup and mixed-owner windows. The fps column gives the quantized cadence implied by the worst live render for that owner.

| Preset / shape | Regime | Eligible windows | Frames | V/E/F/I | Blends/frame | Scope ms/frame | Render ms/frame | Live peak ms | fps | Live spilled |
|---|---|--:|---|---|--:|--:|--:|--:|--:|--:|
| wave-mirror | held preset | 17 | 545–576 | — | — | 35.754 | 39.175 | 45.089 | 16 | 0/598 |
| cup-hue | held preset | 17 | 1601–1632 | — | — | 35.754 | 39.192 | 47.014 | 16 | 0/1065 |

### Per-pixel figures

The representative window has no complete blend counter for its 10,368 output pixels.

## Column-ISR / DMA marshaling cost

Frames 833–864, measured over the separate 2,001,173 µs interrupt interval. Each row gives calls per frame, min/mean/max cost per call, and CPU share.

```
isr_wake            1152.8/frame  0.505/1.786/25.218 us  3.29%
  isr_pack           144.1/frame  6.970/7.596/10.250 us  1.75%
  isr_dma_submit     144.1/frame  0.605/0.943/8.590 us  0.21%
```

Inclusive wake time leaves 60.444 ms per display window outside the flywheel ISR. Pack and submit run inside wake. Submission starts asynchronous SPI transfer. The 600-byte strobed column has a 230 µs transfer budget at 24 MHz. DMA completion and other interrupts have no separate timing counter.

## Summary ranking

1. `fx_shader_draw` took 36.190 ms/frame (83.5% of draw time).
2. `fx_prepare_frame` took 3.071 ms/frame (7.1% of draw time).
3. `fx_palette_base_bake` took 2.478 ms/frame (5.7% of draw time).

## Caveats

Foreground scopes include interrupt time and instrumentation overhead. The first caller determines where `filter_blend` appears. Mixed-parent and duplicate-name scope totals can overlap. The image uses shipping selective-O3 and authored preset timing. Captured on board COM3 at source `bd07d2547`, the tip recorded in the capture provenance; its diff against `0728acc4d` touches only `patterns/knotwork.shader.json` and `tools/profile_one.sh`, neither of which this effect reads. The working tree held only uncommitted `docs/` and `hardware/phantasm/diffuser/` changes, so the firmware source was clean. Scoped optimization regions include `core/render/scan/shader.h` and the pullback runtime/palette kernels. The single-entry harness measures duration from effect construction. Inter-effect handoff timing requires a playlist capture.

## Harness

`targets/Profile/Profile.ino` uses `HS_PROFILE_TARGET=KaleidoscopeMandala` and `HS_PROFILE_WINDOW=32`. The measured checkout's recorded source diff held documentation changes only.
