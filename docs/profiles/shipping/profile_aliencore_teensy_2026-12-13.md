# AlienCore on-device profile — Teensy 4.0, segmented mode (2026-12-13, **selective -O3**)

Point-in-time capture of the 60-second Phantasm slot. Raw capture `build/prof/aliencore_ship.log` (a preserved copy, mtime kept, lives in `build/sweep/logs_laneA/aliencore_ship.log`). Supersedes `profile_aliencore_teensy_2026-11-20.md`.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM3, 600 MHz |
| Image | Shipping selective `-O3` regions on the `-Os` base, newlib-nano |
| Driver | `POVSegmented<288,4,480>`, segment 0 master, synchronized, flywheel and DMA interrupts enabled |
| Effect | AlienCore at source `bd07d254722163a127e5cdfc1cd883ea6f28a0f8` |
| Method | 60 s slot, 66 s acquisition, 32 frames per counter dump |
| Reproduce | `HS_TEENSY_PORT=COM3 bash tools/profile_one.sh AlienCore profile 66 32` from the captured revision |

Captured 2026-12-13 11:20, America/Los_Angeles. Compiler `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `a2a4d92694f919903611cf65aae24b958b7b8a6fad7563036dc902828566a494`.

Profile image size `FLASH: code:105752, data:153092, headers:8420 free for files:1764352 / RAM1: variables:314176, code:29640, padding:3128 free for local variables:177344 / RAM2: variables:520064 free for malloc/new:4224`.

Shipping Phantasm image size `FLASH: code:1313224, data:447164, headers:9068 free for files:262160 / RAM1: variables:313760, code:172952, padding:23656 free for local variables:13920 / RAM2: variables:520064 free for malloc/new:4224`.

Profile ELF SHA-256 `9c152e535fe687476178dbaff668e0e061f642de598ef00011ee4758d59fc418`. Shipping Phantasm ELF SHA-256 `cf343fb9b664cffa56f77a99522a8fc1140f41ceec03750dd6759c702ac5aee5`.

Exactness cross-check, frames 897–928. The root counter measured 737497.405 µs, compared with 737,497 µs of draw time (0.55 ppm).

## Frame cadence

**Peak confirmed live render 26.500 ms** at frame 381 (AlienCore). **0/940 confirmed live frames spilled** over 62.5 ms. Setup frame 1 took 40.701 ms. Live render averaged 21.300 ms.

Among complete live readouts, the largest window mean was 23.045 ms/frame at frames 897–928. The dominant scope averaged 18.599 ms/frame across those readouts.

The shipping ELF assigns 480 revolutions (60 s). The single-effect harness records elapsed microseconds from its initial ISR snapshot at construction. Consecutive ISR intervals include foreground waits and USB output. Draw durations bound frame completions within the readout that crosses 60 s. Frames 2–941 are confirmed live. The raw file contains 1,001 frames, including 41 confirmed after the boundary.

Boundary resolution leaves 19 frame(s), 942–960, with uncertain membership. Their largest render was 25.860 ms and 0 exceeded the budget. The live denominator lies between 940 and 959. Ranked cells use confirmed frames. Peak and spill count hold under either cutoff.

The renderer covers one quadrant (10,368 pixels). Half a revolution is 62.5 ms, giving 16 display opportunities per second. Render telemetry subtracts `canvas_buffer_wait` from draw time. The driver also waits between draws.

README cells: peak 🟢 26.500, spilled 🟢 0/940 (0.00%).

README setup frame 1: 40.701 ms.

Versus 2026-11-20 (COM4, source `6cca5fb7`): peak live render 27.527 to 26.500 ms (-1.027 ms, -3.7%), setup frame 1 41.722 to 40.701 ms (-1.021 ms), mean live render 21.842 to 21.300 ms (-2.5%), dominant-scope mean 18.524 to 18.599 ms (+0.4%). The earlier capture was on COM4 and this one on COM3 (boards are interchangeable); neither has a spilled frame.

## Phase-by-phase readout

### Entry and setup (frames 1–32)

```
frame                    21.247 ms 12.75 Mcyc 100.0%
  pov_preserve_half      141.18 us  84.7 kcyc   0.7% x0.97 146 us/call
  fx_shader_draw         18.998 ms 11.40 Mcyc  89.4% x1 18998 us/call
    fx_prepare_column    817.50 us 490.5 kcyc   3.8% x144 5.68 us/call
  fx_palette_base_bake   609.03 us 365.4 kcyc   2.9% x1 609 us/call
    fx_palette_rgb_bake  488.14 us 292.9 kcyc   2.3% x1 488 us/call
  fx_prepare_frame       125.70 us  75.4 kcyc   0.6% x1 126 us/call
  fx_advance              1.004 ms 602.2 kcyc   4.7% x1 1004 us/call
    palette_cycle_step   961.19 us 576.7 kcyc   4.5% x1 961 us/call
  fx_timeline_step        67.09 us  40.3 kcyc   0.3% x1 67.1 us/call
  canvas_clear            94.10 us  56.5 kcyc   0.4% x1 94.1 us/call
  canvas_buffer_wait       2.01 us   1.2 kcyc   0.0% x1 2.01 us/call
```

Wall min/mean/max was 19.561/21.246/40.704 ms. Render averaged 21.245 ms per frame, including 18.998 ms in `fx_shader_draw`.

This regime leaves 41.255 ms of mean render headroom per display window.

### Window containing the live peak (frames 353–384)

```
frame                    21.413 ms 12.85 Mcyc 100.0%
  pov_preserve_half      143.75 us  86.2 kcyc   0.7% x1 144 us/call
  fx_shader_draw         18.534 ms 11.12 Mcyc  86.6% x1 18534 us/call
    fx_prepare_column    809.95 us 486.0 kcyc   3.8% x144 5.62 us/call
  fx_palette_base_bake    1.317 ms 790.1 kcyc   6.1% x1 1317 us/call
    fx_palette_rgb_bake   1.199 ms 719.3 kcyc   5.6% x1 1199 us/call
  fx_prepare_frame        55.70 us  33.4 kcyc   0.3% x1 55.7 us/call
  fx_advance              1.014 ms 608.6 kcyc   4.7% x1 1014 us/call
    palette_cycle_step   972.04 us 583.2 kcyc   4.5% x1 972 us/call
  fx_timeline_step        64.12 us  38.5 kcyc   0.3% x1 64.1 us/call
  canvas_clear            88.45 us  53.1 kcyc   0.4% x1 88.4 us/call
  canvas_buffer_wait       2.10 us   1.3 kcyc   0.0% x1 2.10 us/call
```

Wall min/mean/max was 20.228/21.412/26.502 ms. Render averaged 21.411 ms per frame, including 18.534 ms in `fx_shader_draw`.

This regime leaves 41.089 ms of mean render headroom per display window.

### Final complete in-show window (frames 897–928)

```
frame                    23.047 ms 13.83 Mcyc 100.0%
  pov_preserve_half      145.05 us  87.0 kcyc   0.6% x1 145 us/call
  fx_shader_draw         19.452 ms 11.67 Mcyc  84.4% x1 19452 us/call
    fx_prepare_column    812.17 us 487.3 kcyc   3.5% x144 5.64 us/call
  fx_palette_base_bake    1.992 ms  1.20 Mcyc   8.6% x1 1992 us/call
    fx_palette_rgb_bake   1.869 ms  1.12 Mcyc   8.1% x1 1869 us/call
  fx_prepare_frame        55.69 us  33.4 kcyc   0.2% x1 55.7 us/call
  fx_advance              1.051 ms 630.8 kcyc   4.6% x1 1051 us/call
    palette_cycle_step    1.009 ms 605.4 kcyc   4.4% x1 1009 us/call
  fx_timeline_step        61.90 us  37.1 kcyc   0.3% x1 61.9 us/call
  canvas_clear            88.94 us  53.4 kcyc   0.4% x1 88.9 us/call
  canvas_buffer_wait       2.10 us   1.3 kcyc   0.0% x1 2.10 us/call
```

Wall min/mean/max was 20.071/23.046/26.125 ms. Render averaged 23.045 ms per frame, including 19.452 ms in `fx_shader_draw`.

This regime leaves 39.455 ms of mean render headroom per display window.

### Per-pixel figures

The representative window has no complete blend counter for its 10,368 output pixels.

## Column-ISR / DMA marshaling cost

Frames 353–384, measured over the separate 2,000,105 µs interrupt interval. Each row gives calls per frame, min/mean/max cost per call, and CPU share.

```
isr_wake            1152.1/frame  0.505/1.753/19.485 us  3.23%
  isr_pack           144.0/frame  6.763/7.581/10.030 us  1.74%
  isr_dma_submit     144.0/frame  0.668/0.940/7.066 us  0.21%
```

Inclusive wake time leaves 60.481 ms per display window outside the flywheel ISR. Pack and submit run inside wake. Submission starts asynchronous SPI transfer. The 600-byte strobed column has a 230 µs transfer budget at 24 MHz. DMA completion and other interrupts have no separate timing counter.

## Summary ranking

1. `fx_shader_draw` took 18.534 ms/frame (86.6% of draw time).
2. `fx_palette_base_bake` took 1.317 ms/frame (6.1% of draw time).
3. `fx_palette_rgb_bake` took 1.199 ms/frame (5.6% of draw time).

## Caveats

Foreground scopes include interrupt time and instrumentation overhead. The first caller determines where `filter_blend` appears. Mixed-parent and duplicate-name scope totals can overlap. The image uses shipping selective-O3 and authored preset timing. Captured on board COM3 at source `bd07d2547`, the tip recorded in the capture provenance; its diff against `0728acc4d` touches only `patterns/knotwork.shader.json` and `tools/profile_one.sh`, neither of which this effect reads. The working tree held only uncommitted `docs/` and `hardware/phantasm/diffuser/` changes, so the firmware source was clean. Scoped optimization regions include `core/render/scan/shader.h` and the pullback runtime/palette kernels. The single-entry harness measures duration from effect construction. Inter-effect handoff timing requires a playlist capture.

## Harness

`targets/Profile/Profile.ino` uses `HS_PROFILE_TARGET=AlienCore` and `HS_PROFILE_WINDOW=32`. The measured checkout's recorded source diff held documentation changes only.
