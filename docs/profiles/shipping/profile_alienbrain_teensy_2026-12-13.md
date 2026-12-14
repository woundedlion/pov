# AlienBrain on-device profile — Teensy 4.0, segmented mode (2026-12-13, **selective -O3**)

Point-in-time capture of the 240-second Phantasm slot. Raw capture `build/prof/alienbrain_ship.log` (a preserved copy, mtime kept, lives in `build/sweep/logs_laneA/alienbrain_ship.log`). Supersedes `profile_alienbrain_teensy_2026-11-20.md`.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM3, 600 MHz |
| Image | Shipping selective `-O3` regions on the `-Os` base, newlib-nano |
| Driver | `POVSegmented<288,4,480>`, segment 0 master, synchronized, flywheel and DMA interrupts enabled |
| Effect | AlienBrain at source `bd07d254722163a127e5cdfc1cd883ea6f28a0f8` |
| Method | 240 s slot, 246 s acquisition, 16 frames per counter dump |
| Reproduce | `HS_TEENSY_PORT=COM3 bash tools/profile_one.sh AlienBrain profile 246 16` from the captured revision |

Captured 2026-12-13 11:13, America/Los_Angeles. Compiler `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `a492a105a69c6c3b7d356aa91a07f41f9dbca67543b2f993d886dcce114251a9`.

Profile image size `FLASH: code:107336, data:153348, headers:8628 free for files:1762304 / RAM1: variables:314176, code:29752, padding:3016 free for local variables:177344 / RAM2: variables:520064 free for malloc/new:4224`.

Shipping Phantasm image size `FLASH: code:1313224, data:447164, headers:9068 free for files:262160 / RAM1: variables:313760, code:172952, padding:23656 free for local variables:13920 / RAM2: variables:520064 free for malloc/new:4224`.

Profile ELF SHA-256 `687d70f5fcf26ab68575e6e15e79f1693ca5be37df03a8be3bbaf7784ad4305e`. Shipping Phantasm ELF SHA-256 `c9432b5535ae8517fe47b0c53ba126fe30ee1808e38afce9aa8b1d99a28370f7`.

Exactness cross-check, frames 897–912. The root counter measured 532903.953 µs, compared with 532,901 µs of draw time (5.54 ppm) Per-window root-vs-wall deltas across the 241 windows run 0.0–10.3 ppm (median 2.5 ppm); the spread is the known frame-start phase-lock and `micros()` truncation scatter, not a drift. The 5 ppm validate gate flags 5.5 ppm at frames 897–912 for that reason alone; every other check passes..

## Frame cadence

**Peak confirmed live render 37.790 ms** at frame 2042 (alien-brain-2 → alien-brain-3). **0/3,826 confirmed live frames spilled** over 62.5 ms. Setup frame 1 took 58.280 ms. Live render averaged 30.113 ms.

Among complete live readouts, the largest window mean was 33.305 ms/frame at frames 897–912. The dominant scope averaged 26.730 ms/frame across those readouts.

The shipping ELF assigns 1,920 revolutions (240 s). The single-effect harness records elapsed microseconds from its initial ISR snapshot at construction. Consecutive ISR intervals include foreground waits and USB output. Draw durations bound frame completions within the readout that crosses 240 s. Frames 2–3827 are confirmed live. The raw file contains 3,864 frames, including 24 confirmed after the boundary.

Boundary resolution leaves 13 frame(s), 3828–3840, with uncertain membership. Their largest render was 35.584 ms and 0 exceeded the budget. The live denominator lies between 3,826 and 3,839. Ranked cells use confirmed frames. Peak and spill count hold under either cutoff.

The renderer covers one quadrant (10,368 pixels). Half a revolution is 62.5 ms, giving 16 display opportunities per second. Render telemetry subtracts `canvas_buffer_wait` from draw time. The driver also waits between draws.

README cells: peak 🟢 37.790 (4), spilled 🟢 0/3826 (0.00%).

README setup frame 1: 58.280 ms.

Versus 2026-11-20 (COM3, source `6cca5fb7`): peak live render 37.554 to 37.790 ms (+0.236 ms, +0.6%), setup frame 1 58.378 to 58.280 ms (-0.098 ms), mean live render 30.103 to 30.113 ms (+0.0%), dominant-scope mean 26.663 to 26.730 ms (+0.3%). Both captures are from COM3 and neither has a spilled frame.

## Phase-by-phase readout

### Entry and setup (frames 1–16)

```
frame                    31.277 ms 18.77 Mcyc 100.0%
  pov_preserve_half      133.33 us  80.0 kcyc   0.4% x0.94 142 us/call
  fx_shader_draw         28.345 ms 17.01 Mcyc  90.6% x1 28345 us/call
    fx_prepare_column    563.12 us 337.9 kcyc   1.8% x144 3.91 us/call
  fx_palette_base_bake   629.37 us 377.6 kcyc   2.0% x1 629 us/call
    fx_palette_rgb_bake  508.03 us 304.8 kcyc   1.6% x1 508 us/call
  fx_prepare_frame       695.37 us 417.2 kcyc   2.2% x1 695 us/call
  fx_advance              1.064 ms 638.4 kcyc   3.4% x1 1064 us/call
    palette_cycle_step   999.90 us 599.9 kcyc   3.2% x1 1000 us/call
  fx_timeline_step        94.76 us  56.9 kcyc   0.3% x1 94.8 us/call
  canvas_clear           101.10 us  60.7 kcyc   0.3% x1 101 us/call
  canvas_buffer_wait       1.52 us    911 cyc   0.0% x1 1.52 us/call
```

Wall min/mean/max was 27.834/31.277/58.283 ms. Render averaged 31.276 ms per frame, including 28.345 ms in `fx_shader_draw`.

This regime leaves 31.224 ms of mean render headroom per display window.

### Window containing the live peak (frames 2033–2048)

```
frame                    32.491 ms 19.49 Mcyc 100.0%
  pov_preserve_half      141.38 us  84.8 kcyc   0.4% x1 141 us/call
  fx_shader_draw         28.414 ms 17.05 Mcyc  87.5% x1 28414 us/call
    fx_prepare_column     1.050 ms 629.7 kcyc   3.2% x144 7.29 us/call
  fx_palette_base_bake    1.683 ms  1.01 Mcyc   5.2% x1 1682 us/call
    fx_palette_rgb_bake   1.543 ms 925.8 kcyc   4.7% x1 1543 us/call
  fx_prepare_frame       695.93 us 417.6 kcyc   2.1% x1 696 us/call
  fx_advance              1.075 ms 645.1 kcyc   3.3% x1 1075 us/call
    palette_cycle_step   995.87 us 597.5 kcyc   3.1% x1 996 us/call
  fx_timeline_step       191.74 us 115.0 kcyc   0.6% x1 192 us/call
  canvas_clear            93.79 us  56.3 kcyc   0.3% x1 93.8 us/call
  canvas_buffer_wait       2.32 us   1.4 kcyc   0.0% x1 2.32 us/call
```

Wall min/mean/max was 30.011/32.491/37.791 ms. Render averaged 32.489 ms per frame, including 28.414 ms in `fx_shader_draw`.

This regime leaves 30.011 ms of mean render headroom per display window.

### Most expensive qualified preset window (frames 3521–3536)

```
frame                    31.402 ms 18.84 Mcyc 100.0%
  pov_preserve_half      143.71 us  86.2 kcyc   0.5% x1 144 us/call
  fx_shader_draw         28.086 ms 16.85 Mcyc  89.4% x1 28086 us/call
    fx_prepare_column    553.70 us 332.2 kcyc   1.8% x144 3.85 us/call
  fx_palette_base_bake    1.048 ms 628.7 kcyc   3.3% x1 1048 us/call
    fx_palette_rgb_bake  919.01 us 551.4 kcyc   2.9% x1 919 us/call
  fx_prepare_frame       693.30 us 416.0 kcyc   2.2% x1 693 us/call
  fx_advance              1.032 ms 619.1 kcyc   3.3% x1 1032 us/call
    palette_cycle_step   971.47 us 582.9 kcyc   3.1% x1 971 us/call
  fx_timeline_step        89.99 us  54.0 kcyc   0.3% x1 90.0 us/call
  canvas_clear            94.15 us  56.5 kcyc   0.3% x1 94.2 us/call
  canvas_buffer_wait       1.78 us   1.1 kcyc   0.0% x1 1.78 us/call
```

Wall min/mean/max was 29.638/31.402/33.124 ms. Render averaged 31.400 ms per frame, including 28.086 ms in `fx_shader_draw`.

This regime leaves 31.100 ms of mean render headroom per display window.

### Highest render outside qualified holds (frames 897–912)

```
frame                    33.306 ms 19.98 Mcyc 100.0%
  pov_preserve_half      141.66 us  85.0 kcyc   0.4% x1 142 us/call
  fx_shader_draw         28.811 ms 17.29 Mcyc  86.5% x1 28811 us/call
    fx_prepare_column     1.051 ms 630.9 kcyc   3.2% x144 7.30 us/call
  fx_palette_base_bake    2.172 ms  1.30 Mcyc   6.5% x1 2172 us/call
    fx_palette_rgb_bake   2.039 ms  1.22 Mcyc   6.1% x1 2039 us/call
  fx_prepare_frame       597.87 us 358.7 kcyc   1.8% x1 598 us/call
  fx_advance              1.092 ms 655.1 kcyc   3.3% x1 1092 us/call
    palette_cycle_step    1.010 ms 606.1 kcyc   3.0% x1 1010 us/call
  fx_timeline_step       195.90 us 117.5 kcyc   0.6% x1 196 us/call
  canvas_clear            92.75 us  55.7 kcyc   0.3% x1 92.8 us/call
  canvas_buffer_wait       1.48 us    890 cyc   0.0% x1 1.48 us/call
```

Wall min/mean/max was 29.652/33.306/37.025 ms. Render averaged 33.305 ms per frame, including 28.811 ms in `fx_shader_draw`.

This regime leaves 29.195 ms of mean render headroom per display window.

### Final complete in-show window (frames 3809–3824)

```
frame                    30.840 ms 18.50 Mcyc 100.0%
  pov_preserve_half      143.20 us  85.9 kcyc   0.5% x1 143 us/call
  fx_shader_draw         26.680 ms 16.01 Mcyc  86.5% x1 26680 us/call
    fx_prepare_column    569.86 us 341.9 kcyc   1.8% x144 3.96 us/call
  fx_palette_base_bake    1.873 ms  1.12 Mcyc   6.1% x1 1873 us/call
    fx_palette_rgb_bake   1.746 ms  1.05 Mcyc   5.7% x1 1746 us/call
  fx_prepare_frame       664.25 us 398.5 kcyc   2.2% x1 664 us/call
  fx_advance              1.085 ms 651.0 kcyc   3.5% x1 1085 us/call
    palette_cycle_step    1.024 ms 614.6 kcyc   3.3% x1 1024 us/call
  fx_timeline_step        91.58 us  54.9 kcyc   0.3% x1 91.6 us/call
  canvas_clear            94.40 us  56.6 kcyc   0.3% x1 94.4 us/call
  canvas_buffer_wait       1.67 us    999 cyc   0.0% x1 1.67 us/call
```

Wall min/mean/max was 28.094/30.840/35.616 ms. Render averaged 30.838 ms per frame, including 26.680 ms in `fx_shader_draw`.

This regime leaves 31.662 ms of mean render headroom per display window.

### Per-preset table

Live peaks and spills include transitions attributed to each serial owner. Each row selects the eligible complete window with the largest dominant-scope cost. Bounds exclude setup and mixed-owner windows. The fps column gives the quantized cadence implied by the worst live render for that owner.

| Preset / shape | Regime | Eligible windows | Frames | V/E/F/I | Blends/frame | Scope ms/frame | Render ms/frame | Live peak ms | fps | Live spilled |
|---|---|--:|---|---|--:|--:|--:|--:|--:|--:|
| alien-brain-4 | held preset | 36 | 3521–3536 | — | — | 28.086 | 31.400 | 36.569 | 16 | 0/1070 |
| alien-brain | held preset | 36 | 321–336 | — | — | 27.899 | 31.473 | 36.877 | 16 | 0/598 |
| alien-brain-2 | held preset | 36 | 1441–1456 | — | — | 27.467 | 30.352 | 37.025 | 16 | 0/1079 |
| alien-brain-3 | held preset | 37 | 2593–2608 | — | — | 26.481 | 30.848 | 37.790 | 16 | 0/1079 |

### Per-pixel figures

The representative window has no complete blend counter for its 10,368 output pixels.

## Column-ISR / DMA marshaling cost

Frames 2033–2048, measured over the separate 999,695 µs interrupt interval. Each row gives calls per frame, min/mean/max cost per call, and CPU share.

```
isr_wake            1151.7/frame  0.500/1.731/25.816 us  3.19%
  isr_pack           143.9/frame  6.176/7.181/9.815 us  1.65%
  isr_dma_submit     143.9/frame  0.641/0.930/0.973 us  0.21%
```

Inclusive wake time leaves 60.506 ms per display window outside the flywheel ISR. Pack and submit run inside wake. Submission starts asynchronous SPI transfer. The 600-byte strobed column has a 230 µs transfer budget at 24 MHz. DMA completion and other interrupts have no separate timing counter.

## Summary ranking

1. `fx_shader_draw` took 28.414 ms/frame (87.5% of draw time).
2. `fx_palette_base_bake` took 1.683 ms/frame (5.2% of draw time).
3. `fx_palette_rgb_bake` took 1.543 ms/frame (4.7% of draw time).

## Caveats

Foreground scopes include interrupt time and instrumentation overhead. The first caller determines where `filter_blend` appears. Mixed-parent and duplicate-name scope totals can overlap. The image uses shipping selective-O3 and authored preset timing. Captured on board COM3 at source `bd07d2547`, the tip recorded in the capture provenance; its diff against `0728acc4d` touches only `patterns/knotwork.shader.json` and `tools/profile_one.sh`, neither of which this effect reads. The working tree held only uncommitted `docs/` and `hardware/phantasm/diffuser/` changes, so the firmware source was clean. Scoped optimization regions include `core/render/scan/shader.h` and the pullback runtime/palette kernels. The single-entry harness measures duration from effect construction. Inter-effect handoff timing requires a playlist capture.

## Harness

`targets/Profile/Profile.ino` uses `HS_PROFILE_TARGET=AlienBrain` and `HS_PROFILE_WINDOW=16`. The measured checkout's recorded source diff held documentation changes only.
