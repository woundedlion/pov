# KaleidoscopeFlowers on-device profile — Teensy 4.0, segmented mode (2026-12-13, **selective -O3**)

Point-in-time capture of the 173-second Phantasm slot. Raw capture `build/prof/kaleidoscopeflowers_ship.log` (a preserved copy, mtime kept, lives in `build/sweep/logs_laneB/kaleidoscopeflowers_ship.log`). Supersedes `profile_kaleidoscopeflowers_teensy_2026-11-20.md`.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM4, 600 MHz |
| Image | Shipping selective `-O3` regions on the `-Os` base, newlib-nano |
| Driver | `POVSegmented<288,4,480>`, segment 0 master, synchronized, flywheel and DMA interrupts enabled |
| Effect | KaleidoscopeFlowers at source `0728acc4d21424e092f9392a985ff1326277f905` |
| Method | 173 s slot, 176 s acquisition, 16 frames per counter dump |
| Reproduce | `HS_TEENSY_PORT=COM4 bash tools/profile_one.sh KaleidoscopeFlowers profile 176 16` from the captured revision |

Captured 2026-12-13 12:34, America/Los_Angeles. Compiler `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `169e3d59d67a08768b63d9adfb60c85c45b99177605ebea08af2dbae32c05fcb`.

Profile image size `FLASH: code:107784, data:153504, headers:9048 free for files:1761280 / RAM1: variables:314176, code:30088, padding:2680 free for local variables:177344 / RAM2: variables:520064 free for malloc/new:4224`.

Shipping Phantasm image size `FLASH: code:1313224, data:447164, headers:9068 free for files:262160 / RAM1: variables:313760, code:172952, padding:23656 free for local variables:13920 / RAM2: variables:520064 free for malloc/new:4224`.

Profile ELF SHA-256 `a0e0a86db0a63b169bd25c15519ba602ad183be58277fbf254ec8ba35a0b44a2`. Shipping Phantasm ELF SHA-256 `657265a47eb24fba8dcb23b76fe9489ec541e98434a15ed429758f196cec059f`.

Exactness cross-check, frames 1953–1968. The root counter measured 646065.965 µs, compared with 646,065 µs of draw time (1.5 ppm).

## Frame cadence

**Peak confirmed live render 44.066 ms** at frame 1960 (fine-grid). **0/2,755 confirmed live frames spilled** over 62.5 ms. Setup frame 1 took 64.986 ms. Live render averaged 35.287 ms.

Among complete live readouts, the largest window mean was 40.378 ms/frame at frames 1953–1968. The dominant scope averaged 31.962 ms/frame across those readouts.

The shipping ELF assigns 1,384 revolutions (173 s). The single-effect harness records elapsed microseconds from its initial ISR snapshot at construction. Consecutive ISR intervals include foreground waits and USB output. Draw durations bound frame completions within the readout that crosses 173 s. Frames 2–2756 are confirmed live. The raw file contains 2,792 frames, including 24 confirmed after the boundary.

Boundary resolution leaves 12 frame(s), 2757–2768, with uncertain membership. Their largest render was 37.029 ms and 0 exceeded the budget. The live denominator lies between 2,755 and 2,767. Ranked cells use confirmed frames. Peak and spill count hold under either cutoff.

The renderer covers one quadrant (10,368 pixels). Half a revolution is 62.5 ms, giving 16 display opportunities per second. Render telemetry subtracts `canvas_buffer_wait` from draw time. The driver also waits between draws.

README cells: peak 🟢 44.066 (3), spilled 🟢 0/2755 (0.00%).

README setup frame 1: 64.986 ms.

Versus 2026-11-20 (COM3, source `6cca5fb7`): peak live render 44.353 to 44.066 ms (-0.287 ms, -0.6%), setup frame 1 63.854 to 64.986 ms (+1.132 ms), mean live render 34.803 to 35.287 ms (+1.4%), dominant-scope mean 31.433 to 31.962 ms (+1.7%). The earlier capture was on COM3 and this one on COM4 (boards are interchangeable); neither has a spilled frame.

## Phase-by-phase readout

### Entry and setup (frames 1–16)

```
frame                       34.948 ms 20.97 Mcyc 100.0%
  pov_preserve_half         131.75 us  79.1 kcyc   0.4% x0.94 141 us/call
  fx_shader_draw            31.737 ms 19.04 Mcyc  90.8% x1 31737 us/call
    fx_prepare_column       633.38 us 380.0 kcyc   1.8% x144 4.40 us/call
  fx_palette_base_bake      794.62 us 476.8 kcyc   2.3% x1 795 us/call
    fx_palette_rgb_bake     668.00 us 400.8 kcyc   1.9% x1 668 us/call
  fx_prepare_frame          842.12 us 505.3 kcyc   2.4% x1 842 us/call
  fx_advance                 1.052 ms 631.0 kcyc   3.0% x1 1052 us/call
    palette_cycle_step      989.69 us 593.8 kcyc   2.8% x1 990 us/call
  fx_timeline_step           91.31 us  54.8 kcyc   0.3% x1 91.3 us/call
  canvas_clear               98.12 us  58.9 kcyc   0.3% x1 98.1 us/call
  canvas_buffer_wait          0.94 us    599 cyc   0.0% x1 0.94 us/call
```

Wall min/mean/max was 31.205/34.947/64.986 ms. Render averaged 34.946 ms per frame, including 31.737 ms in `fx_shader_draw`.

This regime leaves 27.554 ms of mean render headroom per display window.

### Window containing the live peak (frames 1953–1968)

```
frame                       40.379 ms 24.23 Mcyc 100.0%
  pov_preserve_half         139.44 us  83.7 kcyc   0.3% x1 139 us/call
  fx_shader_draw            35.714 ms 21.43 Mcyc  88.4% x1 35714 us/call
    fx_prepare_column        1.635 ms 981.1 kcyc   4.0% x144 11.4 us/call
  fx_palette_base_bake       2.386 ms  1.43 Mcyc   5.9% x1 2386 us/call
    fx_palette_rgb_bake      2.244 ms  1.35 Mcyc   5.6% x1 2244 us/call
  fx_prepare_frame          765.88 us 459.6 kcyc   1.9% x1 766 us/call
  fx_advance                897.56 us 538.5 kcyc   2.2% x1 898 us/call
    palette_cycle_step      821.75 us 493.1 kcyc   2.0% x1 822 us/call
  fx_timeline_step          198.00 us 118.8 kcyc   0.5% x1 198 us/call
  canvas_clear               88.44 us  53.1 kcyc   0.2% x1 88.4 us/call
  canvas_buffer_wait          0.94 us    578 cyc   0.0% x1 0.94 us/call
```

Wall min/mean/max was 37.908/40.379/44.066 ms. Render averaged 40.378 ms per frame, including 35.714 ms in `fx_shader_draw`.

This regime leaves 22.122 ms of mean render headroom per display window.

### Most expensive qualified window of double-map (frames 193–208)

```
frame                       36.593 ms 21.96 Mcyc 100.0%
  pov_preserve_half         142.56 us  85.6 kcyc   0.4% x1 143 us/call
  fx_shader_draw            32.839 ms 19.70 Mcyc  89.7% x1 32839 us/call
    fx_prepare_column       653.31 us 392.0 kcyc   1.8% x144 4.54 us/call
  fx_palette_base_bake       1.545 ms 927.1 kcyc   4.2% x1 1545 us/call
    fx_palette_rgb_bake      1.410 ms 845.8 kcyc   3.9% x1 1410 us/call
  fx_prepare_frame          769.81 us 461.9 kcyc   2.1% x1 770 us/call
  fx_advance                936.25 us 561.8 kcyc   2.6% x1 936 us/call
    palette_cycle_step      875.94 us 525.6 kcyc   2.4% x1 876 us/call
  fx_timeline_step           89.94 us  54.0 kcyc   0.2% x1 89.9 us/call
  canvas_clear               87.81 us  52.7 kcyc   0.2% x1 87.8 us/call
  canvas_buffer_wait          0.88 us    527 cyc   0.0% x1 0.88 us/call
```

Wall min/mean/max was 35.264/36.592/37.854 ms. Render averaged 36.591 ms per frame, including 32.839 ms in `fx_shader_draw`.

This regime leaves 25.909 ms of mean render headroom per display window.

### Most expensive qualified window of open-grid (frames 1633–1648)

```
frame                       38.140 ms 22.88 Mcyc 100.0%
  pov_preserve_half         141.19 us  84.7 kcyc   0.4% x1 141 us/call
  fx_shader_draw            34.445 ms 20.67 Mcyc  90.3% x1 34445 us/call
    fx_prepare_column       627.31 us 376.4 kcyc   1.6% x144 4.36 us/call
  fx_palette_base_bake       1.508 ms 904.8 kcyc   4.0% x1 1508 us/call
    fx_palette_rgb_bake      1.374 ms 824.3 kcyc   3.6% x1 1374 us/call
  fx_prepare_frame          747.00 us 448.2 kcyc   2.0% x1 747 us/call
  fx_advance                938.69 us 563.2 kcyc   2.5% x1 939 us/call
    palette_cycle_step      878.12 us 526.9 kcyc   2.3% x1 878 us/call
  fx_timeline_step           90.38 us  54.2 kcyc   0.2% x1 90.4 us/call
  canvas_clear               89.56 us  53.8 kcyc   0.2% x1 89.6 us/call
  canvas_buffer_wait          0.75 us    485 cyc   0.0% x1 0.75 us/call
```

Wall min/mean/max was 36.109/38.140/39.957 ms. Render averaged 38.139 ms per frame, including 34.445 ms in `fx_shader_draw`.

This regime leaves 24.361 ms of mean render headroom per display window.

### Final complete in-show window (frames 2737–2752)

```
frame                       35.619 ms 21.37 Mcyc 100.0%
  pov_preserve_half         142.94 us  85.8 kcyc   0.4% x1 143 us/call
  fx_shader_draw            32.380 ms 19.43 Mcyc  90.9% x1 32380 us/call
    fx_prepare_column       662.62 us 397.6 kcyc   1.9% x144 4.60 us/call
  fx_palette_base_bake       1.164 ms 698.2 kcyc   3.3% x1 1164 us/call
    fx_palette_rgb_bake      1.028 ms 616.9 kcyc   2.9% x1 1028 us/call
  fx_prepare_frame          576.38 us 345.8 kcyc   1.6% x1 576 us/call
  fx_advance                990.94 us 594.6 kcyc   2.8% x1 991 us/call
    palette_cycle_step      930.19 us 558.1 kcyc   2.6% x1 930 us/call
  fx_timeline_step           92.19 us  55.3 kcyc   0.3% x1 92.2 us/call
  canvas_clear               88.50 us  53.1 kcyc   0.2% x1 88.5 us/call
  canvas_buffer_wait          1.00 us    630 cyc   0.0% x1 1.00 us/call
```

Wall min/mean/max was 34.221/35.619/37.062 ms. Render averaged 35.618 ms per frame, including 32.380 ms in `fx_shader_draw`.

This regime leaves 26.882 ms of mean render headroom per display window.

### Per-preset table

Live peaks and spills include transitions attributed to each serial owner. Each row selects the eligible complete window with the largest dominant-scope cost. Bounds exclude setup and mixed-owner windows. The fps column gives the quantized cadence implied by the worst live render for that owner.

| Preset / shape | Regime | Eligible windows | Frames | V/E/F/I | Blends/frame | Scope ms/frame | Render ms/frame | Live peak ms | fps | Live spilled |
|---|---|--:|---|---|--:|--:|--:|--:|--:|--:|
| double-map | held preset | 36 | 193–208 | — | — | 32.839 | 36.591 | 40.359 | 16 | 0/598 |
| open-grid | held preset | 66 | 1633–1648 | — | — | 34.445 | 38.139 | 40.793 | 16 | 0/1079 |
| fine-grid | held preset | 67 | 1953–1968 | — | — | 35.714 | 40.378 | 44.066 | 16 | 0/1078 |

The cycle wraps back to preset 1 at frame 2758, past the confirmed live frames. Per-preset live peaks against 2026-11-20: double-map 40.180 to 40.359 ms (+0.4%), open-grid 40.270 to 40.793 ms (+1.3%), fine-grid 44.353 to 44.066 ms (-0.6%).

### Per-pixel figures

The representative window has no complete blend counter for its 10,368 output pixels.

## Column-ISR / DMA marshaling cost

Frames 1953–1968, measured over the separate 1,003,782 µs interrupt interval. Each row gives calls per frame, min/mean/max cost per call, and CPU share.

```
isr_wake             1156.4/frame  0.508/1.790/22.625 us  3.30%
  isr_pack            144.6/frame  6.911/7.615/10.341 us  1.75%
  isr_dma_submit      144.6/frame  0.730/0.938/2.061 us  0.21%
```

Inclusive wake time leaves 60.438 ms per display window outside the flywheel ISR. Pack and submit run inside wake. Submission starts asynchronous SPI transfer. The 600-byte strobed column has a 230 µs transfer budget at 24 MHz. DMA completion and other interrupts have no separate timing counter.

## Summary ranking

1. `fx_shader_draw` took 35.714 ms/frame (88.4% of draw time).
2. `fx_palette_base_bake` took 2.386 ms/frame (5.9% of draw time).
3. `fx_palette_rgb_bake` took 2.244 ms/frame (5.6% of draw time).

## Caveats

Foreground scopes include interrupt time and instrumentation overhead. The first caller determines where `filter_blend` appears. Mixed-parent and duplicate-name scope totals can overlap. The image uses shipping selective-O3 and authored preset timing. Captured on board COM4 (serial 6362390) from the clean detached worktree `C:/work/temp/Holosphere-sweep-20261213` at master `0728acc4d` (provenance `source_sha` `0728acc4d21424e092f9392a985ff1326277f905`). Per-window root-versus-wall exactness spans 0.1–9.2 ppm. This capture is the automatic retry: the first attempt failed `profile_one.sh` verification (`NO CONFIG TAG`) and the retry passed. The single-entry harness measures duration from effect construction. Inter-effect handoff timing requires a playlist capture.

## Harness

`targets/Profile/Profile.ino` uses `HS_PROFILE_TARGET=KaleidoscopeFlowers` and `HS_PROFILE_WINDOW=16`. The measured checkout was clean at `0728acc4d`.
