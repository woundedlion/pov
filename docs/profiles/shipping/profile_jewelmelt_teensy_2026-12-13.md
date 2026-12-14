# JewelMelt on-device profile — Teensy 4.0, segmented mode (2026-12-13, **selective -O3**)

Point-in-time capture of the 60-second Phantasm slot. Raw capture `build/prof/jewelmelt_ship.log` (a preserved copy, mtime kept, lives in `build/sweep/logs_laneB/jewelmelt_ship.log`). Supersedes `profile_jewelmelt_teensy_2026-11-20.md`.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM4, 600 MHz |
| Image | Shipping selective `-O3` regions on the `-Os` base, newlib-nano |
| Driver | `POVSegmented<288,4,480>`, segment 0 master, synchronized, flywheel and DMA interrupts enabled |
| Effect | JewelMelt at source `0728acc4d21424e092f9392a985ff1326277f905` |
| Method | 60 s slot, 64 s acquisition, 32 frames per counter dump |
| Reproduce | `HS_TEENSY_PORT=COM4 bash tools/profile_one.sh JewelMelt profile 64 32` from the captured revision |

Captured 2026-12-13 12:38, America/Los_Angeles. Compiler `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `957003217909f3e57b9988c69a24586e17c180c48d568d410cd1b7f67f1f72fe`.

Profile image size `FLASH: code:106256, data:152208, headers:8800 free for files:1764352 / RAM1: variables:314176, code:31064, padding:1704 free for local variables:177344 / RAM2: variables:520064 free for malloc/new:4224`.

Shipping Phantasm image size `FLASH: code:1313224, data:447164, headers:9068 free for files:262160 / RAM1: variables:313760, code:172952, padding:23656 free for local variables:13920 / RAM2: variables:520064 free for malloc/new:4224`.

Profile ELF SHA-256 `348b8ff95139612bd1c37e99a8587e123436a20ecfddcb223230b4d724e31368`. Shipping Phantasm ELF SHA-256 `657265a47eb24fba8dcb23b76fe9489ec541e98434a15ed429758f196cec059f`.

Exactness cross-check, frames 321–352. The root counter measured 1564297.630 µs, compared with 1,564,297 µs of draw time (0.4 ppm).

## Frame cadence

**Peak confirmed live render 54.139 ms** at frame 319 (JewelMelt). **0/949 confirmed live frames spilled** over 62.5 ms. Setup frame 1 took 83.514 ms. Live render averaged 45.343 ms.

Among complete live readouts, the largest window mean was 48.882 ms/frame at frames 321–352. The dominant scope averaged 39.505 ms/frame across those readouts.

The shipping ELF assigns 480 revolutions (60 s). The single-effect harness records elapsed microseconds from its initial ISR snapshot at construction. Consecutive ISR intervals include foreground waits and USB output. Draw durations bound frame completions within the readout that crosses 60 s. Frames 2–950 are confirmed live. The raw file contains 1,000 frames, including 40 confirmed after the boundary.

Boundary resolution leaves 10 frame(s), 951–960, with uncertain membership. Their largest render was 47.197 ms and 0 exceeded the budget. The live denominator lies between 949 and 959. Ranked cells use confirmed frames. Peak and spill count hold under either cutoff.

The renderer covers one quadrant (10,368 pixels). Half a revolution is 62.5 ms, giving 16 display opportunities per second. Render telemetry subtracts `canvas_buffer_wait` from draw time. The driver also waits between draws.

README cells: peak 🟢 54.139, spilled 🟢 0/949 (0.00%).

README setup frame 1: 83.514 ms.

Versus 2026-11-20 (COM4, source `6cca5fb7`): peak live render 53.778 to 54.139 ms (+0.361 ms, +0.7%), setup frame 1 83.605 to 83.514 ms (-0.091 ms), mean live render 45.185 to 45.343 ms (+0.3%), dominant-scope mean 39.264 to 39.505 ms (+0.6%). Both captures are on COM4; neither has a spilled frame.

## Phase-by-phase readout

### Entry and setup (frames 1–32)

```
frame                       45.668 ms 27.40 Mcyc 100.0%
  pov_preserve_half         134.25 us  80.6 kcyc   0.3% x0.97 139 us/call
  fx_shader_draw            40.194 ms 24.12 Mcyc  88.0% x1 40194 us/call
    fx_prepare_column       552.78 us 331.7 kcyc   1.2% x144 3.84 us/call
  fx_palette_base_bake      878.22 us 526.9 kcyc   1.9% x1 878 us/call
    fx_palette_rgb_bake     731.22 us 438.7 kcyc   1.6% x1 731 us/call
  fx_prepare_frame           3.136 ms  1.88 Mcyc   6.9% x1 3136 us/call
  fx_advance                974.94 us 585.0 kcyc   2.1% x1 975 us/call
    palette_cycle_step      922.78 us 553.7 kcyc   2.0% x1 923 us/call
  fx_timeline_step           88.16 us  52.9 kcyc   0.2% x1 88.2 us/call
  canvas_clear               99.81 us  59.9 kcyc   0.2% x1 99.8 us/call
  canvas_buffer_wait          2.59 us   1.6 kcyc   0.0% x1 2.59 us/call
```

Wall min/mean/max was 42.494/45.668/83.517 ms. Render averaged 45.665 ms per frame, including 40.194 ms in `fx_shader_draw`.

This regime leaves 16.835 ms of mean render headroom per display window.

### Window containing the live peak (frames 289–320)

```
frame                       47.707 ms 28.62 Mcyc 100.0%
  pov_preserve_half         137.75 us  82.7 kcyc   0.3% x1 138 us/call
  fx_shader_draw            40.416 ms 24.25 Mcyc  84.7% x1 40416 us/call
    fx_prepare_column       554.41 us 332.6 kcyc   1.2% x144 3.85 us/call
  fx_palette_base_bake       2.724 ms  1.63 Mcyc   5.7% x1 2724 us/call
    fx_palette_rgb_bake      2.576 ms  1.55 Mcyc   5.4% x1 2576 us/call
  fx_prepare_frame           3.187 ms  1.91 Mcyc   6.7% x1 3187 us/call
  fx_advance                893.31 us 536.0 kcyc   1.9% x1 893 us/call
    palette_cycle_step      842.97 us 505.8 kcyc   1.8% x1 843 us/call
  fx_timeline_step           90.72 us  54.4 kcyc   0.2% x1 90.7 us/call
  canvas_clear               96.97 us  58.2 kcyc   0.2% x1 97.0 us/call
  canvas_buffer_wait          2.91 us   1.8 kcyc   0.0% x1 2.91 us/call
```

Wall min/mean/max was 43.262/47.706/54.141 ms. Render averaged 47.704 ms per frame, including 40.416 ms in `fx_shader_draw`.

This regime leaves 14.796 ms of mean render headroom per display window.

### Final complete in-show window (frames 897–928)

```
frame                       46.472 ms 27.88 Mcyc 100.0%
  pov_preserve_half         137.91 us  82.8 kcyc   0.3% x1 138 us/call
  fx_shader_draw            40.458 ms 24.27 Mcyc  87.1% x1 40458 us/call
    fx_prepare_column       585.34 us 351.2 kcyc   1.3% x144 4.06 us/call
  fx_palette_base_bake       1.496 ms 897.8 kcyc   3.2% x1 1496 us/call
    fx_palette_rgb_bake      1.345 ms 807.1 kcyc   2.9% x1 1345 us/call
  fx_prepare_frame           3.099 ms  1.86 Mcyc   6.7% x1 3099 us/call
  fx_advance                934.53 us 560.7 kcyc   2.0% x1 935 us/call
    palette_cycle_step      884.28 us 530.6 kcyc   1.9% x1 884 us/call
  fx_timeline_step           85.47 us  51.3 kcyc   0.2% x1 85.5 us/call
  canvas_clear               95.66 us  57.4 kcyc   0.2% x1 95.7 us/call
  canvas_buffer_wait          2.69 us   1.6 kcyc   0.0% x1 2.69 us/call
```

Wall min/mean/max was 42.982/46.472/49.765 ms. Render averaged 46.470 ms per frame, including 40.458 ms in `fx_shader_draw`.

This regime leaves 16.030 ms of mean render headroom per display window.

### Per-pixel figures

The representative window has no complete blend counter for its 10,368 output pixels.

## Column-ISR / DMA marshaling cost

Frames 289–320, measured over the separate 2,001,436 µs interrupt interval. Each row gives calls per frame, min/mean/max cost per call, and CPU share.

```
isr_wake             1152.9/frame  0.505/1.781/17.825 us  3.28%
  isr_pack            144.1/frame  6.853/7.550/10.476 us  1.73%
  isr_dma_submit      144.1/frame  0.718/0.941/7.955 us  0.21%
```

Inclusive wake time leaves 60.450 ms per display window outside the flywheel ISR. Pack and submit run inside wake. Submission starts asynchronous SPI transfer. The 600-byte strobed column has a 230 µs transfer budget at 24 MHz. DMA completion and other interrupts have no separate timing counter.

## Summary ranking

1. `fx_shader_draw` took 40.416 ms/frame (84.7% of draw time).
2. `fx_prepare_frame` took 3.187 ms/frame (6.7% of draw time).
3. `fx_palette_base_bake` took 2.724 ms/frame (5.7% of draw time).

## Caveats

Foreground scopes include interrupt time and instrumentation overhead. The first caller determines where `filter_blend` appears. Mixed-parent and duplicate-name scope totals can overlap. The image uses shipping selective-O3 and authored preset timing. Captured on board COM4 (serial 6362390) from the clean detached worktree `C:/work/temp/Holosphere-sweep-20261213` at master `0728acc4d` (provenance `source_sha` `0728acc4d21424e092f9392a985ff1326277f905`). Per-window root-versus-wall exactness spans 0.2–3.9 ppm. The single-entry harness measures duration from effect construction. Inter-effect handoff timing requires a playlist capture.

## Harness

`targets/Profile/Profile.ino` uses `HS_PROFILE_TARGET=JewelMelt` and `HS_PROFILE_WINDOW=32`. The measured checkout was clean at `0728acc4d`.
