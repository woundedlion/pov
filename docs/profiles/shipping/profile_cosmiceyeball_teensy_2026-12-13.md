# CosmicEyeball on-device profile — Teensy 4.0, segmented mode (2026-12-13, **selective -O3**)

Point-in-time capture of the 60-second Phantasm slot. Raw capture `build/prof/cosmiceyeball_ship.log` (a preserved copy, mtime kept, lives in `build/sweep/logs_laneB/cosmiceyeball_ship.log`). Supersedes `profile_cosmiceyeball_teensy_2026-11-20.md`.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM4, 600 MHz |
| Image | Shipping selective `-O3` regions on the `-Os` base, newlib-nano |
| Driver | `POVSegmented<288,4,480>`, segment 0 master, synchronized, flywheel and DMA interrupts enabled |
| Effect | CosmicEyeball at source `0728acc4d21424e092f9392a985ff1326277f905` |
| Method | 60 s slot, 64 s acquisition, 32 frames per counter dump |
| Reproduce | `HS_TEENSY_PORT=COM4 bash tools/profile_one.sh CosmicEyeball profile 64 32` from the captured revision |

Captured 2026-12-13 12:36, America/Los_Angeles. Compiler `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `813597361c3f4760216f2044dfea92b22c7bf4f5adce6c343f8a5f7d14a6b5f5`.

Profile image size `FLASH: code:102352, data:152452, headers:8364 free for files:1768448 / RAM1: variables:314176, code:29128, padding:3640 free for local variables:177344 / RAM2: variables:520064 free for malloc/new:4224`.

Shipping Phantasm image size `FLASH: code:1313224, data:447164, headers:9068 free for files:262160 / RAM1: variables:313760, code:172952, padding:23656 free for local variables:13920 / RAM2: variables:520064 free for malloc/new:4224`.

Profile ELF SHA-256 `c0540dcdb75cfcb04fdb1ff34775cee7b0e1b8570ff7eac628ed1def919d3508`. Shipping Phantasm ELF SHA-256 `657265a47eb24fba8dcb23b76fe9489ec541e98434a15ed429758f196cec059f`.

Exactness cross-check, frames 1–32. The root counter measured 802488.802 µs, compared with 802,487 µs of draw time (2.2 ppm).

## Frame cadence

**Peak confirmed live render 26.928 ms** at frame 389 (CosmicEyeball). **0/942 confirmed live frames spilled** over 62.5 ms. Setup frame 1 took 45.690 ms. Live render averaged 24.701 ms.

Among complete live readouts, the largest window mean was 25.025 ms/frame at frames 865–896. The dominant scope averaged 22.027 ms/frame across those readouts.

The shipping ELF assigns 480 revolutions (60 s). The single-effect harness records elapsed microseconds from its initial ISR snapshot at construction. Consecutive ISR intervals include foreground waits and USB output. Draw durations bound frame completions within the readout that crosses 60 s. Frames 2–943 are confirmed live. The raw file contains 1,001 frames, including 41 confirmed after the boundary.

Boundary resolution leaves 17 frame(s), 944–960, with uncertain membership. Their largest render was 26.504 ms and 0 exceeded the budget. The live denominator lies between 942 and 959. Ranked cells use confirmed frames. Peak and spill count hold under either cutoff.

The renderer covers one quadrant (10,368 pixels). Half a revolution is 62.5 ms, giving 16 display opportunities per second. Render telemetry subtracts `canvas_buffer_wait` from draw time. The driver also waits between draws.

README cells: peak 🟢 26.928, spilled 🟢 0/942 (0.00%).

README setup frame 1: 45.690 ms.

Versus 2026-11-20 (COM4, source `6cca5fb7`): peak live render 27.513 to 26.928 ms (-0.585 ms, -2.1%), setup frame 1 47.003 to 45.690 ms (-1.313 ms), mean live render 25.260 to 24.701 ms (-2.2%), dominant-scope mean 22.528 to 22.027 ms (-2.2%). Both captures are on COM4; neither has a spilled frame.

## Phase-by-phase readout

### Entry and setup (frames 1–32)

```
frame                       25.078 ms 15.05 Mcyc 100.0%
  pov_preserve_half         142.84 us  85.7 kcyc   0.6% x0.97 147 us/call
  fx_shader_draw            22.531 ms 13.52 Mcyc  89.8% x1 22531 us/call
    fx_prepare_column       809.50 us 485.7 kcyc   3.2% x144 5.62 us/call
  fx_palette_base_bake      561.34 us 336.8 kcyc   2.2% x1 561 us/call
    fx_palette_rgb_bake     447.56 us 268.5 kcyc   1.8% x1 448 us/call
  fx_prepare_frame          423.00 us 253.8 kcyc   1.7% x1 423 us/call
  fx_advance                 1.045 ms 627.1 kcyc   4.2% x1 1045 us/call
    palette_cycle_step      997.47 us 598.5 kcyc   4.0% x1 997 us/call
  fx_timeline_step           87.19 us  52.3 kcyc   0.3% x1 87.2 us/call
  canvas_clear               95.91 us  57.6 kcyc   0.4% x1 95.9 us/call
  canvas_buffer_wait          4.06 us   2.5 kcyc   0.0% x1 4.06 us/call
```

Wall min/mean/max was 23.004/25.077/45.692 ms. Render averaged 25.074 ms per frame, including 22.531 ms in `fx_shader_draw`.

This regime leaves 37.426 ms of mean render headroom per display window.

### Window containing the live peak (frames 385–416)

```
frame                       24.977 ms 14.99 Mcyc 100.0%
  pov_preserve_half         143.28 us  86.0 kcyc   0.6% x1 143 us/call
  fx_shader_draw            22.216 ms 13.33 Mcyc  88.9% x1 22216 us/call
    fx_prepare_column       814.06 us 488.4 kcyc   3.3% x144 5.65 us/call
  fx_palette_base_bake      790.72 us 474.4 kcyc   3.2% x1 791 us/call
    fx_palette_rgb_bake     671.69 us 403.0 kcyc   2.7% x1 672 us/call
  fx_prepare_frame          425.88 us 255.5 kcyc   1.7% x1 426 us/call
  fx_advance                 1.038 ms 622.5 kcyc   4.2% x1 1038 us/call
    palette_cycle_step      991.34 us 594.8 kcyc   4.0% x1 991 us/call
  fx_timeline_step           87.53 us  52.5 kcyc   0.4% x1 87.5 us/call
  canvas_clear               92.16 us  55.3 kcyc   0.4% x1 92.2 us/call
  canvas_buffer_wait          3.81 us   2.3 kcyc   0.0% x1 3.81 us/call
```

Wall min/mean/max was 23.527/24.976/26.929 ms. Render averaged 24.973 ms per frame, including 22.216 ms in `fx_shader_draw`.

This regime leaves 37.527 ms of mean render headroom per display window.

### Final complete in-show window (frames 897–928)

```
frame                       24.880 ms 14.93 Mcyc 100.0%
  pov_preserve_half         144.31 us  86.6 kcyc   0.6% x1 144 us/call
  fx_shader_draw            21.968 ms 13.18 Mcyc  88.3% x1 21968 us/call
    fx_prepare_column       810.62 us 486.4 kcyc   3.3% x144 5.63 us/call
  fx_palette_base_bake      926.47 us 555.9 kcyc   3.7% x1 926 us/call
    fx_palette_rgb_bake     811.06 us 486.6 kcyc   3.3% x1 811 us/call
  fx_prepare_frame          425.19 us 255.1 kcyc   1.7% x1 425 us/call
  fx_advance                 1.046 ms 627.6 kcyc   4.2% x1 1046 us/call
    palette_cycle_step      999.38 us 599.6 kcyc   4.0% x1 999 us/call
  fx_timeline_step           88.16 us  52.9 kcyc   0.4% x1 88.2 us/call
  canvas_clear               91.97 us  55.2 kcyc   0.4% x1 92.0 us/call
  canvas_buffer_wait          4.59 us   2.8 kcyc   0.0% x1 4.59 us/call
```

Wall min/mean/max was 23.351/24.880/26.496 ms. Render averaged 24.875 ms per frame, including 21.968 ms in `fx_shader_draw`.

This regime leaves 37.625 ms of mean render headroom per display window.

### Per-pixel figures

The representative window has no complete blend counter for its 10,368 output pixels.

## Column-ISR / DMA marshaling cost

Frames 385–416, measured over the separate 1,999,801 µs interrupt interval. Each row gives calls per frame, min/mean/max cost per call, and CPU share.

```
isr_wake             1152.0/frame  0.540/1.808/18.643 us  3.33%
  isr_pack            144.0/frame  6.806/7.731/10.281 us  1.78%
  isr_dma_submit      144.0/frame  0.626/0.931/4.123 us  0.21%
```

Inclusive wake time leaves 60.419 ms per display window outside the flywheel ISR. Pack and submit run inside wake. Submission starts asynchronous SPI transfer. The 600-byte strobed column has a 230 µs transfer budget at 24 MHz. DMA completion and other interrupts have no separate timing counter.

## Summary ranking

1. `fx_shader_draw` took 22.216 ms/frame (88.9% of draw time).
2. `fx_advance` took 1.038 ms/frame (4.2% of draw time).
3. `palette_cycle_step` took 0.991 ms/frame (4.0% of draw time).

## Caveats

Foreground scopes include interrupt time and instrumentation overhead. The first caller determines where `filter_blend` appears. Mixed-parent and duplicate-name scope totals can overlap. The image uses shipping selective-O3 and authored preset timing. Captured on board COM4 (serial 6362390) from the clean detached worktree `C:/work/temp/Holosphere-sweep-20261213` at master `0728acc4d` (provenance `source_sha` `0728acc4d21424e092f9392a985ff1326277f905`). Per-window root-versus-wall exactness spans 0.0–7.0 ppm. The single-entry harness measures duration from effect construction. Inter-effect handoff timing requires a playlist capture.

## Harness

`targets/Profile/Profile.ino` uses `HS_PROFILE_TARGET=CosmicEyeball` and `HS_PROFILE_WINDOW=32`. The measured checkout was clean at `0728acc4d`.
