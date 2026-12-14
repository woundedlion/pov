# KaleidoscopeMelt on-device profile — Teensy 4.0, segmented mode (2026-12-13, **selective -O3**)

Point-in-time capture of the 60-second Phantasm slot. Raw capture `build/prof/kaleidoscopemelt_ship.log` (a preserved copy, mtime kept, lives in `build/sweep/logs_laneB/kaleidoscopemelt_ship.log`). Supersedes `profile_kaleidoscopemelt_teensy_2026-11-20.md`.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM4, 600 MHz |
| Image | Shipping selective `-O3` regions on the `-Os` base, newlib-nano |
| Driver | `POVSegmented<288,4,480>`, segment 0 master, synchronized, flywheel and DMA interrupts enabled |
| Effect | KaleidoscopeMelt at source `0728acc4d21424e092f9392a985ff1326277f905` |
| Method | 60 s slot, 64 s acquisition, 32 frames per counter dump |
| Reproduce | `HS_TEENSY_PORT=COM4 bash tools/profile_one.sh KaleidoscopeMelt profile 64 32` from the captured revision |

Captured 2026-12-13 12:39, America/Los_Angeles. Compiler `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `894ee5f2ca85a7ae1feffcf564428809f57fc37055fd1bbdb8cda0cb765328e4`.

Profile image size `FLASH: code:101472, data:152488, headers:9208 free for files:1768448 / RAM1: variables:314144, code:30152, padding:2616 free for local variables:177376 / RAM2: variables:520064 free for malloc/new:4224`.

Shipping Phantasm image size `FLASH: code:1313224, data:447164, headers:9068 free for files:262160 / RAM1: variables:313760, code:172952, padding:23656 free for local variables:13920 / RAM2: variables:520064 free for malloc/new:4224`.

Profile ELF SHA-256 `91dcf1245ca6cd08d142ff0bcb59ad716bdf6d6a9aa5cc5141364df970cdc7f4`. Shipping Phantasm ELF SHA-256 `657265a47eb24fba8dcb23b76fe9489ec541e98434a15ed429758f196cec059f`.

Exactness cross-check, frames 193–224. The root counter measured 1572170.302 µs, compared with 1,572,168 µs of draw time (1.5 ppm).

## Frame cadence

**Peak confirmed live render 51.291 ms** at frame 193 (KaleidoscopeMelt). **0/950 confirmed live frames spilled** over 62.5 ms. Setup frame 1 took 81.196 ms. Live render averaged 47.195 ms.

Among complete live readouts, the largest window mean was 49.129 ms/frame at frames 193–224. The dominant scope averaged 43.041 ms/frame across those readouts.

The shipping ELF assigns 480 revolutions (60 s). The single-effect harness records elapsed microseconds from its initial ISR snapshot at construction. Consecutive ISR intervals include foreground waits and USB output. Draw durations bound frame completions within the readout that crosses 60 s. Frames 2–951 are confirmed live. The raw file contains 1,000 frames, including 40 confirmed after the boundary.

Boundary resolution leaves 9 frame(s), 952–960, with uncertain membership. Their largest render was 49.806 ms and 0 exceeded the budget. The live denominator lies between 950 and 959. Ranked cells use confirmed frames. Peak and spill count hold under either cutoff.

The renderer covers one quadrant (10,368 pixels). Half a revolution is 62.5 ms, giving 16 display opportunities per second. Render telemetry subtracts `canvas_buffer_wait` from draw time. The driver also waits between draws.

README cells: peak 🟢 51.291, spilled 🟢 0/950 (0.00%).

README setup frame 1: 81.196 ms.

Versus 2026-11-20 (COM4, source `6cca5fb7`): peak live render 51.489 to 51.291 ms (-0.198 ms, -0.4%), setup frame 1 81.763 to 81.196 ms (-0.567 ms), mean live render 47.367 to 47.195 ms (-0.4%), dominant-scope mean 43.100 to 43.041 ms (-0.1%). Both captures are on COM4; neither has a spilled frame.

## Phase-by-phase readout

### Entry and setup (frames 1–32)

```
frame                       46.953 ms 28.17 Mcyc 100.0%
  pov_preserve_half         133.19 us  79.9 kcyc   0.3% x0.97 137 us/call
  fx_shader_draw            42.738 ms 25.64 Mcyc  91.0% x1 42738 us/call
    fx_prepare_column       500.88 us 300.5 kcyc   1.1% x144 3.48 us/call
  fx_palette_base_bake      329.38 us 197.6 kcyc   0.7% x1 329 us/call
  fx_prepare_frame           2.447 ms  1.47 Mcyc   5.2% x1 2448 us/call
  fx_advance                972.62 us 583.6 kcyc   2.1% x1 973 us/call
    palette_cycle_step      929.06 us 557.4 kcyc   2.0% x1 929 us/call
  fx_timeline_step           97.12 us  58.3 kcyc   0.2% x1 97.1 us/call
  canvas_clear              101.53 us  60.9 kcyc   0.2% x1 102 us/call
  canvas_buffer_wait          1.69 us   1.0 kcyc   0.0% x1 1.69 us/call
```

Wall min/mean/max was 44.344/46.953/81.200 ms. Render averaged 46.952 ms per frame, including 42.738 ms in `fx_shader_draw`.

This regime leaves 15.548 ms of mean render headroom per display window.

### Window containing the live peak (frames 193–224)

```
frame                       49.130 ms 29.48 Mcyc 100.0%
  pov_preserve_half         137.62 us  82.6 kcyc   0.3% x1 138 us/call
  fx_shader_draw            44.976 ms 26.99 Mcyc  91.5% x1 44976 us/call
    fx_prepare_column       496.53 us 297.9 kcyc   1.0% x144 3.45 us/call
  fx_palette_base_bake      343.34 us 206.0 kcyc   0.7% x1 343 us/call
  fx_prepare_frame           2.458 ms  1.48 Mcyc   5.0% x1 2458 us/call
  fx_advance                882.97 us 529.8 kcyc   1.8% x1 883 us/call
    palette_cycle_step      842.19 us 505.3 kcyc   1.7% x1 842 us/call
  fx_timeline_step           96.31 us  57.8 kcyc   0.2% x1 96.3 us/call
  canvas_clear               96.81 us  58.1 kcyc   0.2% x1 96.8 us/call
  canvas_buffer_wait          1.53 us    933 cyc   0.0% x1 1.53 us/call
```

Wall min/mean/max was 48.111/49.130/51.292 ms. Render averaged 49.129 ms per frame, including 44.976 ms in `fx_shader_draw`.

This regime leaves 13.371 ms of mean render headroom per display window.

### Final complete in-show window (frames 897–928)

```
frame                       48.331 ms 29.00 Mcyc 100.0%
  pov_preserve_half         137.41 us  82.4 kcyc   0.3% x1 137 us/call
  fx_shader_draw            44.123 ms 26.47 Mcyc  91.3% x1 44123 us/call
    fx_prepare_column       502.28 us 301.4 kcyc   1.0% x144 3.49 us/call
  fx_palette_base_bake      345.12 us 207.1 kcyc   0.7% x1 345 us/call
  fx_prepare_frame           2.505 ms  1.50 Mcyc   5.2% x1 2505 us/call
  fx_advance                897.69 us 538.6 kcyc   1.9% x1 898 us/call
    palette_cycle_step      854.06 us 512.5 kcyc   1.8% x1 854 us/call
  fx_timeline_step           96.31 us  57.8 kcyc   0.2% x1 96.3 us/call
  canvas_clear               97.84 us  58.7 kcyc   0.2% x1 97.8 us/call
  canvas_buffer_wait          1.62 us    988 cyc   0.0% x1 1.62 us/call
```

Wall min/mean/max was 45.931/48.330/50.427 ms. Render averaged 48.329 ms per frame, including 44.123 ms in `fx_shader_draw`.

This regime leaves 14.171 ms of mean render headroom per display window.

### Per-pixel figures

The representative window has no complete blend counter for its 10,368 output pixels.

## Column-ISR / DMA marshaling cost

Frames 193–224, measured over the separate 1,999,187 µs interrupt interval. Each row gives calls per frame, min/mean/max cost per call, and CPU share.

```
isr_wake             1151.6/frame  0.598/1.795/14.590 us  3.31%
  isr_pack            143.9/frame  6.911/7.651/10.471 us  1.76%
  isr_dma_submit      143.9/frame  0.616/0.933/6.000 us  0.21%
```

Inclusive wake time leaves 60.431 ms per display window outside the flywheel ISR. Pack and submit run inside wake. Submission starts asynchronous SPI transfer. The 600-byte strobed column has a 230 µs transfer budget at 24 MHz. DMA completion and other interrupts have no separate timing counter.

## Summary ranking

1. `fx_shader_draw` took 44.976 ms/frame (91.5% of draw time).
2. `fx_prepare_frame` took 2.458 ms/frame (5.0% of draw time).
3. `fx_advance` took 0.883 ms/frame (1.8% of draw time).

## Caveats

Foreground scopes include interrupt time and instrumentation overhead. The first caller determines where `filter_blend` appears. Mixed-parent and duplicate-name scope totals can overlap. The image uses shipping selective-O3 and authored preset timing. Captured on board COM4 (serial 6362390) from the clean detached worktree `C:/work/temp/Holosphere-sweep-20261213` at master `0728acc4d` (provenance `source_sha` `0728acc4d21424e092f9392a985ff1326277f905`). Per-window root-versus-wall exactness spans 0.2–4.2 ppm. The single-entry harness measures duration from effect construction. Inter-effect handoff timing requires a playlist capture.

## Harness

`targets/Profile/Profile.ino` uses `HS_PROFILE_TARGET=KaleidoscopeMelt` and `HS_PROFILE_WINDOW=32`. The measured checkout was clean at `0728acc4d`.
