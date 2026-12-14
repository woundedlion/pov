# KaleidoscopeHexBright on-device profile — Teensy 4.0, segmented mode (2026-12-13, **selective -O3**)

Point-in-time capture of the 105-second Phantasm slot. Raw capture `build/prof/kaleidoscopehexbright_ship.log` (a preserved copy, mtime kept, lives in `build/sweep/logs_laneB/kaleidoscopehexbright_ship.log`). Supersedes `profile_kaleidoscopehexbright_teensy_2026-11-20.md`.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM4, 600 MHz |
| Image | Shipping selective `-O3` regions on the `-Os` base, newlib-nano |
| Driver | `POVSegmented<288,4,480>`, segment 0 master, synchronized, flywheel and DMA interrupts enabled |
| Effect | KaleidoscopeHexBright at source `0728acc4d21424e092f9392a985ff1326277f905` |
| Method | 105 s slot, 109 s acquisition, 32 frames per counter dump |
| Reproduce | `HS_TEENSY_PORT=COM4 bash tools/profile_one.sh KaleidoscopeHexBright profile 109 32` from the captured revision |

Captured 2026-12-13 12:26, America/Los_Angeles. Compiler `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `9d6e2204bd319f8b4ca17912442ef1eb957670f72b2cbe21c7c181f9edb4daea`.

Profile image size `FLASH: code:105792, data:152796, headers:8676 free for files:1764352 / RAM1: variables:314176, code:28952, padding:3816 free for local variables:177344 / RAM2: variables:520064 free for malloc/new:4224`.

Shipping Phantasm image size `FLASH: code:1313224, data:447164, headers:9068 free for files:262160 / RAM1: variables:313760, code:172952, padding:23656 free for local variables:13920 / RAM2: variables:520064 free for malloc/new:4224`.

Profile ELF SHA-256 `379b869f6b9208c8fed5fc4e08cd19f195d3015e5eb635285d61ad7bb972c868`. Shipping Phantasm ELF SHA-256 `657265a47eb24fba8dcb23b76fe9489ec541e98434a15ed429758f196cec059f`.

Exactness cross-check, frames 897–928. The root counter measured 1158797.857 µs, compared with 1,158,801 µs of draw time (2.7 ppm).

## Frame cadence

**Peak confirmed live render 41.383 ms** at frame 395 (hex-twin-wave). **0/1,663 confirmed live frames spilled** over 62.5 ms. Setup frame 1 took 58.081 ms. Live render averaged 33.700 ms.

Among complete live readouts, the largest window mean was 36.781 ms/frame at frames 321–352. The dominant scope averaged 28.018 ms/frame across those readouts.

The shipping ELF assigns 840 revolutions (105 s). The single-effect harness records elapsed microseconds from its initial ISR snapshot at construction. Consecutive ISR intervals include foreground waits and USB output. Draw durations bound frame completions within the readout that crosses 105 s. Frames 2–1664 are confirmed live. The raw file contains 1,720 frames, including 40 confirmed after the boundary.

Boundary resolution leaves 16 frame(s), 1665–1680, with uncertain membership. Their largest render was 35.668 ms and 0 exceeded the budget. The live denominator lies between 1,663 and 1,679. Ranked cells use confirmed frames. Peak and spill count hold under either cutoff.

The renderer covers one quadrant (10,368 pixels). Half a revolution is 62.5 ms, giving 16 display opportunities per second. Render telemetry subtracts `canvas_buffer_wait` from draw time. The driver also waits between draws.

README cells: peak 🟢 41.383 (2), spilled 🟢 0/1663 (0.00%).

README setup frame 1: 58.081 ms.

Versus 2026-11-20 (COM3, source `6cca5fb7`): peak live render 42.290 to 41.383 ms (-0.907 ms, -2.1%), setup frame 1 59.706 to 58.081 ms (-1.625 ms), mean live render 34.544 to 33.700 ms (-2.4%), dominant-scope mean 28.697 to 28.018 ms (-2.4%). The earlier capture was on COM3 and this one on COM4 (boards are interchangeable); neither has a spilled frame.

## Phase-by-phase readout

### Entry and setup (frames 1–32)

```
frame                       31.736 ms 19.04 Mcyc 100.0%
  pov_preserve_half         139.69 us  83.8 kcyc   0.4% x0.97 144 us/call
  fx_shader_draw            26.270 ms 15.76 Mcyc  82.8% x1 26270 us/call
    fx_prepare_column       574.03 us 344.4 kcyc   1.8% x144 3.99 us/call
  fx_palette_base_bake      835.62 us 501.4 kcyc   2.6% x1 836 us/call
    fx_palette_rgb_bake     713.38 us 428.0 kcyc   2.2% x1 713 us/call
  fx_prepare_frame           3.110 ms  1.87 Mcyc   9.8% x1 3110 us/call
  fx_advance                996.75 us 598.1 kcyc   3.1% x1 997 us/call
    palette_cycle_step      946.50 us 567.9 kcyc   3.0% x1 946 us/call
  fx_timeline_step           89.94 us  54.0 kcyc   0.3% x1 89.9 us/call
  canvas_clear               95.81 us  57.5 kcyc   0.3% x1 95.8 us/call
  canvas_buffer_wait          2.12 us   1.3 kcyc   0.0% x1 2.12 us/call
```

Wall min/mean/max was 28.987/31.735/58.084 ms. Render averaged 31.733 ms per frame, including 26.270 ms in `fx_shader_draw`.

This regime leaves 30.767 ms of mean render headroom per display window.

### Window containing the live peak (frames 385–416)

```
frame                       36.778 ms 22.07 Mcyc 100.0%
  pov_preserve_half         142.38 us  85.4 kcyc   0.4% x1 142 us/call
  fx_shader_draw            30.192 ms 18.12 Mcyc  82.1% x1 30192 us/call
    fx_prepare_column       608.72 us 365.2 kcyc   1.7% x144 4.23 us/call
  fx_palette_base_bake       2.111 ms  1.27 Mcyc   5.7% x1 2111 us/call
    fx_palette_rgb_bake      1.991 ms  1.19 Mcyc   5.4% x1 1991 us/call
  fx_prepare_frame           3.030 ms  1.82 Mcyc   8.2% x1 3030 us/call
  fx_advance                936.38 us 561.8 kcyc   2.5% x1 936 us/call
    palette_cycle_step      883.25 us 530.0 kcyc   2.4% x1 883 us/call
  fx_timeline_step           86.53 us  51.9 kcyc   0.2% x1 86.5 us/call
  canvas_clear               92.12 us  55.3 kcyc   0.3% x1 92.1 us/call
  canvas_buffer_wait          2.53 us   1.5 kcyc   0.0% x1 2.53 us/call
```

Wall min/mean/max was 32.612/36.777/41.385 ms. Render averaged 36.775 ms per frame, including 30.192 ms in `fx_shader_draw`.

This regime leaves 25.725 ms of mean render headroom per display window.

### Most expensive qualified window of hex-twin-wave-alt (frames 897–928)

```
frame                       36.212 ms 21.73 Mcyc 100.0%
  pov_preserve_half         143.38 us  86.0 kcyc   0.4% x1 143 us/call
  fx_shader_draw            30.305 ms 18.18 Mcyc  83.7% x1 30305 us/call
    fx_prepare_column       920.22 us 552.1 kcyc   2.5% x144 6.39 us/call
  fx_palette_base_bake       1.301 ms 780.6 kcyc   3.6% x1 1301 us/call
    fx_palette_rgb_bake      1.172 ms 703.5 kcyc   3.2% x1 1172 us/call
  fx_prepare_frame           3.082 ms  1.85 Mcyc   8.5% x1 3082 us/call
  fx_advance                902.56 us 541.5 kcyc   2.5% x1 903 us/call
    palette_cycle_step      840.41 us 504.2 kcyc   2.3% x1 840 us/call
  fx_timeline_step          195.97 us 117.6 kcyc   0.5% x1 196 us/call
  canvas_clear               91.50 us  54.9 kcyc   0.3% x1 91.5 us/call
  canvas_buffer_wait          2.62 us   1.6 kcyc   0.0% x1 2.62 us/call
```

Wall min/mean/max was 32.868/36.212/38.895 ms. Render averaged 36.210 ms per frame, including 30.305 ms in `fx_shader_draw`.

This regime leaves 26.290 ms of mean render headroom per display window.

### Final complete in-show window (frames 1633–1664)

```
frame                       35.207 ms 21.12 Mcyc 100.0%
  pov_preserve_half         140.12 us  84.1 kcyc   0.4% x1 140 us/call
  fx_shader_draw            29.040 ms 17.42 Mcyc  82.5% x1 29040 us/call
    fx_prepare_column       580.69 us 348.4 kcyc   1.6% x144 4.03 us/call
  fx_palette_base_bake       1.513 ms 908.0 kcyc   4.3% x1 1513 us/call
    fx_palette_rgb_bake      1.392 ms 835.1 kcyc   4.0% x1 1392 us/call
  fx_prepare_frame           3.190 ms  1.91 Mcyc   9.1% x1 3190 us/call
  fx_advance                950.81 us 570.5 kcyc   2.7% x1 951 us/call
    palette_cycle_step      900.28 us 540.2 kcyc   2.6% x1 900 us/call
  fx_timeline_step           88.09 us  52.9 kcyc   0.3% x1 88.1 us/call
  canvas_clear               92.22 us  55.3 kcyc   0.3% x1 92.2 us/call
  canvas_buffer_wait          2.06 us   1.2 kcyc   0.0% x1 2.06 us/call
```

Wall min/mean/max was 34.026/35.206/36.534 ms. Render averaged 35.205 ms per frame, including 29.040 ms in `fx_shader_draw`.

This regime leaves 27.295 ms of mean render headroom per display window.

### Per-preset table

Live peaks and spills include transitions attributed to each serial owner. Each row selects the eligible complete window with the largest dominant-scope cost. Bounds exclude setup and mixed-owner windows. The fps column gives the quantized cadence implied by the worst live render for that owner.

| Preset / shape | Regime | Eligible windows | Frames | V/E/F/I | Blends/frame | Scope ms/frame | Render ms/frame | Live peak ms | fps | Live spilled |
|---|---|--:|---|---|--:|--:|--:|--:|--:|--:|
| hex-twin-wave | held preset | 17 | 385–416 | — | — | 30.192 | 36.775 | 41.383 | 16 | 0/598 |
| hex-twin-wave-alt | held preset | 33 | 897–928 | — | — | 30.305 | 36.210 | 38.979 | 16 | 0/1065 |

The cycle wraps back to preset 1 at frame 1679, past the confirmed live frames. Per-preset live peaks against 2026-11-20: hex-twin-wave 42.290 to 41.383 ms (-2.1%), hex-twin-wave-alt 39.922 to 38.979 ms (-2.4%).

### Per-pixel figures

The representative window has no complete blend counter for its 10,368 output pixels.

## Column-ISR / DMA marshaling cost

Frames 385–416, measured over the separate 2,000,924 µs interrupt interval. Each row gives calls per frame, min/mean/max cost per call, and CPU share.

```
isr_wake             1152.6/frame  0.500/1.785/19.043 us  3.29%
  isr_pack            144.1/frame  6.726/7.608/10.281 us  1.75%
  isr_dma_submit      144.1/frame  0.643/0.931/2.305 us  0.21%
```

Inclusive wake time leaves 60.444 ms per display window outside the flywheel ISR. Pack and submit run inside wake. Submission starts asynchronous SPI transfer. The 600-byte strobed column has a 230 µs transfer budget at 24 MHz. DMA completion and other interrupts have no separate timing counter.

## Summary ranking

1. `fx_shader_draw` took 30.192 ms/frame (82.1% of draw time).
2. `fx_prepare_frame` took 3.030 ms/frame (8.2% of draw time).
3. `fx_palette_base_bake` took 2.111 ms/frame (5.7% of draw time).

## Caveats

Foreground scopes include interrupt time and instrumentation overhead. The first caller determines where `filter_blend` appears. Mixed-parent and duplicate-name scope totals can overlap. The image uses shipping selective-O3 and authored preset timing. Captured on board COM4 (serial 6362390) from the clean detached worktree `C:/work/temp/Holosphere-sweep-20261213` at master `0728acc4d` (provenance `source_sha` `0728acc4d21424e092f9392a985ff1326277f905`). Per-window root-versus-wall exactness spans 0.3–5.8 ppm. The single-entry harness measures duration from effect construction. Inter-effect handoff timing requires a playlist capture.

## Harness

`targets/Profile/Profile.ino` uses `HS_PROFILE_TARGET=KaleidoscopeHexBright` and `HS_PROFILE_WINDOW=32`. The measured checkout was clean at `0728acc4d`.
