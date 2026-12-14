# KaleidoscopeSmooth on-device profile — Teensy 4.0, segmented mode (2026-12-13, **selective -O3**)

Point-in-time capture of the 240-second Phantasm slot. Raw capture `build/prof/kaleidoscopesmooth_ship.log` (a preserved copy, mtime kept, lives in `build/sweep/logs_laneB/kaleidoscopesmooth_ship.log`). Supersedes `profile_kaleidoscopesmooth_teensy_2026-11-20.md`.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM4, 600 MHz |
| Image | Shipping selective `-O3` regions on the `-Os` base, newlib-nano |
| Driver | `POVSegmented<288,4,480>`, segment 0 master, synchronized, flywheel and DMA interrupts enabled |
| Effect | KaleidoscopeSmooth at source `0728acc4d21424e092f9392a985ff1326277f905` |
| Method | 240 s slot, 243 s acquisition, 16 frames per counter dump |
| Reproduce | `HS_TEENSY_PORT=COM4 bash tools/profile_one.sh KaleidoscopeSmooth profile 243 16` from the captured revision |

Captured 2026-12-13 12:23, America/Los_Angeles. Compiler `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `75a047eee3ae4f9b3cd579876b7814e4641d4cfced4af86a4563019c165bea6d`.

Profile image size `FLASH: code:107464, data:153504, headers:8344 free for files:1762304 / RAM1: variables:314176, code:29752, padding:3016 free for local variables:177344 / RAM2: variables:520064 free for malloc/new:4224`.

Shipping Phantasm image size `FLASH: code:1313224, data:447164, headers:9068 free for files:262160 / RAM1: variables:313760, code:172952, padding:23656 free for local variables:13920 / RAM2: variables:520064 free for malloc/new:4224`.

Profile ELF SHA-256 `3885178d74a25f189f8e453d3c95f1dea9eb13972db2b47625f1121cad53d892`. Shipping Phantasm ELF SHA-256 `657265a47eb24fba8dcb23b76fe9489ec541e98434a15ed429758f196cec059f`.

Exactness cross-check, frames 833–848. The root counter measured 611505.317 µs, compared with 611,505 µs of draw time (0.5 ppm).

## Frame cadence

**Peak confirmed live render 41.482 ms** at frame 307 (coupled-grid). **0/3,825 confirmed live frames spilled** over 62.5 ms. Setup frame 1 took 65.251 ms. Live render averaged 32.087 ms.

Among complete live readouts, the largest window mean was 38.217 ms/frame at frames 833–848. The dominant scope averaged 28.727 ms/frame across those readouts.

The shipping ELF assigns 1,920 revolutions (240 s). The single-effect harness records elapsed microseconds from its initial ISR snapshot at construction. Consecutive ISR intervals include foreground waits and USB output. Draw durations bound frame completions within the readout that crosses 240 s. Frames 2–3826 are confirmed live. The raw file contains 3,864 frames, including 24 confirmed after the boundary.

Boundary resolution leaves 14 frame(s), 3827–3840, with uncertain membership. Their largest render was 36.721 ms and 0 exceeded the budget. The live denominator lies between 3,825 and 3,839. Ranked cells use confirmed frames. Peak and spill count hold under either cutoff.

The renderer covers one quadrant (10,368 pixels). Half a revolution is 62.5 ms, giving 16 display opportunities per second. Render telemetry subtracts `canvas_buffer_wait` from draw time. The driver also waits between draws.

README cells: peak 🟢 41.482 (4), spilled 🟢 0/3825 (0.00%).

README setup frame 1: 65.251 ms.

Versus 2026-11-20 (COM3, source `6cca5fb7`): peak live render 41.435 to 41.482 ms (+0.047 ms, +0.1%), setup frame 1 65.479 to 65.251 ms (-0.228 ms), mean live render 32.508 to 32.087 ms (-1.3%), dominant-scope mean 29.104 to 28.727 ms (-1.3%). The earlier capture was on COM3 and this one on COM4 (boards are interchangeable); neither has a spilled frame.

## Phase-by-phase readout

### Entry and setup (frames 1–16)

```
frame                       34.351 ms 20.61 Mcyc 100.0%
  pov_preserve_half         135.56 us  81.4 kcyc   0.4% x0.94 145 us/call
  fx_shader_draw            31.262 ms 18.76 Mcyc  91.0% x1 31262 us/call
    fx_prepare_column       618.56 us 371.2 kcyc   1.8% x144 4.30 us/call
  fx_palette_base_bake      786.38 us 471.9 kcyc   2.3% x1 786 us/call
    fx_palette_rgb_bake     656.81 us 394.1 kcyc   1.9% x1 657 us/call
  fx_prepare_frame          836.81 us 502.1 kcyc   2.4% x1 837 us/call
  fx_advance                919.56 us 551.8 kcyc   2.7% x1 920 us/call
    palette_cycle_step      861.56 us 517.0 kcyc   2.5% x1 862 us/call
  fx_timeline_step          101.25 us  60.8 kcyc   0.3% x1 101 us/call
  canvas_clear              100.62 us  60.4 kcyc   0.3% x1 101 us/call
  canvas_buffer_wait          2.19 us   1.3 kcyc   0.0% x1 2.19 us/call
```

Wall min/mean/max was 29.939/34.351/65.254 ms. Render averaged 34.349 ms per frame, including 31.262 ms in `fx_shader_draw`.

This regime leaves 28.151 ms of mean render headroom per display window.

### Window containing the live peak (frames 305–320)

```
frame                       36.348 ms 21.81 Mcyc 100.0%
  pov_preserve_half         141.50 us  84.9 kcyc   0.4% x1 142 us/call
  fx_shader_draw            31.487 ms 18.89 Mcyc  86.6% x1 31487 us/call
    fx_prepare_column       659.06 us 395.4 kcyc   1.8% x144 4.58 us/call
  fx_palette_base_bake       2.657 ms  1.59 Mcyc   7.3% x1 2657 us/call
    fx_palette_rgb_bake      2.521 ms  1.51 Mcyc   6.9% x1 2521 us/call
  fx_prepare_frame          751.50 us 450.9 kcyc   2.1% x1 752 us/call
  fx_advance                921.00 us 552.6 kcyc   2.5% x1 921 us/call
    palette_cycle_step      863.94 us 518.4 kcyc   2.4% x1 864 us/call
  fx_timeline_step           99.69 us  59.8 kcyc   0.3% x1 99.7 us/call
  canvas_clear               92.75 us  55.7 kcyc   0.3% x1 92.8 us/call
  canvas_buffer_wait          2.12 us   1.3 kcyc   0.0% x1 2.12 us/call
```

Wall min/mean/max was 31.979/36.347/41.484 ms. Render averaged 36.346 ms per frame, including 31.487 ms in `fx_shader_draw`.

This regime leaves 26.154 ms of mean render headroom per display window.

### Most expensive qualified window of coupled-grid (frames 81–96)

```
frame                       35.977 ms 21.59 Mcyc 100.0%
  pov_preserve_half         140.31 us  84.2 kcyc   0.4% x1 140 us/call
  fx_shader_draw            32.752 ms 19.65 Mcyc  91.0% x1 32752 us/call
    fx_prepare_column       649.12 us 389.5 kcyc   1.8% x144 4.51 us/call
  fx_palette_base_bake       1.074 ms 644.6 kcyc   3.0% x1 1074 us/call
    fx_palette_rgb_bake     937.62 us 562.6 kcyc   2.6% x1 938 us/call
  fx_prepare_frame          700.12 us 420.1 kcyc   1.9% x1 700 us/call
  fx_advance                922.81 us 553.7 kcyc   2.6% x1 923 us/call
    palette_cycle_step      865.94 us 519.6 kcyc   2.4% x1 866 us/call
  fx_timeline_step           96.12 us  57.7 kcyc   0.3% x1 96.1 us/call
  canvas_clear               92.62 us  55.6 kcyc   0.3% x1 92.6 us/call
  canvas_buffer_wait          2.31 us   1.4 kcyc   0.0% x1 2.31 us/call
```

Wall min/mean/max was 32.699/35.977/39.472 ms. Render averaged 35.975 ms per frame, including 32.752 ms in `fx_shader_draw`.

This regime leaves 26.525 ms of mean render headroom per display window.

### Most expensive qualified window of direct-grid (frames 833–848)

```
frame                       38.219 ms 22.93 Mcyc 100.0%
  pov_preserve_half         141.62 us  85.0 kcyc   0.4% x1 142 us/call
  fx_shader_draw            35.057 ms 21.03 Mcyc  91.7% x1 35057 us/call
    fx_prepare_column       773.31 us 464.0 kcyc   2.0% x144 5.37 us/call
  fx_palette_base_bake       1.003 ms 601.8 kcyc   2.6% x1 1003 us/call
    fx_palette_rgb_bake     868.19 us 520.9 kcyc   2.3% x1 868 us/call
  fx_prepare_frame          532.75 us 319.7 kcyc   1.4% x1 533 us/call
  fx_advance                977.88 us 586.7 kcyc   2.6% x1 978 us/call
    palette_cycle_step      904.56 us 542.8 kcyc   2.4% x1 905 us/call
  fx_timeline_step          206.06 us 123.6 kcyc   0.5% x1 206 us/call
  canvas_clear               95.38 us  57.2 kcyc   0.2% x1 95.4 us/call
  canvas_buffer_wait          2.06 us   1.2 kcyc   0.0% x1 2.06 us/call
```

Wall min/mean/max was 35.655/38.219/40.375 ms. Render averaged 38.217 ms per frame, including 35.057 ms in `fx_shader_draw`.

This regime leaves 24.283 ms of mean render headroom per display window.

### Most expensive qualified window of double-map (frames 1937–1952)

```
frame                       34.935 ms 20.96 Mcyc 100.0%
  pov_preserve_half         143.19 us  85.9 kcyc   0.4% x1 143 us/call
  fx_shader_draw            31.006 ms 18.60 Mcyc  88.8% x1 31006 us/call
    fx_prepare_column        1.344 ms 806.6 kcyc   3.8% x144 9.34 us/call
  fx_palette_base_bake       1.541 ms 924.5 kcyc   4.4% x1 1541 us/call
    fx_palette_rgb_bake      1.406 ms 843.6 kcyc   4.0% x1 1406 us/call
  fx_prepare_frame          763.00 us 457.8 kcyc   2.2% x1 763 us/call
  fx_advance                967.56 us 580.6 kcyc   2.8% x1 968 us/call
    palette_cycle_step      890.12 us 534.1 kcyc   2.5% x1 890 us/call
  fx_timeline_step          202.31 us 121.4 kcyc   0.6% x1 202 us/call
  canvas_clear               94.94 us  57.0 kcyc   0.3% x1 94.9 us/call
  canvas_buffer_wait          1.88 us   1.2 kcyc   0.0% x1 1.88 us/call
```

Wall min/mean/max was 33.789/34.934/36.206 ms. Render averaged 34.933 ms per frame, including 31.006 ms in `fx_shader_draw`.

This regime leaves 27.567 ms of mean render headroom per display window.

### Most expensive qualified window of stretched-grid (frames 3105–3120)

```
frame                       32.636 ms 19.58 Mcyc 100.0%
  pov_preserve_half         144.25 us  86.6 kcyc   0.4% x1 144 us/call
  fx_shader_draw            28.876 ms 17.33 Mcyc  88.5% x1 28876 us/call
    fx_prepare_column        1.582 ms 949.0 kcyc   4.8% x144 11.0 us/call
  fx_palette_base_bake       1.394 ms 836.6 kcyc   4.3% x1 1394 us/call
    fx_palette_rgb_bake      1.258 ms 754.9 kcyc   3.9% x1 1258 us/call
  fx_prepare_frame          694.06 us 416.4 kcyc   2.1% x1 694 us/call
  fx_advance                 1.016 ms 609.5 kcyc   3.1% x1 1016 us/call
    palette_cycle_step      935.19 us 561.1 kcyc   2.9% x1 935 us/call
  fx_timeline_step          203.19 us 121.9 kcyc   0.6% x1 203 us/call
  canvas_clear               94.56 us  56.7 kcyc   0.3% x1 94.6 us/call
  canvas_buffer_wait          2.12 us   1.3 kcyc   0.0% x1 2.12 us/call
```

Wall min/mean/max was 30.399/32.636/34.774 ms. Render averaged 32.634 ms per frame, including 28.876 ms in `fx_shader_draw`.

This regime leaves 29.866 ms of mean render headroom per display window.

### Final complete in-show window (frames 3809–3824)

```
frame                       29.559 ms 17.74 Mcyc 100.0%
  pov_preserve_half         142.31 us  85.4 kcyc   0.5% x1 142 us/call
  fx_shader_draw            26.742 ms 16.05 Mcyc  90.5% x1 26742 us/call
    fx_prepare_column       701.94 us 421.2 kcyc   2.4% x144 4.87 us/call
  fx_palette_base_bake      907.75 us 544.7 kcyc   3.1% x1 908 us/call
    fx_palette_rgb_bake     775.38 us 465.3 kcyc   2.6% x1 775 us/call
  fx_prepare_frame          482.81 us 289.7 kcyc   1.6% x1 483 us/call
  fx_advance                893.06 us 535.8 kcyc   3.0% x1 893 us/call
    palette_cycle_step      834.38 us 500.6 kcyc   2.8% x1 834 us/call
  fx_timeline_step           94.69 us  56.8 kcyc   0.3% x1 94.7 us/call
  canvas_clear               92.81 us  55.7 kcyc   0.3% x1 92.8 us/call
  canvas_buffer_wait          1.94 us   1.2 kcyc   0.0% x1 1.94 us/call
```

Wall min/mean/max was 28.213/29.559/30.959 ms. Render averaged 29.557 ms per frame, including 26.742 ms in `fx_shader_draw`.

This regime leaves 32.943 ms of mean render headroom per display window.

### Per-preset table

Live peaks and spills include transitions attributed to each serial owner. Each row selects the eligible complete window with the largest dominant-scope cost. Bounds exclude setup and mixed-owner windows. The fps column gives the quantized cadence implied by the worst live render for that owner.

| Preset / shape | Regime | Eligible windows | Frames | V/E/F/I | Blends/frame | Scope ms/frame | Render ms/frame | Live peak ms | fps | Live spilled |
|---|---|--:|---|---|--:|--:|--:|--:|--:|--:|
| coupled-grid | held preset | 36 | 81–96 | — | — | 32.752 | 35.975 | 41.482 | 16 | 0/598 |
| direct-grid | held preset | 66 | 833–848 | — | — | 35.057 | 38.217 | 40.676 | 16 | 0/1079 |
| double-map | held preset | 67 | 1937–1952 | — | — | 31.006 | 34.933 | 39.531 | 16 | 0/1079 |
| stretched-grid | held preset | 66 | 3105–3120 | — | — | 28.876 | 32.634 | 38.547 | 16 | 0/1069 |

The cycle wraps back to preset 1 at frame 3837, past the confirmed live frames. Per-preset live peaks against 2026-11-20: coupled-grid 41.435 to 41.482 ms (+0.1%), direct-grid 41.061 to 40.676 ms (-0.9%), double-map 39.798 to 39.531 ms (-0.7%), stretched-grid 38.713 to 38.547 ms (-0.4%).

### Per-pixel figures

The representative window has no complete blend counter for its 10,368 output pixels.

## Column-ISR / DMA marshaling cost

Frames 305–320, measured over the separate 998,135 µs interrupt interval. Each row gives calls per frame, min/mean/max cost per call, and CPU share.

```
isr_wake             1149.9/frame  0.500/1.766/18.150 us  3.25%
  isr_pack            143.8/frame  6.900/7.463/10.050 us  1.72%
  isr_dma_submit      143.8/frame  0.615/0.930/1.016 us  0.21%
```

Inclusive wake time leaves 60.469 ms per display window outside the flywheel ISR. Pack and submit run inside wake. Submission starts asynchronous SPI transfer. The 600-byte strobed column has a 230 µs transfer budget at 24 MHz. DMA completion and other interrupts have no separate timing counter.

## Summary ranking

1. `fx_shader_draw` took 31.487 ms/frame (86.6% of draw time).
2. `fx_palette_base_bake` took 2.657 ms/frame (7.3% of draw time).
3. `fx_palette_rgb_bake` took 2.521 ms/frame (6.9% of draw time).

## Caveats

Foreground scopes include interrupt time and instrumentation overhead. The first caller determines where `filter_blend` appears. Mixed-parent and duplicate-name scope totals can overlap. The image uses shipping selective-O3 and authored preset timing. Captured on board COM4 (serial 6362390) from the clean detached worktree `C:/work/temp/Holosphere-sweep-20261213` at master `0728acc4d` (provenance `source_sha` `0728acc4d21424e092f9392a985ff1326277f905`). Per-window root-versus-wall exactness spans 0.0–9.6 ppm. The single-entry harness measures duration from effect construction. Inter-effect handoff timing requires a playlist capture.

## Harness

`targets/Profile/Profile.ino` uses `HS_PROFILE_TARGET=KaleidoscopeSmooth` and `HS_PROFILE_WINDOW=16`. The measured checkout was clean at `0728acc4d`.
