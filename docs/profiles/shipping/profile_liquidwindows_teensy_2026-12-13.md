# LiquidWindows on-device profile — Teensy 4.0, segmented mode (2026-12-13, **selective -O3**)

Point-in-time snapshot (regenerate with `just profile LiquidWindows`). Point-in-time capture of the 60-second Phantasm slot. Raw capture: `build/prof/liquidwindows_ship.log` (a copy lives in `build/sweep/logs_laneA/`). Supersedes `profile_liquidwindows_teensy_2026-11-20.md`.

## Setup

| | |
|---|---|
| Hardware | Teensy 4.0 on COM3 (serial 6362410) @ 600 MHz, POV segmented mode, flywheel + DMA ISRs live |
| Image | `profile` env: shipping selective `-O3` regions on the `-Os` base, newlib-nano. The shader scan path (`core/render/scan/shader.h`) and the pullback runtime and palette kernels carry `HS_O3` regions |
| Driver | `POVSegmented<288, 4, 480>`, board = segment 0 master, synchronized |
| Effect | LiquidWindows 288×144, single-entry playlist, source `868b1ed23d379a97b05c5b1dca81723a0d1b2f32` |
| Method | `HS_PROFILE` cycle scopes, window = 32 frames, 60 s slot, 64 s acquisition (`profile_sweep.sh g5_ship`) |
| Reproduce | `just profile LiquidWindows`; exact: `HS_TEENSY_PORT=COM3 bash tools/profile_one.sh LiquidWindows profile 64 32` |

Captured 2026-12-13 11:48, America/Los_Angeles (mtime of the raw log). Compiler `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `5c608b277244b77b58ad7def753e952bc378098378d81ff1f81e26b7e6f57a2e`.

Image size, profile image: `FLASH: code:103368, data:153540, headers:8308 free for files:1766400 / RAM1: variables:314176, code:30152, padding:2616 free for local variables:177344 / RAM2: variables:520064 free for malloc/new:4224`.

Image size, shipping Phantasm image: `FLASH: code:1313224, data:447164, headers:9068 free for files:262160 / RAM1: variables:313760, code:172952, padding:23656 free for local variables:13920 / RAM2: variables:520064 free for malloc/new:4224`.

Profile ELF SHA-256 `25a6c596cdafb5552d72ada4c343197c366cd18951eefeac986c90ae2b26eb67`. Shipping Phantasm ELF SHA-256 `89c49b96c7542716f5a78171794434bed9903f21e41ab0653ffc2b7fa30490c3`.

Exactness cross-check: window frames 225–256 root counter cyc ÷ 600 MHz is 1,256,437.8 µs against a measured wall sum of 1,256,442 µs, within **3.3 ppm** (`tools/parse_profile.py ... validate`). Across all 31 windows the per-window delta spans 0.1–4.8 ppm.

## Frame cadence

**Pass aggregate** (`parse_profile.py ... windows` footer): `fx_shader_draw` avg 32.66 ms/f, worst window 34.37 ms/f (frames 225-256), peak frame render 68.27 ms (frame 1), spilled 1/992 frames (0.10%). The pass spill is setup frame 1; it is outside the ranked show-slot figures below.

**Peak confirmed live render 45.036 ms** at frame 249. **0/947 confirmed live frames spilled** past 62.5 ms. Setup frame 1 took 68.270 ms render and 68.273 ms wall. Live render averaged 36.473 ms. Among complete live readouts, the largest window mean was 39.419 ms/frame at frames 321–352; the lowest was 34.384 ms/frame at frames 609–640. The dominant scope averaged 32.596 ms/frame across those readouts.

Against the 2026-11-20 capture (source `6cca5fb7f`), peak steady render moved from 42.228 to 45.036 ms (+6.6%), mean live render from 34.241 to 36.473 ms (+6.5%), the dominant-scope mean from 31.115 to 32.596 ms/frame (+4.8%), and setup frame 1 from 64.841 to 68.270 ms (+5.3%). At least one of these moved by more than 5%.

The shipping ELF assigns 480 revolutions (60 s) at 480 RPM. The single-effect harness measures elapsed time from construction, using the first window's clock and successive ISR interval durations; the readouts ending at frames 928 and 960 bracket the cutoff at 58.413 s and 60.413 s. Per-frame wall durations bound the completions inside that window, confirming frames 929–948 before the boundary. Frames 2–948 are confirmed live. The raw file contains 1,000 frames, including 40 past the boundary window.

Boundary resolution leaves 12 frame(s), 949–960, with uncertain membership. Their largest render was 39.564 ms and 0 exceeded the budget. The live denominator lies between 947 and 959. Ranked cells use confirmed frames; peak and spill count hold under either cutoff.

The renderer covers one quadrant (10,368 pixels). A display window is 62.5 ms, giving 16 display opportunities per second. Live render held between 31.9 and 45.0 ms, so every confirmed frame fit one window, with 17.464 ms of margin at the worst frame. Render telemetry subtracts `canvas_buffer_wait` from draw time; the scope is the round-up idle to the next display flip, by design, and the driver also waits between draws.

README cells: peak 🟢 45.036, spilled 🟢 0/947 (0.00%).

README setup frame 1: 68.270 ms.

## Phase-by-phase readout

Phase schedule: LiquidWindows runs one configuration for the whole slot with no authored preset change. Window-mean render drifts slowly, from 34.38 ms (frames 609–640) to 39.42 ms (frames 321–352); the dominant scope spans 31.15–34.37 ms/frame.

### Entry and setup (frames 1–32)

```
frame                    37.433 ms 22.46 Mcyc 100.0%
  pov_preserve_half      136.28 us  81.8 kcyc   0.4% x0.97 141 us/call
  fx_shader_draw         33.707 ms 20.22 Mcyc  90.0% x1 33707 us/call
    fx_prepare_column     1.283 ms 769.5 kcyc   3.4% x144 8.91 us/call
  fx_palette_base_bake   841.53 us 504.9 kcyc   2.2% x1 842 us/call
    fx_palette_rgb_bake  716.62 us 430.0 kcyc   1.9% x1 717 us/call
  fx_prepare_frame       641.91 us 385.2 kcyc   1.7% x1 642 us/call
  fx_advance              1.873 ms  1.12 Mcyc   5.0% x1 1873 us/call
    palette_cycle_step    1.863 ms  1.12 Mcyc   5.0% x1 1863 us/call
  fx_timeline_step        15.44 us   9.3 kcyc   0.0% x1 15.4 us/call
  canvas_clear            95.59 us  57.4 kcyc   0.3% x1 95.6 us/call
  canvas_buffer_wait       1.22 us    747 cyc   0.0% x1 1.22 us/call
```

Wall min/mean/max was 33.595/37.433/68.273 ms. Render averaged 37.432 ms per frame, including 33.707 ms in `fx_shader_draw`.

Frame 1 rendered in 68.270 ms, over the display window, and is excluded from the ranked cells; the remaining 31 frames of this window average 36.437 ms. This regime leaves 25.068 ms of mean render headroom per display window.

### Window containing the live peak (frames 225–256)

```
frame                    39.264 ms 23.56 Mcyc 100.0%
  pov_preserve_half      140.00 us  84.0 kcyc   0.4% x1 140 us/call
  fx_shader_draw         34.367 ms 20.62 Mcyc  87.5% x1 34367 us/call
    fx_prepare_column     1.384 ms 830.6 kcyc   3.5% x144 9.61 us/call
  fx_palette_base_bake    2.090 ms  1.25 Mcyc   5.3% x1 2090 us/call
    fx_palette_rgb_bake   1.970 ms  1.18 Mcyc   5.0% x1 1970 us/call
  fx_prepare_frame       738.72 us 443.2 kcyc   1.9% x1 739 us/call
  fx_advance              1.706 ms  1.02 Mcyc   4.3% x1 1706 us/call
    palette_cycle_step    1.696 ms  1.02 Mcyc   4.3% x1 1696 us/call
  fx_timeline_step        15.50 us   9.3 kcyc   0.0% x1 15.5 us/call
  canvas_clear            88.97 us  53.4 kcyc   0.2% x1 89.0 us/call
  canvas_buffer_wait       1.19 us    719 cyc   0.0% x1 1.19 us/call
```

Wall min/mean/max was 35.650/39.263/45.037 ms. Render averaged 39.262 ms per frame, including 34.367 ms in `fx_shader_draw`.

The peak live frame, 45.036 ms at frame 249, sits in this window. This regime leaves 23.238 ms of mean render headroom per display window.

### Final complete in-show window (frames 897–928)

```
frame                    36.784 ms 22.07 Mcyc 100.0%
  pov_preserve_half      141.00 us  84.6 kcyc   0.4% x1 141 us/call
  fx_shader_draw         32.855 ms 19.71 Mcyc  89.3% x1 32856 us/call
    fx_prepare_column     1.366 ms 819.8 kcyc   3.7% x144 9.49 us/call
  fx_palette_base_bake    1.269 ms 761.3 kcyc   3.4% x1 1269 us/call
    fx_palette_rgb_bake   1.145 ms 686.9 kcyc   3.1% x1 1145 us/call
  fx_prepare_frame       590.38 us 354.2 kcyc   1.6% x1 590 us/call
  fx_advance              1.710 ms  1.03 Mcyc   4.6% x1 1710 us/call
    palette_cycle_step    1.700 ms  1.02 Mcyc   4.6% x1 1700 us/call
  fx_timeline_step        14.75 us   8.9 kcyc   0.0% x1 14.8 us/call
  canvas_clear            89.62 us  53.8 kcyc   0.2% x1 89.6 us/call
  canvas_buffer_wait       1.19 us    729 cyc   0.0% x1 1.19 us/call
```

Wall min/mean/max was 34.185/36.783/39.584 ms. Render averaged 36.782 ms per frame, including 32.855 ms in `fx_shader_draw`.

This regime leaves 25.718 ms of mean render headroom per display window.

### Per-pixel figures

The representative window has no complete blend counter for its 10,368 output pixels.

## Column-ISR / DMA marshaling cost

Frames 225–256, measured over the separate 1,999,631 µs interrupt interval. Each row gives calls per frame, min/mean/max cost per call, and CPU share.

```
isr_wake             1151.9/frame  0.580/1.780/24.285 us  3.28%
  isr_pack            144.0/frame  6.751/7.493/10.203 us  1.72%
  isr_dma_submit      144.0/frame  0.603/0.936/0.991 us  0.21%
```

- Pack costs 7.493 µs per call on average against 0.936 µs for the DMA submit (1.72% and 0.21% of CPU).
- Submission starts asynchronous SPI transfer. The 600-byte strobed column has a 230 µs transfer budget at 24 MHz; the wire time overlaps foreground work.
- Inclusive `isr_wake` takes 3.28% of CPU, leaving 60.450 ms of each 62.5 ms display window outside the flywheel ISR. Pack and submit run nested inside wake and are not added to it. Render telemetry already includes ISR time, so the worst live frame (45.036 ms) is compared with the 62.5 ms window directly: 17.464 ms of margin, no speedup required in any phase. DMA completion and other interrupts have no separate timing counter.

## Summary ranking

1. `fx_shader_draw` took 34.367 ms/frame (87.5% of draw time).
2. `fx_palette_base_bake` took 2.090 ms/frame (5.3% of draw time).
3. `fx_palette_rgb_bake` took 1.970 ms/frame (5.0% of draw time).

This report makes no WASM or native comparison.

## Caveats

- All scopes absorb ISR time (CYCCNT free-runs), and instrumentation adds its own overhead.
- `filter_blend` parents under whichever scope first enters it; this effect's windows carry no blend counter.
- Selective-O3: the shader scan path (`core/render/scan/shader.h`) and the pullback runtime and palette kernels carry the `HS_O3` regions this effect crosses.
- No dwell-compression knobs were used; the capture ran at shipping preset timing with the default epoch.
- Captured on board COM3 from the main checkout `C:/work/Holosphere`. The raw log's provenance records source `868b1ed23d379a97b05c5b1dca81723a0d1b2f32`, which differs from the sweep's start tip `0728acc4d` only by commits that touch `patterns/knotwork.shader.json`, `tests/test_effect_factory.h` and `tools/profile_one.sh`; no effect or engine source changed. The working tree carried only uncommitted `docs/` and `hardware/phantasm/diffuser/` changes.
- The 2026-11-20 LiquidWindows row was itself a remeasure at `e76722518`. Since then only `1d63c736a` (runtime palette-cycle-speed multiplier, shared with the other palette effects, which did not move) touched this effect's source. The +6.6% peak and +6.5% live-mean rise is not attributed to a specific commit.
- Exactness: per-window root cyc versus wall differs by 0.1–4.8 ppm.

## Harness

`targets/Profile/Profile.ino` + `HS_PROFILE_TARGET=LiquidWindows`, `HS_PROFILE_WINDOW=32`; `just profile LiquidWindows` = build + flash + capture.
