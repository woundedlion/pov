# ChromaticLichen on-device profile — Teensy 4.0, segmented mode (2026-12-13, **selective -O3**)

Point-in-time snapshot (regenerate with `just profile ChromaticLichen`). Point-in-time capture of the 60-second Phantasm slot. Raw capture: `build/prof/chromaticlichen_ship.log` (a copy lives in `build/sweep/logs_laneA/`). Supersedes `profile_chromaticlichen_teensy_2026-11-20.md`.

## Setup

| | |
|---|---|
| Hardware | Teensy 4.0 on COM3 (serial 6362410) @ 600 MHz, POV segmented mode, flywheel + DMA ISRs live |
| Image | `profile` env: shipping selective `-O3` regions on the `-Os` base, newlib-nano. The shader scan path (`core/render/scan/shader.h`) and the pullback runtime and palette kernels carry `HS_O3` regions |
| Driver | `POVSegmented<288, 4, 480>`, board = segment 0 master, synchronized |
| Effect | ChromaticLichen 288×144, single-entry playlist, source `868b1ed23d379a97b05c5b1dca81723a0d1b2f32` |
| Method | `HS_PROFILE` cycle scopes, window = 32 frames, 60 s slot, 64 s acquisition (`profile_sweep.sh g5_ship`) |
| Reproduce | `just profile ChromaticLichen`; exact: `HS_TEENSY_PORT=COM3 bash tools/profile_one.sh ChromaticLichen profile 64 32` |

Captured 2026-12-13 11:39, America/Los_Angeles (mtime of the raw log). Compiler `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `08180ae9842e25830eb08f48fe2c4c9e78c947c137262e5fb75584f90b8fa6fd`.

Image size, profile image: `FLASH: code:106168, data:152132, headers:8964 free for files:1764352 / RAM1: variables:314176, code:31064, padding:1704 free for local variables:177344 / RAM2: variables:520064 free for malloc/new:4224`.

Image size, shipping Phantasm image: `FLASH: code:1313224, data:447164, headers:9068 free for files:262160 / RAM1: variables:313760, code:172952, padding:23656 free for local variables:13920 / RAM2: variables:520064 free for malloc/new:4224`.

Profile ELF SHA-256 `d271ccf9da1d36c85a2d053f78a584e4a531805777a5c620bb932948ff26e5b2`. Shipping Phantasm ELF SHA-256 `c9b7c085dab8d173332d5e03c2216cce877502d4d9c23570cff3f7269c181650`.

Exactness cross-check: window frames 321–352 root counter cyc ÷ 600 MHz is 1,324,790.8 µs against a measured wall sum of 1,324,789 µs, within **1.4 ppm** (`tools/parse_profile.py ... validate`). Across all 31 windows the per-window delta spans 0.2–5.9 ppm, the known scatter from frame starts phase-locking to the display window and `micros()` truncating.

## Frame cadence

**Pass aggregate** (`parse_profile.py ... windows` footer): `fx_shader_draw` avg 31.47 ms/f, worst window 33.70 ms/f (frames 321-352), peak frame render 67.94 ms (frame 1), spilled 1/992 frames (0.10%). The pass spill is setup frame 1; it is outside the ranked show-slot figures below.

**Peak confirmed live render 46.013 ms** at frame 259. **0/948 confirmed live frames spilled** past 62.5 ms. Setup frame 1 took 67.935 ms render and 67.936 ms wall. Live render averaged 37.254 ms. Among complete live readouts, the largest window mean was 41.398 ms/frame at frames 321–352; the lowest was 34.764 ms/frame at frames 641–672. The dominant scope averaged 31.430 ms/frame across those readouts.

Against the 2026-11-20 capture (source `6cca5fb7f`), peak steady render moved from 45.706 to 46.013 ms (+0.7%), mean live render from 37.928 to 37.254 ms (-1.8%), the dominant-scope mean from 32.226 to 31.430 ms/frame (-2.5%), and setup frame 1 from 68.909 to 67.935 ms (-1.4%). Every comparison is within 5%.

The shipping ELF assigns 480 revolutions (60 s) at 480 RPM. The single-effect harness measures elapsed time from construction, using the first window's clock and successive ISR interval durations; the readouts ending at frames 928 and 960 bracket the cutoff at 58.413 s and 60.413 s. Per-frame wall durations bound the completions inside that window, confirming frames 929–949 before the boundary. Frames 2–949 are confirmed live. The raw file contains 1,000 frames, including 40 past the boundary window.

Boundary resolution leaves 11 frame(s), 950–960, with uncertain membership. Their largest render was 39.354 ms and 0 exceeded the budget. The live denominator lies between 948 and 959. Ranked cells use confirmed frames; peak and spill count hold under either cutoff.

The renderer covers one quadrant (10,368 pixels). A display window is 62.5 ms, giving 16 display opportunities per second. Live render held between 33.3 and 46.0 ms, so every confirmed frame fit one window, with 16.487 ms of margin at the worst frame. Render telemetry subtracts `canvas_buffer_wait` from draw time; the scope is the round-up idle to the next display flip, by design, and the driver also waits between draws.

README cells: peak 🟢 46.013, spilled 🟢 0/948 (0.00%).

README setup frame 1: 67.935 ms.

## Phase-by-phase readout

Phase schedule: ChromaticLichen runs one configuration for the whole slot with no authored preset change. Window-mean render drifts slowly, from 34.76 ms (frames 641–672) to 41.40 ms (frames 321–352); the dominant scope spans 29.78–33.70 ms/frame.

### Entry and setup (frames 1–32)

```
frame                    37.783 ms 22.67 Mcyc 100.0%
  pov_preserve_half      135.53 us  81.3 kcyc   0.4% x0.97 140 us/call
  fx_shader_draw         32.301 ms 19.38 Mcyc  85.5% x1 32301 us/call
    fx_prepare_column    596.91 us 358.2 kcyc   1.6% x144 4.15 us/call
  fx_palette_base_bake   883.19 us 529.9 kcyc   2.3% x1 883 us/call
    fx_palette_rgb_bake  734.09 us 440.5 kcyc   1.9% x1 734 us/call
  fx_prepare_frame        3.068 ms  1.84 Mcyc   8.1% x1 3068 us/call
  fx_advance              1.056 ms 633.5 kcyc   2.8% x1 1056 us/call
    palette_cycle_step    1.018 ms 610.8 kcyc   2.7% x1 1018 us/call
  fx_timeline_step        75.03 us  45.0 kcyc   0.2% x1 75.0 us/call
  canvas_clear            98.22 us  58.9 kcyc   0.3% x1 98.2 us/call
  canvas_buffer_wait       1.72 us   1.0 kcyc   0.0% x1 1.72 us/call
```

Wall min/mean/max was 34.871/37.782/67.936 ms. Render averaged 37.781 ms per frame, including 32.301 ms in `fx_shader_draw`.

Frame 1 rendered in 67.935 ms, over the display window, and is excluded from the ranked cells; the remaining 31 frames of this window average 36.808 ms. This regime leaves 24.719 ms of mean render headroom per display window.

### Window containing the live peak (frames 257–288)

```
frame                    40.127 ms 24.08 Mcyc 100.0%
  pov_preserve_half      141.34 us  84.8 kcyc   0.4% x1 141 us/call
  fx_shader_draw         33.379 ms 20.03 Mcyc  83.2% x1 33379 us/call
    fx_prepare_column    598.88 us 359.3 kcyc   1.5% x144 4.16 us/call
  fx_palette_base_bake    2.197 ms  1.32 Mcyc   5.5% x1 2197 us/call
    fx_palette_rgb_bake   2.055 ms  1.23 Mcyc   5.1% x1 2055 us/call
  fx_prepare_frame        3.198 ms  1.92 Mcyc   8.0% x1 3198 us/call
  fx_advance             882.34 us 529.4 kcyc   2.2% x1 882 us/call
    palette_cycle_step   846.00 us 507.6 kcyc   2.1% x1 846 us/call
  fx_timeline_step        76.06 us  45.6 kcyc   0.2% x1 76.1 us/call
  canvas_clear            93.81 us  56.3 kcyc   0.2% x1 93.8 us/call
  canvas_buffer_wait       1.72 us   1.0 kcyc   0.0% x1 1.72 us/call
```

Wall min/mean/max was 37.885/40.126/46.014 ms. Render averaged 40.125 ms per frame, including 33.379 ms in `fx_shader_draw`.

The peak live frame, 46.013 ms at frame 259, sits in this window. This regime leaves 22.375 ms of mean render headroom per display window.

### Final complete in-show window (frames 897–928)

```
frame                    37.693 ms 22.62 Mcyc 100.0%
  pov_preserve_half      141.81 us  85.1 kcyc   0.4% x1 142 us/call
  fx_shader_draw         31.679 ms 19.01 Mcyc  84.0% x1 31679 us/call
    fx_prepare_column    594.16 us 356.5 kcyc   1.6% x144 4.13 us/call
  fx_palette_base_bake    1.562 ms 937.2 kcyc   4.1% x1 1562 us/call
    fx_palette_rgb_bake   1.414 ms 848.6 kcyc   3.8% x1 1414 us/call
  fx_prepare_frame        3.078 ms  1.85 Mcyc   8.2% x1 3078 us/call
  fx_advance             902.44 us 541.5 kcyc   2.4% x1 902 us/call
    palette_cycle_step   865.72 us 519.4 kcyc   2.3% x1 866 us/call
  fx_timeline_step        79.50 us  47.7 kcyc   0.2% x1 79.5 us/call
  canvas_clear            94.19 us  56.5 kcyc   0.2% x1 94.2 us/call
  canvas_buffer_wait       1.53 us    930 cyc   0.0% x1 1.53 us/call
```

Wall min/mean/max was 36.112/37.692/39.298 ms. Render averaged 37.691 ms per frame, including 31.679 ms in `fx_shader_draw`.

This regime leaves 24.809 ms of mean render headroom per display window.

### Per-pixel figures

The representative window has no complete blend counter for its 10,368 output pixels.

## Column-ISR / DMA marshaling cost

Frames 257–288, measured over the separate 1,999,769 µs interrupt interval. Each row gives calls per frame, min/mean/max cost per call, and CPU share.

```
isr_wake             1152.0/frame  0.540/1.741/16.636 us  3.21%
  isr_pack            144.0/frame  6.440/7.201/10.006 us  1.65%
  isr_dma_submit      144.0/frame  0.601/0.933/6.616 us  0.21%
```

- Pack costs 7.201 µs per call on average against 0.933 µs for the DMA submit (1.65% and 0.21% of CPU).
- Submission starts asynchronous SPI transfer. The 600-byte strobed column has a 230 µs transfer budget at 24 MHz; the wire time overlaps foreground work.
- Inclusive `isr_wake` takes 3.21% of CPU, leaving 60.494 ms of each 62.5 ms display window outside the flywheel ISR. Pack and submit run nested inside wake and are not added to it. Render telemetry already includes ISR time, so the worst live frame (46.013 ms) is compared with the 62.5 ms window directly: 16.487 ms of margin, no speedup required in any phase. DMA completion and other interrupts have no separate timing counter.

## Summary ranking

1. `fx_shader_draw` took 33.379 ms/frame (83.2% of draw time).
2. `fx_prepare_frame` took 3.198 ms/frame (8.0% of draw time).
3. `fx_palette_base_bake` took 2.197 ms/frame (5.5% of draw time).

This report makes no WASM or native comparison.

## Caveats

- All scopes absorb ISR time (CYCCNT free-runs), and instrumentation adds its own overhead.
- `filter_blend` parents under whichever scope first enters it; this effect's windows carry no blend counter.
- Selective-O3: the shader scan path (`core/render/scan/shader.h`) and the pullback runtime and palette kernels carry the `HS_O3` regions this effect crosses.
- No dwell-compression knobs were used; the capture ran at shipping preset timing with the default epoch.
- Captured on board COM3 from the main checkout `C:/work/Holosphere`. The raw log's provenance records source `868b1ed23d379a97b05c5b1dca81723a0d1b2f32`, which differs from the sweep's start tip `0728acc4d` only by commits that touch `patterns/knotwork.shader.json`, `tests/test_effect_factory.h` and `tools/profile_one.sh`; no effect or engine source changed. The working tree carried only uncommitted `docs/` and `hardware/phantasm/diffuser/` changes.
- Exactness: per-window root cyc versus wall differs by 0.2–5.9 ppm, the known frame-start phase-lock and micros() truncation scatter.

## Harness

`targets/Profile/Profile.ino` + `HS_PROFILE_TARGET=ChromaticLichen`, `HS_PROFILE_WINDOW=32`; `just profile ChromaticLichen` = build + flash + capture.
