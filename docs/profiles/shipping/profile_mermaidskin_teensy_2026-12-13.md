# MermaidSkin on-device profile — Teensy 4.0, segmented mode (2026-12-13, **selective -O3**)

Point-in-time snapshot (regenerate with `just profile MermaidSkin`). Point-in-time capture of the 60-second Phantasm slot. Raw capture: `build/prof/mermaidskin_ship.log` (a copy lives in `build/sweep/logs_laneA/`). Supersedes `profile_mermaidskin_teensy_2026-11-20.md`.

## Setup

| | |
|---|---|
| Hardware | Teensy 4.0 on COM3 (serial 6362410) @ 600 MHz, POV segmented mode, flywheel + DMA ISRs live |
| Image | `profile` env: shipping selective `-O3` regions on the `-Os` base, newlib-nano. The shader scan path (`core/render/scan/shader.h`) and the pullback runtime and palette kernels carry `HS_O3` regions |
| Driver | `POVSegmented<288, 4, 480>`, board = segment 0 master, synchronized |
| Effect | MermaidSkin 288×144, single-entry playlist, source `868b1ed23d379a97b05c5b1dca81723a0d1b2f32` |
| Method | `HS_PROFILE` cycle scopes, window = 32 frames, 60 s slot, 64 s acquisition (`profile_sweep.sh g5_ship`) |
| Reproduce | `just profile MermaidSkin`; exact: `HS_TEENSY_PORT=COM3 bash tools/profile_one.sh MermaidSkin profile 64 32` |

Captured 2026-12-13 11:41, America/Los_Angeles (mtime of the raw log). Compiler `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `7fdf4cb2e80d5c31a0e90f8215164550c1a870ddbfbd78df95eb8dd706cbfefa`.

Image size, profile image: `FLASH: code:106360, data:152128, headers:8776 free for files:1764352 / RAM1: variables:314176, code:31064, padding:1704 free for local variables:177344 / RAM2: variables:520064 free for malloc/new:4224`.

Image size, shipping Phantasm image: `FLASH: code:1313224, data:447164, headers:9068 free for files:262160 / RAM1: variables:313760, code:172952, padding:23656 free for local variables:13920 / RAM2: variables:520064 free for malloc/new:4224`.

Profile ELF SHA-256 `95ae5cc756ef95ccf58d2b15911cbee7ee096fa553cd1e890d5ba6b5b43add66`. Shipping Phantasm ELF SHA-256 `31456429698261a5f1b0bb29507e87564721db204703609040167e3d1fa620cb`.

Exactness cross-check: window frames 225–256 root counter cyc ÷ 600 MHz is 1,310,415.3 µs against a measured wall sum of 1,310,414 µs, within **1.0 ppm** (`tools/parse_profile.py ... validate`). Across all 31 windows the per-window delta spans 0.0–5.1 ppm, the known scatter from frame starts phase-locking to the display window and `micros()` truncating.

## Frame cadence

**Pass aggregate** (`parse_profile.py ... windows` footer): `fx_shader_draw` avg 31.90 ms/f, worst window 33.90 ms/f (frames 225-256), peak frame render 69.03 ms (frame 1), spilled 1/992 frames (0.10%). The pass spill is setup frame 1; it is outside the ranked show-slot figures below.

**Peak confirmed live render 46.506 ms** at frame 247. **0/948 confirmed live frames spilled** past 62.5 ms. Setup frame 1 took 69.025 ms render and 69.026 ms wall. Live render averaged 37.674 ms. Among complete live readouts, the largest window mean was 40.948 ms/frame at frames 225–256; the lowest was 35.652 ms/frame at frames 577–608. The dominant scope averaged 31.780 ms/frame across those readouts.

Against the 2026-11-20 capture (source `6cca5fb7f`), peak steady render moved from 45.788 to 46.506 ms (+1.6%), mean live render from 38.020 to 37.674 ms (-0.9%), the dominant-scope mean from 32.270 to 31.780 ms/frame (-1.5%), and setup frame 1 from 69.784 to 69.025 ms (-1.1%). Every comparison is within 5%.

The shipping ELF assigns 480 revolutions (60 s) at 480 RPM. The single-effect harness measures elapsed time from construction, using the first window's clock and successive ISR interval durations; the readouts ending at frames 928 and 960 bracket the cutoff at 58.414 s and 60.415 s. Per-frame wall durations bound the completions inside that window, confirming frames 929–949 before the boundary. Frames 2–949 are confirmed live. The raw file contains 1,000 frames, including 40 past the boundary window.

Boundary resolution leaves 11 frame(s), 950–960, with uncertain membership. Their largest render was 40.601 ms and 0 exceeded the budget. The live denominator lies between 948 and 959. Ranked cells use confirmed frames; peak and spill count hold under either cutoff.

The renderer covers one quadrant (10,368 pixels). A display window is 62.5 ms, giving 16 display opportunities per second. Live render held between 34.0 and 46.5 ms, so every confirmed frame fit one window, with 15.994 ms of margin at the worst frame. Render telemetry subtracts `canvas_buffer_wait` from draw time; the scope is the round-up idle to the next display flip, by design, and the driver also waits between draws.

README cells: peak 🟢 46.506, spilled 🟢 0/948 (0.00%).

README setup frame 1: 69.025 ms.

## Phase-by-phase readout

Phase schedule: MermaidSkin runs one configuration for the whole slot with no authored preset change. Window-mean render drifts slowly, from 35.65 ms (frames 577–608) to 40.95 ms (frames 225–256); the dominant scope spans 30.61–33.90 ms/frame.

### Entry and setup (frames 1–32)

```
frame                    38.509 ms 23.11 Mcyc 100.0%
  pov_preserve_half      136.97 us  82.2 kcyc   0.4% x0.97 141 us/call
  fx_shader_draw         32.995 ms 19.80 Mcyc  85.7% x1 32995 us/call
    fx_prepare_column    594.81 us 356.9 kcyc   1.5% x144 4.13 us/call
  fx_palette_base_bake   882.69 us 529.6 kcyc   2.3% x1 883 us/call
    fx_palette_rgb_bake  742.06 us 445.3 kcyc   1.9% x1 742 us/call
  fx_prepare_frame        3.066 ms  1.84 Mcyc   8.0% x1 3066 us/call
  fx_advance              1.080 ms 648.2 kcyc   2.8% x1 1080 us/call
    palette_cycle_step    1.038 ms 623.0 kcyc   2.7% x1 1038 us/call
  fx_timeline_step        83.16 us  49.9 kcyc   0.2% x1 83.2 us/call
  canvas_clear            97.12 us  58.3 kcyc   0.3% x1 97.1 us/call
  canvas_buffer_wait       1.97 us   1.2 kcyc   0.0% x1 1.97 us/call
```

Wall min/mean/max was 35.649/38.508/69.026 ms. Render averaged 38.507 ms per frame, including 32.995 ms in `fx_shader_draw`.

Frame 1 rendered in 69.025 ms, over the display window, and is excluded from the ranked cells; the remaining 31 frames of this window average 37.523 ms. This regime leaves 23.993 ms of mean render headroom per display window.

### Window containing the live peak (frames 225–256)

```
frame                    40.950 ms 24.57 Mcyc 100.0%
  pov_preserve_half      139.78 us  83.9 kcyc   0.3% x1 140 us/call
  fx_shader_draw         33.899 ms 20.34 Mcyc  82.8% x1 33899 us/call
    fx_prepare_column    603.25 us 362.0 kcyc   1.5% x144 4.19 us/call
  fx_palette_base_bake    2.501 ms  1.50 Mcyc   6.1% x1 2501 us/call
    fx_palette_rgb_bake   2.357 ms  1.41 Mcyc   5.8% x1 2357 us/call
  fx_prepare_frame        3.187 ms  1.91 Mcyc   7.8% x1 3187 us/call
  fx_advance             897.06 us 538.3 kcyc   2.2% x1 897 us/call
    palette_cycle_step   857.19 us 514.3 kcyc   2.1% x1 857 us/call
  fx_timeline_step        81.06 us  48.6 kcyc   0.2% x1 81.1 us/call
  canvas_clear            92.59 us  55.6 kcyc   0.2% x1 92.6 us/call
  canvas_buffer_wait       1.94 us   1.2 kcyc   0.0% x1 1.94 us/call
```

Wall min/mean/max was 38.425/40.950/46.508 ms. Render averaged 40.948 ms per frame, including 33.899 ms in `fx_shader_draw`.

The peak live frame, 46.506 ms at frame 247, sits in this window. This regime leaves 21.552 ms of mean render headroom per display window.

### Final complete in-show window (frames 897–928)

```
frame                    38.160 ms 22.90 Mcyc 100.0%
  pov_preserve_half      141.00 us  84.6 kcyc   0.4% x1 141 us/call
  fx_shader_draw         32.124 ms 19.27 Mcyc  84.2% x1 32124 us/call
    fx_prepare_column    605.91 us 363.5 kcyc   1.6% x144 4.21 us/call
  fx_palette_base_bake    1.574 ms 944.3 kcyc   4.1% x1 1574 us/call
    fx_palette_rgb_bake   1.433 ms 860.0 kcyc   3.8% x1 1433 us/call
  fx_prepare_frame        3.075 ms  1.84 Mcyc   8.1% x1 3075 us/call
  fx_advance             916.16 us 549.7 kcyc   2.4% x1 916 us/call
    palette_cycle_step   875.66 us 525.4 kcyc   2.3% x1 876 us/call
  fx_timeline_step        80.69 us  48.4 kcyc   0.2% x1 80.7 us/call
  canvas_clear            92.84 us  55.7 kcyc   0.2% x1 92.8 us/call
  canvas_buffer_wait       1.91 us   1.2 kcyc   0.0% x1 1.91 us/call
```

Wall min/mean/max was 36.253/38.159/39.831 ms. Render averaged 38.158 ms per frame, including 32.124 ms in `fx_shader_draw`.

This regime leaves 24.342 ms of mean render headroom per display window.

### Per-pixel figures

The representative window has no complete blend counter for its 10,368 output pixels.

## Column-ISR / DMA marshaling cost

Frames 225–256, measured over the separate 1,999,961 µs interrupt interval. Each row gives calls per frame, min/mean/max cost per call, and CPU share.

```
isr_wake             1152.1/frame  0.558/1.803/20.543 us  3.32%
  isr_pack            144.0/frame  6.931/7.706/10.708 us  1.77%
  isr_dma_submit      144.0/frame  0.613/0.933/7.001 us  0.21%
```

- Pack costs 7.706 µs per call on average against 0.933 µs for the DMA submit (1.77% and 0.21% of CPU).
- Submission starts asynchronous SPI transfer. The 600-byte strobed column has a 230 µs transfer budget at 24 MHz; the wire time overlaps foreground work.
- Inclusive `isr_wake` takes 3.32% of CPU, leaving 60.425 ms of each 62.5 ms display window outside the flywheel ISR. Pack and submit run nested inside wake and are not added to it. Render telemetry already includes ISR time, so the worst live frame (46.506 ms) is compared with the 62.5 ms window directly: 15.994 ms of margin, no speedup required in any phase. DMA completion and other interrupts have no separate timing counter.

## Summary ranking

1. `fx_shader_draw` took 33.899 ms/frame (82.8% of draw time).
2. `fx_prepare_frame` took 3.187 ms/frame (7.8% of draw time).
3. `fx_palette_base_bake` took 2.501 ms/frame (6.1% of draw time).

This report makes no WASM or native comparison.

## Caveats

- All scopes absorb ISR time (CYCCNT free-runs), and instrumentation adds its own overhead.
- `filter_blend` parents under whichever scope first enters it; this effect's windows carry no blend counter.
- Selective-O3: the shader scan path (`core/render/scan/shader.h`) and the pullback runtime and palette kernels carry the `HS_O3` regions this effect crosses.
- No dwell-compression knobs were used; the capture ran at shipping preset timing with the default epoch.
- Captured on board COM3 from the main checkout `C:/work/Holosphere`. The raw log's provenance records source `868b1ed23d379a97b05c5b1dca81723a0d1b2f32`, which differs from the sweep's start tip `0728acc4d` only by commits that touch `patterns/knotwork.shader.json`, `tests/test_effect_factory.h` and `tools/profile_one.sh`; no effect or engine source changed. The working tree carried only uncommitted `docs/` and `hardware/phantasm/diffuser/` changes.
- Exactness: per-window root cyc versus wall differs by 0.0–5.1 ppm, the known frame-start phase-lock and micros() truncation scatter.

## Harness

`targets/Profile/Profile.ino` + `HS_PROFILE_TARGET=MermaidSkin`, `HS_PROFILE_WINDOW=32`; `just profile MermaidSkin` = build + flash + capture.
