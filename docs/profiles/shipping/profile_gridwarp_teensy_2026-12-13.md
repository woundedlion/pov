# GridWarp on-device profile — Teensy 4.0, segmented mode (2026-12-13, **selective -O3**)

Point-in-time snapshot (regenerate with `just profile GridWarp`). Point-in-time capture of the 60-second Phantasm slot. Raw capture: `build/prof/gridwarp_ship.log` (a copy lives in `build/sweep/logs_laneA/`). Supersedes `profile_gridwarp_teensy_2026-11-20.md`.

## Setup

| | |
|---|---|
| Hardware | Teensy 4.0 on COM3 (serial 6362410) @ 600 MHz, POV segmented mode, flywheel + DMA ISRs live |
| Image | `profile` env: shipping selective `-O3` regions on the `-Os` base, newlib-nano. The shader scan path (`core/render/scan/shader.h`) and the pullback runtime and palette kernels carry `HS_O3` regions |
| Driver | `POVSegmented<288, 4, 480>`, board = segment 0 master, synchronized |
| Effect | GridWarp 288×144, single-entry playlist, source `868b1ed23d379a97b05c5b1dca81723a0d1b2f32` |
| Method | `HS_PROFILE` cycle scopes, window = 32 frames, 60 s slot, 64 s acquisition (`profile_sweep.sh g5_ship`) |
| Reproduce | `just profile GridWarp`; exact: `HS_TEENSY_PORT=COM3 bash tools/profile_one.sh GridWarp profile 64 32` |

Captured 2026-12-13 11:52, America/Los_Angeles (mtime of the raw log). Compiler `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `8184859d82777777bd7c531b147724d61c5d984ef3472609d1472553a9111538`.

Image size, profile image: `FLASH: code:115488, data:155448, headers:8616 free for files:1752064 / RAM1: variables:314176, code:29992, padding:2776 free for local variables:177344 / RAM2: variables:520064 free for malloc/new:4224`.

Image size, shipping Phantasm image: `FLASH: code:1313224, data:447164, headers:9068 free for files:262160 / RAM1: variables:313760, code:172952, padding:23656 free for local variables:13920 / RAM2: variables:520064 free for malloc/new:4224`.

Profile ELF SHA-256 `bddc85e2990cb25bbfe4077ff4ac55700f06eeb7d3ede9502eb2040d4266a7cc`. Shipping Phantasm ELF SHA-256 `c7def779c83402983ffd327b5d9a0cfc9b661da94af11b238ee89c6b0d006e9c`.

Exactness cross-check: window frames 225–256 root counter cyc ÷ 600 MHz is 1,453,485.6 µs against a measured wall sum of 1,453,485 µs, within **0.4 ppm** (`tools/parse_profile.py ... validate`). Across all 31 windows the per-window delta spans 0.0–5.6 ppm, the known scatter from frame starts phase-locking to the display window and `micros()` truncating.

## Frame cadence

**Pass aggregate** (`parse_profile.py ... windows` footer): `fx_shader_draw` avg 36.97 ms/f, worst window 38.67 ms/f (frames 225-256), peak frame render 77.84 ms (frame 1), spilled 1/992 frames (0.10%). The pass spill is setup frame 1; it is outside the ranked show-slot figures below.

**Peak confirmed live render 50.190 ms** at frame 251. **0/949 confirmed live frames spilled** past 62.5 ms. Setup frame 1 took 77.839 ms render and 77.843 ms wall. Live render averaged 42.578 ms. Among complete live readouts, the largest window mean was 45.418 ms/frame at frames 225–256; the lowest was 40.505 ms/frame at frames 577–608. The dominant scope averaged 36.847 ms/frame across those readouts.

Against the 2026-11-20 capture (source `6cca5fb7f`), peak steady render moved from 50.732 to 50.190 ms (-1.1%), mean live render from 42.704 to 42.578 ms (-0.3%), the dominant-scope mean from 36.739 to 36.847 ms/frame (+0.3%), and setup frame 1 from 78.390 to 77.839 ms (-0.7%). Every comparison is within 5%.

The shipping ELF assigns 480 revolutions (60 s) at 480 RPM. The single-effect harness measures elapsed time from construction, using the first window's clock and successive ISR interval durations; the readouts ending at frames 928 and 960 bracket the cutoff at 58.419 s and 60.419 s. Per-frame wall durations bound the completions inside that window, confirming frames 929–950 before the boundary. Frames 2–950 are confirmed live. The raw file contains 1,000 frames, including 40 past the boundary window.

Boundary resolution leaves 10 frame(s), 951–960, with uncertain membership. Their largest render was 45.472 ms and 0 exceeded the budget. The live denominator lies between 949 and 959. Ranked cells use confirmed frames; peak and spill count hold under either cutoff.

The renderer covers one quadrant (10,368 pixels). A display window is 62.5 ms, giving 16 display opportunities per second. Live render held between 38.9 and 50.2 ms, so every confirmed frame fit one window, with 12.310 ms of margin at the worst frame. Render telemetry subtracts `canvas_buffer_wait` from draw time; the scope is the round-up idle to the next display flip, by design, and the driver also waits between draws.

README cells: peak 🟢 50.190, spilled 🟢 0/949 (0.00%).

README setup frame 1: 77.839 ms.

## Phase-by-phase readout

Phase schedule: GridWarp runs one configuration for the whole slot with no authored preset change. Window-mean render drifts slowly, from 40.51 ms (frames 577–608) to 45.42 ms (frames 225–256); the dominant scope spans 35.55–38.67 ms/frame.

### Entry and setup (frames 1–32)

```
frame                    43.791 ms 26.27 Mcyc 100.0%
  pov_preserve_half      134.09 us  80.5 kcyc   0.3% x0.97 138 us/call
  fx_shader_draw         38.349 ms 23.01 Mcyc  87.6% x1 38349 us/call
    fx_prepare_column     1.091 ms 654.9 kcyc   2.5% x144 7.58 us/call
  fx_palette_base_bake   832.53 us 499.5 kcyc   1.9% x1 833 us/call
    fx_palette_rgb_bake  699.16 us 419.5 kcyc   1.6% x1 699 us/call
  fx_prepare_frame        3.104 ms  1.86 Mcyc   7.1% x1 3104 us/call
  fx_advance             981.25 us 588.8 kcyc   2.2% x1 981 us/call
    palette_cycle_step   928.62 us 557.2 kcyc   2.1% x1 929 us/call
  fx_timeline_step        87.03 us  52.2 kcyc   0.2% x1 87.0 us/call
  canvas_clear            95.88 us  57.5 kcyc   0.2% x1 95.9 us/call
  canvas_buffer_wait       3.38 us   2.0 kcyc   0.0% x1 3.38 us/call
```

Wall min/mean/max was 40.534/43.791/77.843 ms. Render averaged 43.788 ms per frame, including 38.349 ms in `fx_shader_draw`.

Frame 1 rendered in 77.839 ms, over the display window, and is excluded from the ranked cells; the remaining 31 frames of this window average 42.690 ms. This regime leaves 18.712 ms of mean render headroom per display window.

### Window containing the live peak (frames 225–256)

```
frame                    45.421 ms 27.25 Mcyc 100.0%
  pov_preserve_half      137.78 us  82.7 kcyc   0.3% x1 138 us/call
  fx_shader_draw         38.666 ms 23.20 Mcyc  85.1% x1 38666 us/call
    fx_prepare_column     1.090 ms 654.0 kcyc   2.4% x144 7.57 us/call
  fx_palette_base_bake    2.096 ms  1.26 Mcyc   4.6% x1 2096 us/call
    fx_palette_rgb_bake   1.963 ms  1.18 Mcyc   4.3% x1 1963 us/call
  fx_prepare_frame        3.207 ms  1.92 Mcyc   7.1% x1 3207 us/call
  fx_advance             932.25 us 559.4 kcyc   2.1% x1 932 us/call
    palette_cycle_step   881.47 us 528.9 kcyc   1.9% x1 881 us/call
  fx_timeline_step        83.91 us  50.4 kcyc   0.2% x1 83.9 us/call
  canvas_clear            92.62 us  55.6 kcyc   0.2% x1 92.6 us/call
  canvas_buffer_wait       3.25 us   2.0 kcyc   0.0% x1 3.25 us/call
```

Wall min/mean/max was 42.889/45.421/50.193 ms. Render averaged 45.418 ms per frame, including 38.666 ms in `fx_shader_draw`.

The peak live frame, 50.190 ms at frame 251, sits in this window. This regime leaves 17.082 ms of mean render headroom per display window.

### Final complete in-show window (frames 897–928)

```
frame                    43.208 ms 25.93 Mcyc 100.0%
  pov_preserve_half      138.97 us  83.4 kcyc   0.3% x1 139 us/call
  fx_shader_draw         37.440 ms 22.46 Mcyc  86.6% x1 37440 us/call
    fx_prepare_column     1.089 ms 653.5 kcyc   2.5% x144 7.56 us/call
  fx_palette_base_bake    1.272 ms 763.1 kcyc   2.9% x1 1272 us/call
    fx_palette_rgb_bake   1.140 ms 684.2 kcyc   2.6% x1 1140 us/call
  fx_prepare_frame        3.066 ms  1.84 Mcyc   7.1% x1 3066 us/call
  fx_advance             910.53 us 546.3 kcyc   2.1% x1 911 us/call
    palette_cycle_step   863.38 us 518.0 kcyc   2.0% x1 863 us/call
  fx_timeline_step        83.75 us  50.3 kcyc   0.2% x1 83.8 us/call
  canvas_clear            91.47 us  54.9 kcyc   0.2% x1 91.5 us/call
  canvas_buffer_wait       3.28 us   2.0 kcyc   0.0% x1 3.28 us/call
```

Wall min/mean/max was 41.395/43.208/45.160 ms. Render averaged 43.205 ms per frame, including 37.440 ms in `fx_shader_draw`.

This regime leaves 19.295 ms of mean render headroom per display window.

### Per-pixel figures

The representative window has no complete blend counter for its 10,368 output pixels.

## Column-ISR / DMA marshaling cost

Frames 225–256, measured over the separate 2,000,007 µs interrupt interval. Each row gives calls per frame, min/mean/max cost per call, and CPU share.

```
isr_wake             1152.1/frame  0.500/1.766/20.461 us  3.25%
  isr_pack            144.0/frame  6.773/7.465/9.943 us  1.72%
  isr_dma_submit      144.0/frame  0.641/0.936/7.260 us  0.21%
```

- Pack costs 7.465 µs per call on average against 0.936 µs for the DMA submit (1.72% and 0.21% of CPU).
- Submission starts asynchronous SPI transfer. The 600-byte strobed column has a 230 µs transfer budget at 24 MHz; the wire time overlaps foreground work.
- Inclusive `isr_wake` takes 3.25% of CPU, leaving 60.469 ms of each 62.5 ms display window outside the flywheel ISR. Pack and submit run nested inside wake and are not added to it. Render telemetry already includes ISR time, so the worst live frame (50.190 ms) is compared with the 62.5 ms window directly: 12.310 ms of margin, no speedup required in any phase. DMA completion and other interrupts have no separate timing counter.

## Summary ranking

1. `fx_shader_draw` took 38.666 ms/frame (85.1% of draw time).
2. `fx_prepare_frame` took 3.207 ms/frame (7.1% of draw time).
3. `fx_palette_base_bake` took 2.096 ms/frame (4.6% of draw time).

This report makes no WASM or native comparison.

## Caveats

- All scopes absorb ISR time (CYCCNT free-runs), and instrumentation adds its own overhead.
- `filter_blend` parents under whichever scope first enters it; this effect's windows carry no blend counter.
- Selective-O3: the shader scan path (`core/render/scan/shader.h`) and the pullback runtime and palette kernels carry the `HS_O3` regions this effect crosses.
- No dwell-compression knobs were used; the capture ran at shipping preset timing with the default epoch.
- Captured on board COM3 from the main checkout `C:/work/Holosphere`. The raw log's provenance records source `868b1ed23d379a97b05c5b1dca81723a0d1b2f32`, which differs from the sweep's start tip `0728acc4d` only by commits that touch `patterns/knotwork.shader.json`, `tests/test_effect_factory.h` and `tools/profile_one.sh`; no effect or engine source changed. The working tree carried only uncommitted `docs/` and `hardware/phantasm/diffuser/` changes.
- Exactness: per-window root cyc versus wall differs by 0.0–5.6 ppm, the known frame-start phase-lock and micros() truncation scatter.

## Harness

`targets/Profile/Profile.ino` + `HS_PROFILE_TARGET=GridWarp`, `HS_PROFILE_WINDOW=32`; `just profile GridWarp` = build + flash + capture.
