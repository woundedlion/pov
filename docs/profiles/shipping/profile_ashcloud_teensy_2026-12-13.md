# AshCloud on-device profile — Teensy 4.0, segmented mode (2026-12-13, **selective -O3**)

Point-in-time snapshot (regenerate with `just profile AshCloud`). Point-in-time capture of the 60-second Phantasm slot. Raw capture: `build/prof/ashcloud_ship.log` (a copy lives in `build/sweep/logs_laneA/`). Supersedes `profile_ashcloud_teensy_2026-11-20.md`.

## Setup

| | |
|---|---|
| Hardware | Teensy 4.0 on COM3 (serial 6362410) @ 600 MHz, POV segmented mode, flywheel + DMA ISRs live |
| Image | `profile` env: shipping selective `-O3` regions on the `-Os` base, newlib-nano. The shader scan path (`core/render/scan/shader.h`) and the pullback runtime and palette kernels carry `HS_O3` regions |
| Driver | `POVSegmented<288, 4, 480>`, board = segment 0 master, synchronized |
| Effect | AshCloud 288×144, single-entry playlist, source `868b1ed23d379a97b05c5b1dca81723a0d1b2f32` |
| Method | `HS_PROFILE` cycle scopes, window = 32 frames, 60 s slot, 64 s acquisition (`profile_sweep.sh g5_ship`) |
| Reproduce | `just profile AshCloud`; exact: `HS_TEENSY_PORT=COM3 bash tools/profile_one.sh AshCloud profile 64 32` |

Captured 2026-12-13 11:43, America/Los_Angeles (mtime of the raw log). Compiler `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `4848ff4fdab4f74da34112282c0553335541e77bf609d2fbeee193f40403a2c7`.

Image size, profile image: `FLASH: code:129288, data:163588, headers:9204 free for files:1729536 / RAM1: variables:314176, code:34920, padding:30616 free for local variables:144576 / RAM2: variables:520064 free for malloc/new:4224`.

Image size, shipping Phantasm image: `FLASH: code:1313224, data:447164, headers:9068 free for files:262160 / RAM1: variables:313760, code:172952, padding:23656 free for local variables:13920 / RAM2: variables:520064 free for malloc/new:4224`.

Profile ELF SHA-256 `6980d39e99df6a1882a6573e55ede675c26ad04c7ca0af20e7c6ede822429292`. Shipping Phantasm ELF SHA-256 `29df254cb7c28ba1385336cc046ab74bc33c612be25771113d3758840c626e91`.

Exactness cross-check: window frames 385–416 root counter cyc ÷ 600 MHz is 1,667,967.5 µs against a measured wall sum of 1,667,968 µs, within **0.3 ppm** (`tools/parse_profile.py ... validate`). Across all 31 windows the per-window delta spans 0.0–2.6 ppm.

## Frame cadence

**Pass aggregate** (`parse_profile.py ... windows` footer): `fx_shader_draw` avg 44.87 ms/f, worst window 48.35 ms/f (frames 385-416), peak frame render 84.51 ms (frame 1), spilled 1/992 frames (0.10%). The pass spill is setup frame 1; it is outside the ranked show-slot figures below.

**Peak confirmed live render 55.015 ms** at frame 409. **0/950 confirmed live frames spilled** past 62.5 ms. Setup frame 1 took 84.513 ms render and 84.516 ms wall. Live render averaged 48.568 ms. Among complete live readouts, the largest window mean was 52.122 ms/frame at frames 385–416; the lowest was 44.540 ms/frame at frames 65–96. The dominant scope averaged 45.114 ms/frame across those readouts.

Against the 2026-11-20 capture (source `6cca5fb7f`), peak steady render moved from 55.513 to 55.015 ms (-0.9%), mean live render from 48.977 to 48.568 ms (-0.8%), the dominant-scope mean from 45.441 to 45.114 ms/frame (-0.7%), and setup frame 1 from 83.423 to 84.513 ms (+1.3%). Every comparison is within 5%.

The shipping ELF assigns 480 revolutions (60 s) at 480 RPM. The single-effect harness measures elapsed time from construction, using the first window's clock and successive ISR interval durations; the readouts ending at frames 928 and 960 bracket the cutoff at 58.426 s and 60.422 s. Per-frame wall durations bound the completions inside that window, confirming frames 929–951 before the boundary. Frames 2–951 are confirmed live. The raw file contains 1,000 frames, including 40 past the boundary window.

Boundary resolution leaves 9 frame(s), 952–960, with uncertain membership. Their largest render was 49.796 ms and 0 exceeded the budget. The live denominator lies between 950 and 959. Ranked cells use confirmed frames; peak and spill count hold under either cutoff.

The renderer covers one quadrant (10,368 pixels). A display window is 62.5 ms, giving 16 display opportunities per second. Live render held between 37.6 and 55.0 ms, so every confirmed frame fit one window, with 7.485 ms of margin at the worst frame. Render telemetry subtracts `canvas_buffer_wait` from draw time; the scope is the round-up idle to the next display flip, by design, and the driver also waits between draws.

README cells: peak 🟢 55.015, spilled 🟢 0/950 (0.00%).

README setup frame 1: 84.513 ms.

## Phase-by-phase readout

Phase schedule: AshCloud runs one configuration for the whole slot with no authored preset change. Window-mean render drifts slowly, from 44.54 ms (frames 65–96) to 52.12 ms (frames 385–416); the dominant scope spans 41.00–48.35 ms/frame.

### Entry and setup (frames 1–32)

```
frame                    43.353 ms 26.01 Mcyc 100.0%
  pov_preserve_half      132.88 us  79.7 kcyc   0.3% x0.97 137 us/call
  fx_shader_draw         40.004 ms 24.00 Mcyc  92.3% x1 40004 us/call
    fx_prepare_column     1.223 ms 733.8 kcyc   2.8% x144 8.49 us/call
  fx_palette_base_bake   580.50 us 348.3 kcyc   1.3% x1 580 us/call
    fx_palette_rgb_bake  440.53 us 264.3 kcyc   1.0% x1 441 us/call
  fx_prepare_frame        1.079 ms 647.5 kcyc   2.5% x1 1079 us/call
  fx_advance              1.135 ms 680.8 kcyc   2.6% x1 1135 us/call
    palette_cycle_step    1.070 ms 641.9 kcyc   2.5% x1 1070 us/call
  fx_timeline_step       115.16 us  69.1 kcyc   0.3% x1 115 us/call
  canvas_clear            97.25 us  58.4 kcyc   0.2% x1 97.2 us/call
  canvas_buffer_wait       2.53 us   1.5 kcyc   0.0% x1 2.53 us/call
```

Wall min/mean/max was 37.579/43.352/84.516 ms. Render averaged 43.350 ms per frame, including 40.004 ms in `fx_shader_draw`.

Frame 1 rendered in 84.513 ms, over the display window, and is excluded from the ranked cells; the remaining 31 frames of this window average 42.022 ms. This regime leaves 19.150 ms of mean render headroom per display window.

### Window containing the live peak (frames 385–416)

```
frame                    52.124 ms 31.27 Mcyc 100.0%
  pov_preserve_half      135.53 us  81.3 kcyc   0.3% x1 136 us/call
  fx_shader_draw         48.355 ms 29.01 Mcyc  92.8% x1 48355 us/call
    fx_prepare_column     2.804 ms  1.68 Mcyc   5.4% x144 19.5 us/call
  fx_palette_base_bake   830.50 us 498.3 kcyc   1.6% x1 830 us/call
    fx_palette_rgb_bake  671.97 us 403.2 kcyc   1.3% x1 672 us/call
  fx_prepare_frame        1.275 ms 765.0 kcyc   2.4% x1 1275 us/call
  fx_advance              1.099 ms 659.6 kcyc   2.1% x1 1099 us/call
    palette_cycle_step    1.035 ms 621.1 kcyc   2.0% x1 1035 us/call
  fx_timeline_step       122.19 us  73.3 kcyc   0.2% x1 122 us/call
  canvas_clear            94.38 us  56.6 kcyc   0.2% x1 94.4 us/call
  canvas_buffer_wait       2.28 us   1.4 kcyc   0.0% x1 2.28 us/call
```

Wall min/mean/max was 49.378/52.124/55.016 ms. Render averaged 52.122 ms per frame, including 48.355 ms in `fx_shader_draw`.

The peak live frame, 55.015 ms at frame 409, sits in this window. This regime leaves 10.378 ms of mean render headroom per display window.

### Final complete in-show window (frames 897–928)

```
frame                    51.137 ms 30.68 Mcyc 100.0%
  pov_preserve_half      136.28 us  81.8 kcyc   0.3% x1 136 us/call
  fx_shader_draw         47.288 ms 28.37 Mcyc  92.5% x1 47288 us/call
    fx_prepare_column     1.878 ms  1.13 Mcyc   3.7% x144 13.0 us/call
  fx_palette_base_bake   953.09 us 571.9 kcyc   1.9% x1 953 us/call
    fx_palette_rgb_bake  800.00 us 480.0 kcyc   1.6% x1 800 us/call
  fx_prepare_frame        1.265 ms 759.1 kcyc   2.5% x1 1265 us/call
  fx_advance              1.073 ms 644.0 kcyc   2.1% x1 1073 us/call
    palette_cycle_step    1.010 ms 605.9 kcyc   2.0% x1 1010 us/call
  fx_timeline_step       123.38 us  74.0 kcyc   0.2% x1 123 us/call
  canvas_clear            94.28 us  56.6 kcyc   0.2% x1 94.3 us/call
  canvas_buffer_wait       2.12 us   1.3 kcyc   0.0% x1 2.12 us/call
```

Wall min/mean/max was 48.345/51.136/54.708 ms. Render averaged 51.135 ms per frame, including 47.288 ms in `fx_shader_draw`.

This regime leaves 11.365 ms of mean render headroom per display window.

### Per-pixel figures

The representative window has no complete blend counter for its 10,368 output pixels.

## Column-ISR / DMA marshaling cost

Frames 385–416, measured over the separate 2,003,568 µs interrupt interval. Each row gives calls per frame, min/mean/max cost per call, and CPU share.

```
isr_wake             1154.1/frame  0.601/1.850/28.251 us  3.41%
  isr_pack            144.2/frame  6.905/7.680/10.568 us  1.76%
  isr_dma_submit      144.2/frame  0.603/0.931/6.136 us  0.21%
```

- Pack costs 7.680 µs per call on average against 0.931 µs for the DMA submit (1.76% and 0.21% of CPU).
- Submission starts asynchronous SPI transfer. The 600-byte strobed column has a 230 µs transfer budget at 24 MHz; the wire time overlaps foreground work.
- Inclusive `isr_wake` takes 3.41% of CPU, leaving 60.369 ms of each 62.5 ms display window outside the flywheel ISR. Pack and submit run nested inside wake and are not added to it. Render telemetry already includes ISR time, so the worst live frame (55.015 ms) is compared with the 62.5 ms window directly: 7.485 ms of margin, no speedup required in any phase. DMA completion and other interrupts have no separate timing counter.

## Summary ranking

1. `fx_shader_draw` took 48.355 ms/frame (92.8% of draw time).
2. `fx_prepare_column` took 2.804 ms/frame (5.4% of draw time).
3. `fx_prepare_frame` took 1.275 ms/frame (2.4% of draw time).

This report makes no WASM or native comparison.

## Caveats

- All scopes absorb ISR time (CYCCNT free-runs), and instrumentation adds its own overhead.
- `filter_blend` parents under whichever scope first enters it; this effect's windows carry no blend counter.
- Selective-O3: the shader scan path (`core/render/scan/shader.h`) and the pullback runtime and palette kernels carry the `HS_O3` regions this effect crosses.
- No dwell-compression knobs were used; the capture ran at shipping preset timing with the default epoch.
- Captured on board COM3 from the main checkout `C:/work/Holosphere`. The raw log's provenance records source `868b1ed23d379a97b05c5b1dca81723a0d1b2f32`, which differs from the sweep's start tip `0728acc4d` only by commits that touch `patterns/knotwork.shader.json`, `tests/test_effect_factory.h` and `tools/profile_one.sh`; no effect or engine source changed. The working tree carried only uncommitted `docs/` and `hardware/phantasm/diffuser/` changes.
- Exactness: per-window root cyc versus wall differs by 0.0–2.6 ppm.

## Harness

`targets/Profile/Profile.ino` + `HS_PROFILE_TARGET=AshCloud`, `HS_PROFILE_WINDOW=32`; `just profile AshCloud` = build + flash + capture.
