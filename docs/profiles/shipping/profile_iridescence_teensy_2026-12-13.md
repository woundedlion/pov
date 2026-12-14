# Iridescence on-device profile — Teensy 4.0, segmented mode (2026-12-13, **selective -O3**)

Point-in-time snapshot (regenerate with `just profile Iridescence`). Point-in-time capture of the 60-second Phantasm slot. Raw capture: `build/prof/iridescence_ship.log` (a copy lives in `build/sweep/logs_laneA/`). Supersedes `profile_iridescence_teensy_2026-11-20.md`.

## Setup

| | |
|---|---|
| Hardware | Teensy 4.0 on COM3 (serial 6362410) @ 600 MHz, POV segmented mode, flywheel + DMA ISRs live |
| Image | `profile` env: shipping selective `-O3` regions on the `-Os` base, newlib-nano. The shader scan path (`core/render/scan/shader.h`) and the pullback runtime and palette kernels carry `HS_O3` regions |
| Driver | `POVSegmented<288, 4, 480>`, board = segment 0 master, synchronized |
| Effect | Iridescence 288×144, single-entry playlist, source `0cbca2134a75560c1d36713788a3ced27bd6c032` |
| Method | `HS_PROFILE` cycle scopes, window = 32 frames, 60 s slot, 64 s acquisition (`profile_sweep.sh g5_ship`) |
| Reproduce | `just profile Iridescence`; exact: `HS_TEENSY_PORT=COM3 bash tools/profile_one.sh Iridescence profile 64 32` |

Captured 2026-12-13 11:57, America/Los_Angeles (mtime of the raw log). Compiler `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `780e19af129dac0aa5fcade9ba80ba418c77137debfdd68b7d5446fa318ebdb5`.

Image size, profile image: `FLASH: code:118712, data:158128, headers:8856 free for files:1745920 / RAM1: variables:314176, code:29032, padding:3736 free for local variables:177344 / RAM2: variables:520064 free for malloc/new:4224`.

Image size, shipping Phantasm image: `FLASH: code:1313224, data:447164, headers:9068 free for files:262160 / RAM1: variables:313760, code:172952, padding:23656 free for local variables:13920 / RAM2: variables:520064 free for malloc/new:4224`.

Profile ELF SHA-256 `ee1c0e407b4536360d072429b617194d307d122043100894fb2bb4978151c77c`. Shipping Phantasm ELF SHA-256 `440bb44809f80767f14f7bd139376ff9a7b3d7d905f930f3bc73778054fe48c5`.

Exactness cross-check: window frames 1–32 root counter cyc ÷ 600 MHz is 1,472,196.6 µs against a measured wall sum of 1,472,191 µs, within **3.8 ppm** (`tools/parse_profile.py ... validate`). Across all 31 windows the per-window delta spans 0.0–5.0 ppm, the known scatter from frame starts phase-locking to the display window and `micros()` truncating.

## Frame cadence

**Pass aggregate** (`parse_profile.py ... windows` footer): `fx_shader_draw` avg 41.79 ms/f, worst window 42.87 ms/f (frames 1-32), peak frame render 83.23 ms (frame 1), spilled 1/992 frames (0.10%). The pass spill is setup frame 1; it is outside the ranked show-slot figures below.

**Peak confirmed live render 45.354 ms** at frame 311. **0/949 confirmed live frames spilled** past 62.5 ms. Setup frame 1 took 83.232 ms render and 83.233 ms wall. Live render averaged 44.803 ms. Among complete live readouts, the largest window mean was 44.954 ms/frame at frames 289–320; the lowest was 44.689 ms/frame at frames 449–480. The dominant scope averaged 41.748 ms/frame across those readouts.

Against the 2026-11-20 capture (source `6cca5fb7f`), peak steady render moved from 45.752 to 45.354 ms (-0.9%), mean live render from 45.286 to 44.803 ms (-1.1%), the dominant-scope mean from 42.263 to 41.748 ms/frame (-1.2%), and setup frame 1 from 84.370 to 83.232 ms (-1.3%). Every comparison is within 5%.

The shipping ELF assigns 480 revolutions (60 s) at 480 RPM. The single-effect harness measures elapsed time from construction, using the first window's clock and successive ISR interval durations; the readouts ending at frames 928 and 960 bracket the cutoff at 58.419 s and 60.419 s. Per-frame wall durations bound the completions inside that window, confirming frames 929–950 before the boundary. Frames 2–950 are confirmed live. The raw file contains 1,000 frames, including 40 past the boundary window.

Boundary resolution leaves 10 frame(s), 951–960, with uncertain membership. Their largest render was 44.847 ms and 0 exceeded the budget. The live denominator lies between 949 and 959. Ranked cells use confirmed frames; peak and spill count hold under either cutoff.

The renderer covers one quadrant (10,368 pixels). A display window is 62.5 ms, giving 16 display opportunities per second. Live render held between 44.2 and 45.4 ms, so every confirmed frame fit one window, with 17.146 ms of margin at the worst frame. Render telemetry subtracts `canvas_buffer_wait` from draw time; the scope is the round-up idle to the next display flip, by design, and the driver also waits between draws.

README cells: peak 🟢 45.354, spilled 🟢 0/949 (0.00%).

README setup frame 1: 83.232 ms.

## Phase-by-phase readout

Phase schedule: Iridescence runs one configuration for the whole slot with no authored preset change. Window-mean render drifts slowly, from 44.69 ms (frames 449–480) to 44.95 ms (frames 289–320); the dominant scope spans 41.64–41.90 ms/frame.

### Entry and setup (frames 1–32)

```
frame                    46.006 ms 27.60 Mcyc 100.0%
  pov_preserve_half      132.84 us  79.7 kcyc   0.3% x0.97 137 us/call
  fx_shader_draw         42.874 ms 25.72 Mcyc  93.2% x1 42874 us/call
    fx_prepare_column     1.039 ms 623.7 kcyc   2.3% x144 7.22 us/call
  fx_palette_base_bake    78.19 us  46.9 kcyc   0.2% x1 78.2 us/call
  fx_prepare_frame        2.553 ms  1.53 Mcyc   5.5% x1 2553 us/call
  fx_advance              28.72 us  17.2 kcyc   0.1% x1 28.7 us/call
  fx_timeline_step        19.03 us  11.4 kcyc   0.0% x1 19.0 us/call
  canvas_clear            99.91 us  59.9 kcyc   0.2% x1 99.9 us/call
  canvas_buffer_wait       0.84 us    507 cyc   0.0% x1 0.84 us/call
```

Wall min/mean/max was 44.512/46.005/83.233 ms. Render averaged 46.005 ms per frame, including 42.874 ms in `fx_shader_draw`.

Frame 1 rendered in 83.232 ms, over the display window, and is excluded from the ranked cells; the remaining 31 frames of this window average 44.804 ms. This regime leaves 16.495 ms of mean render headroom per display window.

### Window containing the live peak (frames 289–320)

```
frame                    44.954 ms 26.97 Mcyc 100.0%
  pov_preserve_half      137.28 us  82.4 kcyc   0.3% x1 137 us/call
  fx_shader_draw         41.901 ms 25.14 Mcyc  93.2% x1 41901 us/call
    fx_prepare_column     1.078 ms 646.8 kcyc   2.4% x144 7.49 us/call
  fx_palette_base_bake    76.75 us  46.1 kcyc   0.2% x1 76.8 us/call
  fx_prepare_frame        2.480 ms  1.49 Mcyc   5.5% x1 2480 us/call
  fx_advance              28.41 us  17.1 kcyc   0.1% x1 28.4 us/call
  fx_timeline_step        21.34 us  12.8 kcyc   0.0% x1 21.3 us/call
  canvas_clear            96.19 us  57.7 kcyc   0.2% x1 96.2 us/call
  canvas_buffer_wait       0.81 us    501 cyc   0.0% x1 0.81 us/call
```

Wall min/mean/max was 44.627/44.954/45.354 ms. Render averaged 44.954 ms per frame, including 41.901 ms in `fx_shader_draw`.

The peak live frame, 45.354 ms at frame 311, sits in this window. This regime leaves 17.546 ms of mean render headroom per display window.

### Final complete in-show window (frames 897–928)

```
frame                    44.892 ms 26.94 Mcyc 100.0%
  pov_preserve_half      139.06 us  83.5 kcyc   0.3% x1 139 us/call
  fx_shader_draw         41.837 ms 25.10 Mcyc  93.2% x1 41837 us/call
    fx_prepare_column     1.063 ms 637.7 kcyc   2.4% x144 7.38 us/call
  fx_palette_base_bake    75.56 us  45.3 kcyc   0.2% x1 75.6 us/call
  fx_prepare_frame        2.483 ms  1.49 Mcyc   5.5% x1 2483 us/call
  fx_advance              27.94 us  16.8 kcyc   0.1% x1 27.9 us/call
  fx_timeline_step        18.03 us  10.8 kcyc   0.0% x1 18.0 us/call
  canvas_clear            96.59 us  58.0 kcyc   0.2% x1 96.6 us/call
  canvas_buffer_wait       0.72 us    448 cyc   0.0% x1 0.72 us/call
```

Wall min/mean/max was 44.545/44.891/45.353 ms. Render averaged 44.891 ms per frame, including 41.837 ms in `fx_shader_draw`.

This regime leaves 17.609 ms of mean render headroom per display window.

### Per-pixel figures

The representative window has no complete blend counter for its 10,368 output pixels.

## Column-ISR / DMA marshaling cost

Frames 289–320, measured over the separate 1,999,888 µs interrupt interval. Each row gives calls per frame, min/mean/max cost per call, and CPU share.

```
isr_wake             1152.0/frame  0.598/1.771/25.030 us  3.26%
  isr_pack            144.0/frame  6.740/7.496/10.050 us  1.72%
  isr_dma_submit      144.0/frame  0.625/0.928/1.670 us  0.21%
```

- Pack costs 7.496 µs per call on average against 0.928 µs for the DMA submit (1.72% and 0.21% of CPU).
- Submission starts asynchronous SPI transfer. The 600-byte strobed column has a 230 µs transfer budget at 24 MHz; the wire time overlaps foreground work.
- Inclusive `isr_wake` takes 3.26% of CPU, leaving 60.463 ms of each 62.5 ms display window outside the flywheel ISR. Pack and submit run nested inside wake and are not added to it. Render telemetry already includes ISR time, so the worst live frame (45.354 ms) is compared with the 62.5 ms window directly: 17.146 ms of margin, no speedup required in any phase. DMA completion and other interrupts have no separate timing counter.

## Summary ranking

1. `fx_shader_draw` took 41.901 ms/frame (93.2% of draw time).
2. `fx_prepare_frame` took 2.480 ms/frame (5.5% of draw time).
3. `fx_prepare_column` took 1.078 ms/frame (2.4% of draw time).

This report makes no WASM or native comparison.

## Caveats

- All scopes absorb ISR time (CYCCNT free-runs), and instrumentation adds its own overhead.
- `filter_blend` parents under whichever scope first enters it; this effect's windows carry no blend counter.
- Selective-O3: the shader scan path (`core/render/scan/shader.h`) and the pullback runtime and palette kernels carry the `HS_O3` regions this effect crosses.
- No dwell-compression knobs were used; the capture ran at shipping preset timing with the default epoch.
- Captured on board COM3 from the main checkout `C:/work/Holosphere`. The raw log's provenance records source `0cbca2134a75560c1d36713788a3ced27bd6c032`, which differs from the sweep's start tip `0728acc4d` only by commits that touch `patterns/knotwork.shader.json`, `tests/test_effect_factory.h` and `tools/profile_one.sh`; no effect or engine source changed. The working tree carried only uncommitted `docs/` and `hardware/phantasm/diffuser/` changes.
- Exactness: per-window root cyc versus wall differs by 0.0–5.0 ppm, the known frame-start phase-lock and micros() truncation scatter.

## Harness

`targets/Profile/Profile.ino` + `HS_PROFILE_TARGET=Iridescence`, `HS_PROFILE_WINDOW=32`; `just profile Iridescence` = build + flash + capture.
