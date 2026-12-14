# Involution on-device profile — Teensy 4.0, segmented mode (2026-12-13, **selective -O3**)

Point-in-time snapshot (regenerate with `just profile Involution`). Point-in-time capture of the 60-second Phantasm slot. Raw capture: `build/prof/involution_ship.log` (a copy lives in `build/sweep/logs_laneA/`). Supersedes `profile_involution_teensy_2026-11-20.md`.

## Setup

| | |
|---|---|
| Hardware | Teensy 4.0 on COM3 (serial 6362410) @ 600 MHz, POV segmented mode, flywheel + DMA ISRs live |
| Image | `profile` env: shipping selective `-O3` regions on the `-Os` base, newlib-nano. The shader scan path (`core/render/scan/shader.h`) and the pullback runtime and palette kernels carry `HS_O3` regions |
| Driver | `POVSegmented<288, 4, 480>`, board = segment 0 master, synchronized |
| Effect | Involution 288×144, single-entry playlist, source `868b1ed23d379a97b05c5b1dca81723a0d1b2f32` |
| Method | `HS_PROFILE` cycle scopes, window = 32 frames, 60 s slot, 64 s acquisition (`profile_sweep.sh g5_ship`) |
| Reproduce | `just profile Involution`; exact: `HS_TEENSY_PORT=COM3 bash tools/profile_one.sh Involution profile 64 32` |

Captured 2026-12-13 11:46, America/Los_Angeles (mtime of the raw log). Compiler `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `eb41b4e6127ebd3b41a3af3b89d1d532ab56c1e93eec0bfa25437701502c42db`.

Image size, profile image: `FLASH: code:126256, data:160500, headers:9180 free for files:1735680 / RAM1: variables:314176, code:29688, padding:3080 free for local variables:177344 / RAM2: variables:520064 free for malloc/new:4224`.

Image size, shipping Phantasm image: `FLASH: code:1313224, data:447164, headers:9068 free for files:262160 / RAM1: variables:313760, code:172952, padding:23656 free for local variables:13920 / RAM2: variables:520064 free for malloc/new:4224`.

Profile ELF SHA-256 `4ab6835605b063aa35f2cd92fa3010fcebf2871ffe598b74c483a79a722eb4b2`. Shipping Phantasm ELF SHA-256 `113b00a31071a2602c98ef40a275848bc01568d1ba048d19e88e3c088a5ea510`.

Exactness cross-check: window frames 1–32 root counter cyc ÷ 600 MHz is 1,463,863.9 µs against a measured wall sum of 1,463,860 µs, within **2.7 ppm** (`tools/parse_profile.py ... validate`). Across all 31 windows the per-window delta spans 0.0–5.3 ppm, the known scatter from frame starts phase-locking to the display window and `micros()` truncating.

## Frame cadence

**Pass aggregate** (`parse_profile.py ... windows` footer): `fx_shader_draw` avg 43.41 ms/f, worst window 45.00 ms/f (frames 1-32), peak frame render 81.59 ms (frame 1), spilled 1/992 frames (0.10%). The pass spill is setup frame 1; it is outside the ranked show-slot figures below.

**Peak confirmed live render 45.107 ms** at frame 10. **0/949 confirmed live frames spilled** past 62.5 ms. Setup frame 1 took 81.591 ms render and 81.594 ms wall. Live render averaged 44.111 ms. Among complete live readouts, the largest window mean was 44.335 ms/frame at frames 33–64; the lowest was 43.915 ms/frame at frames 801–832. The dominant scope averaged 43.363 ms/frame across those readouts.

Against the 2026-11-20 capture (source `6cca5fb7f`), peak steady render moved from 45.232 to 45.107 ms (-0.3%), mean live render from 44.537 to 44.111 ms (-1.0%), the dominant-scope mean from 43.927 to 43.363 ms/frame (-1.3%), and setup frame 1 from 81.961 to 81.591 ms (-0.5%). Every comparison is within 5%.

The shipping ELF assigns 480 revolutions (60 s) at 480 RPM. The single-effect harness measures elapsed time from construction, using the first window's clock and successive ISR interval durations; the readouts ending at frames 928 and 960 bracket the cutoff at 58.418 s and 60.418 s. Per-frame wall durations bound the completions inside that window, confirming frames 929–950 before the boundary. Frames 2–950 are confirmed live. The raw file contains 1,000 frames, including 40 past the boundary window.

Boundary resolution leaves 10 frame(s), 951–960, with uncertain membership. Their largest render was 43.862 ms and 0 exceeded the budget. The live denominator lies between 949 and 959. Ranked cells use confirmed frames; peak and spill count hold under either cutoff.

The renderer covers one quadrant (10,368 pixels). A display window is 62.5 ms, giving 16 display opportunities per second. Live render held between 43.6 and 45.1 ms, so every confirmed frame fit one window, with 17.393 ms of margin at the worst frame. Render telemetry subtracts `canvas_buffer_wait` from draw time; the scope is the round-up idle to the next display flip, by design, and the driver also waits between draws.

README cells: peak 🟢 45.107, spilled 🟢 0/949 (0.00%).

README setup frame 1: 81.591 ms.

## Phase-by-phase readout

Phase schedule: Involution runs one configuration for the whole slot with no authored preset change. Window-mean render drifts slowly, from 43.91 ms (frames 801–832) to 44.34 ms (frames 33–64); the dominant scope spans 43.18–43.59 ms/frame.

### Entry and setup (frames 1–32)

```
frame                    45.746 ms 27.45 Mcyc 100.0%
  pov_preserve_half      132.34 us  79.4 kcyc   0.3% x0.97 137 us/call
  fx_shader_draw         44.999 ms 27.00 Mcyc  98.4% x1 44999 us/call
    fx_prepare_column     1.247 ms 748.2 kcyc   2.7% x144 8.66 us/call
  fx_palette_base_bake   105.66 us  63.4 kcyc   0.2% x1 106 us/call
  fx_prepare_frame        39.88 us  23.9 kcyc   0.1% x1 39.9 us/call
  fx_advance              75.44 us  45.3 kcyc   0.2% x1 75.4 us/call
  fx_timeline_step        90.72 us  54.4 kcyc   0.2% x1 90.7 us/call
  canvas_clear            94.50 us  56.7 kcyc   0.2% x1 94.5 us/call
  canvas_buffer_wait       1.16 us    700 cyc   0.0% x1 1.16 us/call
```

Wall min/mean/max was 43.761/45.745/81.594 ms. Render averaged 45.744 ms per frame, including 44.999 ms in `fx_shader_draw`.

Frame 1 rendered in 81.591 ms, over the display window, and is excluded from the ranked cells; the remaining 31 frames of this window average 44.588 ms. This regime leaves 16.756 ms of mean render headroom per display window.

### Window containing the live peak (frames 1–32)

```
frame                    45.746 ms 27.45 Mcyc 100.0%
  pov_preserve_half      132.34 us  79.4 kcyc   0.3% x0.97 137 us/call
  fx_shader_draw         44.999 ms 27.00 Mcyc  98.4% x1 44999 us/call
    fx_prepare_column     1.247 ms 748.2 kcyc   2.7% x144 8.66 us/call
  fx_palette_base_bake   105.66 us  63.4 kcyc   0.2% x1 106 us/call
  fx_prepare_frame        39.88 us  23.9 kcyc   0.1% x1 39.9 us/call
  fx_advance              75.44 us  45.3 kcyc   0.2% x1 75.4 us/call
  fx_timeline_step        90.72 us  54.4 kcyc   0.2% x1 90.7 us/call
  canvas_clear            94.50 us  56.7 kcyc   0.2% x1 94.5 us/call
  canvas_buffer_wait       1.16 us    700 cyc   0.0% x1 1.16 us/call
```

Wall min/mean/max was 43.761/45.745/81.594 ms. Render averaged 45.744 ms per frame, including 44.999 ms in `fx_shader_draw`.

The peak live frame, 45.107 ms at frame 10, sits in this window. This regime leaves 16.756 ms of mean render headroom per display window.

### Final complete in-show window (frames 897–928)

```
frame                    43.971 ms 26.38 Mcyc 100.0%
  pov_preserve_half      138.56 us  83.1 kcyc   0.3% x1 139 us/call
  fx_shader_draw         43.237 ms 25.94 Mcyc  98.3% x1 43237 us/call
    fx_prepare_column     1.301 ms 780.6 kcyc   3.0% x144 9.03 us/call
  fx_palette_base_bake   101.38 us  60.8 kcyc   0.2% x1 101 us/call
  fx_prepare_frame        35.88 us  21.5 kcyc   0.1% x1 35.9 us/call
  fx_advance              71.97 us  43.2 kcyc   0.2% x1 72.0 us/call
  fx_timeline_step        90.62 us  54.4 kcyc   0.2% x1 90.6 us/call
  canvas_clear            89.69 us  53.8 kcyc   0.2% x1 89.7 us/call
  canvas_buffer_wait       1.09 us    662 cyc   0.0% x1 1.09 us/call
```

Wall min/mean/max was 43.588/43.970/44.516 ms. Render averaged 43.969 ms per frame, including 43.237 ms in `fx_shader_draw`.

This regime leaves 18.531 ms of mean render headroom per display window.

### Per-pixel figures

The representative window has no complete blend counter for its 10,368 output pixels.

## Column-ISR / DMA marshaling cost

Frames 1–32, measured over the separate 2,418,550 µs interrupt interval. Each row gives calls per frame, min/mean/max cost per call, and CPU share.

```
isr_wake             1393.2/frame  0.560/1.538/17.550 us  2.83%
  isr_pack            138.2/frame  5.821/7.578/13.776 us  1.38%
  isr_dma_submit      138.2/frame  0.668/0.928/1.148 us  0.17%
```

- Pack costs 7.578 µs per call on average against 0.928 µs for the DMA submit (1.38% and 0.17% of CPU).
- Submission starts asynchronous SPI transfer. The 600-byte strobed column has a 230 µs transfer budget at 24 MHz; the wire time overlaps foreground work.
- Inclusive `isr_wake` takes 2.83% of CPU, leaving 60.731 ms of each 62.5 ms display window outside the flywheel ISR. Pack and submit run nested inside wake and are not added to it. Render telemetry already includes ISR time, so the worst live frame (45.107 ms) is compared with the 62.5 ms window directly: 17.393 ms of margin, no speedup required in any phase. DMA completion and other interrupts have no separate timing counter.

## Summary ranking

1. `fx_shader_draw` took 44.999 ms/frame (98.4% of draw time).
2. `fx_prepare_column` took 1.247 ms/frame (2.7% of draw time).
3. `pov_preserve_half` took 0.132 ms/frame (0.3% of draw time).

This report makes no WASM or native comparison.

## Caveats

- All scopes absorb ISR time (CYCCNT free-runs), and instrumentation adds its own overhead.
- `filter_blend` parents under whichever scope first enters it; this effect's windows carry no blend counter.
- Selective-O3: the shader scan path (`core/render/scan/shader.h`) and the pullback runtime and palette kernels carry the `HS_O3` regions this effect crosses.
- No dwell-compression knobs were used; the capture ran at shipping preset timing with the default epoch.
- Captured on board COM3 from the main checkout `C:/work/Holosphere`. The raw log's provenance records source `868b1ed23d379a97b05c5b1dca81723a0d1b2f32`, which differs from the sweep's start tip `0728acc4d` only by commits that touch `patterns/knotwork.shader.json`, `tests/test_effect_factory.h` and `tools/profile_one.sh`; no effect or engine source changed. The working tree carried only uncommitted `docs/` and `hardware/phantasm/diffuser/` changes.
- Exactness: per-window root cyc versus wall differs by 0.0–5.3 ppm, the known frame-start phase-lock and micros() truncation scatter.

## Harness

`targets/Profile/Profile.ino` + `HS_PROFILE_TARGET=Involution`, `HS_PROFILE_WINDOW=32`; `just profile Involution` = build + flash + capture.
