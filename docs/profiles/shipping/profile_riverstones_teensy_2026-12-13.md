# RiverStones on-device profile — Teensy 4.0, segmented mode (2026-12-13, **selective -O3**)

Point-in-time snapshot (regenerate with `just profile RiverStones`). Point-in-time capture of the 105-second Phantasm slot. Raw capture: `build/prof/riverstones_ship.log` (a copy lives in `build/sweep/logs_laneA/`). Supersedes `profile_riverstones_teensy_2026-11-20.md`.

## Setup

| | |
|---|---|
| Hardware | Teensy 4.0 on COM3 (serial 6362410) @ 600 MHz, POV segmented mode, flywheel + DMA ISRs live |
| Image | `profile` env: shipping selective `-O3` regions on the `-Os` base, newlib-nano. The shader scan path (`core/render/scan/shader.h`) and the pullback runtime and palette kernels carry `HS_O3` regions |
| Driver | `POVSegmented<288, 4, 480>`, board = segment 0 master, synchronized |
| Effect | RiverStones 288×144, single-entry playlist, source `0cbca2134a75560c1d36713788a3ced27bd6c032` |
| Method | `HS_PROFILE` cycle scopes, window = 32 frames, 105 s slot, 109 s acquisition (`profile_sweep.sh g5_ship`) |
| Reproduce | `just profile RiverStones`; exact: `HS_TEENSY_PORT=COM3 bash tools/profile_one.sh RiverStones profile 109 32` |

Captured 2026-12-13 12:02, America/Los_Angeles (mtime of the raw log). Compiler `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `4aff51c3c3230a43f1dde457124d3f7c95490980b3aafe445e25d5fa6efcb764`.

Image size, profile image: `FLASH: code:132456, data:157408, headers:9144 free for files:1732608 / RAM1: variables:314112, code:31992, padding:776 free for local variables:177408 / RAM2: variables:520064 free for malloc/new:4224`.

Image size, shipping Phantasm image: `FLASH: code:1313224, data:447164, headers:9068 free for files:262160 / RAM1: variables:313760, code:172952, padding:23656 free for local variables:13920 / RAM2: variables:520064 free for malloc/new:4224`.

Profile ELF SHA-256 `5fdb045e6bc8750dd501f292034fc952f9cb05dcb0ae387996e9fe10c44997a0`. Shipping Phantasm ELF SHA-256 `c98bde83038a648288f3c0ec9cacbd708ca94231e15e50231d5b2da795fa437e`.

Exactness cross-check: window frames 993–1024 root counter cyc ÷ 600 MHz is 1,960,143.6 µs against a measured wall sum of 1,960,144 µs, within **0.2 ppm** (`tools/parse_profile.py ... validate`). Across all 53 windows the per-window delta spans 0.0–4.2 ppm.

## Frame cadence

**Pass aggregate** (`parse_profile.py ... windows` footer): `fx_shader_draw` avg 49.28 ms/f, worst window 55.14 ms/f (frames 993-1024), peak frame render 74.45 ms (frame 1), spilled 1/1696 frames (0.06%). The pass spill is setup frame 1; it is outside the ranked show-slot figures below.

**Peak confirmed live render 62.305 ms** at frame 1026. **0/1,669 confirmed live frames spilled** past 62.5 ms. Setup frame 1 took 74.455 ms render and 74.457 ms wall. Live render averaged 55.224 ms. Among complete live readouts, the largest window mean was 61.254 ms/frame at frames 993–1024; the lowest was 50.874 ms/frame at frames 33–64. The dominant scope averaged 49.373 ms/frame across those readouts.

Against the 2026-11-20 capture (source `6cca5fb7f`), peak steady render moved from 58.139 to 62.305 ms (+7.2%), mean live render from 50.913 to 55.224 ms (+8.5%), the dominant-scope mean from 45.069 to 49.373 ms/frame (+9.6%), and setup frame 1 from 69.048 to 74.455 ms (+7.8%). At least one of these moved by more than 5%.

The shipping ELF assigns 840 revolutions (105 s) at 480 RPM. The single-effect harness measures elapsed time from construction, using the first window's clock and successive ISR interval durations; the readouts ending at frames 1664 and 1696 bracket the cutoff at 104.426 s and 106.434 s. Per-frame wall durations bound the completions inside that window, confirming frames 1665–1670 before the boundary. Frames 2–1670 are confirmed live. The raw file contains 1,720 frames, including 46 past the boundary window.

Boundary resolution leaves 4 frame(s), 1671–1674, with uncertain membership. Their largest render was 53.613 ms and 0 exceeded the budget. The live denominator lies between 1,669 and 1,673. Ranked cells use confirmed frames; peak and spill count hold under either cutoff.

The renderer covers one quadrant (10,368 pixels). A display window is 62.5 ms, giving 16 display opportunities per second. Live render held between 47.0 and 62.3 ms, so every confirmed frame fit one window, with 0.195 ms of margin at the worst frame. Render telemetry subtracts `canvas_buffer_wait` from draw time; the scope is the round-up idle to the next display flip, by design, and the driver also waits between draws.

README cells: peak 🟢 62.305 (2), spilled 🟢 0/1669 (0.00%).

README setup frame 1: 74.455 ms.

## Phase-by-phase readout

Phase schedule: RiverStones holds each of its two presets for 600 frames and departs with a 480-frame sinusoidal Lerp (`PRESET_DWELL_FRAMES = 600`, `Segue::Preset::Lerp{480}`). The first preset runs from frame 1; `Preset: 2/2` is logged at frame 600, where the Lerp toward river-stones-2 starts, so frames 600–1079 are the morph and frames 1080 onward hold river-stones-2. `Preset: 1/2` is logged at frame 1679, which wraps the cycle to preset 1; that frame lies past the show boundary, and the wrap is present in the capture.

### Entry and setup (frames 1–32)

```
frame                    49.313 ms 29.59 Mcyc 100.0%
  pov_preserve_half      134.38 us  80.6 kcyc   0.3% x0.97 139 us/call
  fx_shader_draw         43.623 ms 26.17 Mcyc  88.5% x1 43623 us/call
    fx_prepare_column     4.343 ms  2.61 Mcyc   8.8% x144 30.2 us/call
  fx_prepare_frame        5.048 ms  3.03 Mcyc  10.2% x1 5048 us/call
  fx_advance              80.84 us  48.5 kcyc   0.2% x1 80.8 us/call
  fx_timeline_step       100.72 us  60.4 kcyc   0.2% x1 101 us/call
  canvas_clear            99.62 us  59.8 kcyc   0.2% x1 99.6 us/call
  canvas_buffer_wait       0.44 us    276 cyc   0.0% x1 0.44 us/call
```

Wall min/mean/max was 46.969/49.313/74.457 ms. Render averaged 49.313 ms per frame, including 43.623 ms in `fx_shader_draw`.

Frame 1 rendered in 74.455 ms, over the display window, and is excluded from the ranked cells; the remaining 31 frames of this window average 48.502 ms. This regime leaves 13.187 ms of mean render headroom per display window.

### Held river-stones, highest-cost eligible window (frames 193–224)

```
frame                    57.495 ms 34.50 Mcyc 100.0%
  pov_preserve_half      135.94 us  81.6 kcyc   0.2% x1 136 us/call
  fx_shader_draw         51.558 ms 30.93 Mcyc  89.7% x1 51558 us/call
    fx_prepare_column     4.422 ms  2.65 Mcyc   7.7% x144 30.7 us/call
  fx_prepare_frame        5.304 ms  3.18 Mcyc   9.2% x1 5304 us/call
  fx_advance              82.00 us  49.2 kcyc   0.1% x1 82.0 us/call
  fx_timeline_step        95.91 us  57.6 kcyc   0.2% x1 95.9 us/call
  canvas_clear            97.06 us  58.2 kcyc   0.2% x1 97.1 us/call
  canvas_buffer_wait       0.28 us    182 cyc   0.0% x1 0.28 us/call
```

Wall min/mean/max was 56.158/57.495/59.132 ms. Render averaged 57.495 ms per frame, including 51.558 ms in `fx_shader_draw`.

Render averaged 57.495 ms per frame here and the held preset's worst live frame was 59.132 ms. This regime leaves 5.005 ms of mean render headroom per display window.

### Morph river-stones → river-stones-2, window containing the live peak (frames 1025–1056)

```
frame                    57.956 ms 34.77 Mcyc 100.0%
  pov_preserve_half      137.22 us  82.3 kcyc   0.2% x1 137 us/call
  fx_shader_draw         51.835 ms 31.10 Mcyc  89.4% x1 51835 us/call
    fx_prepare_column     5.245 ms  3.15 Mcyc   9.0% x144 36.4 us/call
  fx_prepare_frame        5.311 ms  3.19 Mcyc   9.2% x1 5311 us/call
  fx_advance              98.62 us  59.2 kcyc   0.2% x1 98.6 us/call
  fx_timeline_step       230.66 us 138.4 kcyc   0.4% x1 231 us/call
  canvas_clear            97.09 us  58.3 kcyc   0.2% x1 97.1 us/call
  canvas_buffer_wait       0.34 us    220 cyc   0.0% x1 0.34 us/call
```

Wall min/mean/max was 55.008/57.956/62.305 ms. Render averaged 57.956 ms per frame, including 51.835 ms in `fx_shader_draw`.

The peak live frame, 62.305 ms at frame 1026, sits in this window, 0.195 ms inside the 62.5 ms display window. This regime leaves 4.544 ms of mean render headroom per display window; the morph is the costliest regime of the show.

### Held river-stones-2, highest-cost eligible window (frames 1153–1184)

```
frame                    56.092 ms 33.66 Mcyc 100.0%
  pov_preserve_half      136.97 us  82.2 kcyc   0.2% x1 137 us/call
  fx_shader_draw         50.149 ms 30.09 Mcyc  89.4% x1 50149 us/call
    fx_prepare_column     4.406 ms  2.64 Mcyc   7.9% x144 30.6 us/call
  fx_prepare_frame        5.298 ms  3.18 Mcyc   9.4% x1 5298 us/call
  fx_advance              85.84 us  51.5 kcyc   0.2% x1 85.8 us/call
  fx_timeline_step        97.75 us  58.7 kcyc   0.2% x1 97.8 us/call
  canvas_clear            97.25 us  58.4 kcyc   0.2% x1 97.2 us/call
  canvas_buffer_wait       0.47 us    298 cyc   0.0% x1 0.47 us/call
```

Wall min/mean/max was 53.740/56.092/59.756 ms. Render averaged 56.092 ms per frame, including 50.149 ms in `fx_shader_draw`.

Render averaged 56.092 ms per frame and the held preset's worst live frame was 59.756 ms. This regime leaves 6.408 ms of mean render headroom per display window.

### Per-preset table

Live peaks and spills cover the confirmed live frames of each regime, excluding setup frame 1. Each row's window is the eligible complete window with the largest dominant-scope cost; windows that mix regimes, the setup window and the boundary window are excluded. The fps column gives the quantized cadence implied by the worst live render.

| Preset / shape | Regime | Eligible windows | Frames | V/E/F/I | Blends/frame | Scope ms/frame | Render ms/frame | Live peak ms | fps | Live spilled |
|---|---|--:|---|---|--:|--:|--:|--:|--:|--:|
| river-stones | held preset | 17 | 193–224 | — | — | 51.558 | 57.495 | 59.132 | 16 | 0/598 |
| river-stones → river-stones-2 | morph (Lerp) | 14 | 993–1024 | — | — | 55.135 | 61.254 | 62.305 | 16 | 0/480 |
| river-stones-2 | held preset | 18 | 1153–1184 | — | — | 50.149 | 56.092 | 59.756 | 16 | 0/591 |

The preset cycle wraps back to preset 1 at frame 1679 (`Preset: 1/2`). The window count per regime is in the table. `parse_profile.py buckets` colours bucket 1 red (1/617) only because that bucket contains setup frame 1; with frame 1 excluded both presets are green (bucket 2 peak 62.30 ms, 0/1079).

### Per-pixel figures

The representative window has no complete blend counter for its 10,368 output pixels.

## Column-ISR / DMA marshaling cost

Frames 1025–1056, measured over the separate 1,993,799 µs interrupt interval. Each row gives calls per frame, min/mean/max cost per call, and CPU share.

```
isr_wake             1148.5/frame  0.505/1.836/20.391 us  3.38%
  isr_pack            143.5/frame  6.548/7.551/10.301 us  1.73%
  isr_dma_submit      143.5/frame  0.690/0.938/4.236 us  0.21%
```

- Pack costs 7.551 µs per call on average against 0.938 µs for the DMA submit (1.73% and 0.21% of CPU).
- Submission starts asynchronous SPI transfer. The 600-byte strobed column has a 230 µs transfer budget at 24 MHz; the wire time overlaps foreground work.
- Inclusive `isr_wake` takes 3.38% of CPU, leaving 60.387 ms of each 62.5 ms display window outside the flywheel ISR. Pack and submit run nested inside wake and are not added to it. Render telemetry already includes ISR time, so the worst live frame (62.305 ms) is compared with the 62.5 ms window directly: 0.195 ms of margin, no speedup required in any phase. DMA completion and other interrupts have no separate timing counter.

## Summary ranking

1. `fx_shader_draw` took 51.835 ms/frame (89.4% of draw time).
2. `fx_prepare_frame` took 5.311 ms/frame (9.2% of draw time).
3. `fx_prepare_column` took 5.245 ms/frame (9.0% of draw time).

This report makes no WASM or native comparison.

## Caveats

- All scopes absorb ISR time (CYCCNT free-runs), and instrumentation adds its own overhead.
- `filter_blend` parents under whichever scope first enters it; this effect's windows carry no blend counter.
- Selective-O3: the shader scan path (`core/render/scan/shader.h`) and the pullback runtime and palette kernels carry the `HS_O3` regions this effect crosses.
- No dwell-compression knobs were used; the capture ran at shipping preset timing with the default epoch.
- Captured on board COM3 from the main checkout `C:/work/Holosphere`. The raw log's provenance records source `0cbca2134a75560c1d36713788a3ced27bd6c032`, which differs from the sweep's start tip `0728acc4d` only by commits that touch `patterns/knotwork.shader.json`, `tests/test_effect_factory.h` and `tools/profile_one.sh`; no effect or engine source changed. The working tree carried only uncommitted `docs/` and `hardware/phantasm/diffuser/` changes.
- RiverStones moved up across every regime against 2026-11-20 (peak +7.2%, live mean +8.5%, setup frame 1 +7.8%), and the morph peak now sits 0.195 ms below the 62.5 ms window. Commits touching its source since `6cca5fb7f` are `db6e1db56` (preset 1 made periodic across the cut; edits `patterns/river_stones.shader.json`), `a87bb31b7` and `1d63c736a`; the increase is not attributed to a specific one.
- Exactness: per-window root cyc versus wall differs by 0.0–4.2 ppm.

## Harness

`targets/Profile/Profile.ino` + `HS_PROFILE_TARGET=RiverStones`, `HS_PROFILE_WINDOW=32`; `just profile RiverStones` = build + flash + capture.
