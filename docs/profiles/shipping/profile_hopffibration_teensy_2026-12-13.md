# HopfFibration on-device profile — Teensy 4.0, segmented mode (2026-12-13, **selective -O3**)

Point-in-time snapshot (regenerate with `just profile HopfFibration`).
Raw capture: `build/prof/hopffibration_ship.log` (mtime 2026-12-13 11:42 local; the sweep worktree is temporary, so the log and its provenance, build and envdump siblings are copied to `build/sweep/logs_laneB/`). Replaces `profile_hopffibration_teensy_2026-11-20.md`.

## Setup

| | |
|---|---|
| Hardware | Teensy 4.0 @ 600 MHz on COM4, POV segmented mode, flywheel + DMA ISRs live |
| Image | `profile` env: Phantasm shipping flags + `-D HS_PROFILE_ENABLE`, `-Os` base with the landed `HS_O3` regions; this effect's hot path crosses the shared scan-shapes, spherical-math and filter-pipeline kernels |
| Driver | `POVSegmented<288, 4, 480>`, board = segment 0 master |
| Effect | HopfFibration 288×144, single-entry playlist, tip `0728acc4d` (provenance `source_sha=0728acc4d21424e092f9392a985ff1326277f905`) |
| Method | `HS_PROFILE` cycle scopes, window = 32 frames, 64 s capture of the 60 s show slot (`profile_sweep.sh g2_ship`) |
| Reproduce | `just profile HopfFibration` (sweep form: `HS_TEENSY_PORT=COM4 bash tools/profile_one.sh HopfFibration profile 64 32`) |

Image size (profile): `FLASH: code:132856, data:145976, headers:8912` / `RAM1: variables:312992, code:34248, padding:31288, free:145760` / `RAM2: variables:520064, free:4224`. Shipping Phantasm image: `FLASH: code:1313224, data:447164, headers:9068` / `RAM1: variables:313760, code:172952, padding:23656, free:13920` / `RAM2: variables:520064, free:4224`. Profile ELF SHA-256 `310cd189e4260ed35ca5adcea6e8d040346ba120cd7c5d8a4f93380f14ab1158`; shipping ELF `657265a47eb24fba8dcb23b76fe9489ec541e98434a15ed429758f196cec059f`.

Exactness cross-check: window frames 193–224 root counter cyc ÷ 600 MHz matches the measured wall sum within **1.4 ppm** (`tools/parse_profile.py ... validate`: header, window names, monotonic frames and the 5 ppm exactness check all pass).

## Frame cadence

**Pass aggregate** (`parse_profile.py ... windows` footer, whole 992-frame capture): `hf_render_trails` avg 23.40 ms/f (mean of window means), worst window 42.20 ms/f (frames 193–224), peak frame render 50.51 ms (frames 801–832), spilled 0/992 frames (0.00%).

**Show slot (60 s = 480 revolutions).** The harness clocks elapsed time from its initial ISR snapshot, and each window's ISR interval includes foreground waits and USB output. Windows ending inside 60 s are live; in the window crossing 60 s, a frame is live when its latest possible end (window end minus the draw durations after it) is inside the slot. Frames 1–945 are confirmed live (944 after excluding setup frame 1); frames 946–960 are uncertain (largest render 37.31 ms, 0 over budget); 32 frames follow the boundary. **Peak steady render 50.508 ms** at frame 822. **0/944 steady frames spilled** over 62.5 ms. Setup frame 1 took 0.672 ms. Live render averaged 23.916 ms. Peak and spill count hold under either boundary cutoff.

A display window is 62.5 ms; the effect renders one quadrant ≈ 10,368 px (not `needs_full_frame()`). Render ranges 9.6 ms/f in the entry window up to 42.2 ms/f in the worst window, varying with tumble phase; every frame lands inside one display window (peak 50.5 ms leaves 12.0 ms). The `canvas_buffer_wait` scope is the round-up idle to the next display flip, by design (about 1–2 µs/frame inside the frame scope).

Against the 2026-11-20 report (source `6cca5fb7f`): peak steady 55.490 → 50.508 ms (−9.0%), live render average 26.679 → 23.916 ms (−10.4%), worst window mean 46.807 → 42.711 ms (−8.8%), `hf_render_trails` in the peak window 39.522 → 35.902 ms/f (−9.2%). The effect header changed once in between (`203f02d1c`, Plot::Polyline foundation); the shared Plot/raster paths changed more, so the gain is not attributable to one commit.

README cells: peak 🟢 50.508, spilled 🟢 0/944 (0.00%).

README setup frame 1: 0.672 ms.

## Phase-by-phase readout

Phase schedule: single-entry playlist; no preset advance. The trail geometry tumbles continuously, so cost follows tumble phase rather than discrete regimes.

### Entry and setup (window frames 1–32)

```
frame                       10.09 ms  6.05 Mcyc  100%
  pov_preserve_half        139.53 us   83.7 kcyc    1%
  hf_render_trails           9.63 ms  5.78 Mcyc   95%
  hf_project_record        151.22 us   90.7 kcyc    1%
  hf_advance_tumble          6.88 us   4.1 kcyc    0%
  hf_timeline_step          53.19 us   31.9 kcyc    0%
  canvas_clear              92.91 us   55.8 kcyc    1%
  canvas_buffer_wait         0.34 us    215 cyc    0%
```

Wall min/avg/max = 0.672/10.089/21.718 ms — frame 1 is the 0.672 ms setup frame; render then climbs from 1.7 ms at frame 2 to 21.7 ms at frame 32, so this window understates steady cost.

### Worst window mean (window frames 193–224)

```
frame                       42.71 ms 25.63 Mcyc  100%
  pov_preserve_half        139.56 us   83.7 kcyc    0%
  hf_render_trails          42.20 ms 25.32 Mcyc   99%
  hf_project_record        180.59 us  108.4 kcyc    0%
  hf_advance_tumble          8.00 us   4.8 kcyc    0%
  hf_timeline_step          63.03 us   37.8 kcyc    0%
  canvas_clear              93.09 us   55.9 kcyc    0%
  canvas_buffer_wait         1.94 us   1.2 kcyc    0%
```

Wall min/avg/max = 30.244/42.713/49.501 ms — the densest sustained stretch of the capture; `hf_render_trails` is 98.8% of the frame and everything else together is under 0.5 ms.

### Window containing the live peak (window frames 801–832)

```
frame                       36.41 ms 21.85 Mcyc  100%
  pov_preserve_half        136.41 us   81.8 kcyc    0%
  hf_render_trails          35.90 ms 21.54 Mcyc   99%
  hf_project_record        179.62 us  107.8 kcyc    0%
  hf_advance_tumble          8.28 us   5.0 kcyc    0%
  hf_timeline_step          65.22 us   39.1 kcyc    0%
  canvas_clear              90.59 us   54.4 kcyc    0%
  canvas_buffer_wait         1.84 us   1.1 kcyc    0%
```

Wall min/avg/max = 11.391/36.410/50.510 ms — the window mean is lower than frames 193–224 but its spread is the widest (11.4 to 50.5 ms inside 32 frames), so the single worst frame (822, 50.508 ms) lives here rather than in the densest-mean window.

### Per-pixel figures

The effect has no blended-pixel counter (`filter_blend` is not entered by `hf_render_trails`), so cyc/blend and scan cycles per blended pixel are not reported; `hf_render_trails` covers the 10,368-pixel quadrant output directly.

## Column-ISR / DMA marshaling cost

Window frames 801–832 (peak window), over the separate 2,008,590 µs ISR interval; per-frame call counts, per-call min/avg/max, CPU share.

```
isr_wake        1157.0/frame  min/avg/max 0.485/1.615/21.476 us  cpu 2.97%
isr_pack         144.6/frame  min/avg/max 4.613/6.385/9.745 us   cpu 1.47%
isr_dma_submit   144.6/frame  min/avg/max 0.671/0.936/9.483 us   cpu 0.21%
```

- Pack costs about 6.4 µs per call against 0.9 µs for submit; pack is roughly seven times the submit CPU share.
- Submit only starts the asynchronous SPI transfer; the 600-byte strobed column has a 230 µs wire budget at 24 MHz.
- The inclusive `isr_wake` share of 2.97% leaves about 60.6 ms of every 62.5 ms display window for rendering; the 50.5 ms peak frame fits with 10 ms spare, so no speedup is required in any phase. Pack and submit run nested inside wake and are not added to it. DMA-completion and other interrupts are not measured.

## Summary ranking

1. `hf_render_trails` — 98.7% of the peak-window frame (35.90 ms) and 98.8% of the worst-mean frame (42.20 ms): trail rasterisation is the whole cost.
2. `hf_project_record` — about 0.5% (0.18 ms): per-frame projection and trail recording.
3. `pov_preserve_half` — about 0.3% (0.14 ms).
4. `canvas_clear` — about 0.2% (0.09 ms).

No WASM/native comparison for this effect is in the perf ledger.

## Caveats

- All scopes absorb ISR time (CYCCNT free-runs).
- `filter_blend` parents under whichever scope first enters it and is hidden where that parent had 0 calls; this effect records no `filter_blend` row.
- Selective O3: the image carries the landed `HS_O3` regions; the shared scan-shapes, spherical-math and filter-pipeline kernels sit on this effect's path.
- No dwell-compression knobs were used (default epoch, single 60 s slot).
- Board COM4, from a clean detached checkout `C:/work/temp/Holosphere-sweep-20261213` at `0728acc4d`; no uncommitted working-tree state. Parallel sweep, so the other bench board (COM3) was running a different effect group at the same time.
- Steady peak and spill use a conservative show-slot boundary (frames of uncertain membership excluded); the 2026-11-20 report used a slightly more generous cutoff (945 vs 944 denominator), a one-frame difference that does not move any ranked figure.

## Harness

`targets/Profile/Profile.ino` + `HS_PROFILE_TARGET=HopfFibration`, `HS_PROFILE_WINDOW=32`; `just profile HopfFibration` = build + flash + capture.
