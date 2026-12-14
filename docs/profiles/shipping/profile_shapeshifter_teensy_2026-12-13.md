# ShapeShifter on-device profile — Teensy 4.0, segmented mode (2026-12-13, **selective -O3**)

Point-in-time capture of the 269-second Phantasm slot (regenerate with `just profile ShapeShifter`). Raw capture `build/prof/shapeshifter_ship.log` (protected copy in `build/sweep/logs_tip/shapeshifter_ship.log`). Supersedes the same-day `0728acc4d` capture of this report and `profile_shapeshifter_teensy_2026-11-20.md`.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM3 (serial 6362410), 600 MHz, flywheel and DMA ISRs live |
| Image | `profile` env: shipping selective `-O3` regions on the `-Os` base, newlib-nano; the shared Plot raster, column-walk and filter-pipeline `HS_O3` kernels sit on this effect's path |
| Driver | `POVSegmented<288,4,480>`, segment 0 master, synchronized |
| Effect | ShapeShifter 288×144, single-entry playlist, tip `641194f1dcbf2119e9e17344396f22e66e433011` |
| Method | `HS_PROFILE` cycle scopes, window = 16 frames, 269 s slot (272 s acquisition); the capture ran to the nine-preset cycle wrap (4,320 frames, 270.34 s of ISR time) |
| Reproduce | `HS_PROFILE_TREE=<checkout> HS_TEENSY_PORT=COM3 bash tools/profile_one.sh ShapeShifter profile 269 16` (`just profile ShapeShifter` for the main checkout) |

Captured 2026-12-13 12:33, America/Los_Angeles, from a clean detached checkout of `641194f1d` (`C:/work/temp/Holosphere-sweep-20261213b`) on COM3. Compiler `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `3104fba0d9936937ba50172a156e4fed73c68465730e3c1b7436d9fa56b0315b`.

Profile image size: `FLASH: code:193360, data:153348, headers:8620` / `RAM1: variables:314048, code:40184, padding:25352, free:144704` / `RAM2: variables:520064, free:4224`.

Shipping Phantasm image size: `FLASH: code:1312392, data:447164, headers:8892` / `RAM1: variables:313760, code:173032, padding:23576, free:13920` / `RAM2: variables:520064, free:4224`.

Profile ELF SHA-256 `ee7ff16caa5010c83a6553653489f5f8f9ee9e2cdd8138a966060832079ad4e8`. Shipping Phantasm ELF SHA-256 `73ed2fd6d8088c4615b52cf3666f14d67cffae895f32bb28bfdeb2bde4797d73`.

Exactness cross-check, frames 3553–3568: root counter 534,578,259 cyc ÷ 600 MHz = 890,963.8 µs against a measured wall sum of 890,963 µs, within **0.9 ppm** (`tools/parse_profile.py ... validate`: VALID; across all 270 windows the delta runs −11.3 to +9.1 ppm).

## Frame cadence

**Pass aggregate** (`parse_profile.py ... windows` footer, restricted to the show slot): `ss_draw_all` averaged 35.604 ms/frame over the 268 complete in-show windows. The worst window mean render was 55.573 ms at frames 3553–3568. Peak confirmed live render was **58.226 ms** at frame 3552 (preset 8). **0/4,292 confirmed live frames spilled** past 62.5 ms. Setup frame 1 took 78.899 ms render (78.902 ms wall). Live render averaged 35.964 ms. The raw-log footer (`peak frame render 78.90 ms, spilled 1/4320`) counts setup frame 1 and the post-slot frames; neither is a steady-state spill.

The shipping ELF assigns 2,152 revolutions (269 s). The single-effect harness measures elapsed time from construction using the per-window ISR intervals; per-frame draw durations bound the completions inside the window that crosses 269 s. Frames 2–4293 are confirmed live (4,292 frames). Frames 4294–4304 have uncertain membership, peak at 46.937 ms and none spilled; frames 4305–4320 are confirmed after the cutoff. The peak and the zero spill count hold under either cutoff. Ranked cells use the confirmed frames.

A display window is 62.5 ms; the effect renders one quadrant, 10,368 px. All nine presets hold 16 fps: the heaviest, preset 8, holds 55.3 ms of `ss_draw_all` and leaves 4.3 ms between its worst frame (58.226 ms) and the window; presets 7 and 1 leave 6.9 and 7.2 ms and the other six at least 15.8 ms. `ss_buffer_wait` is 0.11–0.13 ms in every regime: it holds only the clear and the buffer-free spin, and the render scopes carry the cadence.

README cells: peak 🟢 58.226 (9), spilled 🟢 0/4292 (0.00%).

README setup frame 1: 78.899 ms.

## Comparison with the same-day 0728acc4d capture and 2026-11-20

The tip `641194f1d` ("plot: keep polar column bounds in the stroke loop to prevent cache conflicts", `core/render/plot/polar_walk.h`) landed after the `0728acc4d` capture of this effect. The two captures are on different boards (COM3 here, COM4 for `0728acc4d`; identical hardware).

| Capture | Peak steady ms | Spilled | Setup frame 1 ms | Live render mean ms |
|---|--:|--:|--:|--:|
| 2026-11-20 (`6cca5fb7f`, COM3) | 56.029 | 0/4,289 | 76.265 | 34.517 |
| 2026-12-13 `0728acc4d` (COM4) | 69.157 | 283/4,300 | 76.929 | 44.673 |
| 2026-12-13 `641194f1d` (COM3) | 58.226 | 0/4,292 | 78.899 | 35.964 |

The regression is gone. Held `ss_draw_all` ms/frame in the windows the earlier reports quoted, 2026-11-20 → `0728acc4d` → `641194f1d`: preset 4 (frames 1809–1824) 36.402 → 63.16 → 40.53, preset 5 (2145–2160) 31.552 → 57.95 → 29.21, preset 3 (1217–1232) 25.139 → 43.29 → 23.52, preset 9 (4097–4112) 29.443 → 45.30 → 33.04. Presets 4 and 5 no longer spill (0/479 each against 220/479 and 63/479) and preset 4's live peak fell from 69.157 to 42.233 ms. The remaining presets, `0728acc4d` → `641194f1d` best clean hold: preset 8 54.446 → 55.348, preset 7 51.764 → 52.877, preset 1 45.861 → 49.003, preset 6 43.985 → 45.187, preset 2 25.711 → 26.054; they moved up 0.3 to 3.1 ms. Against 2026-11-20 the tip is +2.197 ms on the peak (56.029 → 58.226), +2.29 ms on preset 8 (53.058 → 55.348), +4.13 ms on preset 4 and +3.60 ms on preset 9, and 2.34 and 1.62 ms lower on presets 5 and 3. The residual differences are measured, not attributed; the board and the hot-code layout both differ between the captures.

## Phase-by-phase readout

Phase schedule: ShapeShifter cycles nine presets, each owning 479 frames from its `Preset:` marker (a 464-frame dwell plus the 16-frame fade out, the marker landing at the fade midpoint). Every window has one dominant scope, `ss_draw_all`; there is no separate transition regime in the counters.

### Entry and setup (frames 1–16)

```
frame                       44.642 ms 26.78 Mcyc 100.0%
  pov_preserve_half         130.81 us  78.5 kcyc   0.3%  x0.9375  139.5 us/call
  ss_draw_all               44.257 ms 26.55 Mcyc  99.1%
    ss_surface_knots         5.776 ms  3.47 Mcyc  12.9%  x155.8  37.1 us/call
      ss_surface_mask        3.844 ms  2.31 Mcyc   8.6%  x20.25  189.8 us/call
  ss_timeline_step           86.38 us  51.8 kcyc   0.2%
  ss_buffer_wait            132.81 us  79.7 kcyc   0.3%
    canvas_clear            103.88 us  62.3 kcyc   0.2%
```

Wall min/avg/max = 40.829/44.641/78.902 ms. Frame 1 builds the surface knot mask (`ss_surface_knots`, 155.8 calls/frame across the window) and is the only setup frame over the budget; frames 2–16 render at 44.8 ms and below.

### Preset 8 hold, highest window mean (frames 3553–3568)

```
frame                       55.685 ms 33.41 Mcyc 100.0%
  pov_preserve_half         137.50 us  82.5 kcyc   0.2%
  ss_draw_all               55.348 ms 33.21 Mcyc  99.4%
  ss_timeline_step           68.25 us  41.0 kcyc   0.1%
  ss_buffer_wait            112.06 us  67.3 kcyc   0.2%
    canvas_clear            86.56 us  51.9 kcyc   0.2%
```

Wall min/avg/max = 50.941/55.685/58.181 ms. This is the costliest hold; the window mean is 6.9 ms inside the display window and the window's worst frame 4.3 ms inside. It held 53.058 ms of `ss_draw_all` in the 2026-11-20 capture and 54.446 ms at `0728acc4d`.

### Window containing the live peak (frames 3537–3552, preset 8)

```
frame                       53.907 ms 32.34 Mcyc 100.0%
  pov_preserve_half         136.88 us  82.1 kcyc   0.3%
  ss_draw_all               53.572 ms 32.14 Mcyc  99.4%
  ss_timeline_step           69.50 us  41.7 kcyc   0.1%
  ss_buffer_wait            108.38 us  65.0 kcyc   0.2%
    canvas_clear            86.50 us  51.9 kcyc   0.2%
```

Wall min/avg/max = 51.493/53.906/58.227 ms. Peak frame 3552 renders 58.226 ms, 4.274 ms under the window, in the last frame of this window.

### Preset 4 hold, the 0728acc4d regression window (frames 1809–1824)

```
frame                       40.943 ms 24.57 Mcyc 100.0%
  pov_preserve_half         138.81 us  83.3 kcyc   0.3%
  ss_draw_all               40.530 ms 24.32 Mcyc  99.0%
  ss_timeline_step          110.69 us  66.4 kcyc   0.3%
  ss_buffer_wait            119.81 us  71.9 kcyc   0.3%
    canvas_clear            95.06 us  57.1 kcyc   0.2%
```

Wall min/avg/max = 40.309/40.943/42.093 ms. The same window held 63.16 ms of `ss_draw_all` at `0728acc4d` and 36.402 ms on 2026-11-20. Preset 5 in frames 2145–2160 measures 29.213 ms of `ss_draw_all` here (wall min/avg/max 26.327/29.626/32.654 ms), against 57.95 ms at `0728acc4d` and 31.552 ms on 2026-11-20.

### Preset 3 hold, lightest preset (frames 1377–1392)

```
frame                       24.127 ms 14.48 Mcyc 100.0%
  pov_preserve_half         141.31 us  84.8 kcyc   0.6%
  ss_draw_all               23.705 ms 14.22 Mcyc  98.3%
  ss_timeline_step          115.88 us  69.6 kcyc   0.5%
  ss_buffer_wait            124.75 us  74.9 kcyc   0.5%
    canvas_clear            96.31 us  57.8 kcyc   0.4%
```

Wall min/avg/max = 22.468/24.126/25.675 ms.

### Per-preset table

Wrap confirmed: the last window (frames 4305–4320) carries preset 1 again. Each preset has 28–29 clean hold windows. Live peaks and spills include the transitions attributed to each serial owner and exclude setup frame 1. Each row selects the clean window with the largest `ss_draw_all`. The fps column is the cadence implied by the worst live render. Preset 1 is the entry preset before the first marker (470 live frames); preset 9 is cut by the slot at frame 4293 (469 live frames).

| Preset | Regime | Clean windows | Frames | V/E/F/I | Blends/frame | `ss_draw_all` ms | Render ms | Live peak ms | fps | Live spilled |
|---|---|--:|---|---|--:|--:|--:|--:|--:|--:|
| 8 | held preset | 29 | 3553–3568 | — | — | 55.348 | 55.573 | 58.226 | 16 | 0/479 |
| 7 | held preset | 29 | 3137–3152 | — | — | 52.877 | 53.103 | 55.606 | 16 | 0/479 |
| 1 | held preset | 28 | 81–96 | — | — | 49.003 | 49.264 | 55.350 | 16 | 0/470 |
| 6 | held preset | 29 | 2721–2736 | — | — | 45.187 | 45.411 | 46.744 | 16 | 0/479 |
| 4 | held preset | 29 | 1809–1824 | — | — | 40.530 | 40.823 | 42.233 | 16 | 0/479 |
| 9 | held preset | 29 | 3825–3840 | — | — | 33.053 | 33.349 | 35.471 | 16 | 0/469 |
| 5 | held preset | 29 | 2177–2192 | — | — | 29.365 | 29.657 | 35.350 | 16 | 0/479 |
| 2 | held preset | 29 | 625–640 | — | — | 26.054 | 26.288 | 30.573 | 16 | 0/479 |
| 3 | held preset | 29 | 1377–1392 | — | — | 23.705 | 24.002 | 28.246 | 16 | 0/479 |

### Per-pixel figures

The representative windows carry no blend counter, so there are no per-pixel figures for the 10,368-pixel quadrant.

## Column-ISR / DMA marshaling cost

Frames 3537–3552, over the 1,007,361 µs ISR interval. Rows give calls per frame, min/avg/max cost per call, and CPU share.

```
isr_wake         1160.6/frame  0.496/1.846/20.490 us  cpu 3.40%
isr_pack          145.1/frame  6.325/7.125/9.870 us   cpu 1.64%
isr_dma_submit    145.1/frame  0.601/0.931/6.648 us   cpu 0.21%
```

- Pack costs 7.125 µs per call against 0.931 µs for submit; pack is the larger CPU cost.
- Submit only starts the asynchronous SPI transfer. A 600-byte strobed column has a 230 µs wire budget at 24 MHz.
- The inclusive `isr_wake` share is 3.40%, leaving about 60.4 ms of each 62.5 ms display window for rendering. Pack and submit run nested inside wake and are not added to it. No preset needs a speedup: the worst live frame (58.226 ms) is inside the window by 4.3 ms. DMA-completion and other interrupts are not measured.

## Summary ranking

1. `ss_draw_all` — 99.4% of the frame, 53.572 ms in the peak window (preset 8).
2. `pov_preserve_half` — 0.137 ms/frame (0.3%).
3. `canvas_clear` — 0.087 ms/frame (0.2%).

The effect is entirely rasterization-bound inside `ss_draw_all`. All nine presets hold 16 fps.

## Caveats

- All scopes absorb ISR time (CYCCNT free-runs).
- `filter_blend` parents under whichever scope first enters it and its subtree is hidden in windows where that parent had 0 calls; the captured windows carry no blend counter.
- The image uses shipping selective-O3; the scoped regions include the shared Plot raster, column-walk and filter-pipeline kernels.
- The single-entry harness measures duration from effect construction; inter-effect handoff timing needs a playlist capture. Presets advance on their authored timing; no dwell compression was used.
- The capture tree was a clean detached checkout of `641194f1d`, captured on COM3 (the `0728acc4d` capture of the same day ran on COM4); no uncommitted state.
- The 2026-11-20 comparison spans more than 1,284 commits, so the residual differences from it are measured, not bisected.

## Harness

`targets/Profile/Profile.ino` with `HS_PROFILE_TARGET=ShapeShifter`, `HS_PROFILE_WINDOW=16`; `just profile ShapeShifter` = build + flash + capture.
