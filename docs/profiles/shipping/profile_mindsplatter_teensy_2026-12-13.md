# MindSplatter on-device profile — Teensy 4.0, segmented mode (2026-12-13, **selective -O3**)

Point-in-time capture of the 80-second Phantasm slot (regenerate with `just profile MindSplatter`). Raw capture `build/prof/mindsplatter_ship.log`. Supersedes `profile_mindsplatter_teensy_2026-11-20.md`; the [architecture capture](profile_mindsplatter_architecture_teensy_2026-10-01.md) is a separate variant report.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM4 (serial 6362390), 600 MHz, flywheel and DMA ISRs live |
| Image | `profile` env: shipping selective `-O3` regions on the `-Os` base, newlib-nano; the shared Plot raster, column-walk and filter-pipeline `HS_O3` kernels sit on this effect's path |
| Driver | `POVSegmented<288,4,480>`, segment 0 master, synchronized |
| Effect | MindSplatter 288×144, single-entry playlist, tip `0728acc4d21424e092f9392a985ff1326277f905` |
| Method | `HS_PROFILE` cycle scopes, window = 16 frames, 80 s slot and acquisition; the capture ran to the eight-preset cycle wrap (1,296 frames, 81.38 s of ISR time) |
| Reproduce | `HS_PROFILE_TREE=<checkout> HS_TEENSY_PORT=COM4 bash tools/profile_one.sh MindSplatter profile 80 16` (`just profile MindSplatter` for the main checkout) |

Captured 2026-12-13 11:16, America/Los_Angeles, from a clean detached checkout of `0728acc4d` (`C:/work/temp/Holosphere-sweep-20261213`) on COM4. Compiler `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `8823cc1886ad028dd49d4f590fd62b0e493a9d2f27b3dec5aedff765704fe3d7`.

Profile image size: `FLASH: code:152144, data:201928, headers:8400` / `RAM1: variables:314016, code:40136, padding:25400, free:144736` / `RAM2: variables:520064, free:4224`.

Shipping Phantasm image size: `FLASH: code:1313224, data:447164, headers:9068` / `RAM1: variables:313760, code:172952, padding:23656, free:13920` / `RAM2: variables:520064, free:4224`.

Profile ELF SHA-256 `67f242e01c3c46b4d3d646a42fa80ed761f90696a4ec4b921d94ae89d4447564`. Shipping Phantasm ELF SHA-256 `657265a47eb24fba8dcb23b76fe9489ec541e98434a15ed429758f196cec059f`.

Exactness cross-check, frames 993–1008: root counter 390,255,571 cyc ÷ 600 MHz = 650,425.9 µs against a measured wall sum of 650,423 µs, within **4.5 ppm** (`tools/parse_profile.py ... validate`).

## Frame cadence

**Pass aggregate** (`parse_profile.py ... windows` footer): `msp_draw_particles` averaged 19.016 ms/frame over the complete in-show windows. The worst window mean render was 40.651 ms at frames 993–1008. Peak confirmed live render was **46.088 ms** at frame 1003 (preset 7). **0/1,279 confirmed live frames spilled** past 62.5 ms. Setup frame 1 took 0.662 ms. Live render averaged 21.803 ms.

The shipping ELF assigns 640 revolutions (80 s). The harness measures elapsed time from construction using the per-window ISR intervals; per-frame draw durations bound the completions inside the window that crosses 80 s. Frames 2–1280 are confirmed live (1,279 frames). Frames 1281–1296 have uncertain membership, peak at 27.557 ms and none spilled, so the peak and spill count hold under either cutoff. Ranked cells use the confirmed frames.

A display window is 62.5 ms; the effect renders one quadrant, 10,368 px. Held presets run 22–41 ms per frame at their worst windows, so every preset holds 16 fps with at least 16.4 ms of headroom at the worst frame. `msp_buffer_wait` does not exist; the idle round-up appears as `canvas_buffer_wait`, which is below 0.1% of every frame.

README cells: peak 🟢 46.088 (8), spilled 🟢 0/1279 (0.00%).

README setup frame 1: 0.662 ms.

Change since 2026-11-20 (tip `6cca5fb7f`): peak 45.451 → 46.088 ms (+0.637), live render mean 21.631 → 21.803 ms, largest window mean 41.014 → 40.651 ms, setup frame 0.423 → 0.662 ms; still 0 spilled. Same-window comparisons: frames 993–1008 `msp_draw_particles` 37.573 → 37.230 ms, frames 1249–1264 21.021 → 20.863 ms. MindSplatter is unchanged within about 1% outside the setup window (mean render 0.933 → 1.079 ms). The per-preset table below selects the largest clean window per preset, which is looser than the previous capture's qualified-window rule, so its per-preset values are not directly comparable row for row.

## Phase-by-phase readout

Phase schedule: MindSplatter cycles eight presets of 159 frames (about 10 s); the capture covers 1,296 frames, wrapping to preset 1 at frame 1281. Every window is a single regime dominated by `msp_draw_particles`.

### Entry and setup (frames 1–16)

```
frame                      1.079 ms 647.3 kcyc 100.0%
  pov_preserve_half       139.06 us  83.5 kcyc  12.9%  x0.94  148 us/call
  msp_draw_particles      589.56 us 353.8 kcyc  54.6%  x1  590 us/call
  msp_particle_step       127.62 us  76.6 kcyc  11.8%  x1  128 us/call
  msp_timeline_step        83.25 us  50.0 kcyc   7.7%  x1  83.2 us/call
  canvas_clear             97.06 us  58.3 kcyc   9.0%
```

Wall min/avg/max = 0.663/1.079/1.505 ms. The draw cost climbs with the particle population over the first windows (`msp_draw_particles` means 0.59, 1.65, 3.22, 5.24 ms for frames 1–64), so setup frame 1 is cheap here.

### Window containing the live peak (frames 993–1008, preset 7)

```
frame                     40.652 ms 24.39 Mcyc 100.0%
  pov_preserve_half       138.94 us  83.4 kcyc   0.3%  x1  139 us/call
  msp_draw_particles      37.230 ms 22.34 Mcyc  91.6%  x1  37230 us/call
  msp_particle_step        2.939 ms  1.76 Mcyc   7.2%  x1  2939 us/call
  msp_timeline_step       151.44 us  90.9 kcyc   0.4%  x1  151 us/call
  canvas_clear             92.00 us  55.2 kcyc   0.2%
```

Wall min/avg/max = 36.791/40.651/46.088 ms. `msp_draw_particles` is 91.6% of the frame and `msp_particle_step` 7.2%. This window is both the heaviest mean and the source of the peak frame.

### Preset 2 hold (frames 193–208)

```
frame                     36.240 ms 21.74 Mcyc 100.0%
  pov_preserve_half       137.12 us  82.3 kcyc   0.4%  x1  137 us/call
  msp_draw_particles      33.474 ms 20.08 Mcyc  92.4%  x1  33474 us/call
  msp_particle_step        2.200 ms  1.32 Mcyc   6.1%  x1  2200 us/call
  msp_timeline_step       180.25 us 108.2 kcyc   0.5%  x1  180 us/call
  canvas_clear             92.75 us  55.7 kcyc   0.3%
```

Wall min/avg/max = 26.603/36.240/44.956 ms. The 18 ms spread inside the window is frame-to-frame variation inside the hold; preset 2's worst frame (44.956 ms) is the third highest of the show.

### Final complete in-show window (frames 1249–1264, preset 8)

```
frame                     23.355 ms 14.01 Mcyc 100.0%
  pov_preserve_half       141.81 us  85.1 kcyc   0.6%  x1  142 us/call
  msp_draw_particles      20.863 ms 12.52 Mcyc  89.3%  x1  20863 us/call
  msp_particle_step        2.040 ms  1.22 Mcyc   8.7%  x1  2040 us/call
  msp_timeline_step       133.12 us  79.9 kcyc   0.6%  x1  133 us/call
  canvas_clear             92.88 us  55.8 kcyc   0.4%
```

Wall min/avg/max = 20.931/23.355/25.456 ms, 20.9 ms below the peak window.

### Per-preset table

Wrap confirmed: the last window (frames 1281–1296) carries preset 1 again. Live peaks and spills include the transitions attributed to each serial owner and exclude setup frame 1. Each row selects the clean window with the largest `msp_draw_particles`. The fps column is the cadence implied by the worst live render. Preset 1 owns the entry frames before the first marker.

| Preset | Regime | Clean windows | Frames | V/E/F/I | Blends/frame | `msp_draw_particles` ms | Render ms | Live peak ms | fps | Live spilled |
|---|---|--:|---|---|--:|--:|--:|--:|--:|--:|
| 7 | held preset | 9 | 993–1008 | — | — | 37.230 | 40.651 | 46.088 | 16 | 0/159 |
| 2 | held preset | 9 | 193–208 | — | — | 33.474 | 36.239 | 44.956 | 16 | 0/159 |
| 6 | held preset | 9 | 913–928 | — | — | 29.468 | 37.631 | 42.534 | 16 | 0/159 |
| 4 | held preset | 9 | 529–544 | — | — | 25.971 | 29.451 | 45.171 | 16 | 0/159 |
| 3 | held preset | 9 | 321–336 | — | — | 22.844 | 25.406 | 26.568 | 16 | 0/159 |
| 8 | held preset | 9 | 1121–1136 | — | — | 22.097 | 24.731 | 27.627 | 16 | 0/159 |
| 5 | held preset | 9 | 641–656 | — | — | 20.086 | 22.721 | 27.806 | 16 | 0/159 |
| 1 | held preset | 8 | 129–144 | — | — | 14.295 | 16.664 | 26.718 | 16 | 0/166 |

### Per-pixel figures

The representative windows carry no blend counter, so there are no per-pixel figures for the 10,368-pixel quadrant.

## Column-ISR / DMA marshaling cost

Frames 993–1008, over the 1,002,767 µs ISR interval. Rows give calls per frame, min/avg/max cost per call, and CPU share.

```
isr_wake         1155.6/frame  0.553/1.643/25.291 us  cpu 3.03%
isr_pack          144.5/frame  4.696/6.640/9.475 us   cpu 1.53%
isr_dma_submit    144.5/frame  0.681/0.938/5.193 us   cpu 0.21%
```

- Pack costs 6.640 µs per call against 0.938 µs for submit; pack is the larger CPU cost.
- Submit only starts the asynchronous SPI transfer. A 600-byte strobed column has a 230 µs wire budget at 24 MHz.
- The inclusive `isr_wake` share is 3.03%, leaving about 60.6 ms of each 62.5 ms window for rendering; the peak frame (46.088 ms) needs no speedup. Pack and submit run nested inside wake and are not added to it. DMA-completion and other interrupts are not measured.

## Summary ranking

1. `msp_draw_particles` — 91.6% of the frame, 37.230 ms in the peak window.
2. `msp_particle_step` — 7.2% of the frame, 2.939 ms.
3. `msp_timeline_step` and `pov_preserve_half` — 0.4% and 0.3% of the frame (0.151 ms and 0.139 ms).

## Caveats

- All scopes absorb ISR time (CYCCNT free-runs).
- `filter_blend` parents under whichever scope first enters it and its subtree is hidden in windows where that parent had 0 calls; the captured windows carry no blend counter.
- The image uses shipping selective-O3; the scoped regions include the shared Plot raster, column-walk and filter-pipeline kernels.
- The single-entry harness measures duration from effect construction; inter-effect handoff timing needs a playlist capture. Presets advance on their authored timing; no dwell compression was used.
- The capture tree was a clean detached checkout of `0728acc4d`, captured on COM4 in parallel with a second board running a different group from a separate tree; no uncommitted state.
- The 2026-11-20 comparison spans 1,284 commits and was not bisected.

## Harness

`targets/Profile/Profile.ino` with `HS_PROFILE_TARGET=MindSplatter`, `HS_PROFILE_WINDOW=16`; `just profile MindSplatter` = build + flash + capture.
