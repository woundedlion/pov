# IslamicStars on-device profile — Teensy 4.0, segmented mode (2026-12-13, **selective -O3**)

Point-in-time snapshot (regenerate with `just profile IslamicStars`).
Raw capture: `build/sweep/logs_fix/islamicstars_ship_9f4ba15b7.log` (captured 2026-12-13 19:56, America/Los_Angeles). Supersedes the same-day `dc03fe4e0` capture of this report (14:37), the `641194f1d` capture and the 2026-11-20 IslamicStars report.

## Setup

| | |
|---|---|
| Hardware | Teensy 4.0 on COM3 @ 600 MHz, POV segmented mode, flywheel + DMA ISRs live |
| Image | `profile` env: shipping selective `-O3` regions on the `-Os` base, newlib-nano; the hot path crosses `core/render/scan/mesh.h`, `face_raster.h` and the filter-pipeline kernels |
| Driver | `POVSegmented<288, 4, 480>`, board = segment 0 master, synchronized |
| Effect | IslamicStars 288×144, single-entry playlist, tip `9f4ba15b7` (pushed origin/master, clean tree) |
| Method | `HS_PROFILE` cycle scopes, window = 16 frames, 306 s slot (309 s acquisition; one full 16-shape cycle plus the wrap) |
| Reproduce | `just profile IslamicStars` (`HS_TEENSY_PORT=COM3 HS_PROFILE_TREE=<checkout> bash tools/profile_one.sh IslamicStars profile 306 16`) |

Raw SHA-256 `b623d7553412caa1305f76b12874a041f1e47aaadebab680f021012ed69605c0`. The image-size lines, compiler string and ELF hashes were not recorded for this capture (only the log was copied from the run), so none are quoted here; the mesh-motion path moved from size to speed compilation in `fc57a58f5` and that commit is stated not to change ITCM.

Exactness cross-check: window frames 2049–2064 root counter 552,068,382 cyc ÷ 600 MHz is 920,114.0 µs against a measured wall sum of 920,111 µs, within **3.2 ppm** (`tools/parse_profile.py ... validate`: VALID, all checks pass; across all 307 windows the delta runs −17.6 to +18.4 ppm).

## Frame cadence

**Pass aggregate** (`parse_profile.py ... windows` footer): `is_timeline_step` worst clean-hold window 57.173 ms/f (dodecahedron_hk35_ambo_hk62_ambo_relax_hk42, frames 2049–2064), peak frame render 59.78 ms (same window), spilled 0/4912 frames over the whole capture. Restricted to the 306 s show slot: **peak steady render 59.778 ms** at frame 2056 (dodecahedron_hk35_ambo_hk62_ambo_relax_hk42), **0/4,884 confirmed live frames spilled** past 62.5 ms, setup frame 1 render 17.426 ms, live render mean 25.180 ms.

The shipping ELF assigns the 306 s slot. The harness clock starts at construction, so the cutoff is found from the cumulative ISR window durations: frames 2–4885 are confirmed live, 4886–4896 straddle the cutoff and 4897–4912 are confirmed after it. The 11 uncertain frames peak at 27.226 ms with no spill, so the peak and the zero spills hold under either cutoff; the live denominator lies between 4,884 and 4,895.

A display window is 62.5 ms; the effect renders one quadrant ≈ 10,368 px. All 16 shapes hold 16 fps. Fifteen keep at least 7.2 ms of margin on their worst frame (the next-highest peak is 55.237 ms, frame 2481). The 16th, dodecahedron_hk35_ambo_hk62_ambo_relax_hk42, sits at a 57.5 ms hold mean, 5.0 ms inside the window, and its worst frame (2056, 59.778 ms) is 2.722 ms inside: 35 frames between 2025 and 2070 render above 55 ms, so a frame would need to land about 8.7% above the hold mean to overrun and slip to the next display flip (8 fps cadence for that frame). The `canvas_buffer_wait` scope is the round-up idle to the next display flip, by design (about 1.7 µs per frame here: the frame fills the window).

README cells: peak 🟢 59.778 (16), spilled 🟢 0/4884 (0.00%).

README setup frame 1: 17.426 ms.

## Comparison with the dc03fe4e0 capture and 2026-11-20

The tip `9f4ba15b7` carries three commits after `dc03fe4e0`. `fc57a58f5` compiles the per-frame mesh motion path (motion planning, face picking, column-basis prepare, pole-face fitting helpers) for speed instead of size; it stays in flash, with no ITCM change. `9eeb1738f` and `9f4ba15b7` start each vertex of a held shape's motion planning from the last frame's recorded endpoint turned to the new camera, instead of evaluating the full ripple chain at the frame start; IslamicStars keeps that record packed in free persistent arena space outside builds and drops it on each compaction. Both captures are on COM3. The 2026-11-20 regression was bisected to `cec8e5852` ("mesh motion: retain interior ripple excursions"); `dc03fe4e0` bounded the excursions of coincident-endpoint vertices and recovered about half of it.

**The new commits recovered most of the remainder on the worst shape and kept zero spills.** Against `dc03fe4e0` (same windows, frames 2049–2064): hold render 58.757 → 57.505 ms (−1.252 ms, −2.1%), `is_timeline_step` 58.441 → 57.173 ms, live peak 61.235 → 59.778 ms (0 → 0 spilled), live render mean 25.321 → 25.180 ms, setup frame 1 17.428 → 17.426 ms. The saving is not in the scoped stages: `is_mesh_scan` is unchanged (48.151 → 48.143 ms/f), `scan_mesh_raster` 6,240 → 6,233 calls (27.157 → 27.104 ms/f), the nested `scan_face_setup` 6,865 → 6,857 calls (5.563 → 5.721 ms/f), `mesh_capture` keeps 80 calls (3.027 → 3.095 ms/f) and `mesh_classify` 1.570 → 1.581 ms/f. `mesh_copy_capture` keeps 403 calls but reads 4.283 → 11.036 ms per window (0.268 → 0.690 ms/f). What fell is the part of `is_draw_shape` that no scope names: the difference between `is_draw_shape` and its four listed children shrank from 6.344 to 5.121 ms/f (−1.223 ms/f), which holds the motion planning (this report does not scope that path, and that residual also contains `mesh_capture` and `mesh_classify`).

Per-shape hold render (ms/f over each shape's best clean-hold window) and live peak, `dc03fe4e0` → `9f4ba15b7`, ranked by hold render before:

| Shape | V/E/F/I | Hold render before | Hold render after | Δ | Live peak before | Live peak after | Spilled before | Spilled after |
|---|---|--:|--:|--:|--:|--:|--:|--:|
| dodecahedron_hk35_ambo_hk62_ambo_relax_hk42 | 20/30/12/60 | 58.757 | 57.505 | −1.252 | 61.235 | 59.778 | 0 | 0 |
| truncatedIcosahedron_ambo_relax_truncate001_hankin59 | 60/90/32/180 | 46.498 | 45.997 | −0.501 | 49.954 | 49.314 | 0 | 0 |
| truncatedIcosidodecahedron_truncate50d_ambo_dual | 120/180/62/360 | 45.532 | 45.097 | −0.435 | 55.037 | 55.237 | 0 | 0 |
| truncatedCube_hk90_meta | 24/36/14/72 | 43.794 | 43.466 | −0.328 | 51.035 | 50.669 | 0 | 0 |
| icosahedron_truncate25_hk60_ambo_relax100_hk60 | 12/30/20/60 | 41.358 | 40.663 | −0.695 | 43.069 | 42.410 | 0 | 0 |
| icosahedron_snub_relax_truncate033_hankin62 | 12/30/20/60 | 34.555 | 33.841 | −0.714 | 36.409 | 35.484 | 0 | 0 |
| truncatedIcosahedron_hk58_chamfer63 | 60/90/32/180 | 32.967 | 32.425 | −0.542 | 34.362 | 34.038 | 0 | 0 |
| snubDodecahedron_truncate5d_ambo_dual | 60/150/92/300 | 32.750 | 32.749 | −0.001 | 35.724 | 35.891 | 0 | 0 |
| dodecahedron_hk72_ambo_dual_hk20 | 20/30/12/60 | 32.311 | 32.162 | −0.149 | 35.374 | 35.387 | 0 | 0 |
| dodecahedron_bevel2_relax_gyro | 20/30/12/60 | 31.918 | 31.898 | −0.020 | 34.720 | 34.822 | 0 | 0 |
| rhombicuboctahedron_hk63_ambo_hk63 | 24/48/26/96 | 31.536 | 31.128 | −0.408 | 33.262 | 32.841 | 0 | 0 |
| icosahedron_ambo_truncate033_hankin59 | 12/30/20/60 | 29.236 | 29.112 | −0.124 | 30.958 | 30.926 | 0 | 0 |
| dodecahedron_hk54_ambo_hk72 | 20/30/12/60 | 27.366 | 27.015 | −0.351 | 28.647 | 28.299 | 0 | 0 |
| dodecahedron_hk62_ambo_hk62 | 20/30/12/60 | 26.826 | 26.402 | −0.424 | 27.766 | 27.249 | 0 | 0 |
| octahedron_hk17_ambo_hk73 | 6/12/8/24 | 26.189 | 26.349 | +0.160 | 36.172 | 36.305 | 0 | 0 |
| icosidodecahedron_truncate5d_ambo_dual | 30/60/32/120 | 25.920 | 25.884 | −0.036 | 27.672 | 27.611 | 0 | 0 |

Fifteen of the 16 shapes fell and the 10 largest drops are 0.33–1.25 ms: hk35 −2.1%, icosahedron_snub −2.1%, icosahedron_truncate25 −1.7%, hk58_chamfer −1.6%, hk62_ambo_hk62 −1.6%, rhombicuboctahedron −1.3%, hk54 −1.3%, truncatedIcosahedron_ambo −1.1%, truncatedIcosidodecahedron −1.0% (shape-build window) and truncatedCube −0.7%. Shapes within ±0.16 ms (snubDodecahedron, bevel2_relax_gyro, icosidodecahedron, hk72, icosahedron_ambo, octahedron) did not move beyond noise; octahedron_hk17_ambo_hk73 is +0.160 ms and its live peak 36.172 → 36.305 ms.

Against 2026-11-20 (`6cca5fb7`, COM3, figures from that report): the worst shape's peak is 58.986 → 59.778 ms (+1.3%, 0 → 0 spilled; `641194f1d` was +8.4% with 2 spilled, `dc03fe4e0` +3.8%) and its hold render 56.629 → 57.505 ms (+1.5%; `dc03fe4e0` +3.8%, `641194f1d` +7.5%), so 0.876 of the original 4.223 ms regression remains. In the windows that report measured, render is +1.4% for icosahedron_snub_relax_truncate033_hankin62 (33.379 → 33.841 ms, frames 4465–4480; was +3.5% at `dc03fe4e0`), +2.6% for dodecahedron_hk54_ambo_hk72 (26.321 → 27.015 ms; was +4.0%) and +2.6% for dodecahedron_hk62_ambo_hk62 (25.738 → 26.402 ms; was +4.2%). The live render mean rose 24.907 → 25.180 ms (+1.1%; was +1.7%). The shape-build window (frames 2481–2496: 45.294 → 45.097 ms, −0.4%) and the last in-show window (frames 4865–4880: 25.678 → 25.620 ms, −0.2%) did not move, so the remaining slowdown still sits in the held-shape draw. This report does not attribute it to any commit.

## Phase-by-phase readout

Phase schedule: IslamicStars spawns 16 shapes in a fixed order, each marked by `Spawning Shape: <name> (V= E= F= I=)`; every shape builds its mesh (Conway/Hankin build regime), then holds a completed full-envelope mesh drawn each frame. The first shape is dodecahedron_hk62_ambo_hk62 and the cycle wraps back to it at the end of the capture.

### Entry and setup (window frames 1–16)

```
frame                      10.983 ms  6.59 Mcyc 100.0%
  pov_preserve_half        136.94 us  82.2 kcyc   1.2%  x0.9375  146 us
  is_timeline_step         10.686 ms  6.41 Mcyc  97.3%
    is_draw_shape          10.476 ms  6.29 Mcyc  95.4%
      is_mesh_scan         10.230 ms  6.14 Mcyc  93.1%
        scan_mesh_raster    9.780 ms  5.87 Mcyc  89.0%  x7.94  1232 us
        scan_face_setup    223.75 us 134.3 kcyc   2.0%  x7.94  28.2 us
      is_face_offsets       10.19 us   6.1 kcyc   0.1%
      is_mesh_transform     17.50 us  10.5 kcyc   0.2%
      mesh_visibility       54.19 us  32.5 kcyc   0.5%
  is_ripple_prepare          1.62 us    981 cyc   0.0%
  canvas_clear             101.56 us  60.9 kcyc   0.9%
```

Wall min/avg/max = 9.202/10.983/17.429 ms. The entry frames make only about 8 raster calls each (`x7.94`), so the first window is the cheapest regime; frame 1 (17.426 ms) carries the one-off setup.

### Worst held shape and live peak (dodecahedron_hk35_ambo_hk62_ambo_relax_hk42, window frames 2049–2064)

```
frame                      57.507 ms 34.50 Mcyc 100.0%
  pov_preserve_half        139.56 us  83.7 kcyc   0.2%
  is_timeline_step         57.173 ms 34.30 Mcyc  99.4%
    is_draw_shape          56.998 ms 34.20 Mcyc  99.1%
      is_mesh_scan         48.143 ms 28.89 Mcyc  83.7%
        scan_face_sweep     5.584 ms  3.35 Mcyc   9.7%
          scan_sweep_column  2.350 ms  1.41 Mcyc   4.1%  x144  16.3 us
        mesh_sweep_paths   123.19 us  73.9 kcyc   0.2%
        scan_mesh_raster   27.104 ms 16.26 Mcyc  47.1%  x390  69.6 us
        scan_face_setup     5.721 ms  3.43 Mcyc   9.9%  x429  13.3 us
      is_face_offsets       31.81 us  19.1 kcyc   0.1%
      is_mesh_transform     2.479 ms  1.49 Mcyc   4.3%
      mesh_visibility       1.223 ms 733.9 kcyc   2.1%
  is_ripple_prepare         21.50 us  12.9 kcyc   0.0%
  canvas_clear              98.56 us  59.2 kcyc   0.2%
```

Wall min/avg/max = 55.124/57.506/59.779 ms. This is the capture's costliest shape: 390 raster calls per frame at 69.6 µs, a 5.6 ms face sweep, and the visibility/transform passes sum to 3.7 ms. Mesh capture and classify (3.095 and 1.581 ms/f) and the copy-capture and face-setup scopes appear ahead of the root in the log because they have several parents, so they are not exclusive costs and are not added to the tree above. The worst frame of the pass, 59.779 ms, is 2.721 ms inside the display window; the hold mean is 5.0 ms below it.

### Shape build (truncatedIcosidodecahedron_truncate50d_ambo_dual, window frames 2481–2496)

```
frame                      45.098 ms 27.06 Mcyc 100.0%
  pov_preserve_half        141.75 us  85.1 kcyc   0.3%
  is_timeline_step         43.824 ms 26.29 Mcyc  97.2%
    hk_conway_previous      1.030 ms 618.3 kcyc   2.3%  x0.9375  1099 us
    is_build_draw          40.978 ms 24.59 Mcyc  90.9%
      is_build_scan        39.923 ms 23.95 Mcyc  88.5%
        scan_face_setup     57.56 us  34.6 kcyc   0.1%  x2.5  23.0 us
        mesh_copy_capture   46.31 us  27.8 kcyc   0.1%  x2.62  17.6 us
        mesh_capture       360.81 us 216.5 kcyc   0.8%  x2.81  128 us
        mesh_classify      345.56 us 207.4 kcyc   0.8%  x0.5625  614 us
      is_mesh_transform     62.25 us  37.4 kcyc   0.1%
    hk_conway_compile      369.44 us 221.7 kcyc   0.8%
    hk_conway_sweep         1.182 ms 709.0 kcyc   2.6%
  is_ripple_prepare          3.19 us   1.9 kcyc   0.0%
  canvas_clear              97.88 us  58.8 kcyc   0.2%
```

Wall min/avg/max = 40.759/45.098/55.238 ms. While a shape builds, the frame draws progressively through `is_build_draw` and runs the Conway/Hankin compile and sweep stages; this window's worst frame (55.237 ms render, frame 2481) is the highest live peak of the other 15 shapes and is 7.263 ms inside the display window.

### Final complete in-show window (window frames 4865–4880)

```
frame                      25.622 ms 15.37 Mcyc 100.0%
  pov_preserve_half        144.06 us  86.5 kcyc   0.6%
  is_timeline_step         25.325 ms 15.20 Mcyc  98.8%
    is_draw_shape          25.196 ms 15.12 Mcyc  98.3%
      is_mesh_scan         24.247 ms 14.55 Mcyc  94.6%
        scan_mesh_raster   20.948 ms 12.57 Mcyc  81.8%  x173  121 us
        scan_face_setup     2.463 ms  1.48 Mcyc   9.6%  x184  13.4 us
      is_face_offsets        4.62 us   2.8 kcyc   0.0%
      is_mesh_transform     88.38 us  53.0 kcyc   0.3%
      mesh_visibility      612.81 us 367.7 kcyc   2.4%
  is_ripple_prepare          3.56 us   2.2 kcyc   0.0%
  canvas_clear              93.56 us  56.1 kcyc   0.4%
```

Wall min/avg/max = 25.429/25.621/25.999 ms. A cheap held shape: under half the raster calls of the worst shape at almost twice the per-call cost, 31.9 ms below the worst hold.

### Per-preset table

Rows are read from each shape's clean-hold window among windows wholly inside the show slot (modal `is_timeline_step` call count, no straddling windows), ranked by `is_timeline_step` cost. Live peak and spill count use every confirmed live frame the shape owns, transitions and builds included, excluding setup frame 1. The fps column is the quantized cadence implied by the worst live render. Wrap back to the first shape (dodecahedron_hk62_ambo_hk62) is present in the capture (17 `Spawning Shape` markers, 16 distinct). Each shape has 14–22 clean windows. The `buckets` view agrees: all 16 shapes green, 0 red, bucket peak render 27.2–59.8 ms (its frame counts cover the whole capture rather than the slot).

| # | Shape | V/E/F/I | Clean windows | Frames | `is_timeline_step` ms/f | Render ms/f | Live peak ms | fps | Live spilled |
|--:|---|---|--:|---|--:|--:|--:|--:|--:|
| 1 | dodecahedron_hk35_ambo_hk62_ambo_relax_hk42 | 20/30/12/60 | 21 | 2049–2064 | 57.173 | 57.505 | 59.778 | 16 | 0/352 |
| 2 | truncatedIcosahedron_ambo_relax_truncate001_hankin59 | 60/90/32/180 | 17 | 1425–1440 | 45.666 | 45.997 | 49.314 | 16 | 0/288 |
| 3 | truncatedIcosidodecahedron_truncate50d_ambo_dual | 120/180/62/360 | 18 | 2481–2496 | 43.824 | 45.097 | 55.237 | 16 | 0/312 |
| 4 | truncatedCube_hk90_meta | 24/36/14/72 | 22 | 929–944 | 43.154 | 43.466 | 50.669 | 16 | 0/368 |
| 5 | icosahedron_truncate25_hk60_ambo_relax100_hk60 | 12/30/20/60 | 19 | 4785–4800 | 40.330 | 40.663 | 42.410 | 16 | 0/310 |
| 6 | icosahedron_snub_relax_truncate033_hankin62 | 12/30/20/60 | 17 | 4465–4480 | 33.509 | 33.841 | 35.484 | 16 | 0/288 |
| 7 | snubDodecahedron_truncate5d_ambo_dual | 60/150/92/300 | 18 | 3137–3152 | 32.444 | 32.749 | 35.891 | 16 | 0/312 |
| 8 | truncatedIcosahedron_hk58_chamfer63 | 60/90/32/180 | 14 | 417–432 | 32.092 | 32.425 | 34.038 | 16 | 0/248 |
| 9 | dodecahedron_hk72_ambo_dual_hk20 | 20/30/12/60 | 21 | 4177–4192 | 31.827 | 32.162 | 35.387 | 16 | 0/352 |
| 10 | dodecahedron_bevel2_relax_gyro | 20/30/12/60 | 21 | 641–656 | 31.593 | 31.898 | 34.822 | 16 | 0/352 |
| 11 | rhombicuboctahedron_hk63_ambo_hk63 | 24/48/26/96 | 17 | 3553–3568 | 30.801 | 31.128 | 32.841 | 16 | 0/280 |
| 12 | icosahedron_ambo_truncate033_hankin59 | 12/30/20/60 | 16 | 1697–1712 | 28.774 | 29.112 | 30.926 | 16 | 0/272 |
| 13 | dodecahedron_hk54_ambo_hk72 | 20/30/12/60 | 16 | 3825–3840 | 26.680 | 27.015 | 28.299 | 16 | 0/280 |
| 14 | dodecahedron_hk62_ambo_hk62 | 20/30/12/60 | 17 | 177–192 | 26.070 | 26.402 | 27.249 | 16 | 0/278 |
| 15 | octahedron_hk17_ambo_hk73 | 6/12/8/24 | 17 | 2321–2336 | 26.002 | 26.349 | 36.305 | 16 | 0/280 |
| 16 | icosidodecahedron_truncate5d_ambo_dual | 30/60/32/120 | 19 | 2817–2832 | 25.576 | 25.884 | 27.611 | 16 | 0/312 |

The row numbers rank cost; they are not the spawn order. The 2026-11-20 report selected completed-mesh windows by a different rule, so its per-shape scope column is not directly comparable except where the same window is named above.

### Per-pixel figures

The capture carries no complete blend counter for the 10,368-pixel quadrant, so blended px/frame, cyc/blend and scan cycles per blended pixel are not reported for IslamicStars.

## Column-ISR / DMA marshaling cost

Window frames 2049–2064, over the separate 998,802 µs ISR interval.

```
isr_wake        1150.7/frame  min/avg/max 0.470/1.778/22.230 us  cpu 3.28%
isr_pack         143.8/frame  min/avg/max 6.953/7.608/10.060 us  cpu 1.75%
isr_dma_submit   143.8/frame  min/avg/max 0.653/0.943/7.263 us   cpu 0.21%
```

- Submit is about 0.94 µs per call against 7.61 µs for pack, so packing a column costs eight times the DMA submit.
- Submission only starts the asynchronous SPI transfer; the 600-byte strobed column has a 230 µs wire-transfer budget at 24 MHz, which runs after the ISR returns.
- The inclusive `isr_wake` share is 3.28%, leaving about 60.4 ms of each 62.5 ms display window for non-ISR work; the measured scope times already include that ISR time. No shape spills; the worst shape's worst frame is 2.722 ms (4.4%) inside the window and its hold mean 5.0 ms inside. Pack and submit run nested inside wake and are not added to it. DMA-completion and other interrupts are not measured.

## Summary ranking

1. `is_mesh_scan` — 84% of the frame, 48.1 ms in the worst hold: the mesh raster pass, of which `scan_mesh_raster` is 27.1 ms (47%) over 390 calls.
2. `scan_face_sweep` + `scan_face_setup` — 20% of the frame, 11.3 ms in the worst hold: the face sweep (5.6 ms) and per-face setup (5.7 ms over 429 calls).
3. `is_mesh_transform` + `mesh_visibility` — 6% of the frame, 3.7 ms in the worst hold, visibility and transform of the held mesh.

No WASM/native comparison is recorded for IslamicStars in the perf ledger.

## Caveats

- All scopes absorb ISR time (CYCCNT free-runs); ISR share is 3.3% in the peak window.
- `filter_blend` parents under whichever scope first enters it; its subtree is hidden in windows where that parent had 0 calls, and its calls approximate blended pixels. This capture's tree carries no `filter_blend` row; `is_mesh_transform`, `mesh_capture`, `mesh_classify`, `mesh_copy_capture`, `mesh_sweep_paths`, `mesh_visibility`, `scan_face_setup`, `scan_face_sweep` and `scan_mesh_raster` have mixed parents or duplicate names and are not exclusive costs.
- Selective-O3: the image uses the shipping regions, which include `core/render/scan/mesh.h`, `face_raster.h` and the filter-pipeline kernels that the mesh raster crosses.
- No dwell-compression knobs were used (no `HS_PROFILE_TRANS_SPEED`): the shapes run at authored timing and the 306 s capture equals the show slot, so per-frame cost is unaffected.
- Captured on board COM3 from a clean tree at `9f4ba15b7` (no uncommitted state); the `dc03fe4e0` and `641194f1d` captures also ran on COM3, and the 2026-11-20 report on COM3 at `6cca5fb7`.
- The worst shape holds close to the window without crossing it: frames 2025–2070 include 35 frames above 55 ms, peaking at 59.778 ms (frame 2056); that run is the shape's authored hold, not a startup or boundary artifact.

## Harness

`targets/Profile/Profile.ino` + `HS_PROFILE_TARGET=IslamicStars`, `HS_PROFILE_WINDOW=16`; `just profile IslamicStars` = build + flash + capture.
