# IslamicStars on-device profile — Teensy 4.0, segmented mode (2026-12-13, **selective -O3**)

Point-in-time snapshot (regenerate with `just profile IslamicStars`).
Raw capture: `build/sweep/logs_fix/islamicstars_ship_64eda9cba_COM4.log` (COM4, captured 2026-12-13 21:43, America/Los_Angeles; the worse of two runs of this commit, and the one this report quotes). Confirming run on COM3: `build/sweep/logs_fix/islamicstars_ship_64eda9cba_COM3.log` (captured 21:38). Supersedes the same-day `9f4ba15b7` capture of this report (19:56), the `dc03fe4e0` and `641194f1d` captures and the 2026-11-20 IslamicStars report.

## Setup

| | |
|---|---|
| Hardware | Teensy 4.0 on COM4 @ 600 MHz, POV segmented mode, flywheel + DMA ISRs live; confirming run on COM3 |
| Image | `profile` env: shipping selective `-O3` regions on the `-Os` base, newlib-nano; the hot path crosses `core/render/scan/mesh.h`, `face_raster.h`, `core/render/sdf/face_geometry.h` and the filter-pipeline kernels |
| Driver | `POVSegmented<288, 4, 480>`, board = segment 0 master, synchronized |
| Effect | IslamicStars 288×144, single-entry playlist, tip `64eda9cba` (pushed origin/master) |
| Method | `HS_PROFILE` cycle scopes, window = 16 frames, 306 s slot (309 s acquisition; one full 16-shape cycle plus the wrap); two runs of the same image on two boards, COM4 quoted, COM3 as confirmation |
| Reproduce | `just profile IslamicStars` (`HS_TEENSY_PORT=COM4 HS_PROFILE_TREE=<checkout> bash tools/profile_one.sh IslamicStars profile 309 16`) |

Compiler `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 COM4 `bc19cc26338a65bdbebd516371a4cac61b8d0c172a22ca5a1484871af2a0c58b`, COM3 `9f905ad851b72ec1e8e4bd94152316ac677fd0f604ae5d6414eb1ca8b7090410`. Profile ELF SHA-256 `2356f7dc49a3fd17c5a8d6f328c44116e823ab20b4cc7927c03c1a25f9948f1a` and shipping Phantasm ELF SHA-256 `d6e2a4e43fecdfd998d0625fc331d2d9034beac52f0424f86f2b2e8811eb2898` (the same images on both boards).

Profile image size: `FLASH: code:195968, data:196472, headers:8968` / `RAM1: variables:314688, code:32184, padding:584, free:176832` / `RAM2: variables:520064, free:4224`.

Shipping Phantasm image size: `FLASH: code:1319768, data:447340, headers:8492` / `RAM1: variables:313760, code:172808, padding:23800, free:13920` / `RAM2: variables:520064, free:4224`. Against `9f4ba15b7` (RAM1 code 172,376 B, FLASH code 1,320,088 B) that is +432 B of ITCM and −320 B of FLASH code; the size gate passes.

Exactness cross-check: window frames 2049–2064 root counter 533,939,631 cyc ÷ 600 MHz is 889,899.4 µs against a measured wall sum of 889,901 µs, within **1.8 ppm** (`tools/parse_profile.py ... validate`: VALID, all checks pass; across all 307 windows the delta runs -22.2 to +19.0 ppm). The COM3 run validates VALID at 3.9 ppm for the same window.

## Frame cadence

**Pass aggregate** (`parse_profile.py ... windows` footer): `is_timeline_step` worst clean-hold window 55.288 ms/f (dodecahedron_hk35_ambo_hk62_ambo_relax_hk42, frames 2049–2064), peak frame render 57.85 ms (same window), spilled 0/4912 frames over the whole capture. Restricted to the 306 s show slot: **peak steady render 57.854 ms** at frame 2056 (dodecahedron_hk35_ambo_hk62_ambo_relax_hk42), **0/4,884 confirmed live frames spilled** past 62.5 ms, setup frame 1 render 17.269 ms, live render mean 24.610 ms. The COM3 confirming run reads peak 57.723 ms at frame 2056, 0/4,884 spilled, setup frame 1 17.279 ms and live mean 24.610 ms.

The shipping ELF assigns the 306 s slot. The harness clock starts at construction, so the cutoff is found from the cumulative ISR window durations: frames 2–4885 are confirmed live, 4886–4896 straddle the cutoff and 4897–4912 are confirmed after it. The 11 uncertain frames peak at 26.424 ms with no spill, so the peak and the zero spills hold under either cutoff; the live denominator lies between 4,884 and 4,895.

A display window is 62.5 ms; the effect renders one quadrant ≈ 10,368 px. All 16 shapes hold 16 fps. Fifteen keep at least 6.7 ms of margin on their worst frame (the next-highest peak is 55.747 ms, frame 2481). The 16th, dodecahedron_hk35_ambo_hk62_ambo_relax_hk42, sits at a 55.6 ms hold mean, 6.9 ms inside the window, and its worst frame (2056, 57.854 ms) is 4.646 ms inside: 20 frames between 2025 and 2070 render above 55 ms, so a frame would need to land about 12.4% above the hold mean to overrun and slip to the next display flip (8 fps cadence for that frame). The `canvas_buffer_wait` scope is the round-up idle to the next display flip, by design (about 1.4 µs per frame here: the frame fills the window).

README cells: peak 🟢 57.854 (16), spilled 🟢 0/4884 (0.00%).

README setup frame 1: 17.269 ms.

## Comparison with the 9f4ba15b7 capture and 2026-11-20

The tip `64eda9cba` carries two commits after `9f4ba15b7`, both in the face rasteriser's per-probe distance kernels in `core/render/sdf/face_geometry.h` (ITCM-resident). `fc56f0422` makes `plane_dsq_sector` reuse its sector-boundary cross products for the near-boundary check, use a branch-free far-edge exclusion bound and walk the two sides of the polygon one after the other. `64eda9cba` makes `plane_dsq_exact` pack each edge's row-crossing test as a half-open key range (one unsigned compare) and evaluate edges in pairs. The `9f4ba15b7` capture was on COM3; the new quoted run is on COM4 and the confirming run on COM3.

**The two kernel commits took a further 1.9 ms off the worst shape's hold and 1.9 ms off its live peak, with zero spills.** Against `9f4ba15b7` (same windows, frames 2049–2064): hold render 57.505 → 55.617 ms (−1.888 ms, −3.3%), `is_timeline_step` 57.173 → 55.288 ms, live peak 59.778 → 57.854 ms (0 → 0 spilled; COM3 57.723 ms), live render mean 25.180 → 24.610 ms, setup frame 1 17.426 → 17.269 ms. The saving sits in the raster: `scan_mesh_raster` keeps 6,233 calls and falls 27.104 → 25.788 ms/f (−1.316 ms/f; COM3 25.789), and `is_mesh_scan` falls 48.143 → 46.215 ms/f (−1.928 ms/f). The nested `scan_face_setup` (6,857 calls) goes 5.721 → 5.607 ms/f, `mesh_copy_capture` (403 calls) 11.036 → 7.535 ms per window (0.690 → 0.471 ms/f; this report does not attribute that change), and `mesh_capture` 3.095 → 3.063 ms/f, `mesh_classify` 1.581 → 1.587 ms/f, `is_mesh_transform` 2.479 → 2.475 ms/f and `mesh_visibility` 1.223 ms/f are flat. The part of `is_draw_shape` that no scope names is 5.121 → 5.172 ms/f, unchanged within noise.

Per-shape hold render (ms/f over each shape's best clean-hold window) and live peak, `9f4ba15b7` → `64eda9cba` (COM4), ranked by hold render before:

| Shape | V/E/F/I | Hold render before | Hold render after | Δ | Live peak before | Live peak after | Spilled before | Spilled after |
|---|---|--:|--:|--:|--:|--:|--:|--:|
| dodecahedron_hk35_ambo_hk62_ambo_relax_hk42 | 20/30/12/60 | 57.505 | 55.617 | −1.888 | 59.778 | 57.854 | 0 | 0 |
| truncatedIcosahedron_ambo_relax_truncate001_hankin59 | 60/90/32/180 | 45.997 | 44.249 | −1.748 | 49.314 | 47.667 | 0 | 0 |
| truncatedIcosidodecahedron_truncate50d_ambo_dual | 120/180/62/360 | 45.097 | 45.186 | +0.089 | 55.237 | 55.747 | 0 | 0 |
| truncatedCube_hk90_meta | 24/36/14/72 | 43.466 | 43.074 | −0.392 | 50.669 | 50.463 | 0 | 0 |
| icosahedron_truncate25_hk60_ambo_relax100_hk60 | 12/30/20/60 | 40.663 | 39.386 | −1.277 | 42.410 | 41.285 | 0 | 0 |
| icosahedron_snub_relax_truncate033_hankin62 | 12/30/20/60 | 33.841 | 33.114 | −0.727 | 35.484 | 34.556 | 0 | 0 |
| snubDodecahedron_truncate5d_ambo_dual | 60/150/92/300 | 32.749 | 32.589 | −0.160 | 35.891 | 35.714 | 0 | 0 |
| truncatedIcosahedron_hk58_chamfer63 | 60/90/32/180 | 32.425 | 31.158 | −1.267 | 34.038 | 32.643 | 0 | 0 |
| dodecahedron_hk72_ambo_dual_hk20 | 20/30/12/60 | 32.162 | 31.059 | −1.103 | 35.387 | 34.084 | 0 | 0 |
| dodecahedron_bevel2_relax_gyro | 20/30/12/60 | 31.898 | 31.751 | −0.147 | 34.822 | 34.688 | 0 | 0 |
| rhombicuboctahedron_hk63_ambo_hk63 | 24/48/26/96 | 31.128 | 30.088 | −1.040 | 32.841 | 31.940 | 0 | 0 |
| icosahedron_ambo_truncate033_hankin59 | 12/30/20/60 | 29.112 | 28.247 | −0.865 | 30.926 | 30.205 | 0 | 0 |
| dodecahedron_hk54_ambo_hk72 | 20/30/12/60 | 27.015 | 26.292 | −0.723 | 28.299 | 27.565 | 0 | 0 |
| dodecahedron_hk62_ambo_hk62 | 20/30/12/60 | 26.402 | 25.567 | −0.835 | 27.249 | 26.524 | 0 | 0 |
| octahedron_hk17_ambo_hk73 | 6/12/8/24 | 26.349 | 25.533 | −0.816 | 36.305 | 34.769 | 0 | 0 |
| icosidodecahedron_truncate5d_ambo_dual | 30/60/32/120 | 25.884 | 25.721 | −0.163 | 27.611 | 27.465 | 0 | 0 |

Fifteen of the 16 shapes fell and 11 fell by 0.72–1.89 ms: hk35 −3.3%, truncatedIcosahedron_ambo −3.8%, hk58_chamfer −3.9%, hk72 −3.4%, rhombicuboctahedron −3.3%, hk62_ambo_hk62 −3.2%, octahedron_hk17 −3.1%, icosahedron_truncate25 −3.1%, icosahedron_ambo −3.0%, hk54 −2.7% and icosahedron_snub −2.1%. Shapes within 0.4 ms (truncatedCube, snubDodecahedron, bevel2_relax_gyro, icosidodecahedron) moved less. The exception is the shape-build window of truncatedIcosidodecahedron_truncate50d_ambo_dual (frames 2481–2496), which reads +0.089 ms (45.097 → 45.186 ms; COM3 45.172 ms), and its live peak rose 55.237 → 55.747 ms (COM3 55.712 ms); the build regime is not the held-shape raster, and this report does not attribute the rise.

Against 2026-11-20 (`6cca5fb7`, COM3, figures from that report): the worst shape's peak is 58.986 → 57.854 ms (−1.9%, 0 → 0 spilled) and its hold render 56.629 → 55.617 ms (−1.8%), so the regression bisected to `cec8e5852` is now fully recovered on this shape. In the windows that report measured, render is −0.8% for icosahedron_snub_relax_truncate033_hankin62 (33.379 → 33.114 ms, frames 4465–4480), −0.1% for dodecahedron_hk54_ambo_hk72 (26.321 → 26.292 ms) and −0.7% for dodecahedron_hk62_ambo_hk62 (25.738 → 25.567 ms). The live render mean fell 24.907 → 24.610 ms (−1.2%), the shape-build window (frames 2481–2496) 45.294 → 45.186 ms (−0.2%) and the last in-show window (frames 4865–4880) 25.678 → 24.917 ms (−3.0%). The shipping Phantasm image also re-laid out relative to 2026-11-20 (FLASH code 1,111,904 → 1,319,768 B, data 724,920 → 447,340 B), and this report does not attribute the shift to any commit.

## Phase-by-phase readout

Phase schedule: IslamicStars spawns 16 shapes in a fixed order, each marked by `Spawning Shape: <name> (V= E= F= I=)`; every shape builds its mesh (Conway/Hankin build regime), then holds a completed full-envelope mesh drawn each frame. The first shape is dodecahedron_hk62_ambo_hk62 and the cycle wraps back to it at the end of the capture.

### Entry and setup (window frames 1–16)

```
frame                      10.866 ms  6.52 Mcyc 100.0%
  pov_preserve_half        137.56 us  82.5 kcyc   1.3%  x0.9375  147 us
  is_timeline_step         10.578 ms  6.35 Mcyc  97.3%
    is_draw_shape          10.395 ms  6.24 Mcyc  95.7%
      is_mesh_scan         10.144 ms  6.09 Mcyc  93.4%
        scan_mesh_raster    9.720 ms  5.83 Mcyc  89.5%  x7.94  1225 us
        scan_face_setup    177.00 us 106.2 kcyc   1.6%  x7.94  22.3 us
      is_face_offsets       11.44 us   6.9 kcyc   0.1%
      is_mesh_transform     14.38 us   8.6 kcyc   0.1%
      mesh_visibility       53.12 us  31.9 kcyc   0.5%
  is_ripple_prepare          2.38 us   1.5 kcyc   0.0%
  canvas_clear              95.56 us  57.3 kcyc   0.9%
```

Wall min/avg/max = 9.123/10.866/17.271 ms. The entry frames make only about 8 raster calls each (`x7.94`), so the first window is the cheapest regime; frame 1 (17.269 ms) carries the one-off setup.

### Worst held shape and live peak (dodecahedron_hk35_ambo_hk62_ambo_relax_hk42, window frames 2049–2064)

```
frame                      55.619 ms 33.37 Mcyc 100.0%
  pov_preserve_half        138.94 us  83.4 kcyc   0.2%
  is_timeline_step         55.288 ms 33.17 Mcyc  99.4%
    is_draw_shape          55.119 ms 33.07 Mcyc  99.1%
      is_mesh_scan         46.215 ms 27.73 Mcyc  83.1%
        scan_face_sweep     5.602 ms  3.36 Mcyc  10.1%
          scan_sweep_column  2.365 ms  1.42 Mcyc   4.3%  x144  16.4 us
        mesh_sweep_paths   121.31 us  72.8 kcyc   0.2%
        scan_mesh_raster   25.788 ms 15.47 Mcyc  46.4%  x390  66.2 us
        scan_face_setup     5.607 ms  3.36 Mcyc  10.1%  x429  13.1 us
      is_face_offsets       34.50 us  20.7 kcyc   0.1%
      is_mesh_transform     2.475 ms  1.48 Mcyc   4.4%
      mesh_visibility       1.223 ms 734.0 kcyc   2.2%
  is_ripple_prepare         17.38 us  10.4 kcyc   0.0%
  canvas_clear              99.81 us  59.9 kcyc   0.2%
```

Wall min/avg/max = 53.345/55.618/57.855 ms. This is the capture's costliest shape: 390 raster calls per frame at 66.2 µs, a 5.6 ms face sweep, and the visibility/transform passes sum to 3.7 ms. Mesh capture and classify (3.063 and 1.587 ms/f) and the copy-capture and face-setup scopes appear ahead of the root in the log because they have several parents, so they are not exclusive costs and are not added to the tree above. The worst frame of the pass, 57.855 ms wall, is 4.645 ms inside the display window; the hold mean is 6.9 ms below it.

### Shape build (truncatedIcosidodecahedron_truncate50d_ambo_dual, window frames 2481–2496)

```
frame                      45.188 ms 27.11 Mcyc 100.0%
  pov_preserve_half        141.12 us  84.7 kcyc   0.3%
  is_timeline_step         43.920 ms 26.35 Mcyc  97.2%
    hk_conway_previous      1.027 ms 616.5 kcyc   2.3%  x0.9375  1096 us
    is_build_draw          41.102 ms 24.66 Mcyc  91.0%
      is_build_scan        40.044 ms 24.03 Mcyc  88.6%
        scan_face_setup     51.06 us  30.6 kcyc   0.1%  x2.5  20.4 us
        mesh_copy_capture   43.69 us  26.2 kcyc   0.1%  x2.62  16.6 us
        mesh_capture       367.25 us 220.4 kcyc   0.8%  x2.81  131 us
        mesh_classify      348.56 us 209.2 kcyc   0.8%  x0.5625  620 us
      is_mesh_transform     67.88 us  40.7 kcyc   0.2%
    hk_conway_compile      380.38 us 228.2 kcyc   0.8%
    hk_conway_sweep         1.180 ms 708.0 kcyc   2.6%
  is_ripple_prepare          3.25 us   2.0 kcyc   0.0%
  canvas_clear              98.69 us  59.2 kcyc   0.2%
```

Wall min/avg/max = 41.106/45.187/55.748 ms. While a shape builds, the frame draws progressively through `is_build_draw` and runs the Conway/Hankin compile and sweep stages; this window's worst frame (55.747 ms render, frame 2481) is the highest live peak of the other 15 shapes and is 6.753 ms inside the display window.

### Final complete in-show window (window frames 4865–4880)

```
frame                      24.918 ms 14.95 Mcyc 100.0%
  pov_preserve_half        148.38 us  89.0 kcyc   0.6%
  is_timeline_step         24.626 ms 14.78 Mcyc  98.8%
    is_draw_shape          24.515 ms 14.71 Mcyc  98.4%
      is_mesh_scan         23.564 ms 14.14 Mcyc  94.6%
        scan_mesh_raster   20.246 ms 12.15 Mcyc  81.3%  x173  117 us
        scan_face_setup     2.467 ms  1.48 Mcyc   9.9%  x184  13.4 us
      is_face_offsets        4.62 us   2.8 kcyc   0.0%
      is_mesh_transform     87.06 us  52.2 kcyc   0.3%
      mesh_visibility      614.94 us 369.0 kcyc   2.5%
  is_ripple_prepare          2.00 us   1.2 kcyc   0.0%
  canvas_clear              88.94 us  53.4 kcyc   0.4%
```

Wall min/avg/max = 24.680/24.918/25.296 ms. A cheap held shape: under half the raster calls of the worst shape at almost twice the per-call cost, 30.7 ms below the worst hold.

### Per-preset table

Rows are read from each shape's clean-hold window among windows wholly inside the show slot (modal `is_timeline_step` call count, no straddling windows), ranked by `is_timeline_step` cost. Live peak and spill count use every confirmed live frame the shape owns, transitions and builds included, excluding setup frame 1. The fps column is the quantized cadence implied by the worst live render. Wrap back to the first shape (dodecahedron_hk62_ambo_hk62) is present in the capture (17 `Spawning Shape` markers, 16 distinct). Each shape has 14–22 clean windows. The `buckets` view agrees: all 16 shapes green, 0 red, bucket peak render 26.5–57.9 ms (its frame counts cover the whole capture rather than the slot).

| # | Shape | V/E/F/I | Clean windows | Frames | `is_timeline_step` ms/f | Render ms/f | Live peak ms | fps | Live spilled |
|--:|---|---|--:|---|--:|--:|--:|--:|--:|
| 1 | dodecahedron_hk35_ambo_hk62_ambo_relax_hk42 | 20/30/12/60 | 21 | 2049–2064 | 55.288 | 55.617 | 57.854 | 16 | 0/352 |
| 2 | truncatedIcosidodecahedron_truncate50d_ambo_dual | 120/180/62/360 | 18 | 2481–2496 | 43.920 | 45.186 | 55.747 | 16 | 0/312 |
| 3 | truncatedIcosahedron_ambo_relax_truncate001_hankin59 | 60/90/32/180 | 17 | 1425–1440 | 43.920 | 44.249 | 47.667 | 16 | 0/288 |
| 4 | truncatedCube_hk90_meta | 24/36/14/72 | 22 | 929–944 | 42.767 | 43.074 | 50.463 | 16 | 0/368 |
| 5 | icosahedron_truncate25_hk60_ambo_relax100_hk60 | 12/30/20/60 | 19 | 4785–4800 | 39.058 | 39.386 | 41.285 | 16 | 0/310 |
| 6 | icosahedron_snub_relax_truncate033_hankin62 | 12/30/20/60 | 17 | 4465–4480 | 32.787 | 33.114 | 34.556 | 16 | 0/288 |
| 7 | snubDodecahedron_truncate5d_ambo_dual | 60/150/92/300 | 18 | 3137–3152 | 32.299 | 32.589 | 35.714 | 16 | 0/312 |
| 8 | dodecahedron_bevel2_relax_gyro | 20/30/12/60 | 21 | 641–656 | 31.462 | 31.751 | 34.688 | 16 | 0/352 |
| 9 | truncatedIcosahedron_hk58_chamfer63 | 60/90/32/180 | 14 | 417–432 | 30.833 | 31.158 | 32.643 | 16 | 0/248 |
| 10 | dodecahedron_hk72_ambo_dual_hk20 | 20/30/12/60 | 21 | 4177–4192 | 30.728 | 31.059 | 34.084 | 16 | 0/352 |
| 11 | rhombicuboctahedron_hk63_ambo_hk63 | 24/48/26/96 | 17 | 3553–3568 | 29.760 | 30.088 | 31.940 | 16 | 0/280 |
| 12 | icosahedron_ambo_truncate033_hankin59 | 12/30/20/60 | 16 | 1697–1712 | 27.918 | 28.247 | 30.205 | 16 | 0/272 |
| 13 | dodecahedron_hk54_ambo_hk72 | 20/30/12/60 | 16 | 3825–3840 | 25.961 | 26.292 | 27.565 | 16 | 0/280 |
| 14 | icosidodecahedron_truncate5d_ambo_dual | 30/60/32/120 | 19 | 2817–2832 | 25.427 | 25.721 | 27.465 | 16 | 0/312 |
| 15 | dodecahedron_hk62_ambo_hk62 | 20/30/12/60 | 17 | 177–192 | 25.233 | 25.567 | 26.524 | 16 | 0/278 |
| 16 | octahedron_hk17_ambo_hk73 | 6/12/8/24 | 17 | 2321–2336 | 25.197 | 25.533 | 34.769 | 16 | 0/280 |

The row numbers rank cost; they are not the spawn order. The 2026-11-20 report selected completed-mesh windows by a different rule, so its per-shape scope column is not directly comparable except where the same window is named above.

### Per-pixel figures

The capture carries no complete blend counter for the 10,368-pixel quadrant, so blended px/frame, cyc/blend and scan cycles per blended pixel are not reported for IslamicStars.

## Column-ISR / DMA marshaling cost

Window frames 2049–2064, over the separate 998,583 µs ISR interval.

```
isr_wake        1150.4/frame  min/avg/max 0.470/1.771/17.776 us  cpu 3.26%
isr_pack         143.8/frame  min/avg/max 6.945/7.608/10.115 us  cpu 1.75%
isr_dma_submit   143.8/frame  min/avg/max 0.660/0.931/2.465 us   cpu 0.21%
```

- Submit is about 0.93 µs per call against 7.61 µs for pack, so packing a column costs eight times the DMA submit.
- Submission only starts the asynchronous SPI transfer; the 600-byte strobed column has a 230 µs wire-transfer budget at 24 MHz, which runs after the ISR returns.
- The inclusive `isr_wake` share is 3.26%, leaving about 60.5 ms of each 62.5 ms display window for non-ISR work; the measured scope times already include that ISR time. No shape spills; the worst shape's worst frame is 4.646 ms (7.4%) inside the window and its hold mean 6.9 ms inside. Pack and submit run nested inside wake and are not added to it. DMA-completion and other interrupts are not measured.

## Summary ranking

1. `is_mesh_scan` — 83% of the frame, 46.2 ms in the worst hold: the mesh raster pass, of which `scan_mesh_raster` is 25.8 ms (46%) over 390 calls.
2. `scan_face_sweep` + `scan_face_setup` — 20% of the frame, 11.2 ms in the worst hold: the face sweep (5.6 ms) and per-face setup (5.6 ms over 429 calls).
3. `is_mesh_transform` + `mesh_visibility` — 7% of the frame, 3.7 ms in the worst hold, visibility and transform of the held mesh.

No WASM/native comparison is recorded for IslamicStars in the perf ledger.

## Caveats

- All scopes absorb ISR time (CYCCNT free-runs); ISR share is 3.3% in the peak window.
- `filter_blend` parents under whichever scope first enters it; its subtree is hidden in windows where that parent had 0 calls, and its calls approximate blended pixels. This capture's tree carries no `filter_blend` row; `is_mesh_transform`, `mesh_capture`, `mesh_classify`, `mesh_copy_capture`, `mesh_sweep_paths`, `mesh_visibility`, `scan_face_setup`, `scan_face_sweep` and `scan_mesh_raster` have mixed parents or duplicate names and are not exclusive costs.
- Selective-O3: the image uses the shipping regions, which include `core/render/scan/mesh.h`, `face_raster.h` and the filter-pipeline kernels that the mesh raster crosses; the kernels changed since `9f4ba15b7` are ITCM-resident (+432 B RAM1 code).
- No dwell-compression knobs were used (no `HS_PROFILE_TRANS_SPEED`): the shapes run at authored timing, so per-frame cost is unaffected.
- Captured on board COM4 from `64eda9cba`, with a confirming run of the same image on COM3 (both boards run one ELF); the `9f4ba15b7` capture ran on COM3 and the 2026-11-20 report on COM3 at `6cca5fb7`. Code placement can shift whole-frame peaks, so scope deltas and frame deltas are read separately.
- The worst shape holds well inside the window: frames 2025–2070 include 20 frames above 55 ms, peaking at 57.854 ms (frame 2056); that run is the shape's authored hold, not a startup or boundary artifact.

## Harness

`targets/Profile/Profile.ino` + `HS_PROFILE_TARGET=IslamicStars`, `HS_PROFILE_WINDOW=16`; `just profile IslamicStars` = build + flash + capture.
