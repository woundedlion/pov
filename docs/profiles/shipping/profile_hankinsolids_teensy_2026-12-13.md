# HankinSolids on-device profile — Teensy 4.0, segmented mode (2026-12-13, **selective -O3**)

Point-in-time capture of the 170-second Phantasm slot (regenerate with `just profile HankinSolids`). Raw capture `build/prof/hankinsolids_ship.log`. Supersedes `profile_hankinsolids_teensy_2026-11-20.md`.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM4 (serial 6362390), 600 MHz, flywheel and DMA ISRs live |
| Image | `profile` env: shipping selective `-O3` regions on the `-Os` base, newlib-nano; the shared Plot raster, column-walk and filter-pipeline `HS_O3` kernels sit on this effect's path |
| Driver | `POVSegmented<288,4,480>`, segment 0 master, synchronized |
| Effect | HankinSolids 288×144, single-entry playlist, tip `0728acc4d21424e092f9392a985ff1326277f905` |
| Method | `HS_PROFILE` cycle scopes, window = 16 frames, 170 s slot and acquisition; the capture ran to the 18-solid cycle wrap (2,736 frames, 171.32 s of ISR time) |
| Reproduce | `HS_PROFILE_TREE=<checkout> HS_TEENSY_PORT=COM4 bash tools/profile_one.sh HankinSolids profile 170 16` (`just profile HankinSolids` for the main checkout) |

Captured 2026-12-13 11:21, America/Los_Angeles, from a clean detached checkout of `0728acc4d` (`C:/work/temp/Holosphere-sweep-20261213`) on COM4. Compiler `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `7def0033ee15a42476c3b4fb123b250224f05bc5dc7b2b88e6c2718867fdd0bb`.

Profile image size: `FLASH: code:165200, data:163508, headers:9212` / `RAM1: variables:314656, code:32776, padding:32760, free:144096` / `RAM2: variables:520064, free:4224`.

Shipping Phantasm image size: `FLASH: code:1313224, data:447164, headers:9068` / `RAM1: variables:313760, code:172952, padding:23656, free:13920` / `RAM2: variables:520064, free:4224`.

Profile ELF SHA-256 `3051a233b051d441f2fd9739f9cbe8f0d47e3aaf6271de9cfb5e5025b91a6bbf`. Shipping Phantasm ELF SHA-256 `657265a47eb24fba8dcb23b76fe9489ec541e98434a15ed429758f196cec059f`.

Exactness cross-check, frames 1409–1424: root counter 274,317,512 cyc ÷ 600 MHz = 457,195.9 µs against a measured wall sum of 457,196 µs, within **0.3 ppm** (`tools/parse_profile.py ... validate`).

## Frame cadence

**Pass aggregate** (`parse_profile.py ... windows` footer): `hk_timeline_step` averaged 17.366 ms/frame over the complete in-show windows. The worst window mean render was 28.573 ms at frames 1409–1424. Peak confirmed live render was **32.482 ms** at frame 1915 (truncatedDodecahedron). **0/2,719 confirmed live frames spilled** past 62.5 ms. Setup frame 1 took 19.899 ms. Live render averaged 17.644 ms.

The shipping ELF assigns 1,360 revolutions (170 s). The harness measures elapsed time from construction using the per-window ISR intervals; per-frame draw durations bound the completions inside the window that crosses 170 s. Frames 2–2720 are confirmed live (2,719 frames). Frames 2721–2736 have uncertain membership, peak at 16.102 ms and none spilled, so the peak and spill count hold under either cutoff. Ranked cells use the confirmed frames.

A display window is 62.5 ms; the effect renders one quadrant, 10,368 px. All 18 solids hold 16 fps: the worst frame (32.482 ms) leaves 30.0 ms of headroom, and the worst held window mean (28.573 ms) leaves 33.9 ms. The `canvas_buffer_wait` idle is under 0.01% of the frame.

README cells: peak 🟢 32.482 (18), spilled 🟢 0/2719 (0.00%).

README setup frame 1: 19.899 ms.

Change since 2026-11-20 (tip `6cca5fb7f`): peak 32.517 → 32.482 ms (-0.035), setup frame 19.007 → 19.899 ms, live render mean 17.310 → 17.644 ms, worst window mean 30.119 → 28.573 ms; still 0 spilled. In the same windows `hk_timeline_step` moved from 29.848 → 28.290 ms (frames 1409–1424, truncatedCuboctahedron), 28.564 → 27.292 (961–976), 27.917 → 27.040 (2545–2560), 26.400 → 27.361 (1905–1920) and 15.663 → 15.604 (17–32). Nothing moved materially. The per-preset table below selects the largest clean window per solid, which is looser than the previous capture's qualified-window rule, so its rows are not directly comparable one for one.

## Phase-by-phase readout

Phase schedule: HankinSolids visits all 18 solids once in a fixed order starting at tetrahedron (`Loading shape` markers), each held through its fixed-solid angle sweep and joined to the next by a Conway morph; the capture closes back on tetrahedron.

### Entry and setup (frames 1–16, tetrahedron)

```
frame                     17.286 ms 10.37 Mcyc 100.0%
  pov_preserve_half       134.06 us  80.5 kcyc   0.8%  x0.94  143 us/call
  hk_timeline_step        17.005 ms 10.20 Mcyc  98.4%  x1  17005 us/call
    hk_update_hankin       45.44 us  27.3 kcyc   0.3%  x0.94  48.5 us/call
    hk_draw_mesh          16.739 ms 10.04 Mcyc  96.8%  x1  16739 us/call
      hk_mesh_scan        16.355 ms  9.81 Mcyc  94.6%  x1  16355 us/call
        scan_face_sweep    8.605 ms  5.16 Mcyc  49.8%  x4.12  2086 us/call
          scan_sweep_column   2.602 ms  1.56 Mcyc  15.0%  x594  4.38 us/call
        mesh_sweep_paths   34.00 us  20.4 kcyc   0.2%  x4.12  8.24 us/call
        scan_face_setup   146.75 us  88.1 kcyc   0.8%  x4  36.7 us/call
        mesh_copy_capture   35.19 us  21.1 kcyc   0.2%  x4  8.8 us/call
        mesh_classify      82.88 us  49.7 kcyc   0.5%  x0.81  102 us/call
        scan_mesh_raster   6.917 ms  4.15 Mcyc  40.0%  x6  1153 us/call
        scan_face_setup    68.75 us  41.3 kcyc   0.4%  x2.25  30.6 us/call
      hk_mesh_transform   154.31 us  92.6 kcyc   0.9%  x1  154 us/call
    hk_update_hankin       73.31 us  44.0 kcyc   0.4%  x1  73.3 us/call
  canvas_clear            102.50 us  61.5 kcyc   0.6%
```

Wall min/avg/max = 15.784/17.286/19.899 ms. Frame 1 is the peak of the window (19.899 ms) and the setup frame; the tetrahedron draw is a sweep-heavy regime (`scan_face_sweep` about half the frame) rather than the raster-heavy regime of the large truncated solids.

### Window with the highest held mean (frames 1409–1424, truncatedCuboctahedron)

```
frame                     28.575 ms 17.14 Mcyc 100.0%
  pov_preserve_half       142.69 us  85.6 kcyc   0.5%  x1  143 us/call
  hk_timeline_step        28.290 ms 16.97 Mcyc  99.0%  x1  28290 us/call
    hk_update_hankin      285.44 us 171.3 kcyc   1.0%  x1  285 us/call
    hk_draw_mesh          27.523 ms 16.51 Mcyc  96.3%  x1  27523 us/call
      hk_mesh_scan        26.861 ms 16.12 Mcyc  94.0%  x1  26861 us/call
        scan_face_sweep    2.263 ms  1.36 Mcyc   7.9%  x0.5  4526 us/call
          scan_sweep_column  720.56 us 432.3 kcyc   2.5%  x72  10 us/call
        scan_face_setup    54.62 us  32.8 kcyc   0.2%  x1.88  29.1 us/call
        mesh_capture      125.88 us  75.5 kcyc   0.4%  x3.75  33.6 us/call
        mesh_classify     137.56 us  82.6 kcyc   0.5%  x0.75  183 us/call
        scan_mesh_raster  22.793 ms 13.68 Mcyc  79.8%  x44.75  509 us/call
        scan_face_setup   755.56 us 453.3 kcyc   2.6%  x46.38  16.3 us/call
      hk_mesh_transform   380.75 us 228.5 kcyc   1.3%  x1  381 us/call
    hk_update_hankin      327.94 us 196.8 kcyc   1.1%  x1  328 us/call
  canvas_clear             93.19 us  55.9 kcyc   0.3%
```

Wall min/avg/max = 21.715/28.574/31.117 ms. `scan_mesh_raster` is 79.8% of the frame here (44.75 calls/frame); the face sweep, which dominates the tetrahedron, is 7.9%.

### Window containing the live peak (frames 1905–1920, truncatedDodecahedron)

```
frame                     27.651 ms 16.59 Mcyc 100.0%
  pov_preserve_half       143.75 us  86.3 kcyc   0.5%  x1  144 us/call
  hk_timeline_step        27.361 ms 16.42 Mcyc  99.0%  x1  27361 us/call
    hk_update_hankin      349.81 us 209.9 kcyc   1.3%  x1  350 us/call
    hk_draw_mesh          26.465 ms 15.88 Mcyc  95.7%  x1  26465 us/call
      hk_mesh_scan        25.608 ms 15.37 Mcyc  92.6%  x1  25608 us/call
        scan_face_sweep    4.430 ms  2.66 Mcyc  16.0%  x1.81  2444 us/call
          scan_sweep_column   1.465 ms 879.2 kcyc   5.3%  x209  7.01 us/call
        scan_face_setup   150.44 us  90.3 kcyc   0.5%  x5.75  26.2 us/call
        mesh_copy_capture   68.50 us  41.1 kcyc   0.2%  x7.38  9.29 us/call
        mesh_capture      171.19 us 102.7 kcyc   0.6%  x3.62  47.2 us/call
        mesh_classify     201.56 us 120.9 kcyc   0.7%  x0.88  230 us/call
        scan_mesh_raster  18.743 ms 11.25 Mcyc  67.8%  x56.12  334 us/call
        scan_face_setup   890.00 us 534.0 kcyc   3.2%  x56.06  15.9 us/call
      hk_mesh_transform   537.62 us 322.6 kcyc   1.9%  x1  538 us/call
    hk_update_hankin      390.94 us 234.6 kcyc   1.4%  x1  391 us/call
  canvas_clear             94.12 us  56.5 kcyc   0.3%
```

Wall min/avg/max = 17.123/27.651/32.482 ms. Peak frame 1915 renders 32.482 ms, 30.018 ms under the flip. The 15 ms min-to-max spread is frame-to-frame variation inside the window.

### Final complete in-show window (frames 2689–2704, Conway morph into icosahedron)

```
scan_face_sweep            4.522 ms  2.71 Mcyc  26.8%
  scan_sweep_column        1.062 ms 637.4 kcyc   6.3%  x306.56  3.47 us/call
mesh_sweep_paths           24.31 us  14.6 kcyc   0.1%
scan_face_setup           128.12 us  76.9 kcyc   0.8%
mesh_copy_capture          27.31 us  16.4 kcyc   0.2%
mesh_capture               85.12 us  51.1 kcyc   0.5%
mesh_classify              95.31 us  57.2 kcyc   0.6%
scan_mesh_raster           9.864 ms  5.92 Mcyc  58.4%
scan_face_setup           285.69 us 171.4 kcyc   1.7%
frame                     16.896 ms 10.14 Mcyc 100.0%
  pov_preserve_half       143.75 us  86.3 kcyc   0.9%  x1  144 us/call
  hk_timeline_step        16.605 ms  9.96 Mcyc  98.3%  x1  16605 us/call
    hk_conway_previous     44.88 us  26.9 kcyc   0.3%  x1  44.9 us/call
    hk_draw_mesh          16.158 ms  9.69 Mcyc  95.6%  x1  16158 us/call
      hk_mesh_scan        15.755 ms  9.45 Mcyc  93.2%  x1  15755 us/call
      hk_mesh_transform   186.81 us 112.1 kcyc   1.1%  x1  187 us/call
    hk_conway_compile      47.69 us  28.6 kcyc   0.3%  x1  47.7 us/call
    hk_conway_sweep       129.25 us  77.6 kcyc   0.8%  x1  129 us/call
  canvas_clear             95.62 us  57.4 kcyc   0.6%
```

Wall min/avg/max = 12.815/16.896/20.580 ms. The `hk_conway_*` scopes run once per frame here, adding about 0.22 ms; the cost is the mesh draw. Several `scan_*` and `mesh_*` rows print above the `frame` root because their parent differs between frames; their percentages here are of the frame total and are not exclusive of each other.

### Per-preset table

Wrap confirmed: the capture ends back on tetrahedron. Live peaks and spills include the transitions attributed to each serial owner and exclude setup frame 1. Each row selects the clean window with the largest `hk_timeline_step`. The fps column is the cadence implied by the worst live render.

| Solid | Regime | Clean windows | Frames | V/E/F/I | Blends/frame | `hk_timeline_step` ms | Render ms | Live peak ms | fps | Live spilled |
|---|---|--:|---|---|--:|--:|--:|--:|--:|--:|
| truncatedCuboctahedron | fixed-solid angle sweep | 7 | 1409–1424 | — | — | 28.290 | 28.573 | 31.117 | 16 | 0/117 |
| truncatedIcosidodecahedron | fixed-solid angle sweep | 6 | 2369–2384 | — | — | 27.615 | 27.896 | 31.583 | 16 | 0/117 |
| truncatedDodecahedron | fixed-solid angle sweep | 6 | 1905–1920 | — | — | 27.361 | 27.646 | 32.482 | 16 | 0/105 |
| truncatedCube | fixed-solid angle sweep | 6 | 961–976 | — | — | 27.292 | 27.582 | 30.979 | 16 | 0/105 |
| snubDodecahedron | fixed-solid angle sweep | 6 | 2545–2560 | — | — | 27.040 | 27.319 | 30.287 | 16 | 0/117 |
| rhombicosidodecahedron | fixed-solid angle sweep | 6 | 2193–2208 | — | — | 26.331 | 26.608 | 29.161 | 16 | 0/117 |
| truncatedIcosahedron | fixed-solid angle sweep | 6 | 2033–2048 | — | — | 25.879 | 26.156 | 28.037 | 16 | 0/105 |
| snubCube | fixed-solid angle sweep | 7 | 1553–1568 | — | — | 23.705 | 23.986 | 29.010 | 16 | 0/117 |
| truncatedOctahedron | fixed-solid angle sweep | 6 | 1089–1104 | — | — | 23.530 | 23.819 | 25.468 | 16 | 0/105 |
| icosidodecahedron | fixed-solid angle sweep | 10 | 1793–1808 | — | — | 22.504 | 22.785 | 26.229 | 16 | 0/285 |
| truncatedTetrahedron | fixed-solid angle sweep | 5 | 737–752 | — | — | 21.976 | 22.269 | 27.209 | 16 | 0/105 |
| rhombicuboctahedron | fixed-solid angle sweep | 6 | 1249–1264 | — | — | 20.882 | 21.161 | 24.182 | 16 | 0/105 |
| dodecahedron | fixed-solid angle sweep | 10 | 465–480 | — | — | 19.947 | 20.226 | 22.757 | 16 | 0/225 |
| octahedron | fixed-solid angle sweep | 8 | 289–304 | — | — | 19.146 | 19.434 | 22.053 | 16 | 0/177 |
| cuboctahedron | fixed-solid angle sweep | 9 | 849–864 | — | — | 19.058 | 19.345 | 21.749 | 16 | 0/285 |
| cube | fixed-solid angle sweep | 8 | 193–208 | — | — | 18.750 | 19.036 | 22.983 | 16 | 0/213 |
| icosahedron | fixed-solid angle sweep | 7 | 625–640 | — | — | 18.732 | 19.021 | 23.036 | 16 | 0/177 |
| tetrahedron | fixed-solid angle sweep | 6 | 17–32 | — | — | 15.604 | 15.897 | 18.652 | 16 | 0/142 |

### Per-pixel figures

The representative windows carry no blend counter, so there are no per-pixel figures for the 10,368-pixel quadrant.

## Column-ISR / DMA marshaling cost

Frames 1409–1424, over the 998,604 µs ISR interval. Rows give calls per frame, min/avg/max cost per call, and CPU share.

```
isr_wake         1150.9/frame  0.486/1.708/13.071 us  cpu 3.14%
isr_pack          143.8/frame  6.745/7.310/9.700 us   cpu 1.68%
isr_dma_submit    143.8/frame  0.575/0.931/5.373 us   cpu 0.21%
```

- Pack costs 7.310 µs per call against 0.931 µs for submit; pack is the larger CPU cost.
- Submit only starts the asynchronous SPI transfer. A 600-byte strobed column has a 230 µs wire budget at 24 MHz.
- The inclusive `isr_wake` share is 3.14%, leaving about 60.5 ms of each 62.5 ms window for rendering; no solid needs a speedup. Pack and submit run nested inside wake and are not added to it. DMA-completion and other interrupts are not measured.

## Summary ranking

1. `hk_timeline_step` — 99.0% of the frame, 28.290 ms in the heaviest held window.
2. `hk_draw_mesh` — 96.3% of the frame, 27.523 ms; `scan_mesh_raster` is 22.793 ms (79.8%) of it in that window.
3. `hk_update_hankin` — 1.0% of the frame, 0.285 ms (both `hk_update_hankin` rows together 2.1%).

## Caveats

- All scopes absorb ISR time (CYCCNT free-runs).
- `filter_blend` parents under whichever scope first enters it and its subtree is hidden in windows where that parent had 0 calls; the captured windows carry no blend counter.
- The image uses shipping selective-O3; the scoped regions include the shared Plot raster, column-walk and filter-pipeline kernels.
- `hk_draw_mesh`, `hk_mesh_scan`, `scan_*` and `mesh_*` scopes have mixed parents or duplicate names (`parse_profile.py validate` flags them as not exclusive costs); sum them only within one printed tree.
- The single-entry harness measures duration from effect construction; inter-effect handoff timing needs a playlist capture. Solids advance on their authored timing; no dwell compression was used.
- The capture tree was a clean detached checkout of `0728acc4d`, captured on COM4 in parallel with a second board running a different group from a separate tree; no uncommitted state.

## Harness

`targets/Profile/Profile.ino` with `HS_PROFILE_TARGET=HankinSolids`, `HS_PROFILE_WINDOW=16`; `just profile HankinSolids` = build + flash + capture.
