# SphericalHarmonics on-device profile — Teensy 4.0, segmented mode (2026-12-13, **selective -O3**)

Point-in-time capture of the 96-second Phantasm slot (regenerate with `just profile SphericalHarmonics`). Raw capture `build/prof/sphericalharmonics_ship.log`. Supersedes `profile_sphericalharmonics_teensy_2026-11-20.md`.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM4 (serial 6362390), 600 MHz, flywheel and DMA ISRs live |
| Image | `profile` env: shipping selective `-O3` regions on the `-Os` base, newlib-nano; the shared shader and pullback runtime/palette `HS_O3` kernels sit on this effect's path |
| Driver | `POVSegmented<288,4,480>`, segment 0 master, synchronized |
| Effect | SphericalHarmonics 288×144, single-entry playlist, tip `0728acc4d21424e092f9392a985ff1326277f905` |
| Method | `HS_PROFILE` cycle scopes, window = 16 frames, 96 s slot and acquisition; the capture ran to the 24-mode cycle wrap (1,552 frames, 97.37 s of ISR time) |
| Reproduce | `HS_PROFILE_TREE=<checkout> HS_TEENSY_PORT=COM4 bash tools/profile_one.sh SphericalHarmonics profile 96 16` (`just profile SphericalHarmonics` for the main checkout) |

Captured 2026-12-13 11:23, America/Los_Angeles, from a clean detached checkout of `0728acc4d` (`C:/work/temp/Holosphere-sweep-20261213`) on COM4. Compiler `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `27fd17a1fda5492f02b401a2c4def283f01274e14f16df02171ce3a2583284a6`.

Profile image size: `FLASH: code:45176, data:145412, headers:9092` / `RAM1: variables:312928, code:13000, padding:19768, free:178592` / `RAM2: variables:520064, free:4224`.

Shipping Phantasm image size: `FLASH: code:1313224, data:447164, headers:9068` / `RAM1: variables:313760, code:172952, padding:23656, free:13920` / `RAM2: variables:520064, free:4224`.

Profile ELF SHA-256 `0c95e33cdd16cc1fd2985a9dfd8e9e392666a54736ca2909dc58844272f6841a`. Shipping Phantasm ELF SHA-256 `657265a47eb24fba8dcb23b76fe9489ec541e98434a15ed429758f196cec059f`.

Exactness cross-check, frames 1105–1120: root counter 114,709,310 cyc ÷ 600 MHz = 191,182.2 µs against a measured wall sum of 191,181 µs, a delta of **6.2 ppm**. That is just over `validate`'s 5 ppm limit, so `validate` reports FAIL on this one check; every other check passes. Across all 97 windows the per-window delta ranges from -27.4 to +31.9 ppm (mean +0.5, median +1.4; 52 positive, 45 negative; 63 of 97 exceed 5 ppm in magnitude). The sign is symmetric, so this is scatter, not a one-sided offset. It comes from frame starts phase-locking to the display window while `micros()` truncates at frame end, which biases the wall sum by up to about 1 µs per frame (about 16 ppm at 16 frames per 190 ms window), and it varies with the image. The windows are 11-12 ms frames, so the same 1 µs is a larger fraction than in the heavier effects. The cycle counters themselves are exact; the wall sum is the noisy side.

## Frame cadence

**Pass aggregate** (`parse_profile.py ... windows` footer): `sh_rasterize` averaged 10.971 ms/frame over the complete in-show windows. The worst window mean render was 11.949 ms at frames 1105–1120. Peak confirmed live render was **11.988 ms** at frame 1133 (mode 24, l=4 m=4). **0/1,535 confirmed live frames spilled** past 62.5 ms. Setup frame 1 took 19.914 ms. Live render averaged 11.241 ms.

The shipping ELF assigns 768 revolutions (96 s). The harness measures elapsed time from construction using the per-window ISR intervals; per-frame draw durations bound the completions inside the window that crosses 96 s. Frames 2–1536 are confirmed live (1,535 frames). Frames 1537–1552 have uncertain membership, peak at 10.853 ms and none spilled, so the peak and spill count hold under either cutoff. Ranked cells use the confirmed frames.

A display window is 62.5 ms; the effect renders one quadrant, 10,368 px. Every mode holds 16 fps with at least 50.5 ms of headroom at its worst frame. The spread across all 24 modes is only about 1.5 ms of `sh_rasterize` (10.211 to 11.671 ms). `canvas_buffer_wait` is about 1 µs per frame.

README cells: peak 🟢 11.988 (24), spilled 🟢 0/1535 (0.00%).

README setup frame 1: 19.914 ms.

Change since 2026-11-20 (tip `6cca5fb7f`): peak 12.368 → 11.988 ms (-0.380), setup frame 20.591 → 19.914 ms, live render mean 11.586 → 11.241 ms, worst window mean 12.312 → 11.949 ms; still 0 spilled. Same-window `sh_rasterize`: frames 1105–1120 12.059 → 11.671 ms, 1121–1136 12.040 → 11.65 ms, 673–688 12.044 → 11.63 ms. SphericalHarmonics is about 3% faster across the cycle; nothing regressed.

## Phase-by-phase readout

Phase schedule: SphericalHarmonics morphs continuously between the 24 harmonic modes, 64 frames per mode (one `Mode:` marker each), in the order l=1 (m=-1..1) = modes 1-3, l=2 (m=-2..2) = 4-8, l=3 (m=-3..3) = 9-15, l=4 (m=-4..4) = 16-24. The capture starts on mode 7 and wraps back to it. There is no static hold, so every regime is a morph and every window is a single regime dominated by `sh_rasterize`.

### Entry and setup (frames 1–16)

```
frame                     11.206 ms  6.72 Mcyc 100.0%
  pov_preserve_half       138.88 us  83.4 kcyc   1.2%  x0.94  148 us/call
  sh_rasterize            10.922 ms  6.55 Mcyc  97.5%  x1  10922 us/call
  sh_timeline_step         37.81 us  22.7 kcyc   0.3%  x1  37.8 us/call
  canvas_clear             94.75 us  56.9 kcyc   0.8%
```

Wall min/avg/max = 10.522/11.206/19.916 ms. Frame 1 is the setup frame (19.914 ms render); the rest of the window renders at about 10.5-11 ms.

### Highest window mean (frames 1105–1120, mode 24)

```
frame                     11.949 ms  7.17 Mcyc 100.0%
  pov_preserve_half       143.75 us  86.3 kcyc   1.2%  x1  144 us/call
  sh_rasterize            11.671 ms  7.00 Mcyc  97.7%  x1  11671 us/call
  sh_timeline_step         37.62 us  22.6 kcyc   0.3%  x1  37.6 us/call
  canvas_clear             86.06 us  51.6 kcyc   0.7%
```

Wall min/avg/max = 11.908/11.948/11.985 ms. This window has the worst window mean of the capture and is nearly flat frame to frame (0.08 ms spread).

### Window containing the live peak (frames 1121–1136, mode 24)

```
frame                     11.925 ms  7.16 Mcyc 100.0%
  pov_preserve_half       143.31 us  86.0 kcyc   1.2%  x1  143 us/call
  sh_rasterize            11.649 ms  6.99 Mcyc  97.7%  x1  11649 us/call
  sh_timeline_step         36.69 us  22.0 kcyc   0.3%  x1  36.7 us/call
  canvas_clear             85.81 us  51.5 kcyc   0.7%
```

Wall min/avg/max = 11.856/11.925/11.988 ms. Peak frame 1133 renders 11.988 ms, 50.5 ms under the flip.

### Mode 17 morph (frames 673–688)

```
frame                     11.907 ms  7.14 Mcyc 100.0%
  pov_preserve_half       143.56 us  86.2 kcyc   1.2%  x1  144 us/call
  sh_rasterize            11.631 ms  6.98 Mcyc  97.7%  x1  11631 us/call
  sh_timeline_step         35.00 us  21.0 kcyc   0.3%  x1  35 us/call
  canvas_clear             86.12 us  51.7 kcyc   0.7%
```

Wall min/avg/max = 11.871/11.906/11.940 ms, the second-heaviest mode.

### Final complete in-show window (frames 1505–1520, mode 6)

```
frame                     10.692 ms  6.42 Mcyc 100.0%
  pov_preserve_half       145.69 us  87.4 kcyc   1.4%  x1  146 us/call
  sh_rasterize            10.413 ms  6.25 Mcyc  97.4%  x1  10413 us/call
  sh_timeline_step         35.94 us  21.6 kcyc   0.3%  x1  35.9 us/call
  canvas_clear             86.00 us  51.6 kcyc   0.8%
```

Wall min/avg/max = 10.575/10.691/10.841 ms, 1.3 ms below the peak window.

### Per-preset table

Wrap confirmed: the capture ends on mode 7 again (frames 1537–1552), and all 24 modes were visited. Live peaks and spills include the transitions attributed to each serial owner and exclude setup frame 1. Each row selects the clean window with the largest `sh_rasterize`; every representative window lies in the later part of the continuous 64-frame morph toward the marked mode. The fps column is the cadence implied by the worst live render.

| Mode | Regime | Clean windows | Frames | V/E/F/I | Blends/frame | `sh_rasterize` ms | Render ms | Live peak ms | fps | Live spilled |
|---|---|--:|---|---|--:|--:|--:|--:|--:|--:|
| 24 | late morph toward target | 3 | 1105–1120 | — | — | 11.671 | 11.949 | 11.988 | 16 | 0/64 |
| 17 | late morph toward target | 3 | 673–688 | — | — | 11.631 | 11.907 | 11.940 | 16 | 0/64 |
| 18 | late morph toward target | 3 | 737–752 | — | — | 11.508 | 11.793 | 11.854 | 16 | 0/64 |
| 16 | late morph toward target | 3 | 593–608 | — | — | 11.497 | 11.782 | 11.850 | 16 | 0/64 |
| 23 | late morph toward target | 3 | 1041–1056 | — | — | 11.472 | 11.757 | 11.801 | 16 | 0/64 |
| 22 | late morph toward target | 3 | 977–992 | — | — | 11.354 | 11.632 | 11.723 | 16 | 0/64 |
| 19 | late morph toward target | 3 | 801–816 | — | — | 11.313 | 11.588 | 11.680 | 16 | 0/64 |
| 15 | late morph toward target | 3 | 529–544 | — | — | 11.212 | 11.489 | 11.549 | 16 | 0/64 |
| 10 | late morph toward target | 3 | 225–240 | — | — | 11.201 | 11.479 | 11.530 | 16 | 0/64 |
| 9 | late morph toward target | 3 | 161–176 | — | — | 11.100 | 11.382 | 11.433 | 16 | 0/64 |
| 1 | late morph toward target | 3 | 1185–1200 | — | — | 11.062 | 11.351 | 11.873 | 16 | 0/64 |
| 14 | late morph toward target | 3 | 465–480 | — | — | 11.053 | 11.342 | 11.405 | 16 | 0/64 |
| 11 | late morph toward target | 3 | 273–288 | — | — | 11.040 | 11.329 | 11.419 | 16 | 0/64 |
| 20 | late morph toward target | 3 | 865–880 | — | — | 11.017 | 11.306 | 11.643 | 16 | 0/64 |
| 21 | late morph toward target | 3 | 913–928 | — | — | 10.996 | 11.278 | 11.339 | 16 | 0/64 |
| 12 | late morph toward target | 3 | 353–368 | — | — | 10.812 | 11.090 | 11.302 | 16 | 0/64 |
| 8 | late morph toward target | 3 | 81–96 | — | — | 10.798 | 11.075 | 11.147 | 16 | 0/64 |
| 13 | late morph toward target | 3 | 417–432 | — | — | 10.772 | 11.054 | 11.169 | 16 | 0/64 |
| 5 | late morph toward target | 3 | 1425–1440 | — | — | 10.747 | 11.027 | 11.074 | 16 | 0/64 |
| 4 | late morph toward target | 3 | 1377–1392 | — | — | 10.672 | 10.960 | 11.017 | 16 | 0/64 |
| 7 | late morph toward target | 2 | 17–32 | — | — | 10.476 | 10.758 | 10.887 | 16 | 0/63 |
| 6 | late morph toward target | 3 | 1489–1504 | — | — | 10.469 | 10.749 | 10.883 | 16 | 0/64 |
| 3 | late morph toward target | 3 | 1313–1328 | — | — | 10.240 | 10.521 | 10.594 | 16 | 0/64 |
| 2 | late morph toward target | 3 | 1233–1248 | — | — | 10.211 | 10.496 | 11.203 | 16 | 0/64 |

Mode numbers map to harmonics as above; for example mode 24 is l=4 m=4 and mode 17 is l=4 m=-3.

### Per-pixel figures

The representative windows carry no blend counter, so there are no per-pixel figures for the 10,368-pixel quadrant.

## Column-ISR / DMA marshaling cost

Frames 1105–1120, over the 999,875 µs ISR interval. Rows give calls per frame, min/avg/max cost per call, and CPU share.

```
isr_wake         1152.1/frame  0.463/1.710/12.581 us  cpu 3.15%
isr_pack          144.0/frame  6.856/7.480/9.805 us   cpu 1.72%
isr_dma_submit    144.0/frame  0.630/0.936/0.993 us   cpu 0.21%
```

- Pack costs 7.480 µs per call against 0.936 µs for submit; pack is the larger CPU cost.
- Submit only starts the asynchronous SPI transfer. A 600-byte strobed column has a 230 µs wire budget at 24 MHz.
- The inclusive `isr_wake` share is 3.15%, leaving about 60.5 ms of each 62.5 ms window for rendering; no mode needs a speedup. Pack and submit run nested inside wake and are not added to it. DMA-completion and other interrupts are not measured.

## Summary ranking

1. `sh_rasterize` — 97-98% of the frame, 11.671 ms in the heaviest window (mode 24).
2. `pov_preserve_half` — about 1.2% of the frame (about 0.14 ms).
3. `canvas_clear` — about 0.7% of the frame (about 0.08 ms).

## Caveats

- All scopes absorb ISR time (CYCCNT free-runs).
- `filter_blend` parents under whichever scope first enters it and its subtree is hidden in windows where that parent had 0 calls; the captured windows carry no blend counter.
- The image uses shipping selective-O3; the scoped regions include the shared shader and pullback runtime/palette kernels.
- Wall-vs-cycle exactness is a known-noisy cross-check: per-window deltas range -27.4 to +31.9 ppm across 97 windows (symmetric scatter, mean +0.5 ppm), because frame starts phase-lock to the display window and `micros()` truncates at frame end. `validate` therefore fails its 5 ppm check (6.2 ppm in frames 1105–1120) on this capture; the cycle-counter figures above are unaffected.
- The single-entry harness measures duration from effect construction; inter-effect handoff timing needs a playlist capture. Modes advance on their authored timing; no dwell compression was used.
- The capture tree was a clean detached checkout of `0728acc4d`, captured on COM4 in parallel with a second board running a different group from a separate tree; no uncommitted state.

## Harness

`targets/Profile/Profile.ino` with `HS_PROFILE_TARGET=SphericalHarmonics`, `HS_PROFILE_WINDOW=16`; `just profile SphericalHarmonics` = build + flash + capture.
