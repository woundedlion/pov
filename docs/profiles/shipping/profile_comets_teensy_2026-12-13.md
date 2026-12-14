# Comets on-device profile — Teensy 4.0, segmented mode (2026-12-13, **selective -O3**)

Point-in-time snapshot (regenerate with `just profile Comets`).
Raw capture: `build/prof/comets_ship.log` (captured 2026-12-13 11:26, America/Los_Angeles). Supersedes the 2026-11-20 Comets report.

## Setup

| | |
|---|---|
| Hardware | Teensy 4.0 on COM4 @ 600 MHz, POV segmented mode, flywheel + DMA ISRs live |
| Image | `profile` env: shipping selective `-O3` regions on the `-Os` base, newlib-nano; the hot path crosses the shared Plot raster, column-walk and filter-pipeline kernels |
| Driver | `POVSegmented<288, 4, 480>`, board = segment 0 master, synchronized |
| Effect | Comets 288×144, single-entry playlist, tip `0728acc4d21424e092f9392a985ff1326277f905` (clean detached checkout) |
| Method | `HS_PROFILE` cycle scopes, window = 16 frames, 120 s capture (one full 12-preset cycle plus the wrap) |
| Reproduce | `just profile Comets` (`HS_TEENSY_PORT=COM4 HS_PROFILE_TREE=<checkout> bash tools/profile_one.sh Comets profile 120 16`) |

Compiler `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `12c37b42b8a7a4828ea9ab8fba44e80245f4398b952a8c6d1b1dbfecece6374b`. Profile ELF SHA-256 `3922c2850f68b53322b511a07cc519552e27b449c76a0476795d9bc91909761b`; shipping Phantasm ELF SHA-256 `657265a47eb24fba8dcb23b76fe9489ec541e98434a15ed429758f196cec059f`.

Profile image size: `FLASH: code:83592, data:148728, headers:8320` / `RAM1: variables:313984, code:27064, padding:5704, free:177536` / `RAM2: variables:520064, free:4224`.

Shipping Phantasm image size: `FLASH: code:1313224, data:447164, headers:9068` / `RAM1: variables:313760, code:172952, padding:23656, free:13920` / `RAM2: variables:520064, free:4224`.

Exactness cross-check: window frames 513–528 root counter cyc ÷ 600 MHz is 366,951.1 µs against a measured wall sum of 366,954 µs, a delta of **7.8 ppm** (`tools/parse_profile.py ... validate` fails only this check, against its 5 ppm bar). The delta is scatter, not bias: across all 121 windows it runs from −22.0 to +22.0 ppm with a mean of +0.08 ppm, 57 windows negative and 64 positive, and 63 windows beyond 5 ppm. Frame starts phase-lock to the display window and `micros()` truncates, so a window's wall sum can read a few µs off its cycle count either way. Every other check passes: effect header, all window names, 12 distinct presets, wrap back to preset 1, advance markers present, no epoch reset.

## Frame cadence

**Pass aggregate** (`parse_profile.py ... windows` footer): `cm_draw_trail` worst clean-hold window 20.562 ms/f (preset 4, frames 513–528), peak frame render 30.30 ms (frames 641–656), spilled 0/1936 frames over the whole capture. Restricted to the 120 s show slot: **peak steady render 30.297 ms** at frame 647 (preset 5), **0/1,903 confirmed live frames spilled** past 62.5 ms, setup frame 1 render 0.897 ms, live render mean 15.313 ms.

README cells: peak 🟢 30.297 (12), spilled 🟢 0/1903 (0.00%).

README setup frame 1: 0.897 ms.

The shipping ELF assigns 960 revolutions (120 s). The harness clock starts at construction, so the cutoff is found from the cumulative ISR window durations: frames 2–1904 are confirmed live (window 1889–1904 ends inside the slot), 1905–1920 straddle the cutoff, and 1921–1936 are confirmed after it. The uncertain 16 frames peak at 16.375 ms with no spill, so the peak and the zero-spill result hold under either cutoff; the live denominator lies between 1,903 and 1,919.

A display window is 62.5 ms; the effect renders one quadrant ≈ 10,368 px. Every preset holds 16 fps with the worst frame at 30.297 ms, 32.2 ms inside the window. Hold cost splits into two bands: presets 4, 10, 12, 5, 2, 8, 9 and 11 sit at 18–20.6 ms of `cm_draw_trail`, presets 1, 3, 6 and 7 at 12–15 ms. Windows that include a wipe add about 2 ms of `cm_wipe_rebake`. The `cm_*` scope set has no per-frame blend counter, so per-pixel work is not reported. The `canvas_buffer_wait` scope is the round-up idle to the next display flip, by design (about 1–2 µs per frame here, since renders never reach the window).

Compared with 2026-11-20 the shape is unchanged: peak 29.874 → 30.297 ms (+1.4%), worst hold 20.178 → 20.562 ms (+1.9%), setup frame 0.879 → 0.897 ms. Every preset's clean-hold `cm_draw_trail` cost rose by a uniform +1.1% to +2.5% (preset 1: 12.077 → 12.213 ms; preset 6: 14.698 → 15.063 ms). Nothing moved past 5%; the capture also moved from COM3 to COM4.

## Phase-by-phase readout

Phase schedule: Comets steps 12 presets of 160 frames each (about 10 s); each advance marker (`Preset: i/12`) opens a bucket that holds the morph into that preset, its dwell and the start of the departure. Preset 1 owns frames 2–159 and again from the wrap at frame 1920.

### Entry and setup (window frames 1–16)

```
frame                    2.143 ms  1.29 Mcyc  100%
  pov_preserve_half      140.45 us  84.3 kcyc   7%  x0.938  150 us/call
  cm_draw_trail          1.791 ms  1.07 Mcyc   84%  x1
  cm_wipe_rebake          0.12 us     69 cyc    0%  x1
  cm_timeline_step       93.69 us  56.2 kcyc    4%  x1
  canvas_clear           94.97 us  57.0 kcyc    4%  x1
  canvas_buffer_wait      1.72 us   1.0 kcyc    0%  x1
```

Wall min/avg/max = 0.897/2.143/3.057 ms — the comet trail starts empty and grows over the first ~100 frames (`cm_draw_trail` is 1.8 ms here, 11.5 ms by frames 97–112), so the entry window leaves about 60 ms of headroom per display window.

### Held preset, worst clean hold (preset 4, window frames 513–528)

```
frame                    22.934 ms  13.76 Mcyc  100%
  pov_preserve_half      139.05 us  83.4 kcyc    1%  x1
  cm_draw_trail          20.562 ms  12.34 Mcyc   90%  x1
  cm_wipe_rebake          1.973 ms   1.18 Mcyc    9%  x1
  cm_timeline_step       145.31 us  87.2 kcyc    1%  x1
  canvas_clear            86.13 us  51.7 kcyc    0%  x1
  canvas_buffer_wait       1.88 us   1.1 kcyc    0%  x1
```

Wall min/avg/max = 20.907/22.934/25.275 ms. The dominant scope is the single `cm_draw_trail` pass; `cm_wipe_rebake` adds 1.97 ms in windows that contain a wipe rebake and reads about 0.1 us in the others (entry and cheap-hold windows).

### Window containing the live peak (preset 5, window frames 641–656)

```
frame                    22.376 ms  13.43 Mcyc  100%
  pov_preserve_half      138.76 us  83.3 kcyc    1%  x1
  cm_draw_trail          20.022 ms  12.01 Mcyc   89%  x1
  cm_wipe_rebake          1.968 ms   1.18 Mcyc    9%  x1
  cm_timeline_step       135.50 us  81.3 kcyc    1%  x1
  canvas_clear            86.61 us  52.0 kcyc    0%  x1
  canvas_buffer_wait       1.88 us   1.1 kcyc    0%  x1
```

Wall min/avg/max = 12.582/22.376/30.298 ms. The mean is no higher than preset 4's, but a single frame (647) reaches 30.297 ms, 7.9 ms above the window mean; the peak is a one-frame excursion, not a cadence change.

### Cheapest hold (preset 7, window frames 1089–1104)

```
frame                    12.962 ms   7.78 Mcyc  100%
  pov_preserve_half      140.56 us  84.3 kcyc    1%  x1
  cm_draw_trail          12.607 ms   7.56 Mcyc   97%  x1
  cm_wipe_rebake          0.11 us     68 cyc    0%  x1
  cm_timeline_step       104.48 us  62.7 kcyc    1%  x1
  canvas_clear            86.56 us  51.9 kcyc    1%  x1
  canvas_buffer_wait       1.94 us   1.2 kcyc    0%  x1
```

Wall min/avg/max = 10.356/12.962/15.815 ms. Without the wipe rebake and with a thinner trail the frame is 9.97 ms cheaper than the worst hold.

### Per-preset table

Rows are read from each preset's clean-hold window among windows wholly inside the show slot (the wrap window at frames 1921–1936 follows the cutoff, so preset 1 is read from its initial hold at frames 113–128). Live peak and spill count use every confirmed live frame the preset owns, transitions included, excluding setup frame 1. The fps column is the quantized cadence implied by the worst live render. Wrap back to preset 1 is present in the capture (`Preset: 1/12` at frame 1920).

| Preset | Clean windows | Frames | `cm_draw_trail` ms/f | Render ms/f | Live peak ms | fps | Live spilled |
|--:|--:|---|--:|--:|--:|--:|--:|
| 4 | 9 | 513–528 | 20.562 | 22.933 | 26.196 | 16 | 0/160 |
| 10 | 9 | 1489–1504 | 20.237 | 20.627 | 27.010 | 16 | 0/160 |
| 12 | 9 | 1857–1872 | 20.055 | 20.434 | 23.423 | 16 | 0/145 |
| 5 | 9 | 641–656 | 20.022 | 22.374 | 30.297 | 16 | 0/160 |
| 2 | 9 | 289–304 | 19.614 | 19.998 | 25.081 | 16 | 0/160 |
| 8 | 9 | 1233–1248 | 19.429 | 19.810 | 22.370 | 16 | 0/160 |
| 9 | 9 | 1313–1328 | 19.055 | 21.434 | 25.760 | 16 | 0/160 |
| 11 | 9 | 1633–1648 | 18.060 | 20.397 | 27.377 | 16 | 0/160 |
| 6 | 9 | 801–816 | 15.063 | 17.338 | 20.963 | 16 | 0/160 |
| 3 | 9 | 433–448 | 14.922 | 15.284 | 19.000 | 16 | 0/160 |
| 7 | 9 | 1089–1104 | 12.607 | 12.960 | 15.814 | 16 | 0/160 |
| 1 | 8 | 113–128 | 12.213 | 12.559 | 14.885 | 16 | 0/158 |

The `buckets` view agrees: all 12 presets green, bucket peak render 15.8–30.3 ms, 0 spilled (its frame counts cover the whole capture rather than the slot). Clean-hold counts here are windows, not frames; every frame of every preset holds 16 fps.

### Per-pixel figures

The capture carries no complete blend counter for the 10,368-pixel quadrant, so blended px/frame, cyc/blend and scan cycles per blended pixel are not reported for Comets.

## Column-ISR / DMA marshaling cost

Window frames 641–656, over the separate 994,416 µs ISR interval.

```
isr_wake        1145.6/frame  min/avg/max 0.598/1.531/19.351 us  cpu 2.82%
isr_pack         143.2/frame  min/avg/max 4.535/5.571/9.335 us   cpu 1.28%
isr_dma_submit   143.2/frame  min/avg/max 0.633/0.940/12.646 us  cpu 0.21%
```

- Submit is about 0.94 µs per call against 5.57 µs for pack, so packing a column costs six times the DMA submit.
- Submission only starts the asynchronous SPI transfer; the 600-byte strobed column has a 230 µs wire-transfer budget at 24 MHz, which runs after the ISR returns.
- The inclusive `isr_wake` share is 2.82%, leaving about 60.7 ms of each 62.5 ms display window for rendering. Against the worst frame of 30.297 ms there is a 2.0x margin, so no phase needs a speedup. Pack and submit run nested inside wake and are not added to it. DMA-completion and other interrupts are not measured.

## Summary ranking

1. `cm_draw_trail` — 89% of the frame, 20.0 ms in the peak window (20.6 ms in the worst hold): the whole comet-trail raster.
2. `cm_wipe_rebake` — 9% of the frame, 1.97 ms in wipe windows, essentially free otherwise.
3. `cm_timeline_step` — 0.6% of the frame, 0.136 ms in the peak window.

No WASM/native comparison is recorded for Comets in the perf ledger.

## Caveats

- All scopes absorb ISR time (CYCCNT free-runs); ISR share is 2.8% in the peak window.
- `filter_blend` parents under whichever scope first enters it; its subtree is hidden in windows where that parent had 0 calls, and its calls approximate blended pixels. This capture's tree carries no `filter_blend` row.
- Selective-O3: the image uses the shipping regions, which include the shared Plot raster, column-walk and filter-pipeline kernels that `cm_draw_trail` crosses.
- No dwell-compression knobs were used: the 12 presets run at authored timing and the 120 s capture equals the show slot, so per-frame cost is unaffected.
- Captured on board COM4 from a clean detached checkout of `0728acc4d` (no uncommitted state); the 2026-11-20 report was captured on COM3 at `6cca5fb7`.
- The 7.8 ppm root-versus-wall delta on the validation window and the −22 to +22 ppm per-window scatter come from display-window phase locking and `micros()` truncation, not from counter error.

## Harness

`targets/Profile/Profile.ino` + `HS_PROFILE_TARGET=Comets`, `HS_PROFILE_WINDOW=16`; `just profile Comets` = build + flash + capture.
