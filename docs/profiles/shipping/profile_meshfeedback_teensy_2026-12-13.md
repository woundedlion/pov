# MeshFeedback on-device profile — Teensy 4.0, segmented mode (2026-12-13, **selective -O3**)

Point-in-time snapshot (regenerate with `just profile MeshFeedback`).
Raw capture: `build/prof/meshfeedback_ship.log` (captured 2026-12-13 11:30, America/Los_Angeles). Supersedes the 2026-11-20 MeshFeedback report.

## Setup

| | |
|---|---|
| Hardware | Teensy 4.0 on COM4 @ 600 MHz, POV segmented mode, flywheel + DMA ISRs live |
| Image | `profile` env: shipping selective `-O3` regions on the `-Os` base, newlib-nano; the hot path crosses `core/render/scan/mesh.h`, `face_raster.h` and the filter-pipeline kernels |
| Driver | `POVSegmented<288, 4, 480>`, board = segment 0 master, synchronized |
| Effect | MeshFeedback 288×144, single-entry playlist, tip `0728acc4d21424e092f9392a985ff1326277f905` (clean detached checkout) |
| Method | `HS_PROFILE` cycle scopes, window = 16 frames, 181 s capture (one full 12-style cycle plus the wrap) |
| Reproduce | `just profile MeshFeedback` (`HS_TEENSY_PORT=COM4 HS_PROFILE_TREE=<checkout> bash tools/profile_one.sh MeshFeedback profile 181 16`) |

Compiler `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `dd9d9d9487a69bc0ef1760abcb1db15084b55f85e4d8543ff8fcc49727d2b410`. Profile ELF SHA-256 `8c4dfcdeb67435a339f5f92e59596244c32925fda6073b18340b12df436d05e6`; shipping Phantasm ELF SHA-256 `657265a47eb24fba8dcb23b76fe9489ec541e98434a15ed429758f196cec059f`.

Profile image size: `FLASH: code:196000, data:190644, headers:8620` / `RAM1: variables:314208, code:46152, padding:19384, free:144544` / `RAM2: variables:520064, free:4224`.

Shipping Phantasm image size: `FLASH: code:1313224, data:447164, headers:9068` / `RAM1: variables:313760, code:172952, padding:23656, free:13920` / `RAM2: variables:520064, free:4224`.

Exactness cross-check: window frames 513–528 root counter cyc ÷ 600 MHz is 831,400.9 µs (498,840,527 cyc) against a measured wall sum of 831,401 µs, within **0.15 ppm** (`tools/parse_profile.py ... validate`: VALID, all checks pass; across all 182 windows the delta runs −6.5 to +5.6 ppm).

## Frame cadence

**Pass aggregate** (`parse_profile.py ... windows` footer): `mf_feedback_flush` worst clean-hold window 42.934 ms/f (EnergeticFire, frames 513–528), peak frame render 56.12 ms (frames 2641–2656), spilled 0/2912 frames over the whole capture. Restricted to the 181 s show slot: **peak steady render 56.122 ms** at frame 2651 (preset 12, WigglingWormhole), **0/2,887 confirmed live frames spilled** past 62.5 ms, setup frame 1 render 31.967 ms, live render mean 47.332 ms.

README cells: peak 🟢 56.122 (12), spilled 🟢 0/2887 (0.00%).

README setup frame 1: 31.967 ms.

The shipping ELF assigns the 181 s slot. The harness clock starts at construction, so the cutoff is found from the cumulative ISR window durations: frames 2–2888 are confirmed live, 2889–2893 straddle the cutoff and 2894–2912 are confirmed after it. The five uncertain frames peak at 53.142 ms with no spill, so the peak and the zero-spill result hold under either cutoff; the live denominator lies between 2,887 and 2,892.

A display window is 62.5 ms; the effect renders one quadrant ≈ 10,368 px. Every one of the 12 styles holds 16 fps: held-style render sits at 42–53 ms, the single worst frame is 56.122 ms, leaving 6.4 ms of margin in the worst case. The frame is dominated by `mf_feedback_flush` (35–43 ms), whose `feedback_composite` and `feedback_populate` children trade off by style; the `canvas_buffer_wait` scope is the round-up idle to the next display flip, by design (about 1 µs per frame here, since renders fill the window).

Compared with 2026-11-20 steady cost is unchanged: peak 55.879 → 56.122 ms (+0.4%), every style's flush scope within +0.9% (MeltingHi 38.731 → 39.064 ms is the largest), live peaks within ±0.8%. The one material change is setup frame 1: 6.551 → 31.967 ms (+25.4 ms), because frame 1 now runs the full feedback composite and populate (both `x1` in the entry window, where the earlier capture showed `x0.94`, and the `feedback_litscan` scope no longer appears anywhere in the capture). It stays under 62.5 ms and is excluded from the steady peak.

## Phase-by-phase readout

Phase schedule: MeshFeedback steps 12 styles of 241 frames each (`PRESET_FRAMES = 241`, about 15 s); each `Preset: i/12` marker opens a bucket that holds the morph into that style, its dwell and the start of the departure. Style 1 owns frames 2–240 and again from the wrap at frame 2892.

### Entry and setup (window frames 1–16)

```
frame                    43.257 ms  25.95 Mcyc  100%
  feedback_forward        1.676 ms   1.01 Mcyc    4%  x1
  mf_mesh_draw            6.804 ms   4.08 Mcyc   16%  x1
  mf_feedback_flush      34.589 ms  20.75 Mcyc   80%  x1
    feedback_composite   25.366 ms  15.22 Mcyc   59%  x1
    feedback_populate     7.703 ms   4.62 Mcyc   18%  x1
  mf_timeline_step      121.31 us   72.8 kcyc    0%  x1
  mf_apply_params         7.84 us    4.7 kcyc    0%  x1
  canvas_buffer_wait      1.18 us    708 cyc     0%  x1
```

Wall min/avg/max = 31.969/43.256/47.001 ms. Frame 1 (31.967 ms) is the cheapest of the window; render then climbs from 36.8 ms at frame 2 to 47.0 ms by frame 16.

### Held style, worst clean hold (EnergeticFire, window frames 513–528)

```
frame                    51.963 ms  31.18 Mcyc  100%
  feedback_forward        1.144 ms  686.6 kcyc    2%  x1
  mf_mesh_draw            7.696 ms   4.62 Mcyc   15%  x1
  mf_feedback_flush      42.934 ms  25.76 Mcyc   83%  x1
    feedback_composite   33.567 ms  20.14 Mcyc   65%  x1
    feedback_populate     7.790 ms   4.67 Mcyc   15%  x1
  mf_timeline_step      120.62 us   72.4 kcyc    0%  x1
  mf_apply_params         6.40 us    3.8 kcyc    0%  x1
  canvas_buffer_wait      0.98 us    588 cyc     0%  x1
```

Wall min/avg/max = 51.274/51.962/52.458 ms. This style pays both `feedback_composite` (33.6 ms) and a 7.8 ms `feedback_populate`; the render is flat across the window (1.2 ms wall spread). SlowDust and Miasma, the next costliest holds, are within 0.4 ms of its flush cost.

### Window containing the live peak (styles 11 → 12, window frames 2641–2656)

```
frame                    44.849 ms  26.91 Mcyc  100%
  feedback_forward       813.47 us  488.1 kcyc    2%  x1
  mf_mesh_draw            9.356 ms   5.61 Mcyc   21%  x1
  mf_feedback_flush      34.443 ms  20.67 Mcyc   77%  x1
    feedback_composite   33.433 ms  20.06 Mcyc   75%  x1
    feedback_populate    478.26 us  287.0 kcyc    1%  x1
  mf_timeline_step      114.02 us   68.4 kcyc    0%  x1
  mf_apply_params        60.83 us   36.5 kcyc    0%  x1
  canvas_buffer_wait      0.92 us    550 cyc     0%  x1
```

Wall min/avg/max = 42.621/44.849/56.122 ms. This window straddles the TightWormhole → WigglingWormhole advance. The mean is ordinary for a wormhole style (44.8 ms), but frame 2651, the first frame of style 12 (the previous frame was 43.2 ms), reaches 56.122 ms, 11.3 ms above the window mean; the peak is a single-frame spike at the style hand-over, 6.4 ms inside the display window.

### Held style, Wormhole (WigglingWormhole, window frames 2865–2880)

```
frame                    47.859 ms  28.72 Mcyc  100%
  feedback_forward        1.086 ms  651.3 kcyc    2%  x1
  mf_mesh_draw           11.662 ms   7.00 Mcyc   24%  x1
  mf_feedback_flush      34.933 ms  20.96 Mcyc   73%  x1
    feedback_composite   34.451 ms  20.67 Mcyc   72%  x1
    feedback_populate      3.81 us    2.3 kcyc    0%  x1
  mf_timeline_step      114.34 us   68.6 kcyc    0%  x1
  mf_apply_params         8.95 us    5.4 kcyc    0%  x1
  canvas_buffer_wait      0.93 us    557 cyc     0%  x1
```

Wall min/avg/max = 46.768/47.858/49.414 ms. Here `feedback_populate` drops to about zero while `mf_mesh_draw` rises to 11.7 ms (9.4 ms for TightWormhole, against 7.7 ms for EnergeticFire), so the wormhole holds are composite-bound with a heavier mesh pass.

### Per-preset table

Rows are read from each style's clean-hold window among windows wholly inside the show slot, ranked by `mf_feedback_flush` cost. Live peak and spill count use every confirmed live frame the style owns, transitions included, excluding setup frame 1. The fps column is the quantized cadence implied by the worst live render. Wrap back to style 1 is present in the capture (`Preset: 1/12` at frame 2892), and every style has 14 clean windows (15 for SlowFire) of 15–16 holds. The `buckets` view agrees: all 12 styles green, bucket peak render 46.2–56.1 ms, 0 spilled.

| # | Style | Clean windows | Frames | `mf_feedback_flush` ms/f | Render ms/f | Live peak ms | fps | Live spilled |
|--:|---|--:|---|--:|--:|--:|--:|--:|
| 3 | EnergeticFire | 14 | 513–528 | 42.934 | 51.962 | 53.112 | 16 | 0/241 |
| 9 | Miasma | 14 | 2129–2144 | 42.855 | 53.065 | 53.920 | 16 | 0/241 |
| 5 | SlowDust | 14 | 1137–1152 | 42.595 | 51.455 | 52.174 | 16 | 0/241 |
| 4 | Smoke | 14 | 737–752 | 41.797 | 45.402 | 46.162 | 16 | 0/241 |
| 2 | SlowFire | 15 | 257–272 | 41.724 | 47.614 | 48.539 | 16 | 0/241 |
| 6 | WavyTrails | 14 | 1297–1312 | 41.323 | 51.108 | 53.533 | 16 | 0/241 |
| 8 | MeltingLo | 14 | 1809–1824 | 41.239 | 51.458 | 53.293 | 16 | 0/241 |
| 7 | MeltingHi | 14 | 1569–1584 | 39.064 | 44.672 | 48.900 | 16 | 0/241 |
| 1 | ArcingLightning | 14 | 17–32 | 37.549 | 46.936 | 48.462 | 16 | 0/239 |
| 10 | LooseWormhole | 14 | 2369–2384 | 35.256 | 42.620 | 51.141 | 16 | 0/241 |
| 12 | WigglingWormhole | 14 | 2865–2880 | 34.933 | 47.858 | 56.122 | 16 | 0/238 |
| 11 | TightWormhole | 14 | 2513–2528 | 34.778 | 45.010 | 53.143 | 16 | 0/241 |

### Per-pixel figures

The capture carries no complete blend counter for the 10,368-pixel quadrant, so blended px/frame, cyc/blend and scan cycles per blended pixel are not reported for MeshFeedback.

## Column-ISR / DMA marshaling cost

Window frames 2641–2656, over the separate 1,003,877 µs ISR interval.

```
isr_wake        1156.6/frame  min/avg/max 0.468/1.806/12.745 us  cpu 3.33%
isr_pack         144.6/frame  min/avg/max 6.575/7.940/10.285 us  cpu 1.82%
isr_dma_submit   144.6/frame  min/avg/max 0.773/0.930/0.986 us   cpu 0.21%
```

- Submit is about 0.93 µs per call against 7.94 µs for pack, so packing a column costs eight times the DMA submit.
- Submission only starts the asynchronous SPI transfer; the 600-byte strobed column has a 230 µs wire-transfer budget at 24 MHz, which runs after the ISR returns.
- The inclusive `isr_wake` share is 3.33%, leaving about 60.4 ms of each 62.5 ms display window for rendering. The worst frame of 56.122 ms already fits with 4.3 ms to spare, so no style needs a speedup to hold 16 fps, but the margin on the worst frame is thin. Pack and submit run nested inside wake and are not added to it. DMA-completion and other interrupts are not measured.

## Summary ranking

1. `mf_feedback_flush` — 83% of the frame, 42.9 ms in the worst hold (34.4 ms in the peak window): composite plus populate of the feedback buffer.
2. `feedback_composite` — 65% of the frame, 33.6 ms in the worst hold, the dominant child of the flush in every style.
3. `mf_mesh_draw` — 21% of the frame, 9.4 ms in the peak window, rising to 11.7 ms in WigglingWormhole.

No WASM/native comparison is recorded for MeshFeedback in the perf ledger.

## Caveats

- All scopes absorb ISR time (CYCCNT free-runs); ISR share is 3.3% in the peak window.
- `filter_blend` parents under whichever scope first enters it; its subtree is hidden in windows where that parent had 0 calls, and its calls approximate blended pixels. This capture's tree carries no `filter_blend` row.
- Selective-O3: the image uses the shipping regions, which include `core/render/scan/mesh.h`, `face_raster.h` and the filter-pipeline kernels that the mesh draw and feedback flush cross.
- No dwell-compression knobs were used: the 12 styles run at authored timing, and the 181 s capture equals the show slot, so per-frame cost is unaffected.
- Captured on board COM4 from a clean detached checkout of `0728acc4d` (no uncommitted state); the 2026-11-20 report was captured on COM4 at `6cca5fb7`.

## Harness

`targets/Profile/Profile.ino` + `HS_PROFILE_TARGET=MeshFeedback`, `HS_PROFILE_WINDOW=16`; `just profile MeshFeedback` = build + flash + capture.
