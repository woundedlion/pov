# DreamBalls on-device profile — Teensy 4.0, segmented mode (2026-12-13, **selective -O3**)

Point-in-time snapshot (regenerate with `just profile DreamBalls`).
Raw capture: `build/prof/dreamballs_ship.log` (captured 2026-12-13 11:40, America/Los_Angeles). Supersedes the 2026-11-20 DreamBalls report.

## Setup

| | |
|---|---|
| Hardware | Teensy 4.0 on COM4 @ 600 MHz, POV segmented mode, flywheel + DMA ISRs live |
| Image | `profile` env: shipping selective `-O3` regions on the `-Os` base, newlib-nano; the hot path crosses the shared Plot raster, column-walk and filter-pipeline kernels |
| Driver | `POVSegmented<288, 4, 480>`, board = segment 0 master, synchronized |
| Effect | DreamBalls 288×144, single-entry playlist, tip `0728acc4d21424e092f9392a985ff1326277f905` (clean detached checkout) |
| Method | `HS_PROFILE` cycle scopes, window = 16 frames, 200 s capture (one full 10-preset cycle plus the wrap) |
| Reproduce | `just profile DreamBalls` (`HS_TEENSY_PORT=COM4 HS_PROFILE_TREE=<checkout> bash tools/profile_one.sh DreamBalls profile 200 16`) |

Compiler `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `d740c5efc3324a2ce3bc1e76e98be45420489c8e951a59b84783fc9a70eda8ea`. Profile ELF SHA-256 `e66305f4c86d434cae1a2d190e0ad85c84d90b8faf7cd5498ae884c396a1b5e4`; shipping Phantasm ELF SHA-256 `657265a47eb24fba8dcb23b76fe9489ec541e98434a15ed429758f196cec059f`.

Profile image size: `FLASH: code:155456, data:189720, headers:9128` / `RAM1: variables:314176, code:36824, padding:28712, free:144576` / `RAM2: variables:520064, free:4224`.

Shipping Phantasm image size: `FLASH: code:1313224, data:447164, headers:9068` / `RAM1: variables:313760, code:172952, padding:23656, free:13920` / `RAM2: variables:520064, free:4224`.

Exactness cross-check: window frames 2769–2784 root counter cyc ÷ 600 MHz is 772,128.0 µs (463,276,804 cyc) against a measured wall sum of 772,127 µs, within **1.3 ppm** (`tools/parse_profile.py ... validate`: VALID, all checks pass; across all 201 windows the delta runs −9.3 to +12.6 ppm).

## Frame cadence

**Pass aggregate** (`parse_profile.py ... windows` footer): `db_timeline_step` worst clean-hold window 47.987 ms/f (preset 9, frames 2769–2784), peak frame render 50.74 ms (frames 2753–2768), spilled 0/3216 frames over the whole capture. Restricted to the 200 s show slot: **peak steady render 50.738 ms** at frame 2765 (preset 9), **0/3,188 confirmed live frames spilled** past 62.5 ms, setup frame 1 render 48.002 ms, live render mean 27.971 ms.

README cells: peak 🟢 50.738 (10), spilled 🟢 0/3188 (0.00%).

README setup frame 1: 48.002 ms.

The shipping ELF assigns the 200 s slot. The harness clock starts at construction, so the cutoff is found from the cumulative ISR window durations: frames 2–3189 are confirmed live, 3190–3200 straddle the cutoff and 3201–3216 are confirmed after it. The 11 uncertain frames peak at 33.930 ms with no spill, so the peak and the zero-spill result hold under either cutoff; the live denominator lies between 3,188 and 3,199.

A display window is 62.5 ms; the effect renders one quadrant ≈ 10,368 px. All 10 presets hold 16 fps. Held-preset render ranges from 16.8 ms (preset 5) to 48.3 ms (preset 9); the worst frame of the pass, 50.738 ms, leaves 11.8 ms inside the window. The `canvas_buffer_wait` scope is the round-up idle to the next display flip, by design (about 0.5 µs per frame here, since renders fill the window).

Compared with 2026-11-20 nothing regressed: peak 51.441 → 50.738 ms (−1.4%), setup frame 1 51.219 → 48.002 ms (−6.3%), live render mean 28.275 → 27.971 ms (−1.1%), and every preset's clean-hold `db_timeline_step` fell by 0.1–0.9% (preset 9: 48.250 → 47.987 ms) with live peaks 0.0–1.4% lower. The capture also moved to a new tip (`6cca5fb7` → `0728acc4d`).

## Phase-by-phase readout

Phase schedule: DreamBalls steps 10 presets of 320 frames each (20 s at 16 fps); each `Preset: i/10` marker opens a bucket that holds the morph into that preset, its dwell and the start of the departure. Preset 1 owns frames 2–319 and again from the wrap at frame 3200; the preset 10 bucket is cut by the show slot at 310 live frames.

### Entry and setup (window frames 1–16)

```
frame                    38.325 ms  22.99 Mcyc  100%
  pov_preserve_half      137.19 us   82.3 kcyc    0%  x0.938
  db_timeline_step       38.045 ms  22.83 Mcyc   99%
    db_draw              37.965 ms  22.78 Mcyc   99%
      db_draw_scene      37.961 ms  22.78 Mcyc   99%
        db_mesh_plot     37.375 ms  22.43 Mcyc   98%  x18  2080 us
        db_displace      477.14 us  286.3 kcyc    1%  x18  26.5 us
  canvas_clear           97.78 us   58.7 kcyc    0%
  canvas_buffer_wait      0.57 us    341 cyc     0%
```

Wall min/avg/max = 35.837/38.324/48.003 ms. Frame 1 (48.002 ms) is the setup spike; preset 1 draws 18 plots per frame (`x18`), against 6 for preset 9 and 4 for preset 5 in their holds.

### Window containing the live peak (preset 9, window frames 2753–2768)

```
frame                    47.203 ms  28.32 Mcyc  100%
  pov_preserve_half      142.68 us   85.6 kcyc    0%
  db_timeline_step       46.935 ms  28.16 Mcyc   99%
    db_draw              46.812 ms  28.09 Mcyc   99%
      db_draw_scene      46.810 ms  28.09 Mcyc   99%
        db_mesh_plot     45.389 ms  27.23 Mcyc   96%  x6  7560 us
        db_displace       1.146 ms  687.5 kcyc    2%  x6  191 us
  canvas_clear           88.01 us   52.8 kcyc    0%
  canvas_buffer_wait      0.48 us    286 cyc     0%
```

Wall min/avg/max = 42.376/47.202/50.738 ms. Preset 9 draws only 6 plots per frame but at 7.56 ms each, so it costs more than preset 1's 18 cheaper plots. The window's frame render varies by 8.4 ms between its cheapest and worst frames, with the worst (frame 2765) reaching 50.738 ms.

### Worst clean hold (preset 9, window frames 2769–2784)

```
frame                    48.258 ms  28.95 Mcyc  100%
  pov_preserve_half      141.45 us   84.9 kcyc    0%
  db_timeline_step       47.987 ms  28.79 Mcyc   99%
    db_draw              47.852 ms  28.71 Mcyc   99%
      db_draw_scene      47.850 ms  28.71 Mcyc   99%
        db_mesh_plot     46.413 ms  27.85 Mcyc   96%  x6  7740 us
        db_displace       1.148 ms  688.8 kcyc    2%  x6  191 us
  canvas_clear           89.86 us   53.9 kcyc    0%
  canvas_buffer_wait      0.24 us    144 cyc     0%
```

Wall min/avg/max = 45.851/48.257/50.415 ms. The steady cost of the heaviest preset: `db_mesh_plot` is 96% of the frame and the displace pass 2%; the hold is 14.2 ms inside the display window.

### Cheapest hold (preset 5, window frames 1473–1488)

```
frame                    16.845 ms  10.11 Mcyc  100%
  pov_preserve_half      144.75 us   86.8 kcyc    1%
  db_timeline_step       16.571 ms   9.94 Mcyc   98%
    db_draw              16.452 ms   9.87 Mcyc   98%
      db_draw_scene      16.450 ms   9.87 Mcyc   98%
        db_mesh_plot     16.035 ms   9.62 Mcyc   95%  x4  4010 us
        db_displace      267.59 us  160.6 kcyc    2%  x4  66.9 us
  canvas_clear           87.19 us   52.3 kcyc    1%
  canvas_buffer_wait      0.52 us    315 cyc     0%
```

Wall min/avg/max = 15.956/16.844/18.233 ms. Four plots per frame at about 4.0 ms each: one third the cost of preset 9.

### Per-preset table

Rows are read from each preset's clean-hold window among windows wholly inside the show slot (modal `db_timeline_step` call count, no straddling windows), ranked by `db_timeline_step` cost. Live peak and spill count use every confirmed live frame the preset owns, transitions included, excluding setup frame 1. The fps column is the quantized cadence implied by the worst live render. Wrap back to preset 1 is present in the capture (`Preset: 1/10` at frame 3200). The `buckets` view agrees: all 10 presets green, bucket peak render 18.2–50.7 ms, 0 spilled (its frame counts cover the whole capture rather than the slot).

| # | Clean windows | Frames | `db_timeline_step` ms/f | Render ms/f | Live peak ms | fps | Live spilled |
|--:|--:|---|--:|--:|--:|--:|--:|
| 9 | 19 | 2769–2784 | 47.987 | 48.258 | 50.738 | 16 | 0/320 |
| 1 | 18 | 209–224 | 44.225 | 44.496 | 47.219 | 16 | 0/318 |
| 10 | 19 | 3089–3104 | 35.713 | 35.985 | 39.468 | 16 | 0/310 |
| 8 | 19 | 2417–2432 | 35.281 | 35.553 | 37.959 | 16 | 0/320 |
| 4 | 19 | 1137–1152 | 27.501 | 27.774 | 31.358 | 16 | 0/320 |
| 3 | 19 | 849–864 | 25.730 | 26.000 | 28.507 | 16 | 0/320 |
| 2 | 19 | 353–368 | 24.773 | 25.045 | 27.981 | 16 | 0/320 |
| 7 | 19 | 1953–1968 | 23.361 | 23.636 | 25.250 | 16 | 0/320 |
| 6 | 19 | 1633–1648 | 17.227 | 17.494 | 19.930 | 16 | 0/320 |
| 5 | 19 | 1473–1488 | 16.571 | 16.844 | 18.233 | 16 | 0/320 |

### Per-pixel figures

The capture carries no complete blend counter for the 10,368-pixel quadrant, so blended px/frame, cyc/blend and scan cycles per blended pixel are not reported for DreamBalls.

## Column-ISR / DMA marshaling cost

Window frames 2753–2768, over the separate 998,256 µs ISR interval.

```
isr_wake        1150.1/frame  min/avg/max 0.493/1.603/19.005 us  cpu 2.95%
isr_pack         143.8/frame  min/avg/max 5.065/6.386/9.643 us   cpu 1.47%
isr_dma_submit   143.8/frame  min/avg/max 0.746/0.943/5.473 us   cpu 0.21%
```

- Submit is about 0.94 µs per call against 6.39 µs for pack, so packing a column costs seven times the DMA submit.
- Submission only starts the asynchronous SPI transfer; the 600-byte strobed column has a 230 µs wire-transfer budget at 24 MHz, which runs after the ISR returns.
- The inclusive `isr_wake` share is 2.95%, leaving about 60.7 ms of each 62.5 ms display window for rendering. The worst frame of 50.738 ms is 1.2x under that budget, so no preset needs a speedup to hold 16 fps. Pack and submit run nested inside wake and are not added to it. DMA-completion and other interrupts are not measured.

## Summary ranking

1. `db_mesh_plot` — 96% of the frame, 45.4 ms in the peak window: the per-ball Plot raster (6 plots per frame at 7.56 ms each in preset 9).
2. `db_displace` — 2% of the frame, 1.15 ms in the peak window, scaling with plot count.
3. `pov_preserve_half` — 0.3% of the frame, 0.143 ms in the peak window.

No WASM/native comparison is recorded for DreamBalls in the perf ledger.

## Caveats

- All scopes absorb ISR time (CYCCNT free-runs); ISR share is 3.0% in the peak window.
- `filter_blend` parents under whichever scope first enters it; its subtree is hidden in windows where that parent had 0 calls, and its calls approximate blended pixels. This capture's tree carries no `filter_blend` row.
- Selective-O3: the image uses the shipping regions, which include the shared Plot raster, column-walk and filter-pipeline kernels that `db_mesh_plot` crosses.
- No dwell-compression knobs were used: the 10 presets run at authored timing and the 200 s capture equals the show slot, so per-frame cost is unaffected.
- Captured on board COM4 from a clean detached checkout of `0728acc4d` (no uncommitted state); the 2026-11-20 report was captured on COM4 at `6cca5fb7`.

## Harness

`targets/Profile/Profile.ino` + `HS_PROFILE_TARGET=DreamBalls`, `HS_PROFILE_WINDOW=16`; `just profile DreamBalls` = build + flash + capture.
