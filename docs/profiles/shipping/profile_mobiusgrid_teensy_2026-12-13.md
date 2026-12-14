# MobiusGrid on-device profile — Teensy 4.0, segmented mode (2026-12-13, **selective -O3**)

Point-in-time snapshot (regenerate with `just profile MobiusGrid`).
Raw capture: `build/prof/mobiusgrid_ship.log` (mtime 2026-12-13 11:44 local; the sweep worktree is temporary, so the log and its provenance, build and envdump siblings are copied to `build/sweep/logs_laneB/`). Replaces `profile_mobiusgrid_teensy_2026-11-20.md`.

## Setup

| | |
|---|---|
| Hardware | Teensy 4.0 @ 600 MHz on COM4, POV segmented mode, flywheel + DMA ISRs live |
| Image | `profile` env: Phantasm shipping flags + `-D HS_PROFILE_ENABLE`, `-Os` base with the landed `HS_O3` regions; this effect's hot path crosses `core/render/scan/shader.h` and the pullback runtime/palette kernels |
| Driver | `POVSegmented<288, 4, 480>`, board = segment 0 master |
| Effect | MobiusGrid 288×144, single-entry playlist, tip `0728acc4d` (provenance `source_sha=0728acc4d21424e092f9392a985ff1326277f905`) |
| Method | `HS_PROFILE` cycle scopes, window = 16 frames, 108 s capture of the 105 s show slot (`profile_sweep.sh g2_ship`); one 2-preset cycle plus the wrap |
| Reproduce | `just profile MobiusGrid` (sweep form: `HS_TEENSY_PORT=COM4 bash tools/profile_one.sh MobiusGrid profile 108 16`) |

Image size (profile): `FLASH: code:106872, data:152792, headers:8624` / `RAM1: variables:314144, code:28712, padding:4056, free:177376` / `RAM2: variables:520064, free:4224`. Shipping Phantasm image: `FLASH: code:1313224, data:447164, headers:9068` / `RAM1: variables:313760, code:172952, padding:23656, free:13920` / `RAM2: variables:520064, free:4224`. Profile ELF SHA-256 `fc9938f56c5274f510ccc90f338300818a40a74c3c5028e6e42286f8c769b5c4`; shipping ELF `657265a47eb24fba8dcb23b76fe9489ec541e98434a15ed429758f196cec059f`.

Exactness cross-check: window frames 689–704 root counter cyc ÷ 600 MHz matches the measured wall sum within **0.5 ppm** (`tools/parse_profile.py ... validate`: all checks pass, including the cycle wrap and 2/2 presets visited).

## Frame cadence

**Pass aggregate** (`parse_profile.py ... windows` footer, whole 1,696-frame capture): `fx_shader_draw` avg 27.50 ms/f (mean of window means), worst window 28.97 ms/f (frames 689–704), peak frame render 55.24 ms (frames 1–16, which is setup frame 1), spilled 0/1696 frames (0.00%).

**Show slot (105 s = 840 revolutions).** The harness clocks elapsed time from its initial ISR snapshot, and each window's ISR interval includes foreground waits and USB output. Windows ending inside 105 s are live; in the window crossing 105 s, a frame is live when its latest possible end is inside the slot. Frames 1–1667 are confirmed live (1,666 after excluding setup frame 1); frames 1668–1680 are uncertain (largest render 30.752 ms, 0 over budget); 16 frames follow the boundary. **Peak steady render 33.112 ms** at frame 700 (the `mobius-grid` → `mobius-grid-2` morph). **0/1666 steady frames spilled** over 62.5 ms. Setup frame 1 took 55.243 ms. Live render averaged 29.631 ms. Peak and spill count hold under either boundary cutoff.

A display window is 62.5 ms; the effect renders one quadrant ≈ 10,368 px (not `needs_full_frame()`). Every frame renders in 27–33 ms, inside one display window (16 fps) with at least 29 ms of margin. The `canvas_buffer_wait` scope is the round-up idle to the next display flip, by design.

Against the 2026-11-20 report (source `6cca5fb7f`): peak steady 34.612 → 33.112 ms (−4.3%), setup frame 1 59.131 → 55.243 ms (−6.6%), live render average 31.497 → 29.631 ms (−5.9%), worst window mean 32.634 → 31.204 ms (−4.4%), `fx_shader_draw` in that window 30.153 → 28.970 ms/f (−3.9%), `palette_cycle_step` 1.139 → 0.988 ms/f. `MobiusGrid.h` changed in between (`1d63c736a` runtime palette-cycle-speed multiplier, `a3eb8b736` style); no regression anywhere.

README cells: peak 🟢 33.112 (2), spilled 🟢 0/1666 (0.00%).

README setup frame 1: 55.243 ms.

## Phase-by-phase readout

Phase schedule: two presets, `mobius-grid` (1) and `mobius-grid-2` (2), each with `PRESET_DWELL_FRAMES = 600` and a 480-frame `Segue::Preset::Lerp` departure. `Preset: 2/2` is logged at frame 600 (adoption at the start of the Lerp); `Preset: 1/2` is logged at frame 1679, completing the cycle (it falls inside the uncertain boundary frames, after the show slot).

### Entry and setup (window frames 1–16)

```
frame                       30.72 ms 18.43 Mcyc  100%
  pov_preserve_half        133.94 us   80.4 kcyc    0%
  fx_shader_draw            28.60 ms 17.16 Mcyc   93%
    fx_prepare_column      577.38 us  346.4 kcyc    2%  x144  4.0 us/call
  fx_palette_base_bake     126.56 us   75.9 kcyc    0%
  fx_prepare_frame         425.44 us  255.3 kcyc    1%
  fx_advance                 1.02 ms  611.0 kcyc    3%
    palette_cycle_step     978.19 us  586.9 kcyc    3%
  fx_timeline_step          87.56 us   52.6 kcyc    0%
  canvas_clear              99.69 us   59.8 kcyc    0%
  canvas_buffer_wait         1.69 us   1.0 kcyc    0%
```

Wall min/avg/max = 27.687/30.715/55.244 ms — only frame 1 (55.244 ms) is setup; the rest of the window already sits at the 29 ms steady level.

### Held preset 1 (window frames 577–592, worst preset-1 clean hold)

```
frame                       30.40 ms 18.24 Mcyc  100%
  pov_preserve_half        142.50 us   85.5 kcyc    0%
  fx_shader_draw            28.29 ms 16.98 Mcyc   93%
    fx_prepare_column      625.12 us  375.1 kcyc    2%  x144  4.3 us/call
  fx_palette_base_bake     127.88 us   76.7 kcyc    0%
  fx_prepare_frame         452.56 us  271.6 kcyc    1%
  fx_advance                 1.00 ms  602.2 kcyc    3%
    palette_cycle_step     965.00 us  579.0 kcyc    3%
  fx_timeline_step          83.94 us   50.4 kcyc    0%
  canvas_clear              90.75 us   54.5 kcyc    0%
  canvas_buffer_wait         1.81 us   1.1 kcyc    0%
```

Wall min/avg/max = 28.259/30.400/32.123 ms — the steady single-preset cost; `fx_shader_draw` is 93% and palette cycling 3%.

### Morph into preset 2 and the live peak (window frames 689–704)

```
frame                       31.20 ms 18.72 Mcyc  100%
  pov_preserve_half        141.25 us   84.8 kcyc    0%
  fx_shader_draw            28.97 ms 17.38 Mcyc   93%
    fx_prepare_column        1.03 ms  615.7 kcyc    3%  x144  7.1 us/call
  fx_palette_base_bake     145.06 us   87.1 kcyc    0%
  fx_prepare_frame         450.31 us  270.2 kcyc    1%
  fx_advance                 1.03 ms  618.6 kcyc    3%
    palette_cycle_step     987.88 us  592.7 kcyc    3%
  fx_timeline_step         164.31 us   98.6 kcyc    1%
  canvas_clear              90.38 us   54.3 kcyc    0%
  canvas_buffer_wait         1.75 us   1.1 kcyc    0%
```

Wall min/avg/max = 29.748/31.205/33.113 ms — the Lerp regime (frames 600–1079). It is the costliest window of the capture (the worst `fx_shader_draw` mean and the live peak frame 700, 33.112 ms): `fx_prepare_column` doubles from about 4.3 to 7.1 µs per column and `fx_timeline_step` doubles, consistent with blending two parameter sets. The window costs about 0.8 ms/f over the preset-1 hold and 1.9 ms/f over the final hold.

### Final complete in-show window, preset 2 hold (window frames 1649–1664)

```
frame                       29.26 ms 17.55 Mcyc  100%
  pov_preserve_half        141.81 us   85.1 kcyc    0%
  fx_shader_draw            27.15 ms 16.29 Mcyc   93%
    fx_prepare_column      608.88 us  365.3 kcyc    2%  x144  4.2 us/call
  fx_palette_base_bake     133.75 us   80.3 kcyc    0%
  fx_prepare_frame         440.00 us  264.0 kcyc    2%
  fx_advance                 1.00 ms  601.5 kcyc    3%
    palette_cycle_step     969.50 us  581.7 kcyc    3%
  fx_timeline_step          85.94 us   51.6 kcyc    0%
  canvas_clear              90.06 us   54.1 kcyc    0%
  canvas_buffer_wait         1.75 us   1.1 kcyc    0%
```

Wall min/avg/max = 27.688/29.256/30.706 ms — the lightest held regime; preset 2 holds about 1.1 ms/f cheaper than preset 1 once the morph is over.

### Per-preset table

The per-preset table is read from each preset's best clean-hold window (`parse_profile.py ... presets`); the steady peak and spilled columns count every steady frame inside the 105 s show slot attributed to the preset (preset 1: frames 2–599, preset 2: frames 600–1667, which includes its incoming Lerp). Preset 2 has 67 hold windows (66 clean), preset 1 has 39 (37 clean). The cycle wraps back to preset 1 (`Preset: 1/2` at frame 1679), confirmed by `validate`. `parse_profile.py ... buckets` (whole capture, setup frame included) reports both presets green: preset 1 0/617 spilled, preset 2 0/1079.

| # | name | V/E/F/I | blended px/f | `fx_shader_draw` ms | render ms | fps | steady peak ms | steady spilled |
|---|---|---|--:|--:|--:|--:|--:|--:|
| 2 | `mobius-grid-2` | — | — | 28.97 | 31.20 | 16 | 33.112 | 0/1068 |
| 1 | `mobius-grid` | — | — | 28.29 | 30.40 | 16 | 32.241 | 0/598 |

### Per-pixel figures

The effect has no blended-pixel counter (the shader path writes the 10,368-pixel quadrant directly), so blended px/frame, cyc/blend and scan cycles per blended pixel are not reported.

## Column-ISR / DMA marshaling cost

Window frames 689–704 (peak window), over the separate 1,000,163 µs ISR interval; per-frame call counts, per-call min/avg/max, CPU share.

```
isr_wake        1152.3/frame  min/avg/max 0.585/1.756/22.511 us  cpu 3.23%
isr_pack         144.0/frame  min/avg/max 6.380/7.320/15.001 us  cpu 1.68%
isr_dma_submit   144.0/frame  min/avg/max 0.718/0.940/7.763 us   cpu 0.21%
```

- Pack costs about 7.3 µs per call against 0.9 µs for submit.
- Submit only starts the asynchronous SPI transfer; the 600-byte strobed column has a 230 µs wire budget at 24 MHz.
- The inclusive `isr_wake` share of 3.23% leaves about 60.5 ms of every 62.5 ms display window for rendering; the 33.1 ms peak frame needs no speedup in either preset. Pack and submit run nested inside wake and are not added to it. DMA-completion and other interrupts are not measured.

## Summary ranking

1. `fx_shader_draw` — 93% of the frame, 28.97 ms in the peak window (27.15–28.60 ms elsewhere): the per-pixel shader raster.
2. `fx_advance` / `palette_cycle_step` — 3.3% (1.03 ms; palette cycling is 3.2% of the frame at 0.99 ms).
3. `fx_prepare_column` — 3% (1.03 ms) during the Lerp, 2% (about 0.6 ms) in holds.
4. `fx_prepare_frame` — 1.4% (0.45 ms).

No WASM/native comparison for this effect is in the perf ledger.

## Caveats

- All scopes absorb ISR time (CYCCNT free-runs).
- `filter_blend` parents under whichever scope first enters it and is hidden where that parent had 0 calls; this effect records no `filter_blend` row.
- Selective O3: the image carries the landed `HS_O3` regions; `core/render/scan/shader.h` and the pullback runtime/palette kernels sit on this effect's path.
- No dwell-compression knobs were used (default epoch; the 600-frame dwell is the authored one).
- Board COM4, from a clean detached checkout `C:/work/temp/Holosphere-sweep-20261213` at `0728acc4d`; no uncommitted working-tree state. Parallel sweep, so the other bench board (COM3) was running a different effect group at the same time.
- Steady peak and spill use a conservative show-slot boundary (frames of uncertain membership excluded); the 2026-11-20 report used a slightly more generous cutoff, which does not move any ranked figure here (1,666 in both).

## Harness

`targets/Profile/Profile.ino` + `HS_PROFILE_TARGET=MobiusGrid`, `HS_PROFILE_WINDOW=16`; `just profile MobiusGrid` = build + flash + capture.
