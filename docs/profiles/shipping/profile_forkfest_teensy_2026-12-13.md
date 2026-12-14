# ForkFest on-device profile — Teensy 4.0, segmented mode (2026-12-13, **selective -O3**)

Point-in-time snapshot (regenerate with `just profile ForkFest`).
Raw capture: `build/prof/forkfest_ship.log` (mtime 2026-12-13 12:06 local; the sweep worktree is temporary, so the log and its provenance, build and envdump siblings are copied to `build/sweep/logs_laneB/`). Replaces `profile_forkfest_teensy_2026-12-09.md`, whose 9-preset cycle no longer exists (see Method).

## Setup

| | |
|---|---|
| Hardware | Teensy 4.0 @ 600 MHz on COM4, POV segmented mode, flywheel + DMA ISRs live |
| Image | `profile` env: Phantasm shipping flags + `-D HS_PROFILE_ENABLE`, `-Os` base with the landed `HS_O3` regions; this effect's hot path crosses the Scan column-walk region (`scan_region_body<..., true, false>` pinned in ITCM) with `BranchForest`, `Polyline::get_horizontal_intervals` and `BranchGrowth` in cached FLASH |
| Driver | `POVSegmented<288, 4, 480>`, board = segment 0 master |
| Effect | ForkFest 288×144, single-entry playlist, tip `0728acc4d` (provenance `source_sha=0728acc4d21424e092f9392a985ff1326277f905`); one preset, `storm` |
| Method | `HS_PROFILE` cycle scopes, window = 16 frames, 381 s capture with `-D HS_PROFILE_EPOCH_REVS=3200` (400 s epoch, never crossed) from `profile_sweep.sh g2_ship`, which still carries the 378 s length of the retired 9-preset cycle; the playlist slot is 60 s (`show(ForkFest, 60)`) |
| Reproduce | `just profile ForkFest` (sweep form: `HS_TEENSY_PORT=COM4 bash tools/profile_one.sh ForkFest profile 381 16 -D HS_PROFILE_EPOCH_REVS=3200`) |

Image size (profile): `FLASH: code:244776, data:158172, headers:8700` / `RAM1: variables:313952, code:41208, padding:24328, free:144800` / `RAM2: variables:520064, free:4224`. Shipping Phantasm image: `FLASH: code:1313224, data:447164, headers:9068` / `RAM1: variables:313760, code:172952, padding:23656, free:13920` / `RAM2: variables:520064, free:4224`. Profile ELF SHA-256 `56928cefeef4ae7438756816bee1b0cc72854c6051fad1911da4db11f297d2b0`; shipping ELF `657265a47eb24fba8dcb23b76fe9489ec541e98434a15ed429758f196cec059f`.

Exactness cross-check: window frames 2737–2752 root counter cyc ÷ 600 MHz matches the measured wall sum within **0.8 ppm** (`tools/parse_profile.py ... validate`: header, window names, monotonic frames and the 5 ppm check pass; the parser reports "no preset markers - non-cycling capture").

**No `Preset:` marker, and no per-preset table.** `profile_one.sh`'s verify rejected this capture twice with "NO 'Preset:' MARKER — stale build?". That is a harness false alarm, not a stale image: tip `0728acc4d` ("phantasm: open with ForkFest and shorten Knotwork dwells") reduced `PRESET_IDS` and `PRESETS` in `effects/ForkFest.h` to a single entry (`STORM_PARAMS`, `Segue::Preset::Snap{}`), and `ChoreographedEffect::step_choreography` returns immediately when `preset_count_of() == 1`, so `log_preset()` never runs. The capture is genuine: provenance `source_sha=0728acc4d`, every window is named `ForkFest [288x144]`, frames are monotonic from 1 with no epoch reset, and the `ff_advance` / `ff_render` scopes are present. The 2026-12-09 report's 9-preset cycle (storm, relay, tendrils, cesaro, meander, vicsek, romanesco, lichtenberg, mycelium; 672 frames each, 6,048-frame cycle) no longer exists, so ForkFest is now a steady (non-cycling) effect and this report carries no per-preset table.

## Frame cadence

**Pass aggregate** (`parse_profile.py ... windows` footer, whole 6,064-frame capture): `ff_advance` avg 14.91 ms/f (mean of window means; `ff_render` averages 12.51 ms/f), worst window 20.94 ms/f (frames 2737–2752), peak frame render 56.64 ms (frames 5601–5616), spilled 0/6064 frames (0.00%).

**Show slot (60 s = 480 revolutions, `show(ForkFest, 60)`).** The harness clocks elapsed time from its initial ISR snapshot, and each window's ISR interval includes foreground waits and USB output. Windows ending inside 60 s are live; in the window crossing 60 s, a frame is live when its latest possible end is inside the slot. Frames 1–947 are confirmed live (946 after excluding setup frame 1); frames 948–960 are uncertain (largest render 42.292 ms, 0 over budget). **Peak steady render 45.168 ms** at frame 871. **0/946 steady frames spilled** over 62.5 ms. Setup frame 1 took 1.504 ms. Live render averaged 27.032 ms. Peak and spill count hold under either boundary cutoff.

**Whole 378 s capture** (frames 1–6036 confirmed within 378 s, 6,035 steady): peak steady render **56.638 ms** at frame 5616 (two adjacent windows, frames 5601–5632, hold the only frames above 53 ms; four frames exceed 50 ms and eighteen exceed 45 ms in 6,035), **0/6035 spilled**, live render average 27.720 ms, p99 41.8 ms. Mean window cost is flat across the capture (27.1 ms in the first 960 frames, 27.6–28.2 ms in every later 960-frame block), so the 60 s slot is representative of the average but draws fewer of the rare heavy frames (the 60 s peak 45.2 ms vs 56.6 ms over 378 s). A show shown for 60 s sees the first number; a longer slot should expect the second.

A display window is 62.5 ms; the effect renders one quadrant ≈ 10,368 px (not `needs_full_frame()`). Steady frames render up to 57 ms, inside one display window with 5.9 ms of margin at the worst capture frame and 17.3 ms at the worst in-slot frame. The `canvas_buffer_wait` scope is the round-up idle to the next display flip, by design.

Against the 2026-12-09 report: not like-for-like, since that report's `storm` row was a 672-frame slice of a 9-preset cycle (best clean window 5873–5888, taken at the cycle wrap: `ff_advance` 14.42 ms/f, `ff_render` 35.59 ms/f, live peak 48.38 ms, 0/648 spilled) and its capture-wide peak was 54.025 ms in `relay`. Storm alone now averages `ff_advance` 14.91 ms/f (+3%) and `ff_render` 12.51 ms/f (about a third of the old 35.59 ms/f); its worst window mean is 37.68 ms (frames 2129–2144). `95436b2b5` ("scan: preserve subframe branch growth and reuse scan work") landed between the two captures, but the old figure came from a wrap-point window, so the drop is not attributed to one change. The setup frame is unchanged (1.504 vs 1.491 ms). The capture-wide peak rose 54.025 → 56.638 ms (+4.8%) but belongs to a different workload (Storm only, no cycle).

README cells: peak 🟢 45.168, spilled 🟢 0/946 (0.00%).

README setup frame 1: 1.504 ms.

## Phase-by-phase readout

Phase schedule: single entry, single preset (`storm`: RELAY growth, BIPOLAR roots, 16 seeds, depth 9, SCAN stroke); no preset advance and no segue. Cost is stochastic growth content, not a schedule: window means after the opening ramp wander between 18.5 and 37.7 ms/f with `ff_advance` 5–21 ms/f and `ff_render` 8–19 ms/f.

### Entry and setup (window frames 1–16)

```
frame                        4.10 ms  2.46 Mcyc  100%
  pov_preserve_half        136.19 us   81.7 kcyc    3%
  ff_render                  2.47 ms  1.48 Mcyc   60%
  ff_advance                 1.33 ms 796.7 kcyc   32%
  canvas_clear             100.50 us   60.3 kcyc    2%
  canvas_buffer_wait         2.56 us    1.6 kcyc    0%
```

Wall min/avg/max = 1.317/4.095/7.383 ms — frame 1 (1.504 ms) is setup; the effect then ramps within the first seconds as branch lineages accumulate (window 17–32 already averages 5.5 ms/f in `ff_advance`).

### Window containing the live peak in the 60 s slot (window frames 865–880)

```
frame                       35.73 ms 21.44 Mcyc  100%
  pov_preserve_half        137.38 us   82.5 kcyc    0%
  ff_render                 15.86 ms  9.52 Mcyc   44%
  ff_advance                19.58 ms 11.75 Mcyc   55%
  canvas_clear              92.69 us   55.6 kcyc    0%
  canvas_buffer_wait         2.56 us    1.6 kcyc    0%
```

Wall min/avg/max = 28.857/35.733/45.170 ms — the worst frame of the slot (871, 45.168 ms) with branch advancement (55%) heavier than rendering (44%).

### Worst window mean (window frames 2129–2144)

```
frame                       37.68 ms 22.61 Mcyc  100%
  pov_preserve_half        136.00 us   81.6 kcyc    0%
  ff_render                 18.61 ms 11.16 Mcyc   49%
  ff_advance                18.77 ms 11.26 Mcyc   50%
  canvas_clear              96.00 us   57.6 kcyc    0%
  canvas_buffer_wait         2.62 us    1.6 kcyc    0%
```

Wall min/avg/max = 24.747/37.678/44.843 ms — the densest sustained window of the capture; a roughly even split between `ff_render` and `ff_advance`.

### Whole-capture peak window (window frames 5601–5616)

```
frame                       33.42 ms 20.05 Mcyc  100%
  pov_preserve_half        137.88 us   82.8 kcyc    0%
  ff_render                 17.19 ms 10.32 Mcyc   51%
  ff_advance                15.93 ms  9.56 Mcyc   48%
  canvas_clear              94.81 us   56.9 kcyc    0%
  canvas_buffer_wait         2.44 us    1.5 kcyc    0%
```

Wall min/avg/max = 19.624/33.422/56.640 ms — the window mean is ordinary; one outlier frame (5616, 56.638 ms) sets the peak and the next window (5617–5632) holds the second heaviest (53.93 ms). No window mean in the capture exceeds 37.7 ms, so the outliers are single-frame spikes, not a sustained regime.

### Final window (window frames 6049–6064)

```
frame                       26.01 ms 15.61 Mcyc  100%
  pov_preserve_half        135.56 us   81.4 kcyc    1%
  ff_render                  9.98 ms  5.99 Mcyc   38%
  ff_advance                15.73 ms  9.44 Mcyc   60%
  canvas_clear              93.50 us   56.1 kcyc    0%
  canvas_buffer_wait         2.31 us    1.4 kcyc    0%
```

Wall min/avg/max = 20.062/26.009/33.642 ms — no end-of-capture drift or growth runaway after 380 s; the cost is bounded.

### Per-pixel figures

The effect has no blended-pixel counter (`ff_render` covers the 10,368-pixel quadrant output directly), so blended px/frame, cyc/blend and scan cycles per blended pixel are not reported.

## Column-ISR / DMA marshaling cost

Window frames 865–880 (peak window of the slot), over the separate 1,008,950 µs ISR interval; per-frame call counts, per-call min/avg/max, CPU share.

```
isr_wake        1162.4/frame  min/avg/max 0.478/1.505/23.670 us  cpu 2.77%
isr_pack         145.2/frame  min/avg/max 4.535/5.630/8.353 us   cpu 1.29%
isr_dma_submit   145.2/frame  min/avg/max 0.665/0.941/9.445 us   cpu 0.21%
```

- Pack costs about 5.6 µs per call against 0.9 µs for submit.
- Submit only starts the asynchronous SPI transfer; the 600-byte strobed column has a 230 µs wire budget at 24 MHz.
- The inclusive `isr_wake` share of 2.77% leaves about 60.8 ms of every 62.5 ms display window for rendering; even the 56.6 ms capture peak fits with 4.2 ms to spare, so no speedup is required in any phase. Pack and submit run nested inside wake and are not added to it. DMA-completion and other interrupts are not measured.

## Summary ranking

1. `ff_advance` — 55% of the slot-peak window (19.58 ms) and 50% of the worst-mean window (18.77 ms): branch-growth advancement is now the larger scope (14.91 vs 12.51 ms/f over the capture).
2. `ff_render` — 44% of the slot-peak window (15.86 ms) and 49% of the worst-mean window (18.61 ms): Scan stroke rasterisation.
3. `pov_preserve_half` — about 0.4% (0.14 ms).
4. `canvas_clear` — about 0.3% (0.09 ms).

No WASM/native comparison for this effect is in the perf ledger.

## Caveats

- All scopes absorb ISR time (CYCCNT free-runs).
- `filter_blend` parents under whichever scope first enters it and is hidden where that parent had 0 calls; this effect records no `filter_blend` row.
- Selective O3: the image carries the landed `HS_O3` regions; ForkFest's Scan column-walk loop is pinned in ITCM, the rest of its path runs from cached FLASH.
- `HS_PROFILE_EPOCH_REVS=3200` only keeps the 381 s capture inside one effect instance; it does not change per-frame cost. No other dwell-compression knob was used.
- The capture length (381 s) is the retired 9-preset cycle length carried in `profile_sweep.sh`; the playlist slot is 60 s. The README row uses the 60 s slot; the whole-capture figures (peak 56.638 ms, 0/6035 spilled, Show s 378) are given above for a longer slot.
- `profile_one.sh` verify's "NO 'Preset:' MARKER" check should skip single-preset effects; it failed this run twice though the capture is valid.
- Board COM4, from a clean detached checkout `C:/work/temp/Holosphere-sweep-20261213` at `0728acc4d`; no uncommitted working-tree state. Parallel sweep, so the other bench board (COM3) was running a different effect group at the same time.
- Growth content is stochastic: per-frame spikes differ run to run, so the peak figure carries run-to-run scatter that the ~27 ms mean does not.

## Harness

`targets/Profile/Profile.ino` + `HS_PROFILE_TARGET=ForkFest`, `HS_PROFILE_WINDOW=16`, `-D HS_PROFILE_EPOCH_REVS=3200`; `just profile ForkFest` = build + flash + capture.
