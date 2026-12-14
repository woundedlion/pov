# RingSpin on-device profile — Teensy 4.0, segmented mode (2026-12-13, **selective -O3**)

Point-in-time snapshot (regenerate with `just profile RingSpin`).
Raw capture: `build/prof/ringspin_ship.log` (mtime 2026-12-13 11:49 local; the sweep worktree is temporary, so the log and its provenance, build and envdump siblings are copied to `build/sweep/logs_laneB/`). Replaces `profile_ringspin_teensy_2026-11-20.md`.

## Setup

| | |
|---|---|
| Hardware | Teensy 4.0 @ 600 MHz on COM4, POV segmented mode, flywheel + DMA ISRs live |
| Image | `profile` env: Phantasm shipping flags + `-D HS_PROFILE_ENABLE`, `-Os` base with the landed `HS_O3` regions; this effect's hot path crosses the shared Plot raster, column-walk and filter-pipeline kernels |
| Driver | `POVSegmented<288, 4, 480>`, board = segment 0 master |
| Effect | RingSpin 288×144, single-entry playlist, tip `0728acc4d` (provenance `source_sha=0728acc4d21424e092f9392a985ff1326277f905`) |
| Method | `HS_PROFILE` cycle scopes, window = 32 frames, 64 s capture of the 60 s show slot (`profile_sweep.sh g2_ship`) |
| Reproduce | `just profile RingSpin` (sweep form: `HS_TEENSY_PORT=COM4 bash tools/profile_one.sh RingSpin profile 64 32`) |

Image size (profile): `FLASH: code:76008, data:148208, headers:8232` / `RAM1: variables:313984, code:27192, padding:5576, free:177536` / `RAM2: variables:520064, free:4224`. Shipping Phantasm image: `FLASH: code:1313224, data:447164, headers:9068` / `RAM1: variables:313760, code:172952, padding:23656, free:13920` / `RAM2: variables:520064, free:4224`. Profile ELF SHA-256 `c806c70461b98282c51a52e62efe9c5c2a67bc53c5e1270f3785cda60c5bb424`; shipping ELF `657265a47eb24fba8dcb23b76fe9489ec541e98434a15ed429758f196cec059f`.

Exactness cross-check: window frames 737–768 root counter cyc ÷ 600 MHz matches the measured wall sum within **1.8 ppm** (`tools/parse_profile.py ... validate`: all checks pass).

## Frame cadence

**Pass aggregate** (`parse_profile.py ... windows` footer, whole 992-frame capture): `rs_draw_rings` avg 37.10 ms/f (mean of window means), worst window 39.98 ms/f (frames 737–768), peak frame render 52.07 ms (frames 737–768), spilled 0/992 frames (0.00%).

**Show slot (60 s = 480 revolutions).** The harness clocks elapsed time from its initial ISR snapshot, and each window's ISR interval includes foreground waits and USB output. Windows ending inside 60 s are live; in the window crossing 60 s, a frame is live when its latest possible end is inside the slot. Frames 1–949 are confirmed live (948 after excluding setup frame 1); frames 950–960 are uncertain (largest render 41.989 ms, 0 over budget); 32 frames follow the boundary. **Peak steady render 52.066 ms** at frame 763. **0/948 steady frames spilled** over 62.5 ms. Setup frame 1 took 3.324 ms. Live render averaged 37.389 ms. Peak and spill count hold under either boundary cutoff.

A display window is 62.5 ms; the effect renders one quadrant ≈ 10,368 px (not `needs_full_frame()`). Steady frames render in 24–52 ms, inside one display window with 10.4 ms of margin at the worst frame. The `canvas_buffer_wait` scope is the round-up idle to the next display flip, by design.

Against the 2026-11-20 report (source `6cca5fb7f`): peak steady 50.813 → 52.066 ms (+2.5%), setup frame 1 3.257 → 3.324 ms (+2.1%), live render average 36.473 → 37.389 ms (+2.5%), worst window mean 39.367 → 40.305 ms (+2.4%), `rs_draw_rings` in that window 39.070 → 39.98 ms/f (+2.3%). A uniform ~2.4% rise, below the 5% bar and spill-free; `RingSpin.h` changed in between (`ab4cd035a`, one shared ring definition across Plot, Scan and SDF).

README cells: peak 🟢 52.066, spilled 🟢 0/948 (0.00%).

README setup frame 1: 3.324 ms.

## Phase-by-phase readout

Phase schedule: single-entry playlist; no preset advance. Window means swing between about 34.8 and 40.0 ms/f from window to window with no sustained trend.

### Entry and setup (window frames 1–32)

```
frame                       24.43 ms 14.66 Mcyc  100%
  pov_preserve_half        136.16 us   81.7 kcyc    1%
  rs_draw_rings             24.11 ms 14.47 Mcyc   99%
    rs_ring_scan            23.38 ms 14.03 Mcyc   96%  x54.62  428.1 us/call
  rs_timeline_step          83.12 us   49.9 kcyc    0%
  canvas_clear              90.28 us   54.2 kcyc    0%
  canvas_buffer_wait         0.75 us    452 cyc    0%
```

Wall min/avg/max = 3.295/24.434/46.946 ms — frame 1 is the 3.324 ms setup frame; the first frames are cheap and individual frames reach 47 ms within the window, so the window mean understates steady cost.

### Window containing the live peak and worst mean (window frames 737–768)

```
frame                       40.31 ms 24.18 Mcyc  100%
  pov_preserve_half        142.31 us   85.4 kcyc    0%
  rs_draw_rings             39.98 ms 23.99 Mcyc   99%
    rs_ring_scan            38.95 ms 23.37 Mcyc   97%  x76  512.5 us/call
  rs_timeline_step          83.72 us   50.2 kcyc    0%
  canvas_clear              86.31 us   51.8 kcyc    0%
  canvas_buffer_wait         0.75 us    465 cyc    0%
```

Wall min/avg/max = 29.725/40.305/52.066 ms — 76 ring scans per frame at 513 µs each; `rs_ring_scan` is 96.6% of the frame. The live peak (frame 763, 52.066 ms) sits in this window.

### Final complete in-show window (window frames 897–928)

```
frame                       36.59 ms 21.95 Mcyc  100%
  pov_preserve_half        141.22 us   84.7 kcyc    0%
  rs_draw_rings             36.27 ms 21.76 Mcyc   99%
    rs_ring_scan            35.24 ms 21.14 Mcyc   96%  x76  463.7 us/call
  rs_timeline_step          81.38 us   48.8 kcyc    0%
  canvas_clear              86.34 us   51.8 kcyc    0%
  canvas_buffer_wait         0.59 us    373 cyc    0%
```

Wall min/avg/max = 30.560/36.586/41.758 ms — the same 76 rings per frame at 464 µs each; the 3.7 ms/f drop against the worst window is per-ring cost (513 → 464 µs), not ring count.

### Per-pixel figures

The effect has no blended-pixel counter (`filter_blend` is not entered), so cyc/blend and scan cycles per blended pixel are not reported; `rs_draw_rings` covers the 10,368-pixel quadrant output directly.

## Column-ISR / DMA marshaling cost

Window frames 737–768 (peak window), over the separate 2,005,088 µs ISR interval; per-frame call counts, per-call min/avg/max, CPU share.

```
isr_wake        1155.0/frame  min/avg/max 0.490/1.695/16.151 us  cpu 3.12%
isr_pack         144.3/frame  min/avg/max 4.641/6.906/10.115 us  cpu 1.59%
isr_dma_submit   144.3/frame  min/avg/max 0.640/0.936/1.021 us   cpu 0.21%
```

- Pack costs about 6.9 µs per call against 0.9 µs for submit.
- Submit only starts the asynchronous SPI transfer; the 600-byte strobed column has a 230 µs wire budget at 24 MHz.
- The inclusive `isr_wake` share of 3.12% leaves about 60.6 ms of every 62.5 ms display window for rendering; the 52.1 ms peak frame fits with 8.5 ms to spare, so no speedup is required. Pack and submit run nested inside wake and are not added to it. DMA-completion and other interrupts are not measured.

## Summary ranking

1. `rs_ring_scan` — 96.6% of the peak-window frame (38.95 ms, 76 rings at 513 µs/ring): the per-ring scan raster.
2. `rs_draw_rings` outside `rs_ring_scan` — 2.6% (about 1.0 ms of ring set-up inside the draw scope).
3. `pov_preserve_half` — 0.4% (0.14 ms).
4. `canvas_clear` and `rs_timeline_step` — 0.2% each (0.09 ms).

No WASM/native comparison for this effect is in the perf ledger.

## Caveats

- All scopes absorb ISR time (CYCCNT free-runs).
- `filter_blend` parents under whichever scope first enters it and is hidden where that parent had 0 calls; this effect records no `filter_blend` row.
- Selective O3: the image carries the landed `HS_O3` regions; the shared Plot raster, column-walk and filter-pipeline kernels sit on this effect's path.
- No dwell-compression knobs were used (default epoch, single 60 s slot).
- Board COM4, from a clean detached checkout `C:/work/temp/Holosphere-sweep-20261213` at `0728acc4d`; no uncommitted working-tree state. Parallel sweep, so the other bench board (COM3) was running a different effect group at the same time.
- Steady peak and spill use a conservative show-slot boundary (frames of uncertain membership excluded); the 2026-11-20 report gave the same 948-frame denominator.

## Harness

`targets/Profile/Profile.ino` + `HS_PROFILE_TARGET=RingSpin`, `HS_PROFILE_WINDOW=32`; `just profile RingSpin` = build + flash + capture.
