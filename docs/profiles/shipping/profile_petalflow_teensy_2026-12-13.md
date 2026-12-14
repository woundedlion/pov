# PetalFlow on-device profile — Teensy 4.0, segmented mode (2026-12-13, **selective -O3**)

Point-in-time snapshot (regenerate with `just profile PetalFlow`).
Raw capture: `build/prof/petalflow_ship.log` (mtime 2026-12-13 11:46 local; the sweep worktree is temporary, so the log and its provenance, build and envdump siblings are copied to `build/sweep/logs_laneB/`). Replaces `profile_petalflow_teensy_2026-11-20.md`.

## Setup

| | |
|---|---|
| Hardware | Teensy 4.0 @ 600 MHz on COM4, POV segmented mode, flywheel + DMA ISRs live |
| Image | `profile` env: Phantasm shipping flags + `-D HS_PROFILE_ENABLE`, `-Os` base with the landed `HS_O3` regions; this effect's hot path crosses the shared scan-shapes, spherical-math and filter-pipeline kernels |
| Driver | `POVSegmented<288, 4, 480>`, board = segment 0 master |
| Effect | PetalFlow 288×144, single-entry playlist, tip `0728acc4d` (provenance `source_sha=0728acc4d21424e092f9392a985ff1326277f905`) |
| Method | `HS_PROFILE` cycle scopes, window = 32 frames, 34 s capture of the 30 s show slot (`profile_sweep.sh g2_ship`) |
| Reproduce | `just profile PetalFlow` (sweep form: `HS_TEENSY_PORT=COM4 bash tools/profile_one.sh PetalFlow profile 34 32`) |

Image size (profile): `FLASH: code:114720, data:145948, headers:8644` / `RAM1: variables:312992, code:30568, padding:2200, free:178528` / `RAM2: variables:520064, free:4224`. Shipping Phantasm image: `FLASH: code:1313224, data:447164, headers:9068` / `RAM1: variables:313760, code:172952, padding:23656, free:13920` / `RAM2: variables:520064, free:4224`. Profile ELF SHA-256 `2347869debb5ccda55ac53bb235cb43ada7f94c035a5805c05c79bcb512d9d66`; shipping ELF `657265a47eb24fba8dcb23b76fe9489ec541e98434a15ed429758f196cec059f`.

Exactness cross-check: window frames 321–352 root counter cyc ÷ 600 MHz matches the measured wall sum within **4.8 ppm** (`tools/parse_profile.py ... validate`: all checks pass; 4.8 ppm sits just under the 5 ppm bound, the known phase-locked frame-start and `micros()` truncation scatter).

## Frame cadence

**Pass aggregate** (`parse_profile.py ... windows` footer, whole 512-frame capture): `pf_draw_rings` avg 20.93 ms/f (mean of window means), worst window 23.54 ms/f (frames 321–352), peak frame render 25.82 ms (frames 289–320), spilled 0/512 frames (0.00%).

**Show slot (30 s = 240 revolutions).** The harness clocks elapsed time from its initial ISR snapshot, and each window's ISR interval includes foreground waits and USB output. Windows ending inside 30 s are live; in the window crossing 30 s, a frame is live when its latest possible end is inside the slot. Frames 1–460 are confirmed live (459 after excluding setup frame 1); frames 461–480 are uncertain (largest render 22.100 ms, 0 over budget); 32 frames follow the boundary. **Peak steady render 25.823 ms** at frame 307. **0/459 steady frames spilled** over 62.5 ms. Setup frame 1 took 20.375 ms. Live render averaged 21.341 ms. Peak and spill count hold under either boundary cutoff.

A display window is 62.5 ms; the effect renders one quadrant ≈ 10,368 px (not `needs_full_frame()`). The whole show slot renders in 17–26 ms; the draw finishes inside one display window with at least 36 ms of margin. The `canvas_buffer_wait` scope is the round-up idle to the next display flip, by design.

Against the 2026-11-20 report (source `6cca5fb7f`): peak steady 25.346 → 25.823 ms (+1.9%), setup frame 1 19.772 → 20.375 ms (+3.0%), live render average 20.915 → 21.341 ms (+2.0%), worst window mean 23.395 → 23.844 ms (+1.9%), `pf_draw_rings` in the peak window 23.053 → 23.509 ms/f (+2.0%). A uniform ~2% rise, below the 5% bar; `PetalFlow.h` changed in between (`eb2a71b1c`, rings and spawning stop at sub-resolution speeds).

README cells: peak 🟢 25.823, spilled 🟢 0/459 (0.00%).

README setup frame 1: 20.375 ms.

## Phase-by-phase readout

Phase schedule: single-entry playlist; no preset advance. Per-frame ring count stays at about 23.3 rings/frame throughout, so the slow rise to frames 289–352 and fall afterwards is per-ring scan cost (781 µs/ring at the start, 966 µs/ring at the worst window).

### Entry and setup (window frames 1–32)

```
frame                       19.52 ms 11.71 Mcyc  100%
  pov_preserve_half        134.06 us   80.5 kcyc    1%
  pf_draw_rings             19.21 ms 11.53 Mcyc   98%
    pf_ring_scan            18.23 ms 10.94 Mcyc   93%  x23.34  780.9 us/call
    pf_ring_build          858.03 us  514.8 kcyc    4%  x23.34  36.8 us/call
  pf_timeline_step          58.44 us   35.1 kcyc    0%
  canvas_clear              93.69 us   56.2 kcyc    0%
  canvas_buffer_wait         1.09 us    672 cyc    0%
```

Wall min/avg/max = 17.428/19.520/22.301 ms — frame 1 is the 20.375 ms setup frame; the window sits at the cheap end of the capture.

### Window containing the live peak (window frames 289–320)

```
frame                       23.81 ms 14.29 Mcyc  100%
  pov_preserve_half        135.50 us   81.3 kcyc    1%
  pf_draw_rings             23.51 ms 14.11 Mcyc   99%
    pf_ring_scan            22.52 ms 13.51 Mcyc   95%  x23.34  964.7 us/call
    pf_ring_build          862.25 us  517.4 kcyc    4%  x23.34  36.9 us/call
  pf_timeline_step          58.44 us   35.1 kcyc    0%
  canvas_clear              88.78 us   53.3 kcyc    0%
  canvas_buffer_wait         0.97 us    584 cyc    0%
```

Wall min/avg/max = 21.220/23.812/25.825 ms — the live peak frame (307, 25.823 ms) sits here. Against the entry window, `pf_ring_scan` per ring grows 781 → 965 µs (+24%) while `pf_ring_build` stays flat at 37 µs/ring.

### Worst window mean (window frames 321–352)

```
frame                       23.84 ms 14.31 Mcyc  100%
  pov_preserve_half        136.31 us   81.8 kcyc    1%
  pf_draw_rings             23.54 ms 14.13 Mcyc   99%
    pf_ring_scan            22.55 ms 13.53 Mcyc   95%  x23.34  966.1 us/call
    pf_ring_build          861.16 us  516.7 kcyc    4%  x23.34  36.9 us/call
  pf_timeline_step          57.44 us   34.5 kcyc    0%
  canvas_clear              88.84 us   53.3 kcyc    0%
  canvas_buffer_wait         0.78 us    479 cyc    0%
```

Wall min/avg/max = 21.742/23.844/25.396 ms — the plateau of the cost curve; the window mean differs from frames 289–320 by 0.03 ms.

### Final complete in-show window (window frames 481–512)

```
frame                       20.19 ms 12.11 Mcyc  100%
  pov_preserve_half        137.94 us   82.8 kcyc    1%
  pf_draw_rings             19.88 ms 11.93 Mcyc   98%
    pf_ring_scan            18.90 ms 11.34 Mcyc   94%  x23.34  809.8 us/call
    pf_ring_build          862.97 us  517.8 kcyc    4%  x23.34  37.0 us/call
  pf_timeline_step          58.25 us   35.0 kcyc    0%
  canvas_clear              89.12 us   53.5 kcyc    0%
  canvas_buffer_wait         0.75 us    462 cyc    0%
```

Wall min/avg/max = 18.693/20.190/21.870 ms — the cost has relaxed back to near the entry level, so the capture traces one slow swell.

### Per-pixel figures

The effect has no blended-pixel counter (`filter_blend` is not entered), so cyc/blend and scan cycles per blended pixel are not reported; `pf_draw_rings` covers the 10,368-pixel quadrant output directly.

## Column-ISR / DMA marshaling cost

Window frames 289–320 (peak window), over the separate 2,003,422 µs ISR interval; per-frame call counts, per-call min/avg/max, CPU share.

```
isr_wake        1154.1/frame  min/avg/max 0.480/1.465/18.358 us  cpu 2.70%
isr_pack         144.2/frame  min/avg/max 4.620/5.468/8.260 us   cpu 1.26%
isr_dma_submit   144.2/frame  min/avg/max 0.615/0.933/8.563 us   cpu 0.21%
```

- Pack costs about 5.5 µs per call against 0.9 µs for submit.
- Submit only starts the asynchronous SPI transfer; the 600-byte strobed column has a 230 µs wire budget at 24 MHz.
- The inclusive `isr_wake` share of 2.70% leaves about 60.8 ms of every 62.5 ms display window for rendering; the 25.8 ms peak frame needs no speedup. Pack and submit run nested inside wake and are not added to it. DMA-completion and other interrupts are not measured.

## Summary ranking

1. `pf_ring_scan` — 95% of the peak-window frame (22.52 ms, 23.3 rings at 965 µs/ring): the per-ring scan raster.
2. `pf_ring_build` — 3.6% (0.86 ms, 37 µs/ring), flat across the capture.
3. `pov_preserve_half` — 0.6% (0.14 ms).
4. `canvas_clear` — 0.4% (0.09 ms); `pf_timeline_step` 0.2% (0.06 ms).

No WASM/native comparison for this effect is in the perf ledger.

## Caveats

- All scopes absorb ISR time (CYCCNT free-runs).
- `filter_blend` parents under whichever scope first enters it and is hidden where that parent had 0 calls; this effect records no `filter_blend` row.
- Selective O3: the image carries the landed `HS_O3` regions; the shared scan-shapes, spherical-math and filter-pipeline kernels sit on this effect's path.
- No dwell-compression knobs were used (default epoch, single 30 s slot).
- Board COM4, from a clean detached checkout `C:/work/temp/Holosphere-sweep-20261213` at `0728acc4d`; no uncommitted working-tree state. Parallel sweep, so the other bench board (COM3) was running a different effect group at the same time.
- Steady peak and spill use a conservative show-slot boundary (frames of uncertain membership excluded); the 2026-11-20 report's cutoff gave the same 459-frame denominator.

## Harness

`targets/Profile/Profile.ino` + `HS_PROFILE_TARGET=PetalFlow`, `HS_PROFILE_WINDOW=32`; `just profile PetalFlow` = build + flash + capture.
