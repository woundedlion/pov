# Raymarch on-device profile — Teensy 4.0, segmented mode (2026-12-13, **selective -O3**)

Point-in-time snapshot (regenerate with `just profile Raymarch`).
Raw capture: `build/prof/raymarch_ship.log` (mtime 2026-12-13 11:47 local; the sweep worktree is temporary, so the log and its provenance, build and envdump siblings are copied to `build/sweep/logs_laneB/`). Replaces `profile_raymarch_teensy_2026-11-20.md`.

## Setup

| | |
|---|---|
| Hardware | Teensy 4.0 @ 600 MHz on COM4, POV segmented mode, flywheel + DMA ISRs live |
| Image | `profile` env: Phantasm shipping flags + `-D HS_PROFILE_ENABLE`, `-Os` base with the landed `HS_O3` regions; this effect's hot path crosses `core/render/scan/shader.h` and the pullback runtime/palette kernels |
| Driver | `POVSegmented<288, 4, 480>`, board = segment 0 master |
| Effect | Raymarch 288×144, single-entry playlist, tip `0728acc4d` (provenance `source_sha=0728acc4d21424e092f9392a985ff1326277f905`) |
| Method | `HS_PROFILE` cycle scopes, window = 32 frames, 34 s capture of the 30 s show slot (`profile_sweep.sh g2_ship`) |
| Reproduce | `just profile Raymarch` (sweep form: `HS_TEENSY_PORT=COM4 bash tools/profile_one.sh Raymarch profile 34 32`) |

Image size (profile): `FLASH: code:108456, data:186848, headers:8824` / `RAM1: variables:313952, code:27304, padding:5464, free:177568` / `RAM2: variables:520064, free:4224`. Shipping Phantasm image: `FLASH: code:1313224, data:447164, headers:9068` / `RAM1: variables:313760, code:172952, padding:23656, free:13920` / `RAM2: variables:520064, free:4224`. Profile ELF SHA-256 `17d597ef6bd1b2b660bc172fd22e6bba93390eefb257dcaaf65b07a526755346`; shipping ELF `657265a47eb24fba8dcb23b76fe9489ec541e98434a15ed429758f196cec059f`.

Exactness cross-check: window frames 1–32 root counter cyc ÷ 600 MHz matches the measured wall sum within **0.9 ppm** (`tools/parse_profile.py ... validate`: all checks pass).

## Frame cadence

**Pass aggregate** (`parse_profile.py ... windows` footer, whole 512-frame capture): `rm_shader_draw` avg 45.84 ms/f (mean of window means), worst window 47.68 ms/f (frames 1–32, the setup window), peak frame render 97.13 ms (frame 1, setup), spilled 1/512 frames. That one spilled frame is setup frame 1 and is excluded from the steady figures below; the worst complete post-setup window is frames 321–352 (46.83 ms/f).

**Show slot (30 s = 240 revolutions).** The harness clocks elapsed time from its initial ISR snapshot, and each window's ISR interval includes foreground waits and USB output. Windows ending inside 30 s are live; in the window crossing 30 s, a frame is live when its latest possible end is inside the slot. Frames 1–471 are confirmed live (470 after excluding setup frame 1); frames 472–480 are uncertain (largest render 51.466 ms, 0 over budget); 32 frames follow the boundary. **Peak steady render 53.974 ms** at frame 10. **0/470 steady frames spilled** over 62.5 ms. Setup frame 1 took 97.132 ms (over one display window by itself). Live render averaged 48.715 ms. Peak and spill count hold under either boundary cutoff.

A display window is 62.5 ms; the effect renders one quadrant ≈ 10,368 px (not `needs_full_frame()`). Steady frames render in 45–54 ms, inside one display window with 8.5 ms of margin at the worst frame and about 14 ms on average. The `canvas_buffer_wait` scope is the round-up idle to the next display flip, by design.

Against the 2026-11-20 report (source `6cca5fb7f`): peak steady 52.092 → 53.974 ms (+3.6%), setup frame 1 93.629 → 97.132 ms (+3.7%), live render average 46.912 → 48.715 ms (+3.8%), largest window mean 47.902 → 49.742 ms (+3.8%, frames 321–352), `rm_shader_draw` in the final window (417–448) 44.474 → 46.21 ms/f (+3.9%). A uniform ~3.8% rise, below the 5% bar and spill-free; `Raymarch.h` changed in between (`da929682f` clearance calibration at construction, `188ccb42f` animation continuity on solid change, style sweeps). Worth re-checking if a further rise lands, since the margin is already thin.

README cells: peak 🟢 53.974, spilled 🟢 0/470 (0.00%).

README setup frame 1: 97.132 ms.

## Phase-by-phase readout

Phase schedule: single-entry playlist; no preset advance. Cost wanders within a 44–47 ms/f band with no dominant regime.

### Entry and setup (window frames 1–32)

```
frame                       50.59 ms 30.35 Mcyc  100%
  pov_preserve_half        128.81 us   77.3 kcyc    0%
  rm_shader_draw            47.68 ms 28.61 Mcyc   94%
  rm_timeline_step         346.09 us  207.7 kcyc    1%
  canvas_clear              91.09 us   54.7 kcyc    0%
  canvas_buffer_wait         1.44 us    868 cyc    0%
```

Wall min/avg/max = 44.994/50.591/97.132 ms — frame 1 (97.132 ms) is setup and the steady frames after it already run at 45–54 ms (the live peak, frame 10 at 53.974 ms, is in this window); setup alone adds 1.5 ms to this window's mean.

### Worst complete post-setup window mean (window frames 321–352)

```
frame                       49.74 ms 29.85 Mcyc  100%
  pov_preserve_half        132.50 us   79.5 kcyc    0%
  rm_shader_draw            46.83 ms 28.10 Mcyc   94%
  rm_timeline_step         341.34 us  204.8 kcyc    1%
  canvas_clear              86.91 us   52.1 kcyc    0%
  canvas_buffer_wait         1.72 us    1.0 kcyc    0%
```

Wall min/avg/max = 45.257/49.742/53.195 ms — the raymarch shader is 94% of the frame; the timeline step is 0.7% and the rest is under 0.5%. The spread between windows (44.0–47.7 ms/f) follows scene content, not a phase change.

### Final complete in-show window (window frames 417–448)

```
frame                       49.12 ms 29.47 Mcyc  100%
  pov_preserve_half        132.53 us   79.5 kcyc    0%
  rm_shader_draw            46.21 ms 27.73 Mcyc   94%
  rm_timeline_step         342.12 us  205.3 kcyc    1%
  canvas_clear              87.22 us   52.3 kcyc    0%
  canvas_buffer_wait         1.53 us    932 cyc    0%
```

Wall min/avg/max = 46.220/49.117/50.968 ms — same structure as the worst window; no drift toward the end of the slot.

### Per-pixel figures

The effect has no blended-pixel counter (the shader path writes the 10,368-pixel quadrant directly), so blended px/frame, cyc/blend and scan cycles per blended pixel are not reported. At the worst window's 46.83 ms/f, `rm_shader_draw` spends about 2,710 cyc per output pixel across the quadrant (28.10 Mcyc ÷ 10,368).

## Column-ISR / DMA marshaling cost

Window frames 321–352, over the separate 1,996,979 µs ISR interval; per-frame call counts, per-call min/avg/max, CPU share.

```
isr_wake        1150.3/frame  min/avg/max 0.540/1.620/14.156 us  cpu 2.98%
isr_pack         143.8/frame  min/avg/max 4.535/6.288/9.363 us   cpu 1.44%
isr_dma_submit   143.8/frame  min/avg/max 0.666/0.936/1.110 us   cpu 0.21%
```

- Pack costs about 6.3 µs per call against 0.9 µs for submit.
- Submit only starts the asynchronous SPI transfer; the 600-byte strobed column has a 230 µs wire budget at 24 MHz.
- The inclusive `isr_wake` share of 2.98% leaves about 60.6 ms of every 62.5 ms display window for rendering; the 54.0 ms peak frame fits with 6.6 ms to spare, so no speedup is required. Pack and submit run nested inside wake and are not added to it. DMA-completion and other interrupts are not measured.

## Summary ranking

1. `rm_shader_draw` — 94% of the frame, 46.83 ms in the worst window: the raymarch shader dominates everything.
2. `rm_timeline_step` — 0.7% (0.34 ms).
3. `pov_preserve_half` — 0.3% (0.13 ms).
4. `canvas_clear` — 0.2% (0.09 ms).

No WASM/native comparison for this effect is in the perf ledger.

## Caveats

- All scopes absorb ISR time (CYCCNT free-runs).
- `filter_blend` parents under whichever scope first enters it and is hidden where that parent had 0 calls; this effect records no `filter_blend` row.
- Selective O3: the image carries the landed `HS_O3` regions; `core/render/scan/shader.h` and the pullback runtime/palette kernels sit on this effect's path.
- No dwell-compression knobs were used (default epoch, single 30 s slot).
- Board COM4, from a clean detached checkout `C:/work/temp/Holosphere-sweep-20261213` at `0728acc4d`; no uncommitted working-tree state. Parallel sweep, so the other bench board (COM3) was running a different effect group at the same time.
- Steady peak and spill use a conservative show-slot boundary (frames of uncertain membership excluded); the 2026-11-20 report used a slightly more generous cutoff (469 vs 470 denominator), a one-frame difference that does not move any ranked figure.
- The parser's whole-capture footer counts setup frame 1 as a spilled frame (1/512); the README steady cell excludes it by the shipping-table convention.

## Harness

`targets/Profile/Profile.ino` + `HS_PROFILE_TARGET=Raymarch`, `HS_PROFILE_WINDOW=32`; `just profile Raymarch` = build + flash + capture.
