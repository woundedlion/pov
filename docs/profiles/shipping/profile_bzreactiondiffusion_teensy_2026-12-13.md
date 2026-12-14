# BZReactionDiffusion on-device profile — Teensy 4.0, segmented mode (2026-12-13, **selective -O3**)

Point-in-time snapshot (regenerate with `just profile BZReactionDiffusion`) of the 60-second Phantasm slot. Raw capture `build/prof/bzreactiondiffusion_ship.log` (a preserved copy, mtime kept, lives in `build/sweep/logs_laneA2/bzreactiondiffusion_ship.log`). Supersedes `profile_bzreactiondiffusion_teensy_2026-11-20.md`.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM3 (serial 6362410), 600 MHz |
| Image | `profile` env: shipping selective `-O3` regions on the `-Os` base, newlib-nano |
| Driver | `POVSegmented<288,4,480>`, segment 0 master, synchronized, flywheel and DMA interrupts enabled |
| Effect | BZReactionDiffusion 288×144, single-entry playlist, source `0728acc4d21424e092f9392a985ff1326277f905` |
| Method | `HS_PROFILE` cycle scopes, window = 32 frames, 60 s slot, 64 s acquisition (`tools/profile_sweep.sh g1_ship`) |
| Reproduce | `just profile BZReactionDiffusion`; exact: `HS_TEENSY_PORT=COM3 bash tools/profile_one.sh BZReactionDiffusion profile 64 32` from the captured revision |

Captured 2026-12-13 12:18, America/Los_Angeles (mtime of the raw log). Compiler `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `1136436d736d66effdd21bb9b1ee3537e7ddcd593dc732a2dac108e65f3247b3`.

Image size, profile image: `FLASH: code:65568, data:248856, headers:9160 free for files:1708032 / RAM1: variables:314048, code:18040, padding:14728 free for local variables:177472 / RAM2: variables:520064 free for malloc/new:4224`.

Image size, shipping Phantasm image: `FLASH: code:1313224, data:447164, headers:9068 free for files:262160 / RAM1: variables:313760, code:172952, padding:23656 free for local variables:13920 / RAM2: variables:520064 free for malloc/new:4224`.

Profile ELF SHA-256 `889bb60d1d12990c49ef27b7c81976374d09ad0799c28ff79c76ae9c86b013a0`. Shipping Phantasm ELF SHA-256 `657265a47eb24fba8dcb23b76fe9489ec541e98434a15ed429758f196cec059f`.

Exactness cross-check: window frames 1–32 root counter cyc ÷ 600 MHz is 1,666,999.2 µs against a measured wall sum of 1,667,000 µs, within **0.5 ppm** (`tools/parse_profile.py ... validate`). Across all 31 windows the per-window delta spans 0.1–2.6 ppm.

## Frame cadence

**Pass aggregate** (`parse_profile.py ... windows` footer): `bz_render` avg 51.31 ms/f, worst window 51.82 ms/f (frames 1-32), peak frame render 90.62 ms (frame 1), spilled 1/992 frames (0.10%). The pass spill is setup frame 1; it is outside the ranked show-slot figures below.

**Peak confirmed live render 51.873 ms** at frame 604. **0/950 confirmed live frames spilled** past 62.5 ms. Setup frame 1 took 90.616 ms render and 90.616 ms wall. Live render averaged 51.533 ms. Among complete live readouts, the largest window mean was 51.664 ms/frame at frames 97–128; the lowest was 51.431 ms/frame at frames 897–928. The dominant scope averaged 51.295 ms/frame across those readouts.

Against the 2026-11-20 capture (source `6cca5fb7f`, COM4), peak steady render moved from 50.177 to 51.873 ms (+3.4%), mean live render from 49.902 to 51.533 ms (+3.3%), the dominant-scope mean from 49.657 to 51.295 ms/frame (+3.3%), and setup frame 1 from 87.527 to 90.616 ms (+3.5%). Every comparison is within 5%. The earlier capture was on COM4 and this one on COM3.

The shipping ELF assigns 480 revolutions (60 s) at 480 RPM. The single-effect harness measures elapsed time from construction, using the first window's clock and successive ISR interval durations; the readouts ending at frames 928 and 960 bracket the cutoff at 58.425 s and 60.426 s. Per-frame wall durations bound the completions inside that window, confirming frames 929–951 before the boundary. Frames 2–951 are confirmed live. The raw file contains 1,000 frames, including 42 past the boundary window.

Boundary resolution leaves 7 frame(s), 952–958, with uncertain membership. Their largest render was 51.730 ms and 0 exceeded the budget. The live denominator lies between 950 and 957. Ranked cells use confirmed frames; peak and spill count hold under either cutoff.

The renderer covers one quadrant (10,368 pixels). A display window is 62.5 ms, giving 16 display opportunities per second. Live render held between 49.2 and 51.9 ms, so every confirmed frame fit one window, with 10.627 ms of margin at the worst frame. Render telemetry subtracts `canvas_buffer_wait` from draw time; the scope is the round-up idle to the next display flip, by design, and the driver also waits between draws.

README cells: peak 🟢 51.873, spilled 🟢 0/950 (0.00%).

README setup frame 1: 90.616 ms.

## Phase-by-phase readout

Phase schedule: BZReactionDiffusion runs one configuration for the whole slot with no authored preset change. Window-mean render drifts from 51.43 ms (frames 897–928) to 51.66 ms (frames 97–128); the dominant scope spans 51.17–51.40 ms/frame.

### Entry and setup (frames 1–32)

```
frame                       52.094 ms 31.26 Mcyc 100.0%
  pov_preserve_half         131.88 us  79.1 kcyc   0.3% x0.97 136 us/call
  bz_render                 51.824 ms 31.09 Mcyc  99.5% x1 51824 us/call
    bz_raster               47.530 ms 28.52 Mcyc  91.2% x2 23765 us/call
    bz_physics               4.183 ms  2.51 Mcyc   8.0% x2 2092 us/call
    rd_lattice_basis        105.69 us  63.4 kcyc   0.2% x1 106 us/call
  rd_timeline_step           40.38 us  24.2 kcyc   0.1% x1 40.4 us/call
  canvas_clear               90.44 us  54.3 kcyc   0.2% x1 90.4 us/call
  canvas_buffer_wait          0.12 us     89 cyc   0.0% x1 0.12 us/call
```

Wall min/mean/max was 49.249/52.093/90.616 ms. Render averaged 52.093 ms per frame, including 51.824 ms in `bz_render`.

Frame 1 rendered in 90.616 ms, over the display window, and is excluded from the ranked cells; the remaining 31 frames of this window average 50.850 ms. This regime leaves 10.407 ms of mean render headroom per display window.

### Window containing the live peak (frames 577–608)

```
frame                       51.640 ms 30.98 Mcyc 100.0%
  pov_preserve_half         135.41 us  81.3 kcyc   0.3% x1 135 us/call
  bz_render                 51.379 ms 30.83 Mcyc  99.5% x1 51379 us/call
    bz_raster               47.125 ms 28.27 Mcyc  91.3% x2 23562 us/call
    bz_physics               4.146 ms  2.49 Mcyc   8.0% x2 2073 us/call
    rd_lattice_basis        104.28 us  62.6 kcyc   0.2% x1 104 us/call
  rd_timeline_step           32.41 us  19.5 kcyc   0.1% x1 32.4 us/call
  canvas_clear               86.09 us  51.7 kcyc   0.2% x1 86.1 us/call
  canvas_buffer_wait          0.12 us     87 cyc   0.0% x1 0.12 us/call
```

Wall min/mean/max was 51.436/51.639/51.873 ms. Render averaged 51.639 ms per frame, including 51.379 ms in `bz_render`.

The peak live frame, 51.873 ms at frame 604, sits in this window. This regime leaves 10.861 ms of mean render headroom per display window.

### Final complete in-show window (frames 897–928)

```
frame                       51.431 ms 30.86 Mcyc 100.0%
  pov_preserve_half         135.16 us  81.1 kcyc   0.3% x1 135 us/call
  bz_render                 51.168 ms 30.70 Mcyc  99.5% x1 51168 us/call
    bz_raster               46.897 ms 28.14 Mcyc  91.2% x2 23448 us/call
    bz_physics               4.163 ms  2.50 Mcyc   8.1% x2 2082 us/call
    rd_lattice_basis        104.28 us  62.6 kcyc   0.2% x1 104 us/call
  rd_timeline_step           34.53 us  20.7 kcyc   0.1% x1 34.5 us/call
  canvas_clear               86.56 us  51.9 kcyc   0.2% x1 86.6 us/call
  canvas_buffer_wait          0.12 us     87 cyc   0.0% x1 0.12 us/call
```

Wall min/mean/max was 51.298/51.431/51.573 ms. Render averaged 51.431 ms per frame, including 51.168 ms in `bz_render`.

This regime leaves 11.069 ms of mean render headroom per display window.

### Per-pixel figures

The representative window has no complete blend counter for its 10,368 output pixels.

## Column-ISR / DMA marshaling cost

Frames 577–608, measured over the separate 2,000,049 µs interrupt interval. Each row gives calls per frame, min/mean/max cost per call, and CPU share.

```
isr_wake             1152.1/frame  0.511/1.765/12.515 us  3.25%
  isr_pack            144.0/frame  7.155/7.755/10.151 us  1.78%
  isr_dma_submit      144.0/frame  0.576/0.930/3.016 us  0.21%
```

- Pack costs 7.755 µs per call on average against 0.930 µs for the DMA submit (1.78% and 0.21% of CPU).
- Submission starts asynchronous SPI transfer. The 600-byte strobed column has a 230 µs transfer budget at 24 MHz; the wire time overlaps foreground work.
- Inclusive `isr_wake` takes 3.25% of CPU, leaving 60.469 ms of each 62.5 ms display window outside the flywheel ISR. Pack and submit run nested inside wake and are not added to it. Render telemetry already includes ISR time, so the worst live frame (51.873 ms) is compared with the 62.5 ms window directly: 10.627 ms of margin, no speedup required in any phase. DMA completion and other interrupts have no separate timing counter.

## Summary ranking

1. `bz_render` took 51.379 ms/frame (99.5% of draw time).
2. `bz_raster` took 47.125 ms/frame (91.3% of draw time).
3. `bz_physics` took 4.146 ms/frame (8.0% of draw time).

This report makes no WASM or native comparison.

## Caveats

- All scopes absorb ISR time (CYCCNT free-runs), and instrumentation adds its own overhead.
- `filter_blend` parents under whichever scope first enters it; this effect's windows carry no blend counter.
- Mixed-parent and duplicate-name scope totals can overlap.
- Selective-O3: the image is the shipping `-Os` base with the landed `HS_O3` regions active; this report does not attribute them to individual scopes.
- No dwell-compression knobs were used; the capture ran at shipping preset timing with the default epoch.
- Captured on board COM3 from the clean detached worktree `C:/work/temp/Holosphere-sweep-20261213b` at master `0728acc4d` (provenance `source_sha`).
- Exactness: per-window root cyc versus wall differs by 0.1–2.6 ppm.

## Harness

`targets/Profile/Profile.ino` + `HS_PROFILE_TARGET=BZReactionDiffusion`, `HS_PROFILE_WINDOW=32`; `just profile BZReactionDiffusion` = build + flash + capture.
