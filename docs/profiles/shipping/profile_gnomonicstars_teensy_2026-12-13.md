# GnomonicStars on-device profile — Teensy 4.0, segmented mode (2026-12-13, **selective -O3**)

Point-in-time snapshot (regenerate with `just profile GnomonicStars`) of the 60-second Phantasm slot. Raw capture `build/prof/gnomonicstars_ship.log` (a preserved copy, mtime kept, lives in `build/sweep/logs_laneA2/gnomonicstars_ship.log`). Supersedes `profile_gnomonicstars_teensy_2026-11-20.md`.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM3 (serial 6362410), 600 MHz |
| Image | `profile` env: shipping selective `-O3` regions on the `-Os` base, newlib-nano |
| Driver | `POVSegmented<288,4,480>`, segment 0 master, synchronized, flywheel and DMA interrupts enabled |
| Effect | GnomonicStars 288×144, single-entry playlist, source `0728acc4d21424e092f9392a985ff1326277f905` |
| Method | `HS_PROFILE` cycle scopes, window = 32 frames, 60 s slot, 64 s acquisition (`tools/profile_sweep.sh g1_ship`) |
| Reproduce | `just profile GnomonicStars`; exact: `HS_TEENSY_PORT=COM3 bash tools/profile_one.sh GnomonicStars profile 64 32` from the captured revision |

Captured 2026-12-13 12:25, America/Los_Angeles (mtime of the raw log). Compiler `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `314c6b0d31b14207a4079ee01cb9e959118a0bdf3b02516601e27386010714e1`.

Image size, profile image: `FLASH: code:72440, data:149188, headers:8772 free for files:1801216 / RAM1: variables:314080, code:20680, padding:12088 free for local variables:177440 / RAM2: variables:520064 free for malloc/new:4224`.

Image size, shipping Phantasm image: `FLASH: code:1313224, data:447164, headers:9068 free for files:262160 / RAM1: variables:313760, code:172952, padding:23656 free for local variables:13920 / RAM2: variables:520064 free for malloc/new:4224`.

Profile ELF SHA-256 `7ff1a842e6e200158c1e166022f2bd22e576553b6cbc3476d9a9fef9a056582c`. Shipping Phantasm ELF SHA-256 `657265a47eb24fba8dcb23b76fe9489ec541e98434a15ed429758f196cec059f`.

Exactness cross-check: window frames 193–224 root counter cyc ÷ 600 MHz is 595,313.9 µs against a measured wall sum of 595,312 µs, within **3.2 ppm** (`tools/parse_profile.py ... validate`). Across all 31 windows the per-window delta spans 0.2–15.6 ppm, the known scatter from frame starts phase-locking to the display window and `micros()` truncating.

## Frame cadence

**Pass aggregate** (`parse_profile.py ... windows` footer): `gn_draw_stars` avg 11.96 ms/f, worst window 18.28 ms/f (frames 193-224), peak frame render 28.29 ms (frame 787), spilled 0/992 frames (0.00%). No pass frame spilled.

**Peak confirmed live render 28.291 ms** at frame 787. **0/929 confirmed live frames spilled** past 62.5 ms. Setup frame 1 took 15.383 ms render and 15.383 ms wall. Live render averaged 12.239 ms. Among complete live readouts, the largest window mean was 18.602 ms/frame at frames 193–224; the lowest was 9.165 ms/frame at frames 97–128. The dominant scope averaged 11.974 ms/frame across those readouts.

Against the 2026-11-20 capture (source `6cca5fb7f`, COM4), peak steady render moved from 28.079 to 28.291 ms (+0.8%), mean live render from 12.011 to 12.239 ms (+1.9%), the dominant-scope mean from 11.733 to 11.974 ms/frame (+2.1%), and setup frame 1 from 15.235 to 15.383 ms (+1.0%). Every comparison is within 5%. The earlier capture was on COM4 and this one on COM3.

The shipping ELF assigns 480 revolutions (60 s) at 480 RPM. The single-effect harness measures elapsed time from construction, using the first window's clock and successive ISR interval durations; the readouts ending at frames 928 and 960 bracket the cutoff at 58.390 s and 60.389 s. Per-frame wall durations bound the completions inside that window, confirming frames 929–930 before the boundary. Frames 2–930 are confirmed live. The raw file contains 1,001 frames, including 41 past the boundary window.

Boundary resolution leaves 30 frame(s), 931–960, with uncertain membership. Their largest render was 23.362 ms and 0 exceeded the budget. The live denominator lies between 929 and 959. Ranked cells use confirmed frames; peak and spill count hold under either cutoff.

The renderer covers one quadrant (10,368 pixels). A display window is 62.5 ms, giving 16 display opportunities per second. Live render held between 4.6 and 28.3 ms, so every confirmed frame fit one window, with 34.209 ms of margin at the worst frame. Render telemetry subtracts `canvas_buffer_wait` from draw time; the scope is the round-up idle to the next display flip, by design, and the driver also waits between draws.

README cells: peak 🟢 28.291, spilled 🟢 0/929 (0.00%).

README setup frame 1: 15.383 ms.

## Phase-by-phase readout

Phase schedule: GnomonicStars runs one configuration for the whole slot with no authored preset change. Window-mean render drifts from 9.16 ms (frames 97–128) to 18.60 ms (frames 193–224); the dominant scope spans 8.85–18.28 ms/frame.

### Entry and setup (frames 1–32)

```
frame                       10.714 ms  6.43 Mcyc 100.0%
  pov_preserve_half         138.97 us  83.4 kcyc   1.3% x0.97 143 us/call
  gn_draw_stars             10.374 ms  6.22 Mcyc  96.8% x1 10374 us/call
    gn_star_scan             8.644 ms  5.19 Mcyc  80.7% x252.81 34.2 us/call
  gn_spiral_build            17.47 us  10.5 kcyc   0.2% x0.03 559 us/call
  gn_timeline_step           78.88 us  47.3 kcyc   0.7% x1 78.9 us/call
    animation_mobius_step    25.06 us  15.1 kcyc   0.2% x1 25.1 us/call
  canvas_clear               90.81 us  54.5 kcyc   0.8% x1 90.8 us/call
  canvas_buffer_wait          1.31 us    788 cyc   0.0% x1 1.31 us/call
```

Wall min/mean/max was 4.587/10.714/15.383 ms. Render averaged 10.713 ms per frame, including 10.374 ms in `gn_draw_stars`.

Frame 1 rendered in 15.383 ms, and is excluded from the ranked cells; the remaining 31 frames of this window average 10.562 ms. This regime leaves 51.787 ms of mean render headroom per display window.

### Window containing the live peak (frames 769–800)

```
frame                       15.095 ms  9.06 Mcyc 100.0%
  pov_preserve_half         141.16 us  84.7 kcyc   0.9% x1 141 us/call
  gn_draw_stars             14.778 ms  8.87 Mcyc  97.9% x1 14778 us/call
    gn_star_scan            13.120 ms  7.87 Mcyc  86.9% x241.78 54.3 us/call
  gn_timeline_step           74.56 us  44.7 kcyc   0.5% x1 74.6 us/call
    animation_mobius_step    23.94 us  14.4 kcyc   0.2% x1 23.9 us/call
  canvas_clear               86.44 us  51.9 kcyc   0.6% x1 86.4 us/call
  canvas_buffer_wait          1.44 us    875 cyc   0.0% x1 1.44 us/call
```

Wall min/mean/max was 5.812/15.094/28.292 ms. Render averaged 15.093 ms per frame, including 14.778 ms in `gn_draw_stars`.

The peak live frame, 28.291 ms at frame 787, sits in this window. This regime leaves 47.407 ms of mean render headroom per display window.

### Final complete in-show window (frames 897–928)

```
frame                       12.836 ms  7.70 Mcyc 100.0%
  pov_preserve_half         144.31 us  86.6 kcyc   1.1% x1 144 us/call
  gn_draw_stars             12.514 ms  7.51 Mcyc  97.5% x1 12514 us/call
    gn_star_scan            10.845 ms  6.51 Mcyc  84.5% x233.34 46.5 us/call
  gn_timeline_step           76.97 us  46.2 kcyc   0.6% x1 77.0 us/call
    animation_mobius_step    24.41 us  14.7 kcyc   0.2% x1 24.4 us/call
  canvas_clear               86.34 us  51.8 kcyc   0.7% x1 86.3 us/call
  canvas_buffer_wait          1.44 us    880 cyc   0.0% x1 1.44 us/call
```

Wall min/mean/max was 7.892/12.835/17.375 ms. Render averaged 12.834 ms per frame, including 12.514 ms in `gn_draw_stars`.

This regime leaves 49.666 ms of mean render headroom per display window.

### Per-pixel figures

The representative window has no complete blend counter for its 10,368 output pixels.

## Column-ISR / DMA marshaling cost

Frames 769–800, measured over the separate 1,992,670 µs interrupt interval. Each row gives calls per frame, min/mean/max cost per call, and CPU share.

```
isr_wake             1147.8/frame  0.485/1.496/13.191 us  2.76%
  isr_pack            143.5/frame  4.535/5.645/9.176 us  1.30%
  isr_dma_submit      143.5/frame  0.640/0.936/0.996 us  0.21%
```

- Pack costs 5.645 µs per call on average against 0.936 µs for the DMA submit (1.30% and 0.21% of CPU).
- Submission starts asynchronous SPI transfer. The 600-byte strobed column has a 230 µs transfer budget at 24 MHz; the wire time overlaps foreground work.
- Inclusive `isr_wake` takes 2.76% of CPU, leaving 60.775 ms of each 62.5 ms display window outside the flywheel ISR. Pack and submit run nested inside wake and are not added to it. Render telemetry already includes ISR time, so the worst live frame (28.291 ms) is compared with the 62.5 ms window directly: 34.209 ms of margin, no speedup required in any phase. DMA completion and other interrupts have no separate timing counter.

## Summary ranking

1. `gn_draw_stars` took 14.778 ms/frame (97.9% of draw time).
2. `gn_star_scan` took 13.120 ms/frame (86.9% of draw time).
3. `pov_preserve_half` took 0.141 ms/frame (0.9% of draw time).

This report makes no WASM or native comparison.

## Caveats

- All scopes absorb ISR time (CYCCNT free-runs), and instrumentation adds its own overhead.
- `filter_blend` parents under whichever scope first enters it; this effect's windows carry no blend counter.
- Mixed-parent and duplicate-name scope totals can overlap.
- Selective-O3: the image is the shipping `-Os` base with the landed `HS_O3` regions active; this report does not attribute them to individual scopes.
- No dwell-compression knobs were used; the capture ran at shipping preset timing with the default epoch.
- Captured on board COM3 from the clean detached worktree `C:/work/temp/Holosphere-sweep-20261213b` at master `0728acc4d` (provenance `source_sha`).
- Exactness: per-window root cyc versus wall differs by 0.2–15.6 ppm, the known frame-start phase-lock and micros() truncation scatter.

## Harness

`targets/Profile/Profile.ino` + `HS_PROFILE_TARGET=GnomonicStars`, `HS_PROFILE_WINDOW=32`; `just profile GnomonicStars` = build + flash + capture.
