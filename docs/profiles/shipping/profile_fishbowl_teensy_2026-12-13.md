# Fishbowl on-device profile — Teensy 4.0, segmented mode (2026-12-13, **selective -O3**)

Point-in-time snapshot (regenerate with `just profile Fishbowl`) of the 60-second Phantasm slot. Raw capture `build/prof/fishbowl_ship.log` (a preserved copy, mtime kept, lives in `build/sweep/logs_laneA2/fishbowl_ship.log`). Supersedes `profile_fishbowl_teensy_2026-11-20.md`.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM3 (serial 6362410), 600 MHz |
| Image | `profile` env: shipping selective `-O3` regions on the `-Os` base, newlib-nano |
| Driver | `POVSegmented<288,4,480>`, segment 0 master, synchronized, flywheel and DMA interrupts enabled |
| Effect | Fishbowl 288×144, single-entry playlist, source `0728acc4d21424e092f9392a985ff1326277f905` |
| Method | `HS_PROFILE` cycle scopes, window = 32 frames, 60 s slot, 64 s acquisition (`tools/profile_sweep.sh g1_ship`) |
| Reproduce | `just profile Fishbowl`; exact: `HS_TEENSY_PORT=COM3 bash tools/profile_one.sh Fishbowl profile 64 32` from the captured revision |

Captured 2026-12-13 12:19, America/Los_Angeles (mtime of the raw log). Compiler `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `8231f1757994bdf01f894431acb6196eba587b68cf066de3ad93b7271dcda9ed`.

Image size, profile image: `FLASH: code:142632, data:148676, headers:8724 free for files:1731584 / RAM1: variables:314080, code:40872, padding:24664 free for local variables:144672 / RAM2: variables:520064 free for malloc/new:4224`.

Image size, shipping Phantasm image: `FLASH: code:1313224, data:447164, headers:9068 free for files:262160 / RAM1: variables:313760, code:172952, padding:23656 free for local variables:13920 / RAM2: variables:520064 free for malloc/new:4224`.

Profile ELF SHA-256 `0df01216359575f3bbe3ff8d93d184f05e59c03202b2ba24842459c8c7017f42`. Shipping Phantasm ELF SHA-256 `657265a47eb24fba8dcb23b76fe9489ec541e98434a15ed429758f196cec059f`.

Exactness cross-check: window frames 737–768 root counter cyc ÷ 600 MHz is 738,742.0 µs against a measured wall sum of 738,744 µs, within **2.7 ppm** (`tools/parse_profile.py ... validate`). Across all 31 windows the per-window delta spans 0.1–9.3 ppm, the known scatter from frame starts phase-locking to the display window and `micros()` truncating.

## Frame cadence

**Pass aggregate** (`parse_profile.py ... windows` footer): `fish_build_vertices` avg 12.00 ms/f, worst window 12.75 ms/f (frames 737-768), peak frame render 27.11 ms (frame 215), spilled 0/992 frames (0.00%). No pass frame spilled.

**Peak confirmed live render 27.113 ms** at frame 215. **0/941 confirmed live frames spilled** past 62.5 ms. Setup frame 1 took 1.695 ms render and 1.696 ms wall. Live render averaged 21.379 ms. Among complete live readouts, the largest window mean was 24.061 ms/frame at frames 193–224; the lowest was 10.084 ms/frame at frames 33–64. The dominant scope averaged 12.315 ms/frame across those readouts.

Against the 2026-11-20 capture (source `6cca5fb7f`, COM4), peak steady render moved from 27.892 to 27.113 ms (-2.8%), mean live render from 21.518 to 21.379 ms (-0.6%), the dominant-scope mean from 12.223 to 12.315 ms/frame (+0.8%), and setup frame 1 from 1.653 to 1.695 ms (+2.5%). Every comparison is within 5%. The earlier capture was on COM4 and this one on COM3.

The shipping ELF assigns 480 revolutions (60 s) at 480 RPM. The single-effect harness measures elapsed time from construction, using the first window's clock and successive ISR interval durations; the readouts ending at frames 928 and 960 bracket the cutoff at 58.395 s and 60.395 s. Per-frame wall durations bound the completions inside that window, confirming frames 929–942 before the boundary. Frames 2–942 are confirmed live. The raw file contains 1,001 frames, including 41 past the boundary window.

Boundary resolution leaves 18 frame(s), 943–960, with uncertain membership. Their largest render was 24.960 ms and 0 exceeded the budget. The live denominator lies between 941 and 959. Ranked cells use confirmed frames; peak and spill count hold under either cutoff.

The renderer covers one quadrant (10,368 pixels). A display window is 62.5 ms, giving 16 display opportunities per second. Live render held between 1.4 and 27.1 ms, so every confirmed frame fit one window, with 35.387 ms of margin at the worst frame. Render telemetry subtracts `canvas_buffer_wait` from draw time; the scope is the round-up idle to the next display flip, by design, and the driver also waits between draws.

README cells: peak 🟢 27.113, spilled 🟢 0/941 (0.00%).

README setup frame 1: 1.695 ms.

## Phase-by-phase readout

Phase schedule: Fishbowl runs one configuration for the whole slot with no authored preset change. Window-mean render drifts from 10.08 ms (frames 33–64) to 24.06 ms (frames 193–224); the dominant scope spans 5.42–12.75 ms/frame.

### Entry and setup (frames 1–32)

```
frame                        4.272 ms  2.56 Mcyc 100.0%
  pov_preserve_half         140.66 us  84.4 kcyc   3.3% x0.97 145 us/call
  fish_multiline_draw        1.770 ms  1.06 Mcyc  41.4% x1 1770 us/call
  fish_build_vertices        1.881 ms  1.13 Mcyc  44.0% x1 1881 us/call
  fish_noise_prepare          8.53 us   5.1 kcyc   0.2% x1 8.53 us/call
  fish_timeline_step        214.84 us 128.9 kcyc   5.0% x1 215 us/call
    animation_noise_clock     0.19 us    114 cyc   0.0% x1 0.19 us/call
  canvas_clear               99.75 us  59.9 kcyc   2.3% x1 99.8 us/call
  canvas_buffer_wait          1.88 us   1.1 kcyc   0.0% x1 1.88 us/call
```

Wall min/mean/max was 1.405/4.272/8.119 ms. Render averaged 4.270 ms per frame, including 1.881 ms in `fish_build_vertices`.

Frame 1 rendered in 1.695 ms, and is excluded from the ranked cells; the remaining 31 frames of this window average 4.353 ms. This regime leaves 58.230 ms of mean render headroom per display window.

### Window containing the live peak (frames 193–224)

```
frame                       24.063 ms 14.44 Mcyc 100.0%
  pov_preserve_half         137.97 us  82.8 kcyc   0.6% x1 138 us/call
  fish_multiline_draw       10.231 ms  6.14 Mcyc  42.5% x1 10231 us/call
  fish_build_vertices       12.709 ms  7.63 Mcyc  52.8% x1 12709 us/call
  fish_noise_prepare          7.78 us   4.7 kcyc   0.0% x1 7.78 us/call
  fish_timeline_step        222.47 us 133.5 kcyc   0.9% x1 222 us/call
    animation_noise_clock     0.19 us    113 cyc   0.0% x1 0.19 us/call
  canvas_clear               95.88 us  57.5 kcyc   0.4% x1 95.9 us/call
  canvas_buffer_wait          1.94 us   1.2 kcyc   0.0% x1 1.94 us/call
```

Wall min/mean/max was 21.599/24.062/27.114 ms. Render averaged 24.061 ms per frame, including 12.709 ms in `fish_build_vertices`.

The peak live frame, 27.113 ms at frame 215, sits in this window. This regime leaves 38.439 ms of mean render headroom per display window.

### Final complete in-show window (frames 897–928)

```
frame                       23.187 ms 13.91 Mcyc 100.0%
  pov_preserve_half         139.56 us  83.8 kcyc   0.6% x1 140 us/call
  fish_multiline_draw        9.347 ms  5.61 Mcyc  40.3% x1 9347 us/call
  fish_build_vertices       12.711 ms  7.63 Mcyc  54.8% x1 12711 us/call
  fish_noise_prepare          8.72 us   5.2 kcyc   0.0% x1 8.72 us/call
  fish_timeline_step        225.91 us 135.5 kcyc   1.0% x1 226 us/call
    animation_noise_clock     0.19 us    113 cyc   0.0% x1 0.19 us/call
  canvas_clear               96.03 us  57.6 kcyc   0.4% x1 96.0 us/call
  canvas_buffer_wait          2.16 us   1.3 kcyc   0.0% x1 2.16 us/call
```

Wall min/mean/max was 21.230/23.187/25.446 ms. Render averaged 23.185 ms per frame, including 12.711 ms in `fish_build_vertices`.

This regime leaves 39.315 ms of mean render headroom per display window.

### Per-pixel figures

The representative window has no complete blend counter for its 10,368 output pixels.

## Column-ISR / DMA marshaling cost

Frames 193–224, measured over the separate 2,001,087 µs interrupt interval. Each row gives calls per frame, min/mean/max cost per call, and CPU share.

```
isr_wake             1152.7/frame  0.538/1.470/20.690 us  2.71%
  isr_pack            144.1/frame  4.563/5.261/7.795 us  1.21%
  isr_dma_submit      144.1/frame  0.633/0.933/6.881 us  0.21%
```

- Pack costs 5.261 µs per call on average against 0.933 µs for the DMA submit (1.21% and 0.21% of CPU).
- Submission starts asynchronous SPI transfer. The 600-byte strobed column has a 230 µs transfer budget at 24 MHz; the wire time overlaps foreground work.
- Inclusive `isr_wake` takes 2.71% of CPU, leaving 60.806 ms of each 62.5 ms display window outside the flywheel ISR. Pack and submit run nested inside wake and are not added to it. Render telemetry already includes ISR time, so the worst live frame (27.113 ms) is compared with the 62.5 ms window directly: 35.387 ms of margin, no speedup required in any phase. DMA completion and other interrupts have no separate timing counter.

## Summary ranking

1. `fish_build_vertices` took 12.709 ms/frame (52.8% of draw time).
2. `fish_multiline_draw` took 10.231 ms/frame (42.5% of draw time).
3. `fish_timeline_step` took 0.222 ms/frame (0.9% of draw time).

This report makes no WASM or native comparison.

## Caveats

- All scopes absorb ISR time (CYCCNT free-runs), and instrumentation adds its own overhead.
- `filter_blend` parents under whichever scope first enters it; this effect's windows carry no blend counter.
- Mixed-parent and duplicate-name scope totals can overlap.
- Selective-O3: the image is the shipping `-Os` base with the landed `HS_O3` regions active; this report does not attribute them to individual scopes.
- No dwell-compression knobs were used; the capture ran at shipping preset timing with the default epoch.
- Captured on board COM3 from the clean detached worktree `C:/work/temp/Holosphere-sweep-20261213b` at master `0728acc4d` (provenance `source_sha`).
- Exactness: per-window root cyc versus wall differs by 0.1–9.3 ppm, the known frame-start phase-lock and micros() truncation scatter.

## Harness

`targets/Profile/Profile.ino` + `HS_PROFILE_TARGET=Fishbowl`, `HS_PROFILE_WINDOW=32`; `just profile Fishbowl` = build + flash + capture.
