# DisplacementField on-device profile — Teensy 4.0, segmented mode (2026-12-13, **selective -O3**)

Point-in-time snapshot (regenerate with `just profile DisplacementField`) of the 121-second Phantasm slot. Raw capture `build/prof/displacementfield_ship.log` (a preserved copy, mtime kept, lives in `build/sweep/logs_laneA2/displacementfield_ship.log`). Supersedes `profile_displacementfield_teensy_2026-11-20.md`.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM3 (serial 6362410), 600 MHz |
| Image | `profile` env: shipping selective `-O3` regions on the `-Os` base, newlib-nano |
| Driver | `POVSegmented<288,4,480>`, segment 0 master, synchronized, flywheel and DMA interrupts enabled |
| Effect | DisplacementField 288×144, single-entry playlist, source `0728acc4d21424e092f9392a985ff1326277f905` |
| Method | `HS_PROFILE` cycle scopes, window = 32 frames, 121 s slot, 125 s acquisition (`tools/profile_sweep.sh g1_ship`) |
| Reproduce | `just profile DisplacementField`; exact: `HS_TEENSY_PORT=COM3 bash tools/profile_one.sh DisplacementField profile 125 32` from the captured revision |

Captured 2026-12-13 12:22, America/Los_Angeles (mtime of the raw log). Compiler `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `3e34e4b6cbaceacbc2f68ff6e4556204ecdbacf73c0daf7a63c6727bca421574`.

Image size, profile image: `FLASH: code:123168, data:150984, headers:8472 free for files:1748992 / RAM1: variables:314432, code:25992, padding:6776 free for local variables:177088 / RAM2: variables:520064 free for malloc/new:4224`.

Image size, shipping Phantasm image: `FLASH: code:1313224, data:447164, headers:9068 free for files:262160 / RAM1: variables:313760, code:172952, padding:23656 free for local variables:13920 / RAM2: variables:520064 free for malloc/new:4224`.

Profile ELF SHA-256 `a1b46e44efdd115756318ced2be39c5fefb585df8194894c81217adf462b5ada`. Shipping Phantasm ELF SHA-256 `657265a47eb24fba8dcb23b76fe9489ec541e98434a15ed429758f196cec059f`.

Exactness cross-check: window frames 737–768 root counter cyc ÷ 600 MHz is 1,348,257.9 µs against a measured wall sum of 1,348,259 µs, within **0.8 ppm** (`tools/parse_profile.py ... validate`). Across all 61 windows the per-window delta spans 0.0–8.9 ppm, the known scatter from frame starts phase-locking to the display window and `micros()` truncating.

## Frame cadence

**Pass aggregate** (`parse_profile.py ... windows` footer): `df_timeline_step` avg 35.24 ms/f, worst window 41.85 ms/f (frames 737-768), peak frame render 43.59 ms (frame 603), spilled 0/1952 frames (0.00%). No pass frame spilled.

**Peak confirmed live render 43.593 ms** at frame 603. **0/1,919 confirmed live frames spilled** past 62.5 ms. Setup frame 1 took 18.441 ms render and 18.441 ms wall. Live render averaged 35.639 ms. Among complete live readouts, the largest window mean was 42.131 ms/frame at frames 737–768; the lowest was 16.786 ms/frame at frames 1889–1920. The dominant scope averaged 35.449 ms/frame across those readouts.

Against the 2026-11-20 capture (source `6cca5fb7f`, COM3), peak steady render moved from 44.765 to 43.593 ms (-2.6%), mean live render from 35.847 to 35.639 ms (-0.6%), the dominant-scope mean from 35.648 to 35.449 ms/frame (-0.6%), and setup frame 1 from 18.584 to 18.441 ms (-0.8%). Every comparison is within 5%.

The shipping ELF assigns 968 revolutions (121 s) at 480 RPM. The single-effect harness measures elapsed time from construction, using the first window's clock and successive ISR interval durations; the readouts ending at frames 1920 and 1952 bracket the cutoff at 120.402 s and 122.404 s. The crossing window's ISR interval (2.003 s) exceeds its frame wall sum (0.953 s) by 1.050 s of foreground wait, which is more than any single frame lasts, so no frame inside it can be confirmed before the boundary. Frames 2–1920 are confirmed live. The raw file contains 1,976 frames, including 36 past the boundary window.

Boundary resolution leaves 20 frame(s), 1921–1940, with uncertain membership. Their largest render was 30.334 ms and 0 exceeded the budget. The live denominator lies between 1,919 and 1,939. Ranked cells use confirmed frames; peak and spill count hold under either cutoff.

The renderer covers one quadrant (10,368 pixels). A display window is 62.5 ms, giving 16 display opportunities per second. Live render held between 11.0 and 43.6 ms, so every confirmed frame fit one window, with 18.907 ms of margin at the worst frame. Render telemetry subtracts `canvas_buffer_wait` from draw time; the scope is the round-up idle to the next display flip, by design, and the driver also waits between draws.

README cells: peak 🟢 43.593 (2), spilled 🟢 0/1919 (0.00%).

README setup frame 1: 18.441 ms.

## Phase-by-phase readout

Phase schedule: the serial `Preset:` markers split the capture into frames 1–899 noise; frames 900–1911 balls; frames 1912–1920 noise. Owners follow the marker convention: a frame belongs to the preset whose marker most recently preceded it, so frames before the first marker belong to noise. The wrap back to `Preset: 1/2` is logged at frame 1912, inside the confirmed live frames. DisplacementField alternates a noise phase and a ball phase. The source declares `NOISE_HOLD_FRAMES = 600`, `NOISE_FADE_FRAMES = 150` and `BALL_PHASE_FRAMES = 900`; the capture shows `Preset: 2/2` (balls) at frame 900 and the wrap to `Preset: 1/2` (noise) at frame 1912.

### Entry and setup (frames 1–32)

```
frame                       28.694 ms 17.22 Mcyc 100.0%
  pov_preserve_half         141.19 us  84.7 kcyc   0.5% x0.97 146 us/call
  df_timeline_step          28.410 ms 17.05 Mcyc  99.0% x1 28410 us/call
    df_draw_rings           28.281 ms 16.97 Mcyc  98.6% x1 28281 us/call
      df_fused_scan         13.843 ms  8.31 Mcyc  48.2% x0.78 17719 us/call
      df_lut_bake            9.309 ms  5.59 Mcyc  32.4% x36 259 us/call
        df_hue_table_prep   322.38 us 193.4 kcyc   1.1% x12.78 25.2 us/call
        df_octave_noise      6.562 ms  3.94 Mcyc  22.9% x36 182 us/call
      df_chunk_cull         332.06 us 199.3 kcyc   1.2% x36.75 9.04 us/call
      df_lut_bake           657.34 us 394.4 kcyc   2.3% x9 73.0 us/call
        df_hue_table_prep     7.56 us   4.5 kcyc   0.0% x2.62 2.88 us/call
      df_chunk_cull         142.78 us  85.7 kcyc   0.5% x9 15.9 us/call
      df_fused_scan          2.433 ms  1.46 Mcyc   8.5% x0.22 11122 us/call
        ring_stack_table     1.737 ms  1.04 Mcyc   6.1% x1.78 975 us/call
    animation_noise_clock     0.16 us    110 cyc   0.0% x1 0.16 us/call
  canvas_clear              100.31 us  60.2 kcyc   0.3% x1 100 us/call
  canvas_buffer_wait          1.94 us   1.2 kcyc   0.0% x1 1.94 us/call
  df_prepare_fields           2.50 us   1.5 kcyc   0.0% x1 2.50 us/call
```

Wall min/mean/max was 17.047/28.694/32.377 ms. Render averaged 28.692 ms per frame, including 28.410 ms in `df_timeline_step`.

Frame 1 rendered in 18.441 ms, and is excluded from the ranked cells; the remaining 31 frames of this window average 29.023 ms. This regime leaves 33.808 ms of mean render headroom per display window.

### noise, highest-cost eligible window (frames 737–768)

```
frame                       42.133 ms 25.28 Mcyc 100.0%
  pov_preserve_half         142.38 us  85.4 kcyc   0.3% x1 142 us/call
  df_timeline_step          41.851 ms 25.11 Mcyc  99.3% x1 41851 us/call
    df_draw_rings           41.685 ms 25.01 Mcyc  98.9% x1 41685 us/call
      df_fused_scan         25.123 ms 15.07 Mcyc  59.6% x1 25123 us/call
      df_lut_bake           14.705 ms  8.82 Mcyc  34.9% x43.12 341 us/call
        df_hue_table_prep    1.105 ms 663.1 kcyc   2.6% x21.97 50.3 us/call
        df_octave_noise     10.331 ms  6.20 Mcyc  24.5% x43.12 240 us/call
      df_chunk_cull         434.09 us 260.5 kcyc   1.0% x45.28 9.59 us/call
    animation_noise_clock     0.16 us    112 cyc   0.0% x1 0.16 us/call
  canvas_clear               97.00 us  58.2 kcyc   0.2% x1 97.0 us/call
  canvas_buffer_wait          2.06 us   1.2 kcyc   0.0% x1 2.06 us/call
  df_prepare_fields           2.59 us   1.6 kcyc   0.0% x1 2.59 us/call
```

Wall min/mean/max was 41.355/42.133/43.069 ms. Render averaged 42.131 ms per frame, including 41.851 ms in `df_timeline_step`. Mixed-parent counters listed outside the frame tree: `ring_stack_table` 1.895 ms/frame over 2.00 calls/frame; their time is also counted inside the scopes that call them.

This is the costliest eligible window of noise by `df_timeline_step`; the preset's worst live frame was 43.593 ms (frame 603). This regime leaves 20.369 ms of mean render headroom per display window.

### balls, highest-cost eligible window (frames 1601–1632)

```
frame                       36.297 ms 21.78 Mcyc 100.0%
  pov_preserve_half         142.12 us  85.3 kcyc   0.4% x1 142 us/call
  df_timeline_step          35.984 ms 21.59 Mcyc  99.1% x1 35984 us/call
    df_draw_rings           35.703 ms 21.42 Mcyc  98.4% x1 35703 us/call
      df_fused_scan         20.385 ms 12.23 Mcyc  56.2% x1 20385 us/call
      df_lut_bake           12.932 ms  7.76 Mcyc  35.6% x41.62 311 us/call
        df_hue_table_prep   359.50 us 215.7 kcyc   1.0% x36.12 9.95 us/call
      df_chunk_cull         406.78 us 244.1 kcyc   1.1% x44 9.25 us/call
    animation_noise_clock     0.19 us    117 cyc   0.0% x1 0.19 us/call
  canvas_clear               97.75 us  58.7 kcyc   0.3% x1 97.8 us/call
  canvas_buffer_wait          2.72 us   1.6 kcyc   0.0% x1 2.72 us/call
  df_prepare_fields          13.88 us   8.3 kcyc   0.0% x1 13.9 us/call
```

Wall min/mean/max was 34.234/36.297/37.703 ms. Render averaged 36.295 ms per frame, including 35.984 ms in `df_timeline_step`. Mixed-parent counters listed outside the frame tree: `ring_stack_table` 1.747 ms/frame over 2.00 calls/frame; their time is also counted inside the scopes that call them.

This is the costliest eligible window of balls by `df_timeline_step`; the preset's worst live frame was 38.091 ms (frame 1053). This regime leaves 26.205 ms of mean render headroom per display window.

### Window containing the live peak (frames 577–608)

```
frame                       41.322 ms 24.79 Mcyc 100.0%
  pov_preserve_half         143.56 us  86.1 kcyc   0.3% x1 144 us/call
  df_timeline_step          41.038 ms 24.62 Mcyc  99.3% x1 41038 us/call
    df_draw_rings           40.879 ms 24.53 Mcyc  98.9% x1 40879 us/call
      df_fused_scan         24.432 ms 14.66 Mcyc  59.1% x1 24432 us/call
      df_lut_bake           14.597 ms  8.76 Mcyc  35.3% x42.78 341 us/call
        df_hue_table_prep    1.086 ms 651.6 kcyc   2.6% x21.25 51.1 us/call
        df_octave_noise     10.299 ms  6.18 Mcyc  24.9% x42.78 241 us/call
      df_chunk_cull         424.97 us 255.0 kcyc   1.0% x44.09 9.64 us/call
    animation_noise_clock     0.16 us    110 cyc   0.0% x1 0.16 us/call
  canvas_clear              100.09 us  60.1 kcyc   0.2% x1 100 us/call
  canvas_buffer_wait          2.00 us   1.2 kcyc   0.0% x1 2.00 us/call
  df_prepare_fields           2.56 us   1.5 kcyc   0.0% x1 2.56 us/call
```

Wall min/mean/max was 39.208/41.321/43.595 ms. Render averaged 41.319 ms per frame, including 41.038 ms in `df_timeline_step`. Mixed-parent counters listed outside the frame tree: `ring_stack_table` 1.845 ms/frame over 2.00 calls/frame; their time is also counted inside the scopes that call them.

The peak live frame, 43.593 ms at frame 603, sits in this window. This regime leaves 21.181 ms of mean render headroom per display window.

### Final complete in-show window (frames 1889–1920)

```
frame                       16.789 ms 10.07 Mcyc 100.0%
  pov_preserve_half         147.25 us  88.4 kcyc   0.9% x1 147 us/call
  df_timeline_step          16.496 ms  9.90 Mcyc  98.3% x1 16496 us/call
    df_draw_rings           16.308 ms  9.78 Mcyc  97.1% x1 16308 us/call
      df_fused_scan          9.341 ms  5.60 Mcyc  55.6% x0.78 11956 us/call
      df_lut_bake            2.725 ms  1.63 Mcyc  16.2% x10.84 251 us/call
        df_hue_table_prep    80.38 us  48.2 kcyc   0.5% x8.88 9.06 us/call
        df_octave_noise     449.75 us 269.9 kcyc   2.7% x2 225 us/call
      df_chunk_cull         118.38 us  71.0 kcyc   0.7% x11.72 10.1 us/call
      df_lut_bake           527.72 us 316.6 kcyc   3.1% x6 88.0 us/call
        df_hue_table_prep     9.38 us   5.6 kcyc   0.1% x3.31 2.83 us/call
      df_chunk_cull         112.56 us  67.5 kcyc   0.7% x7.41 15.2 us/call
      df_fused_scan          2.107 ms  1.26 Mcyc  12.6% x0.22 9633 us/call
        ring_stack_table     1.312 ms 787.3 kcyc   7.8% x1.78 737 us/call
    animation_noise_clock     0.19 us    117 cyc   0.0% x1 0.19 us/call
  canvas_clear               95.28 us  57.2 kcyc   0.6% x1 95.3 us/call
  canvas_buffer_wait          2.91 us   1.7 kcyc   0.0% x1 2.91 us/call
  df_prepare_fields           6.69 us   4.0 kcyc   0.0% x1 6.69 us/call
```

Wall min/mean/max was 10.964/16.788/28.637 ms. Render averaged 16.786 ms per frame, including 16.496 ms in `df_timeline_step`.

This regime leaves 45.714 ms of mean render headroom per display window.

### Per-preset table

Live peaks and spills include transitions attributed to each serial owner. Each row selects the eligible complete window with the largest dominant-scope cost. Bounds exclude setup and mixed-owner windows. The fps column gives the quantized cadence implied by the worst live render for that owner.

| Preset / shape | Regime | Eligible windows | Frames | V/E/F/I | Blends/frame | Scope ms/frame | Render ms/frame | Live peak ms | fps | Live spilled |
|---|---|--:|---|---|--:|--:|--:|--:|--:|--:|
| noise | noise phase | 27 | 737–768 | — | — | 41.851 | 42.131 | 43.593 | 16 | 0/907 |
| balls | ball phase | 30 | 1601–1632 | — | — | 35.984 | 36.295 | 38.091 | 16 | 0/1012 |

The preset cycle wraps back to preset 1 at frame 1912 (`Preset: 1/2`). Against 2026-11-20 the per-preset live peaks moved noise 44.765 to 43.593 ms (-2.6%), balls 37.338 to 38.091 ms (+2.0%).



### Per-pixel figures

The representative window has no complete blend counter for its 10,368 output pixels.

## Column-ISR / DMA marshaling cost

Frames 577–608, measured over the separate 2,002,643 µs interrupt interval. Each row gives calls per frame, min/mean/max cost per call, and CPU share.

```
isr_wake             1153.6/frame  0.515/1.681/20.278 us  3.09%
  isr_pack            144.2/frame  5.871/7.035/9.945 us  1.62%
  isr_dma_submit      144.2/frame  0.620/0.940/5.841 us  0.21%
```

- Pack costs 7.035 µs per call on average against 0.940 µs for the DMA submit (1.62% and 0.21% of CPU).
- Submission starts asynchronous SPI transfer. The 600-byte strobed column has a 230 µs transfer budget at 24 MHz; the wire time overlaps foreground work.
- Inclusive `isr_wake` takes 3.09% of CPU, leaving 60.569 ms of each 62.5 ms display window outside the flywheel ISR. Pack and submit run nested inside wake and are not added to it. Render telemetry already includes ISR time, so the worst live frame (43.593 ms) is compared with the 62.5 ms window directly: 18.907 ms of margin, no speedup required in any phase. DMA completion and other interrupts have no separate timing counter.

## Summary ranking

1. `df_timeline_step` took 41.038 ms/frame (99.3% of draw time).
2. `df_draw_rings` took 40.879 ms/frame (98.9% of draw time).
3. `df_fused_scan` took 24.432 ms/frame (59.1% of draw time).

This report makes no WASM or native comparison.

## Caveats

- All scopes absorb ISR time (CYCCNT free-runs), and instrumentation adds its own overhead.
- `filter_blend` parents under whichever scope first enters it; this effect's windows carry no blend counter.
- Mixed-parent and duplicate-name scope totals can overlap.
- Selective-O3: the image is the shipping `-Os` base with the landed `HS_O3` regions active; this report does not attribute them to individual scopes.
- No dwell-compression knobs were used; the capture ran at shipping preset timing with the default epoch.
- Captured on board COM3 from the clean detached worktree `C:/work/temp/Holosphere-sweep-20261213b` at master `0728acc4d` (provenance `source_sha`).
- Exactness: per-window root cyc versus wall differs by 0.0–8.9 ppm, the known frame-start phase-lock and micros() truncation scatter.

## Harness

`targets/Profile/Profile.ino` + `HS_PROFILE_TARGET=DisplacementField`, `HS_PROFILE_WINDOW=32`; `just profile DisplacementField` = build + flash + capture.
