# GSReactionDiffusion on-device profile — Teensy 4.0, segmented mode (2026-12-13, **selective -O3**)

Point-in-time snapshot (regenerate with `just profile GSReactionDiffusion`) of the 60-second Phantasm slot. Raw capture `build/prof/gsreactiondiffusion_ship.log` (a preserved copy, mtime kept, lives in `build/sweep/logs_laneA2/gsreactiondiffusion_ship.log`). Supersedes `profile_gsreactiondiffusion_teensy_2026-11-20.md`.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM3 (serial 6362410), 600 MHz |
| Image | `profile` env: shipping selective `-O3` regions on the `-Os` base, newlib-nano |
| Driver | `POVSegmented<288,4,480>`, segment 0 master, synchronized, flywheel and DMA interrupts enabled |
| Effect | GSReactionDiffusion 288×144, single-entry playlist, source `0728acc4d21424e092f9392a985ff1326277f905` |
| Method | `HS_PROFILE` cycle scopes, window = 32 frames, 60 s slot, 64 s acquisition (`tools/profile_sweep.sh g1_ship`) |
| Reproduce | `just profile GSReactionDiffusion`; exact: `HS_TEENSY_PORT=COM3 bash tools/profile_one.sh GSReactionDiffusion profile 64 32` from the captured revision |

Captured 2026-12-13 12:27, America/Los_Angeles (mtime of the raw log). Compiler `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `c0ff3ab84e1c3b0034dad91051e036982cb25089be98b28fee20924a94bc8a1c`.

Image size, profile image: `FLASH: code:82744, data:249340, headers:8908 free for files:1690624 / RAM1: variables:314272, code:18840, padding:13928 free for local variables:177248 / RAM2: variables:520064 free for malloc/new:4224`.

Image size, shipping Phantasm image: `FLASH: code:1313224, data:447164, headers:9068 free for files:262160 / RAM1: variables:313760, code:172952, padding:23656 free for local variables:13920 / RAM2: variables:520064 free for malloc/new:4224`.

Profile ELF SHA-256 `ed8ee6c0cbec265544b7c33902ec6688c29860f32f414b2b66f74d42526e64b5`. Shipping Phantasm ELF SHA-256 `657265a47eb24fba8dcb23b76fe9489ec541e98434a15ed429758f196cec059f`.

Exactness cross-check: window frames 801–832 root counter cyc ÷ 600 MHz is 1,496,603.0 µs against a measured wall sum of 1,496,601 µs, within **1.3 ppm** (`tools/parse_profile.py ... validate`). Across all 31 windows the per-window delta spans 0.1–4.1 ppm.

## Frame cadence

**Pass aggregate** (`parse_profile.py ... windows` footer): `grd_render` avg 38.41 ms/f, worst window 46.47 ms/f (frames 801-832), peak frame render 47.41 ms (frame 812), spilled 0/992 frames (0.00%). No pass frame spilled.

**Peak confirmed live render 47.409 ms** at frame 812. **0/945 confirmed live frames spilled** past 62.5 ms. Setup frame 1 took 24.664 ms render and 24.666 ms wall. Live render averaged 38.986 ms. Among complete live readouts, the largest window mean was 46.767 ms/frame at frames 801–832; the lowest was 26.300 ms/frame at frames 865–896. The dominant scope averaged 39.383 ms/frame across those readouts.

Against the 2026-11-20 capture (source `6cca5fb7f`, COM4), peak steady render moved from 47.186 to 47.409 ms (+0.5%), mean live render from 38.932 to 38.986 ms (+0.1%), the dominant-scope mean from 39.343 to 39.383 ms/frame (+0.1%), and setup frame 1 from 24.668 to 24.664 ms (-0.0%). Every comparison is within 5%. The earlier capture was on COM4 and this one on COM3.

The shipping ELF assigns 480 revolutions (60 s) at 480 RPM. The single-effect harness measures elapsed time from construction, using the first window's clock and successive ISR interval durations; the readouts ending at frames 928 and 960 bracket the cutoff at 58.400 s and 60.404 s. Per-frame wall durations bound the completions inside that window, confirming frames 929–946 before the boundary. Frames 2–946 are confirmed live. The raw file contains 1,000 frames, including 40 past the boundary window.

Boundary resolution leaves 14 frame(s), 947–960, with uncertain membership. Their largest render was 32.617 ms and 0 exceeded the budget. The live denominator lies between 945 and 959. Ranked cells use confirmed frames; peak and spill count hold under either cutoff.

The renderer covers one quadrant (10,368 pixels). A display window is 62.5 ms, giving 16 display opportunities per second. Live render held between 18.2 and 47.4 ms, so every confirmed frame fit one window, with 15.091 ms of margin at the worst frame. Render telemetry subtracts `canvas_buffer_wait` from draw time; the scope is the round-up idle to the next display flip, by design, and the driver also waits between draws.

README cells: peak 🟢 47.409, spilled 🟢 0/945 (0.00%).

README setup frame 1: 24.664 ms.

## Phase-by-phase readout

Phase schedule: GSReactionDiffusion runs one configuration for the whole slot with no authored preset change. Window-mean render drifts from 26.30 ms (frames 865–896) to 46.77 ms (frames 801–832); the dominant scope spans 26.00–46.47 ms/frame.

### Entry and setup (frames 1–32)

```
frame                       24.379 ms 14.63 Mcyc 100.0%
  pov_preserve_half         133.88 us  80.3 kcyc   0.5% x0.97 138 us/call
  grd_render                24.073 ms 14.44 Mcyc  98.7% x1 24073 us/call
    grd_shader_draw          9.936 ms  5.96 Mcyc  40.8% x6 1656 us/call
    grd_cull_flags          724.66 us 434.8 kcyc   3.0% x6 121 us/call
    grd_publish              1.959 ms  1.18 Mcyc   8.0% x6 327 us/call
    grd_physics              5.170 ms  3.10 Mcyc  21.2% x6 862 us/call
    grd_pigment              3.080 ms  1.85 Mcyc  12.6% x1 3080 us/call
    rd_lattice_basis        134.19 us  80.5 kcyc   0.6% x1 134 us/call
    grd_color_noise          2.319 ms  1.39 Mcyc   9.5% x1 2319 us/call
  rd_timeline_step           43.75 us  26.3 kcyc   0.2% x1 43.8 us/call
  canvas_clear               93.31 us  56.0 kcyc   0.4% x1 93.3 us/call
  canvas_buffer_wait          1.22 us    745 cyc   0.0% x1 1.22 us/call
```

Wall min/mean/max was 19.773/24.379/26.865 ms. Render averaged 24.378 ms per frame, including 24.073 ms in `grd_render`. Mixed-parent counters listed outside the frame tree: `grd_color_palette` 0.424 ms/frame over 0.03 calls/frame, `grd_seed_reaction` 0.411 ms/frame over 0.03 calls/frame; their time is also counted inside the scopes that call them.

Frame 1 rendered in 24.664 ms, and is excluded from the ranked cells; the remaining 31 frames of this window average 24.369 ms. This regime leaves 38.122 ms of mean render headroom per display window.

### Window containing the live peak (frames 801–832)

```
frame                       46.769 ms 28.06 Mcyc 100.0%
  pov_preserve_half         134.12 us  80.5 kcyc   0.3% x1 134 us/call
  grd_render                46.468 ms 27.88 Mcyc  99.4% x1 46468 us/call
    grd_shader_draw         27.679 ms 16.61 Mcyc  59.2% x6 4613 us/call
    grd_cull_flags          725.31 us 435.2 kcyc   1.6% x6 121 us/call
    grd_publish              4.698 ms  2.82 Mcyc  10.0% x6 783 us/call
    grd_physics              5.186 ms  3.11 Mcyc  11.1% x6 864 us/call
    grd_pigment              4.231 ms  2.54 Mcyc   9.0% x1 4231 us/call
    rd_lattice_basis        135.00 us  81.0 kcyc   0.3% x1 135 us/call
    grd_color_noise          2.330 ms  1.40 Mcyc   5.0% x1 2330 us/call
  rd_timeline_step           40.84 us  24.5 kcyc   0.1% x1 40.8 us/call
  canvas_clear               89.72 us  53.8 kcyc   0.2% x1 89.7 us/call
  canvas_buffer_wait          1.19 us    724 cyc   0.0% x1 1.19 us/call
```

Wall min/mean/max was 45.487/46.768/47.410 ms. Render averaged 46.767 ms per frame, including 46.468 ms in `grd_render`.

The peak live frame, 47.409 ms at frame 812, sits in this window. This regime leaves 15.733 ms of mean render headroom per display window.

### Final complete in-show window (frames 897–928)

```
frame                       27.786 ms 16.67 Mcyc 100.0%
  pov_preserve_half         136.69 us  82.0 kcyc   0.5% x1 137 us/call
  grd_render                27.484 ms 16.49 Mcyc  98.9% x1 27484 us/call
    grd_shader_draw         12.857 ms  7.71 Mcyc  46.3% x6 2143 us/call
    grd_cull_flags          724.94 us 435.0 kcyc   2.6% x6 121 us/call
    grd_publish              1.950 ms  1.17 Mcyc   7.0% x6 325 us/call
    grd_physics              5.163 ms  3.10 Mcyc  18.6% x6 861 us/call
    grd_pigment              3.589 ms  2.15 Mcyc  12.9% x1 3589 us/call
    rd_lattice_basis        129.97 us  78.0 kcyc   0.5% x1 130 us/call
    grd_color_noise          2.321 ms  1.39 Mcyc   8.4% x1 2321 us/call
  rd_timeline_step           39.25 us  23.6 kcyc   0.1% x1 39.2 us/call
  canvas_clear               89.44 us  53.7 kcyc   0.3% x1 89.4 us/call
  canvas_buffer_wait          1.06 us    646 cyc   0.0% x1 1.06 us/call
```

Wall min/mean/max was 24.023/27.786/31.954 ms. Render averaged 27.785 ms per frame, including 27.484 ms in `grd_render`.

This regime leaves 34.715 ms of mean render headroom per display window.

### Per-pixel figures

The representative window has no complete blend counter for its 10,368 output pixels.

## Column-ISR / DMA marshaling cost

Frames 801–832, measured over the separate 1,999,988 µs interrupt interval. Each row gives calls per frame, min/mean/max cost per call, and CPU share.

```
isr_wake             1152.1/frame  0.516/1.758/23.756 us  3.24%
  isr_pack            144.0/frame  5.966/7.471/18.093 us  1.72%
  isr_dma_submit      144.0/frame  0.616/0.945/5.125 us  0.21%
```

- Pack costs 7.471 µs per call on average against 0.945 µs for the DMA submit (1.72% and 0.21% of CPU).
- Submission starts asynchronous SPI transfer. The 600-byte strobed column has a 230 µs transfer budget at 24 MHz; the wire time overlaps foreground work.
- Inclusive `isr_wake` takes 3.24% of CPU, leaving 60.475 ms of each 62.5 ms display window outside the flywheel ISR. Pack and submit run nested inside wake and are not added to it. Render telemetry already includes ISR time, so the worst live frame (47.409 ms) is compared with the 62.5 ms window directly: 15.091 ms of margin, no speedup required in any phase. DMA completion and other interrupts have no separate timing counter.

## Summary ranking

1. `grd_render` took 46.468 ms/frame (99.4% of draw time).
2. `grd_shader_draw` took 27.679 ms/frame (59.2% of draw time).
3. `grd_physics` took 5.186 ms/frame (11.1% of draw time).

This report makes no WASM or native comparison.

## Caveats

- All scopes absorb ISR time (CYCCNT free-runs), and instrumentation adds its own overhead.
- `filter_blend` parents under whichever scope first enters it; this effect's windows carry no blend counter.
- Mixed-parent and duplicate-name scope totals can overlap.
- Selective-O3: the image is the shipping `-Os` base with the landed `HS_O3` regions active; this report does not attribute them to individual scopes.
- No dwell-compression knobs were used; the capture ran at shipping preset timing with the default epoch.
- Captured on board COM3 from the clean detached worktree `C:/work/temp/Holosphere-sweep-20261213b` at master `0728acc4d` (provenance `source_sha`).
- Exactness: per-window root cyc versus wall differs by 0.1–4.1 ppm.

## Harness

`targets/Profile/Profile.ino` + `HS_PROFILE_TARGET=GSReactionDiffusion`, `HS_PROFILE_WINDOW=32`; `just profile GSReactionDiffusion` = build + flash + capture.
