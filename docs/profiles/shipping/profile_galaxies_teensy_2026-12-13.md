# Galaxies on-device profile — Teensy 4.0, segmented mode (2026-12-13, **selective -O3**)

Point-in-time snapshot (regenerate with `just profile Galaxies`) of the 60-second Phantasm slot. Raw capture `build/prof/galaxies_ship.log` (a preserved copy, mtime kept, lives in `build/sweep/logs_laneA2/galaxies_ship.log`). Supersedes `profile_galaxies_teensy_2026-11-20.md`.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM3 (serial 6362410), 600 MHz |
| Image | `profile` env: shipping selective `-O3` regions on the `-Os` base, newlib-nano |
| Driver | `POVSegmented<288,4,480>`, segment 0 master, synchronized, flywheel and DMA interrupts enabled |
| Effect | Galaxies 288×144, single-entry playlist, source `0728acc4d21424e092f9392a985ff1326277f905` |
| Method | `HS_PROFILE` cycle scopes, window = 16 frames, 60 s slot, 63 s acquisition (`tools/profile_sweep.sh g1_ship`) |
| Reproduce | `just profile Galaxies`; exact: `HS_TEENSY_PORT=COM3 bash tools/profile_one.sh Galaxies profile 63 16` from the captured revision |

Captured 2026-12-13 12:16, America/Los_Angeles (mtime of the raw log). Compiler `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `4d91fbe50f470db4bce17f399a870e567bf4ac614cfe8efdf881514f363acbd4`.

Image size, profile image: `FLASH: code:88152, data:149620, headers:9012 free for files:1784832 / RAM1: variables:313984, code:23944, padding:8824 free for local variables:177536 / RAM2: variables:520064 free for malloc/new:4224`.

Image size, shipping Phantasm image: `FLASH: code:1313224, data:447164, headers:9068 free for files:262160 / RAM1: variables:313760, code:172952, padding:23656 free for local variables:13920 / RAM2: variables:520064 free for malloc/new:4224`.

Profile ELF SHA-256 `b9c5bd0006a9271847eb383d2b77ac41a3b77b33c3f3021eb88036744e17f6be`. Shipping Phantasm ELF SHA-256 `657265a47eb24fba8dcb23b76fe9489ec541e98434a15ed429758f196cec059f`.

Exactness cross-check: window frames 865–880 root counter cyc ÷ 600 MHz is 691,319.0 µs against a measured wall sum of 691,320 µs, within **1.5 ppm** (`tools/parse_profile.py ... validate`). Across all 61 windows the per-window delta spans 0.0–143.1 ppm, the known scatter from frame starts phase-locking to the display window and `micros()` truncating; windows of very short frames (here the early 1.5-3 ms frames) amplify the 1 µs truncation per frame into the largest ppm figures.

## Frame cadence

**Pass aggregate** (`parse_profile.py ... windows` footer): `gx_particle_step` avg 16.00 ms/f, worst window 26.98 ms/f (frames 865-880), peak frame render 43.78 ms (frame 879), spilled 0/976 frames (0.00%). No pass frame spilled.

**Peak confirmed live render 43.783 ms** at frame 879. **0/949 confirmed live frames spilled** past 62.5 ms. Setup frame 1 took 1.475 ms render and 1.477 ms wall. Live render averaged 24.910 ms. Among complete live readouts, the largest window mean was 43.206 ms/frame at frames 865–880; the lowest was 2.280 ms/frame at frames 17–32. The dominant scope averaged 15.888 ms/frame across those readouts.

Against the 2026-11-20 capture (source `6cca5fb7f`, COM4), peak steady render moved from 43.659 to 43.783 ms (+0.3%), mean live render from 24.752 to 24.910 ms (+0.6%), the dominant-scope mean from 15.827 to 15.888 ms/frame (+0.4%), and setup frame 1 from 1.470 to 1.475 ms (+0.3%). Every comparison is within 5%. The earlier capture was on COM4 and this one on COM3.

The shipping ELF assigns 480 revolutions (60 s) at 480 RPM. The single-effect harness measures elapsed time from construction, using the first window's clock and successive ISR interval durations; the readouts ending at frames 944 and 960 bracket the cutoff at 59.416 s and 60.416 s. Per-frame wall durations bound the completions inside that window, confirming frames 945–950 before the boundary. Frames 2–950 are confirmed live. The raw file contains 984 frames, including 27 past the boundary window.

Boundary resolution leaves 7 frame(s), 951–957, with uncertain membership. Their largest render was 43.427 ms and 0 exceeded the budget. The live denominator lies between 949 and 956. Ranked cells use confirmed frames; peak and spill count hold under either cutoff.

The renderer covers one quadrant (10,368 pixels). A display window is 62.5 ms, giving 16 display opportunities per second. Live render held between 1.2 and 43.8 ms, so every confirmed frame fit one window, with 18.717 ms of margin at the worst frame. Render telemetry subtracts `canvas_buffer_wait` from draw time; the scope is the round-up idle to the next display flip, by design, and the driver also waits between draws.

README cells: peak 🟢 43.783, spilled 🟢 0/949 (0.00%).

README setup frame 1: 1.475 ms.

## Phase-by-phase readout

Phase schedule: Galaxies runs one configuration for the whole slot with no authored preset change. Window-mean render drifts from 2.28 ms (frames 17–32) to 43.21 ms (frames 865–880); the dominant scope spans 0.93–26.98 ms/frame. Cost climbs from 2.3 ms per frame at the start to roughly 42 ms by frames 785–800, then holds between 41.3 and 43.2 ms window mean through the end of the slot.

### Entry and setup (frames 1–16)

```
frame                        1.534 ms 920.6 kcyc 100.0%
  pov_preserve_half         139.44 us  83.7 kcyc   9.1% x0.94 149 us/call
  gx_draw_particles         832.06 us 499.2 kcyc  54.2% x1 832 us/call
  gx_particle_step          388.50 us 233.1 kcyc  25.3% x1 388 us/call
  gx_timeline_step           57.12 us  34.3 kcyc   3.7% x1 57.1 us/call
  canvas_clear               94.50 us  56.7 kcyc   6.2% x1 94.5 us/call
  canvas_buffer_wait          1.12 us    679 cyc   0.1% x1 1.12 us/call
```

Wall min/mean/max was 1.160/1.534/2.002 ms. Render averaged 1.533 ms per frame, including 0.389 ms in `gx_particle_step`.

Frame 1 rendered in 1.475 ms, and is excluded from the ranked cells; the remaining 15 frames of this window average 1.537 ms. This regime leaves 60.967 ms of mean render headroom per display window.

### Window containing the live peak (frames 865–880)

```
frame                       43.207 ms 25.92 Mcyc 100.0%
  pov_preserve_half         144.81 us  86.9 kcyc   0.3% x1 145 us/call
  gx_draw_particles         15.906 ms  9.54 Mcyc  36.8% x1 15906 us/call
  gx_particle_step          26.984 ms 16.19 Mcyc  62.5% x1 26984 us/call
  gx_timeline_step           61.31 us  36.8 kcyc   0.1% x1 61.3 us/call
  canvas_clear               86.62 us  52.0 kcyc   0.2% x1 86.6 us/call
  canvas_buffer_wait          1.06 us    646 cyc   0.0% x1 1.06 us/call
```

Wall min/mean/max was 42.629/43.207/43.784 ms. Render averaged 43.206 ms per frame, including 26.984 ms in `gx_particle_step`.

The peak live frame, 43.783 ms at frame 879, sits in this window. This regime leaves 19.294 ms of mean render headroom per display window.

### Final complete in-show window (frames 929–944)

```
frame                       41.858 ms 25.11 Mcyc 100.0%
  pov_preserve_half         144.31 us  86.6 kcyc   0.3% x1 144 us/call
  gx_draw_particles         14.624 ms  8.77 Mcyc  34.9% x1 14624 us/call
  gx_particle_step          26.923 ms 16.15 Mcyc  64.3% x1 26923 us/call
  gx_timeline_step           55.06 us  33.0 kcyc   0.1% x1 55.1 us/call
  canvas_clear               86.06 us  51.6 kcyc   0.2% x1 86.1 us/call
  canvas_buffer_wait          1.06 us    645 cyc   0.0% x1 1.06 us/call
```

Wall min/mean/max was 41.193/41.857/42.801 ms. Render averaged 41.856 ms per frame, including 26.923 ms in `gx_particle_step`.

This regime leaves 20.644 ms of mean render headroom per display window.

### Per-pixel figures

The representative window has no complete blend counter for its 10,368 output pixels.

## Column-ISR / DMA marshaling cost

Frames 865–880, measured over the separate 999,585 µs interrupt interval. Each row gives calls per frame, min/mean/max cost per call, and CPU share.

```
isr_wake             1151.6/frame  0.485/1.620/19.670 us  2.98%
  isr_pack            143.9/frame  4.753/6.263/9.155 us  1.44%
  isr_dma_submit      143.9/frame  0.676/0.930/0.988 us  0.21%
```

- Pack costs 6.263 µs per call on average against 0.930 µs for the DMA submit (1.44% and 0.21% of CPU).
- Submission starts asynchronous SPI transfer. The 600-byte strobed column has a 230 µs transfer budget at 24 MHz; the wire time overlaps foreground work.
- Inclusive `isr_wake` takes 2.98% of CPU, leaving 60.637 ms of each 62.5 ms display window outside the flywheel ISR. Pack and submit run nested inside wake and are not added to it. Render telemetry already includes ISR time, so the worst live frame (43.783 ms) is compared with the 62.5 ms window directly: 18.717 ms of margin, no speedup required in any phase. DMA completion and other interrupts have no separate timing counter.

## Summary ranking

1. `gx_particle_step` took 26.984 ms/frame (62.5% of draw time).
2. `gx_draw_particles` took 15.906 ms/frame (36.8% of draw time).
3. `pov_preserve_half` took 0.145 ms/frame (0.3% of draw time).

This report makes no WASM or native comparison.

## Caveats

- All scopes absorb ISR time (CYCCNT free-runs), and instrumentation adds its own overhead.
- `filter_blend` parents under whichever scope first enters it; this effect's windows carry no blend counter.
- Mixed-parent and duplicate-name scope totals can overlap.
- Selective-O3: the image is the shipping `-Os` base with the landed `HS_O3` regions active; this report does not attribute them to individual scopes.
- No dwell-compression knobs were used; the capture ran at shipping preset timing with the default epoch.
- Captured on board COM3 from the clean detached worktree `C:/work/temp/Holosphere-sweep-20261213b` at master `0728acc4d` (provenance `source_sha`).
- Exactness: per-window root cyc versus wall differs by 0.0–143.1 ppm, the known frame-start phase-lock and micros() truncation scatter.

## Harness

`targets/Profile/Profile.ino` + `HS_PROFILE_TARGET=Galaxies`, `HS_PROFILE_WINDOW=16`; `just profile Galaxies` = build + flash + capture.
