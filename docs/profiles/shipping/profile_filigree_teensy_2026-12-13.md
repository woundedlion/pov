# Filigree on-device profile — Teensy 4.0, segmented mode (2026-12-13, **selective -O3**)

Point-in-time snapshot (regenerate with `just profile Filigree`) of the 105-second Phantasm slot. Raw capture `build/prof/filigree_ship.log` (a preserved copy, mtime kept, lives in `build/sweep/logs_laneA2/filigree_ship.log`). Supersedes `profile_filigree_teensy_2026-11-20.md`.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM3 (serial 6362410), 600 MHz |
| Image | `profile` env: shipping selective `-O3` regions on the `-Os` base, newlib-nano |
| Driver | `POVSegmented<288,4,480>`, segment 0 master, synchronized, flywheel and DMA interrupts enabled |
| Effect | Filigree 288×144, single-entry playlist, source `0728acc4d21424e092f9392a985ff1326277f905` |
| Method | `HS_PROFILE` cycle scopes, window = 16 frames, 105 s slot, 108 s acquisition (`tools/profile_sweep.sh g5_ship`) |
| Reproduce | `just profile Filigree`; exact: `HS_TEENSY_PORT=COM3 bash tools/profile_one.sh Filigree profile 108 16` from the captured revision |

Captured 2026-12-13 12:10, America/Los_Angeles (mtime of the raw log). Compiler `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `c67cb32f16969727d0d7753ff480ef304ad8c25dfab3a9bb9cf1fae4b7779810`.

Image size, profile image: `FLASH: code:175728, data:205328, headers:9088 free for files:1641472 / RAM1: variables:314336, code:31656, padding:1112 free for local variables:177184 / RAM2: variables:520064 free for malloc/new:4224`.

Image size, shipping Phantasm image: `FLASH: code:1313224, data:447164, headers:9068 free for files:262160 / RAM1: variables:313760, code:172952, padding:23656 free for local variables:13920 / RAM2: variables:520064 free for malloc/new:4224`.

Profile ELF SHA-256 `4870c90614103798c33e651fadfee13761cfa92f3ec20adee210f6543e6b5d51`. Shipping Phantasm ELF SHA-256 `657265a47eb24fba8dcb23b76fe9489ec541e98434a15ed429758f196cec059f`.

Exactness cross-check: window frames 1–16 root counter cyc ÷ 600 MHz is 492,861.8 µs against a measured wall sum of 492,863 µs, within **2.4 ppm** (`tools/parse_profile.py ... validate`). Across all 106 windows the per-window delta spans 0.1–12.2 ppm, the known scatter from frame starts phase-locking to the display window and `micros()` truncating.

## Frame cadence

**Pass aggregate** (`parse_profile.py ... windows` footer): `fx_shader_draw` avg 27.42 ms/f, worst window 29.35 ms/f (frames 1-16), peak frame render 56.46 ms (frame 1), spilled 0/1696 frames (0.00%). No pass frame spilled.

**Peak confirmed live render 50.127 ms** at frame 1271. **0/1,665 confirmed live frames spilled** past 62.5 ms. Setup frame 1 took 56.460 ms render and 56.480 ms wall. Live render averaged 28.543 ms. Among complete live readouts, the largest window mean was 31.005 ms/frame at frames 609–624; the lowest was 26.800 ms/frame at frames 737–752. The dominant scope averaged 27.389 ms/frame across those readouts.

Against the 2026-11-20 capture (source `6cca5fb7f`, COM4), peak steady render moved from 55.155 to 50.127 ms (-9.1%), mean live render from 42.602 to 28.543 ms (-33.0%), the dominant-scope mean from 41.791 to 27.389 ms/frame (-34.5%), and setup frame 1 from 78.329 to 56.460 ms (-27.9%). At least one of these moved by more than 5%. The earlier capture was on COM4 and this one on COM3.

The shipping ELF assigns 840 revolutions (105 s) at 480 RPM. The single-effect harness measures elapsed time from construction, using the first window's clock and successive ISR interval durations; the readouts ending at frames 1664 and 1680 bracket the cutoff at 104.403 s and 105.403 s. Per-frame wall durations bound the completions inside that window, confirming frames 1665–1666 before the boundary. Frames 2–1666 are confirmed live. The raw file contains 1,705 frames, including 25 past the boundary window.

Boundary resolution leaves 14 frame(s), 1667–1680, with uncertain membership. Their largest render was 29.498 ms and 0 exceeded the budget. The live denominator lies between 1,665 and 1,679. Ranked cells use confirmed frames; peak and spill count hold under either cutoff.

The renderer covers one quadrant (10,368 pixels). A display window is 62.5 ms, giving 16 display opportunities per second. Live render held between 26.2 and 50.1 ms, so every confirmed frame fit one window, with 12.373 ms of margin at the worst frame. Render telemetry subtracts `canvas_buffer_wait` from draw time; the scope is the round-up idle to the next display flip, by design, and the driver also waits between draws.

README cells: peak 🟢 50.127 (2), spilled 🟢 0/1665 (0.00%).

README setup frame 1: 56.460 ms.

## Phase-by-phase readout

Phase schedule: the serial `Preset:` markers split the capture into frames 1–623 jade-weave; frames 624–1270 ember-lattice; frames 1271–1666 jade-weave. Owners follow the marker convention: a frame belongs to the preset whose marker most recently preceded it, so frames before the first marker belong to jade-weave. The wrap back to `Preset: 1/2` is logged at frame 1271, inside the confirmed live frames. Filigree dwells 600 frames per preset (`PRESET_DWELL_FRAMES`) and departs with `Segue::Preset::Fade{48}`; the next preset's marker is logged at the fade's dark midpoint, so frame 624 begins ember-lattice's adoption.

### Entry and setup (frames 1–16)

```
frame                       30.804 ms 18.48 Mcyc 100.0%
  pov_preserve_half         132.12 us  79.3 kcyc   0.4% x0.94 141 us/call
  fx_shader_draw            29.348 ms 17.61 Mcyc  95.3% x1 29348 us/call
    fx_prepare_column        1.450 ms 869.9 kcyc   4.7% x144 10.1 us/call
  fx_palette_base_bake      777.88 us 466.7 kcyc   2.5% x1 778 us/call
    fx_palette_rgb_bake     660.94 us 396.6 kcyc   2.1% x1 661 us/call
  fx_prepare_frame           38.88 us  23.3 kcyc   0.1% x1 38.9 us/call
  fx_advance                164.50 us  98.7 kcyc   0.5% x1 164 us/call
  fx_timeline_step           17.38 us  10.4 kcyc   0.1% x1 17.4 us/call
  canvas_clear              102.69 us  61.6 kcyc   0.3% x1 103 us/call
  canvas_buffer_wait          2.44 us   1.5 kcyc   0.0% x1 2.44 us/call
```

Wall min/mean/max was 28.891/30.803/56.480 ms. Render averaged 30.802 ms per frame, including 29.348 ms in `fx_shader_draw`. Mixed-parent counters listed outside the frame tree: `fx_source_store` 2.995 ms/frame over 1.06 calls/frame; their time is also counted inside the scopes that call them.

Frame 1 rendered in 56.460 ms, and is excluded from the ranked cells; the remaining 15 frames of this window average 29.091 ms. This regime leaves 31.698 ms of mean render headroom per display window.

### jade-weave, highest-cost eligible window (frames 1425–1440)

```
frame                       29.326 ms 17.60 Mcyc 100.0%
  pov_preserve_half         143.50 us  86.1 kcyc   0.5% x1 144 us/call
  fx_shader_draw            28.053 ms 16.83 Mcyc  95.7% x1 28053 us/call
    fx_prepare_column        1.444 ms 866.3 kcyc   4.9% x144 10.0 us/call
  fx_palette_base_bake      719.25 us 431.6 kcyc   2.5% x1 719 us/call
    fx_palette_rgb_bake     606.12 us 363.7 kcyc   2.1% x1 606 us/call
  fx_prepare_frame           37.88 us  22.7 kcyc   0.1% x1 37.9 us/call
  fx_advance                 46.62 us  28.0 kcyc   0.2% x1 46.6 us/call
  fx_timeline_step           17.31 us  10.4 kcyc   0.1% x1 17.3 us/call
  canvas_clear               94.94 us  57.0 kcyc   0.3% x1 94.9 us/call
  canvas_buffer_wait          1.31 us    797 cyc   0.0% x1 1.31 us/call
```

Wall min/mean/max was 29.013/29.326/29.654 ms. Render averaged 29.325 ms per frame, including 28.053 ms in `fx_shader_draw`. Mixed-parent counters listed outside the frame tree: `fx_source_store` 0.005 ms/frame over 1.00 calls/frame; their time is also counted inside the scopes that call them.

This is the costliest eligible window of jade-weave by `fx_shader_draw`; the preset's worst live frame was 50.127 ms (frame 1271). This regime leaves 33.175 ms of mean render headroom per display window.

### ember-lattice, highest-cost eligible window (frames 993–1008)

```
frame                       28.009 ms 16.81 Mcyc 100.0%
  pov_preserve_half         139.56 us  83.7 kcyc   0.5% x1 140 us/call
  fx_shader_draw            27.280 ms 16.37 Mcyc  97.4% x1 27280 us/call
    fx_prepare_column        1.636 ms 981.8 kcyc   5.8% x144 11.4 us/call
  fx_palette_base_bake      110.69 us  66.4 kcyc   0.4% x1 111 us/call
  fx_prepare_frame           40.25 us  24.2 kcyc   0.1% x1 40.2 us/call
  fx_advance                 51.06 us  30.7 kcyc   0.2% x1 51.1 us/call
  fx_timeline_step           17.75 us  10.7 kcyc   0.1% x1 17.8 us/call
  canvas_clear               95.50 us  57.3 kcyc   0.3% x1 95.5 us/call
  canvas_buffer_wait          1.00 us    614 cyc   0.0% x1 1.00 us/call
```

Wall min/mean/max was 27.651/28.009/28.207 ms. Render averaged 28.008 ms per frame, including 27.280 ms in `fx_shader_draw`. Mixed-parent counters listed outside the frame tree: `fx_source_store` 0.006 ms/frame over 1.00 calls/frame; their time is also counted inside the scopes that call them.

This is the costliest eligible window of ember-lattice by `fx_shader_draw`; the preset's worst live frame was 49.673 ms (frame 624). This regime leaves 34.492 ms of mean render headroom per display window.

### Window containing the live peak (frames 1265–1280)

```
frame                       30.326 ms 18.20 Mcyc 100.0%
  pov_preserve_half         149.94 us  90.0 kcyc   0.5% x1 150 us/call
  fx_shader_draw            25.666 ms 15.40 Mcyc  84.6% x0.94 27378 us/call
    fx_prepare_column        1.445 ms 867.2 kcyc   4.8% x135 10.7 us/call
  fx_palette_base_bake      501.75 us 301.1 kcyc   1.7% x0.94 535 us/call
    fx_palette_rgb_bake     395.19 us 237.1 kcyc   1.3% x0.56 703 us/call
  fx_prepare_frame           99.75 us  59.9 kcyc   0.3% x1 99.8 us/call
  fx_advance                 50.12 us  30.1 kcyc   0.2% x1 50.1 us/call
  fx_timeline_step           40.81 us  24.5 kcyc   0.1% x1 40.8 us/call
  canvas_clear               96.50 us  57.9 kcyc   0.3% x1 96.5 us/call
  canvas_buffer_wait          1.06 us    663 cyc   0.0% x1 1.06 us/call
```

Wall min/mean/max was 27.257/30.325/50.127 ms. Render averaged 30.325 ms per frame, including 25.666 ms in `fx_shader_draw`. Mixed-parent counters listed outside the frame tree: `fx_source_store` 3.047 ms/frame over 1.00 calls/frame; their time is also counted inside the scopes that call them.

The peak live frame, 50.127 ms at frame 1271, sits in this window; the window contains a preset adoption, so it is not an eligible hold. `fx_source_store` totals 48.8 ms over the window's 16 frames, which matches one adoption-frame rebuild: the window's wall maximum is 50.127 ms against a 27.257 ms minimum. This regime leaves 32.175 ms of mean render headroom per display window.

### Final complete in-show window (frames 1649–1664)

```
frame                       29.241 ms 17.54 Mcyc 100.0%
  pov_preserve_half         139.12 us  83.5 kcyc   0.5% x1 139 us/call
  fx_shader_draw            27.962 ms 16.78 Mcyc  95.6% x1 27962 us/call
    fx_prepare_column        1.459 ms 875.7 kcyc   5.0% x144 10.1 us/call
  fx_palette_base_bake      722.25 us 433.4 kcyc   2.5% x1 722 us/call
    fx_palette_rgb_bake     606.81 us 364.1 kcyc   2.1% x1 607 us/call
  fx_prepare_frame           37.50 us  22.5 kcyc   0.1% x1 37.5 us/call
  fx_advance                 47.56 us  28.6 kcyc   0.2% x1 47.6 us/call
  fx_timeline_step           17.12 us  10.3 kcyc   0.1% x1 17.1 us/call
  canvas_clear               95.44 us  57.3 kcyc   0.3% x1 95.4 us/call
  canvas_buffer_wait          1.19 us    717 cyc   0.0% x1 1.19 us/call
```

Wall min/mean/max was 28.991/29.241/29.461 ms. Render averaged 29.240 ms per frame, including 27.962 ms in `fx_shader_draw`. Mixed-parent counters listed outside the frame tree: `fx_source_store` 0.006 ms/frame over 1.00 calls/frame; their time is also counted inside the scopes that call them.

This regime leaves 33.260 ms of mean render headroom per display window.

### Per-preset table

Live peaks and spills include transitions attributed to each serial owner. Each row selects the eligible complete window with the largest dominant-scope cost. Bounds exclude setup and mixed-owner windows. The fps column gives the quantized cadence implied by the worst live render for that owner.

| Preset / shape | Regime | Eligible windows | Frames | V/E/F/I | Blends/frame | Scope ms/frame | Render ms/frame | Live peak ms | fps | Live spilled |
|---|---|--:|---|---|--:|--:|--:|--:|--:|--:|
| jade-weave | held preset | 61 | 1425–1440 | — | — | 28.053 | 29.325 | 50.127 | 16 | 0/1018 |
| ember-lattice | held preset | 40 | 993–1008 | — | — | 27.280 | 28.008 | 49.673 | 16 | 0/647 |

The preset cycle wraps back to preset 1 at frame 1271 (`Preset: 1/2`). Against 2026-11-20 the per-preset live peaks moved jade-weave 45.828 to 50.127 ms (+9.4%), ember-lattice 55.155 to 49.673 ms (-9.9%).

The owner frame counts differ from the earlier capture (jade-weave 598 then 1018 now, ember-lattice 1068 then 647 now), because the preset schedule moved, so these per-preset peaks are not like for like.

### Per-pixel figures

The representative window has no complete blend counter for its 10,368 output pixels.

## Column-ISR / DMA marshaling cost

Frames 1265–1280, measured over the separate 1,002,647 µs interrupt interval. Each row gives calls per frame, min/mean/max cost per call, and CPU share.

```
isr_wake             1155.1/frame  0.576/1.503/12.865 us  2.77%
  isr_pack            144.4/frame  4.535/5.533/8.350 us  1.27%
  isr_dma_submit      144.4/frame  0.640/0.931/4.590 us  0.21%
```

- Pack costs 5.533 µs per call on average against 0.931 µs for the DMA submit (1.27% and 0.21% of CPU).
- Submission starts asynchronous SPI transfer. The 600-byte strobed column has a 230 µs transfer budget at 24 MHz; the wire time overlaps foreground work.
- Inclusive `isr_wake` takes 2.77% of CPU, leaving 60.769 ms of each 62.5 ms display window outside the flywheel ISR. Pack and submit run nested inside wake and are not added to it. Render telemetry already includes ISR time, so the worst live frame (50.127 ms) is compared with the 62.5 ms window directly: 12.373 ms of margin, no speedup required in any phase. DMA completion and other interrupts have no separate timing counter.

## Summary ranking

1. `fx_shader_draw` took 25.666 ms/frame (84.6% of draw time).
2. `fx_prepare_column` took 1.445 ms/frame (4.8% of draw time).
3. `fx_palette_base_bake` took 0.502 ms/frame (1.7% of draw time).

This report makes no WASM or native comparison.

## Caveats

- All scopes absorb ISR time (CYCCNT free-runs), and instrumentation adds its own overhead.
- `filter_blend` parents under whichever scope first enters it; this effect's windows carry no blend counter.
- Mixed-parent and duplicate-name scope totals can overlap.
- Selective-O3: the image is the shipping `-Os` base with the landed `HS_O3` regions active; this report does not attribute them to individual scopes.
- No dwell-compression knobs were used; the capture ran at shipping preset timing with the default epoch.
- Captured on board COM3 from the clean detached worktree `C:/work/temp/Holosphere-sweep-20261213b` at master `0728acc4d` (provenance `source_sha`).
- Exactness: per-window root cyc versus wall differs by 0.1–12.2 ppm, the known frame-start phase-lock and micros() truncation scatter.

## Harness

`targets/Profile/Profile.ino` + `HS_PROFILE_TARGET=Filigree`, `HS_PROFILE_WINDOW=16`; `just profile Filigree` = build + flash + capture.
