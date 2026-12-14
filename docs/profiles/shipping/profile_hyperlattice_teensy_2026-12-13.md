# HyperLattice on-device profile — Teensy 4.0, segmented mode (2026-12-13, **selective -O3**)

Point-in-time capture of the 340-second Phantasm slot. Raw capture `build/prof/hyperlattice_ship.log` (a preserved copy, mtime kept, lives in `build/sweep/logs_laneA/hyperlattice_ship.log`). Supersedes `profile_hyperlattice_teensy_2026-11-20.md`.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM3, 600 MHz |
| Image | Shipping selective `-O3` regions on the `-Os` base, newlib-nano |
| Driver | `POVSegmented<288,4,480>`, segment 0 master, synchronized, flywheel and DMA interrupts enabled |
| Effect | HyperLattice at source `bd07d254722163a127e5cdfc1cd883ea6f28a0f8` |
| Method | 340 s slot, 346 s acquisition, 16 frames per counter dump |
| Reproduce | `HS_TEENSY_PORT=COM3 bash tools/profile_one.sh HyperLattice profile 346 16` from the captured revision |

Captured 2026-12-13 11:37, America/Los_Angeles. Compiler `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `67de1ac2ac48befc0f1cc4e88ba48c7cc166fe3884fe41844faff38fbc2b1ace`.

Profile image size `FLASH: code:132856, data:149168, headers:8792 free for files:1740800 / RAM1: variables:313024, code:14216, padding:18552 free for local variables:178496 / RAM2: variables:520064 free for malloc/new:4224`.

Shipping Phantasm image size `FLASH: code:1313224, data:447164, headers:9068 free for files:262160 / RAM1: variables:313760, code:172952, padding:23656 free for local variables:13920 / RAM2: variables:520064 free for malloc/new:4224`.

Profile ELF SHA-256 `9a97cf8bf2be99795a9c2adeee335e2e2cf351b97cccc16633c8bd18a19e47f7`. Shipping Phantasm ELF SHA-256 `723a70c84f7c2a989584fca6c2fcb8f1ee5c22e49dbfc991858656f0223195bb`.

Exactness cross-check, frames 3089–3104. The root counter measured 764620.098 µs, compared with 764,618 µs of draw time (2.74 ppm).

## Frame cadence

**Peak confirmed live render 56.299 ms** at frame 3209 (octet-4d-flight). **0/5,423 confirmed live frames spilled** over 62.5 ms. Setup frame 1 took 46.475 ms. Live render averaged 29.870 ms.

Among complete live readouts, the largest window mean was 47.787 ms/frame at frames 3089–3104. The dominant scope averaged 27.702 ms/frame across those readouts.

The shipping ELF assigns 2,720 revolutions (340 s). The single-effect harness records elapsed microseconds from its initial ISR snapshot at construction. Consecutive ISR intervals include foreground waits and USB output. Draw durations bound frame completions within the readout that crosses 340 s. Frames 2–5424 are confirmed live. The raw file contains 5,465 frames, including 25 confirmed after the boundary.

Boundary resolution leaves 16 frame(s), 5425–5440, with uncertain membership. Their largest render was 27.492 ms and 0 exceeded the budget. The live denominator lies between 5,423 and 5,439. Ranked cells use confirmed frames. Peak and spill count hold under either cutoff.

The renderer covers one quadrant (10,368 pixels). Half a revolution is 62.5 ms, giving 16 display opportunities per second. Render telemetry subtracts `canvas_buffer_wait` from draw time. The driver also waits between draws.

README cells: peak 🟢 56.299 (9), spilled 🟢 0/5423 (0.00%).

README setup frame 1: 46.475 ms.

Versus 2026-11-20 (COM4, source `6cca5fb7`): peak live render 53.279 to 56.299 ms (+3.020 ms, +5.7%), setup frame 1 45.645 to 46.475 ms (+0.830 ms), mean live render 29.859 to 29.870 ms (+0.0%), dominant-scope mean 27.775 to 27.702 ms (-0.3%). The earlier capture was on COM4 and this one on COM3 (boards are interchangeable); neither has a spilled frame. The movement is confined to octet-4d-flight: its held-window scope cost went 43.161 to 45.754 ms/frame (+6.0%) and its live peak 53.279 to 56.299 ms; the other eight presets are within about 1.5% of the earlier table and the overall mean is unchanged. Treat it as a flag to re-measure rather than a settled regression.

## Phase-by-phase readout

### Entry and setup (frames 1–16)

```
frame                    27.170 ms 16.30 Mcyc 100.0%
  pov_preserve_half      133.50 us  80.1 kcyc   0.5% x0.94 142 us/call
  hl_shader_draw         22.402 ms 13.44 Mcyc  82.5% x0.94 23896 us/call
  hl_shader_draw          2.864 ms  1.72 Mcyc  10.5% x0.06 45828 us/call
  palette_cycle_step      1.295 ms 777.1 kcyc   4.8% x1 1295 us/call
  hl_timeline_step        16.21 us   9.7 kcyc   0.1% x1 16.2 us/call
  canvas_clear           107.52 us  64.5 kcyc   0.4% x1 108 us/call
  canvas_buffer_wait       1.66 us    996 cyc   0.0% x1 1.66 us/call
```

Wall min/mean/max was 25.012/27.169/46.484 ms. Render averaged 27.168 ms per frame, including 2.864 ms in `hl_shader_draw`.

This regime leaves 35.332 ms of mean render headroom per display window.

### Window containing the live peak (frames 3201–3216)

```
frame                    47.069 ms 28.24 Mcyc 100.0%
  pov_preserve_half      136.09 us  81.7 kcyc   0.3% x1 136 us/call
  hl_shader_draw         45.025 ms 27.01 Mcyc  95.7% x1 45025 us/call
  palette_cycle_step      1.405 ms 843.2 kcyc   3.0% x1 1405 us/call
  hl_timeline_step        17.07 us  10.2 kcyc   0.0% x1 17.1 us/call
  canvas_clear            95.16 us  57.1 kcyc   0.2% x1 95.2 us/call
  canvas_buffer_wait       2.03 us   1.2 kcyc   0.0% x1 2.03 us/call
```

Wall min/mean/max was 40.643/47.069/56.300 ms. Render averaged 47.067 ms per frame, including 45.025 ms in `hl_shader_draw`.

This regime leaves 15.433 ms of mean render headroom per display window.

### Most expensive qualified preset window (frames 3089–3104)

```
frame                    47.789 ms 28.67 Mcyc 100.0%
  pov_preserve_half      137.94 us  82.8 kcyc   0.3% x1 138 us/call
  hl_shader_draw         45.754 ms 27.45 Mcyc  95.7% x1 45754 us/call
  palette_cycle_step      1.414 ms 848.6 kcyc   3.0% x1 1414 us/call
  hl_timeline_step         4.55 us   2.7 kcyc   0.0% x1 4.55 us/call
  canvas_clear            94.98 us  57.0 kcyc   0.2% x1 95.0 us/call
  canvas_buffer_wait       1.91 us   1.1 kcyc   0.0% x1 1.91 us/call
```

Wall min/mean/max was 46.093/47.788/48.869 ms. Render averaged 47.787 ms per frame, including 45.754 ms in `hl_shader_draw`.

This regime leaves 14.713 ms of mean render headroom per display window.

### Highest render outside qualified holds (frames 3105–3120)

```
frame                    47.267 ms 28.36 Mcyc 100.0%
  pov_preserve_half      139.46 us  83.7 kcyc   0.3% x1 139 us/call
  hl_shader_draw         45.211 ms 27.13 Mcyc  95.6% x1 45211 us/call
  palette_cycle_step      1.423 ms 853.6 kcyc   3.0% x1 1423 us/call
  hl_timeline_step         8.77 us   5.3 kcyc   0.0% x1 8.77 us/call
  canvas_clear            95.29 us  57.2 kcyc   0.2% x1 95.3 us/call
  canvas_buffer_wait       1.93 us   1.2 kcyc   0.0% x1 1.93 us/call
```

Wall min/mean/max was 45.240/47.267/49.265 ms. Render averaged 47.266 ms per frame, including 45.211 ms in `hl_shader_draw`.

This regime leaves 15.234 ms of mean render headroom per display window.

### Final complete in-show window (frames 5409–5424)

```
frame                    26.840 ms 16.10 Mcyc 100.0%
  pov_preserve_half      142.68 us  85.6 kcyc   0.5% x1 143 us/call
  hl_shader_draw         24.784 ms 14.87 Mcyc  92.3% x1 24784 us/call
  palette_cycle_step      1.387 ms 832.3 kcyc   5.2% x1 1387 us/call
  hl_timeline_step        77.40 us  46.4 kcyc   0.3% x1 77.4 us/call
  canvas_clear            97.77 us  58.7 kcyc   0.4% x1 97.8 us/call
  canvas_buffer_wait       0.88 us    525 cyc   0.0% x1 0.88 us/call
```

Wall min/mean/max was 25.335/26.840/28.172 ms. Render averaged 26.839 ms per frame, including 24.784 ms in `hl_shader_draw`.

This regime leaves 35.661 ms of mean render headroom per display window.

### Per-preset table

Live peaks and spills include transitions attributed to each serial owner. Each row selects the eligible complete window with the largest dominant-scope cost. Bounds exclude setup and mixed-owner windows. The fps column gives the quantized cadence implied by the worst live render for that owner.

Authored departures last 240 frames. Cubic, octet and shell flight interpolate into their wide or close variant; the other departures fade through black. The serial marker lands at interpolation start or fade midpoint. Only complete windows inside the 320-frame dwell qualify.

| Preset / shape | Regime | Eligible windows | Frames | V/E/F/I | Blends/frame | Scope ms/frame | Render ms/frame | Live peak ms | fps | Live spilled |
|---|---|--:|---|---|--:|--:|--:|--:|--:|--:|
| octet-4d-flight | held preset | 19 | 3089–3104 | — | — | 45.754 | 47.787 | 56.299 | 16 | 0/559 |
| shell-4d-flight | held preset | 19 | 4593–4608 | — | — | 32.905 | 34.873 | 38.230 | 16 | 0/559 |
| shell-close-flight | held preset | 19 | 4145–4160 | — | — | 29.287 | 31.291 | 34.342 | 16 | 0/679 |
| octet-wide-flight | held preset | 19 | 2273–2288 | — | — | 29.234 | 31.252 | 31.918 | 16 | 0/679 |
| hypercube-flight | held preset | 19 | 1185–1200 | — | — | 28.817 | 30.815 | 38.466 | 16 | 0/559 |
| octet-flight | held preset | 19 | 1809–1824 | — | — | 27.869 | 29.878 | 32.778 | 16 | 0/439 |
| cubic-wide-flight | held preset | 19 | 769–784 | — | — | 25.671 | 27.631 | 29.739 | 16 | 0/753 |
| shell-flight | held preset | 19 | 3553–3568 | — | — | 25.252 | 27.259 | 30.156 | 16 | 0/439 |
| cubic-flight | held preset | 37 | 5249–5264 | — | — | 24.849 | 26.824 | 27.517 | 16 | 0/757 |

### Per-pixel figures

The representative window has no complete blend counter for its 10,368 output pixels.

## Column-ISR / DMA marshaling cost

Frames 3201–3216, measured over the separate 994,249 µs interrupt interval. Each row gives calls per frame, min/mean/max cost per call, and CPU share.

```
isr_wake            1145.4/frame  0.596/1.605/16.363 us  2.96%
  isr_pack           143.2/frame  4.535/6.151/9.721 us  1.41%
  isr_dma_submit     143.2/frame  0.603/0.935/9.218 us  0.21%
```

Inclusive wake time leaves 60.650 ms per display window outside the flywheel ISR. Pack and submit run inside wake. Submission starts asynchronous SPI transfer. The 600-byte strobed column has a 230 µs transfer budget at 24 MHz. DMA completion and other interrupts have no separate timing counter.

## Summary ranking

1. `hl_shader_draw` took 45.025 ms/frame (95.7% of draw time).
2. `palette_cycle_step` took 1.405 ms/frame (3.0% of draw time).
3. `pov_preserve_half` took 0.136 ms/frame (0.3% of draw time).

## Caveats

Foreground scopes include interrupt time and instrumentation overhead. The first caller determines where `filter_blend` appears. Mixed-parent and duplicate-name scope totals can overlap. The image uses shipping selective-O3 and authored preset timing. Captured on board COM3 at source `bd07d2547`, the tip recorded in the capture provenance; its diff against `0728acc4d` touches only `patterns/knotwork.shader.json` and `tools/profile_one.sh`, neither of which this effect reads. The working tree held only uncommitted `docs/` and `hardware/phantasm/diffuser/` changes, so the firmware source was clean. Scoped optimization regions include `core/render/scan/shader.h` and the pullback runtime/palette kernels. The single-entry harness measures duration from effect construction. Inter-effect handoff timing requires a playlist capture.

## Harness

`targets/Profile/Profile.ino` uses `HS_PROFILE_TARGET=HyperLattice` and `HS_PROFILE_WINDOW=16`. The measured checkout's recorded source diff held documentation changes only.
