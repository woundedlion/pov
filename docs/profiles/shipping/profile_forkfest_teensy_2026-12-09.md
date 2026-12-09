# ForkFest on-device profile — Teensy 4.0, segmented mode (2026-12-09, **selective -O3**)

Point-in-time capture of the 378-second Phantasm slot (`-D HS_PROFILE_EPOCH_REVS=3200`). Raw capture `C:/work/Holosphere/build/prof/forkfest_stage7_rebased.log`.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM3 (serial 6362410), 600 MHz |
| Image | Shipping selective `-O3` regions on the `-Os` base, newlib-nano |
| Driver | `POVSegmented<288,4,480>`, segment 0 master, synchronized, flywheel and DMA interrupts enabled |
| Effect | ForkFest 288×144, single-entry playlist, Stage 7 qualification rebased onto `12fe0eaef` |
| Method | 378 s slot (1 full 9-preset cycle), 378 s acquisition, 16 frames per counter dump |
| Reproduce | `HS_TEENSY_PORT=COM3 bash tools/profile_one.sh ForkFest profile 378 16 -D HS_PROFILE_EPOCH_REVS=3200` |

Captured 2026-12-09 14:04, America/Los_Angeles. Compiler `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `1a47661d53d67cbc679a86a11dbc5707d07cadd30ad02776dc1f74d00865c441`.

Profile image size `FLASH: code:246336, data:163564, headers:8916 free for files:1612800 / RAM1: variables:313952, code:40632, padding:24904 free for local variables:144800 / RAM2: variables:520064 free for malloc/new:4224`.

Shipping Phantasm image size `FLASH: code:1240832, data:448424, headers:8512 free for files:333848 / RAM1: variables:313760, code:170776, padding:25832 free for local variables:13920 / RAM2: variables:520064 free for malloc/new:4224` (`+1,568 B` ITCM over the 43-effect baseline `169,208 B`).

Profile ELF SHA-256 `6116677c84dcbb0d026cd5c67f116c6c29cbe4c784407e192c44385a551147c2`. Shipping Phantasm ELF SHA-256 `8e4e10008167d99b38f2f52e40bc584f4b5838c4f11c146b36d8f294f084831f`.

Exactness cross-check, frames 5777–5792. The root counter measured 703,602 cyc/600 µs (422,161,215 cyc), compared with 703,604 µs of draw time (2.8 ppm).

## Frame cadence

**Peak confirmed live render 54.025 ms** at frame 643 (Preset 2 `relay`). **0/6,024 confirmed live frames spilled** over 62.5 ms (`green=9 red=0`). Setup frame 1 took 1.491 ms render (1.491 ms wall). Live render averaged 15.948 ms across the 6,024 live frames.

Among complete live readouts (376 windows, frames 1–6016), the largest window mean was 43.973 ms/frame at frames 5777–5792 (`mycelium`, Preset 9). `ff_render` averaged 41.74 ms/frame in that window; `parse_profile.py` aggregate over complete windows reports `peak frame render 54.02 ms (frames 641-656), spilled 0/6016 frames`, plus 9 trailing frames (6017–6025, max render 14.654 ms, 0 spills).

The renderer covers one quadrant (10,368 pixels). Half a revolution is 62.5 ms, giving 16 display opportunities per second. Render telemetry subtracts `canvas_buffer_wait` from draw time.

README cells: peak 🟢 54.025 (9), spilled 🟢 0/6024 (0.00%).

README setup frame 1: 1.491 ms.

## Phase-by-phase readout

ForkFest schedules 9 presets with a 480-frame hold (30 s at 16 fps) and a 192-frame departure transition (12 s, `DEPARTURE{192}`), giving 672 frames per preset and 6,048 frames (378 s) per full cycle (`HS_PROFILE_EPOCH_REVS=3200`).

### Entry and setup (frames 1–16)

```
frame                    4.222 ms  2.53 Mcyc 100.0%
  ff_render              2.621 ms  1.57 Mcyc  62.1% x1 2621 us/call
  ff_advance             1.288 ms  773 kcyc   30.5% x1 1288 us/call
  pov_preserve_half      137.0 us  82.2 kcyc   3.2% x0.94 146 us/call
  canvas_clear           100.2 us  60.2 kcyc   2.4% x1 100 us/call
  canvas_buffer_wait      2.50 us  1.51 kcyc   0.1% x1 2.50 us/call
```

Wall min/avg/max was 1.340/4.222/7.578 ms. Render averaged 4.220 ms per frame, including 2.621 ms in `ff_render` and 1.288 ms in `ff_advance`.

This warm-up regime leaves 58.280 ms of mean render headroom per display window.

### Window containing the live peak (frames 641–656, Preset 2 `relay`, Plot)

```
frame                   41.162 ms 24.70 Mcyc 100.0%
  ff_render             25.718 ms 15.43 Mcyc  62.5% x1 25718 us/call
  ff_advance            15.136 ms  9.08 Mcyc  36.8% x1 15136 us/call
  pov_preserve_half      137.6 us  82.6 kcyc   0.3% x1 138 us/call
  canvas_clear            91.1 us  54.7 kcyc   0.2% x1 91.1 us/call
  canvas_buffer_wait      2.63 us  1.61 kcyc   0.0% x1 2.63 us/call
```

Wall min/avg/max was 28.222/41.161/54.027 ms. Render averaged 41.159 ms per frame and hit the live peak of 54.025 ms at frame 643, when 16 active `RELAY` Plot lineages combine 25.718 ms of anti-aliased edge plotting with 15.136 ms of branch advancement.

This peak regime leaves 21.341 ms of mean render headroom (8.475 ms min headroom at the peak frame).

### Worst window mean (frames 5777–5792, Preset 9 `mycelium`, Scan)

```
frame                   43.975 ms 26.39 Mcyc 100.0%
  ff_render             41.742 ms 25.04 Mcyc  94.9% x1 41742 us/call
  ff_advance             1.934 ms  1.16 Mcyc   4.4% x1 1934 us/call
  pov_preserve_half      129.4 us  77.6 kcyc   0.3% x1 129 us/call
  canvas_clear            92.2 us  55.3 kcyc   0.2% x1 92.2 us/call
  canvas_buffer_wait      2.88 us  1.76 kcyc   0.0% x1 2.88 us/call
```

Wall min/avg/max was 40.607/43.975/49.866 ms. Render averaged 43.973 ms per frame (`41.742 ms` in `ff_render`), with Scan `walk` pinned in ITCM and interval/setup helpers in FLASH. Preset 9 peaked at 50.448 ms in the adjacent window (frames 5793–5808).

This steady Scan regime leaves 18.527 ms of mean render headroom per display window.

### Final complete in-show window (frames 6001–6016, Preset 1 `storm` wrap)

```
frame                   12.073 ms  7.24 Mcyc 100.0%
  ff_render              9.723 ms  5.83 Mcyc  80.5% x1 9723 us/call
  ff_advance             2.037 ms  1.22 Mcyc  16.9% x1 2037 us/call
  pov_preserve_half      138.1 us  82.9 kcyc   1.1% x1 138 us/call
  canvas_clear            91.4 us  54.9 kcyc   0.8% x1 91.4 us/call
  canvas_buffer_wait      2.75 us  1.68 kcyc   0.0% x1 2.75 us/call
```

Wall min/avg/max was 9.596/12.072/15.193 ms. Render averaged 12.070 ms per frame (`ff_render` 9.723 ms, `ff_advance` 2.037 ms).

This wrap regime leaves 50.430 ms of mean render headroom per display window.

### Per-preset table

Clean-hold windows exclude the boundary windows at each preset marker; live peak and spilled counts come from `parse_profile.py ... buckets` and include transitions owned by that preset.

| Preset | Name | Stroke | Regime | Best clean window | `ff_advance` ms/f | `ff_render` ms/f | Live peak ms | fps | Live spilled |
|---|---|---|---|---|--:|--:|--:|--:|--:|
| 9 | `mycelium` | `SCAN` | held preset | 5777–5792 | 2.26 | 41.74 | 50.45 | 16 | 0/671 |
| 7 | `romanesco` | `SCAN` | held preset | 4225–4240 | 2.92 | 38.48 | 46.28 | 16 | 0/671 |
| 1 | `storm` | `PLOT` | held + handoff | 5873–5888 | 14.42 | 35.59 | 48.38 | 16 | 0/648 |
| 8 | `lichtenberg` | `SCAN` | held preset | 4801–4816 | 2.78 | 28.23 | 38.53 | 16 | 0/671 |
| 2 | `relay` | `PLOT` | held preset | 641–656 | 15.14 | 25.72 | 54.02 | 16 | 0/671 |
| 6 | `vicsek` | `SCAN` | held preset | 3201–3216 | 2.27 | 21.23 | 26.08 | 16 | 0/671 |
| 5 | `meander` | `SCAN` | held preset | 3073–3088 | 0.82 | 21.17 | 24.85 | 16 | 0/671 |
| 3 | `tendrils` | `PLOT` | held preset | 1441–1456 | 1.26 | 8.09 | 11.84 | 16 | 0/671 |
| 4 | `cesaro` | `SCAN` | held preset | 2081–2096 | 1.31 | 6.03 | 11.67 | 16 | 0/671 |

### Per-pixel figures

Representative peak and Scan windows carry no separate blended-pixel counter (`ff_render` covers the 10,368-pixel quadrant output directly).

## Column-ISR / DMA marshaling cost

Frames 641–656 (peak live window), measured over the separate 983,466 µs interrupt interval. Each row gives calls per frame, min/mean/max cost per call, and CPU share.

```
isr_wake            1133.0/frame  0.518/1.615/23.411 us  2.97%
  isr_pack           141.6/frame  4.621/5.890/8.841 us   1.35%
  isr_dma_submit     141.6/frame  0.756/0.940/5.091 us   0.21%
```

Inclusive wake time leaves 60.644 ms per 62.5 ms display window outside the flywheel ISR. Pack and submit run inside wake. Submission starts asynchronous SPI transfer. DMA completion and other interrupts have no separate timing counter.

## Summary ranking

1. `ff_render` — 62.5% of the peak-render frame (25.718 ms) and 94.9% of the worst-mean frame (41.742 ms in Scan `mycelium`).
2. `ff_advance` — 36.8% of the peak-render frame (15.136 ms in `RELAY` Plot) and 4.4% of the worst-mean frame (1.934 ms).
3. `pov_preserve_half` — 0.3% of live heavy frames (~0.129–0.138 ms).
4. `canvas_clear` — 0.2% of live heavy frames (~0.091–0.092 ms).

## Caveats

- Foreground scopes absorb interrupt time and `HS_PROFILE` counter overhead.
- `ff_advance` vs `ff_render` balance depends strongly on stroke mode: `PLOT` presets (`storm`, `relay`) spend ~14–15 ms in `ff_advance` and draw fast, whereas dense `SCAN` presets (`romanesco`, `mycelium`) spend most of the frame in `ff_render`.
- Scoped ITCM placement pins `ForkFest`'s single `scan_region_body<..., true, false>` column-walk loop (`1,920 B`) while keeping `ForkFest`, `BranchForest`, `Polyline::get_horizontal_intervals`, and `BranchGrowth` in cached FLASH (`+1,568 B` total `RAM1 code` delta over the 43-effect baseline).
- Captured at the rebased Stage 7 source code prior to final profile-report and index commit.

## Harness

`targets/Profile/Profile.ino` uses `HS_PROFILE_TARGET=ForkFest`, `HS_PROFILE_WINDOW=16`, and `-D HS_PROFILE_EPOCH_REVS=3200`.
