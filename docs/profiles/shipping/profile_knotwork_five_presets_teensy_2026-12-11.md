# Knotwork on-device profile — Teensy 4.0, segmented mode (2026-12-11, **selective -O3**)

Point-in-time capture of the 210-second Phantasm slot. Raw capture `C:/work/Holosphere/build/prof/knotwork_ship.log`. Replaces the earlier 2026-12-11 planar cycle-breaker capture (`55.995 ms` live peak).

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM3 (serial 6362410), 600 MHz |
| Image | Shipping selective `-O3` regions on the `-Os` base, newlib-nano |
| Driver | `POVSegmented<288,4,480>`, segment 0 master, synchronized, flywheel and DMA interrupts enabled |
| Effect | Knotwork 288×144, single-entry playlist, captured at `0a6e3202d23319fff9b402c41e9b506ced68d2bc` (`fix/20261211-knotwork-weave` rebased on `master`) |
| Method | 210 s slot (1 full 5-preset cycle), 210 s acquisition, 16 frames per counter dump |
| Reproduce | `HS_TEENSY_PORT=COM3 bash tools/profile_one.sh Knotwork profile 210 16` from the captured revision |

Captured 2026-12-11 13:18, America/Los_Angeles. Compiler `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `171499269acba074e4f519e1ba674b409d9fac88236ab532e53db651d5ca263c`.

Shipping Phantasm image size `FLASH: code:1275440, data:450260, headers:8932 free for files:296984 / RAM1: variables:313760, code:171336, padding:25272 free for local variables:13920 / RAM2: variables:520064 free for malloc/new:4224` (`+64 B` ITCM over the 44-effect `master` baseline `171,272 B`, `+0 B` over the prior Knotwork baseline).

Profile ELF SHA-256 `b5294c66a6d53d51d61c8d2f56fe93650ad5fc3738597343f626103824c08a09`. Shipping Phantasm ELF SHA-256 `7b398f5e1ae1a244ec643863ee56c7ecb4a6abe215dcd9307a81a1cbd4df2671`.

Exactness cross-check, frames 3025–3040. The root counter measured 702,682.8 µs (`421,609,675 cyc`), compared with 702,681 µs of wall frame time (2.5 ppm).

## Frame cadence

**Peak confirmed live render 50.009 ms** at frame 3114 (Preset 5 `icosidodec-gothic`). **0/3,335 confirmed live frames spilled** over 62.5 ms (`green=5 red=0` once setup frame 1 is excluded). Setup frame 1 took 76.326 ms render (`76.328 ms` wall). Live render averaged 35.336 ms across frames 2–3336.

Among complete live readouts (208 windows, frames 1–3328), the largest window mean was 44.506 ms/frame render (44.507 ms/frame wall) at frames 3185–3200 (`icosidodec-gothic`, Preset 5). `fx_shader_draw` averaged 41.841 ms/frame in that window (and 41.938 ms/frame in clean hold window 3025–3040); the trailing 8 frames (3329–3336, Preset 1 hold) completed with 0 spills.

The renderer covers one quadrant (10,368 pixels). Half a revolution is 62.5 ms, giving 16 display opportunities per second. Render telemetry subtracts `canvas_buffer_wait` from draw time.

README cells: peak 🟢 50.009 (5), spilled 🟢 0/3335 (0.00%).

README setup frame 1: 76.326 ms.

## Phase-by-phase readout

Knotwork schedules 5 presets with a 600-frame hold and 48-frame `Fade{48}` linear departure transition (648 frames / 40.5 s per slot at 16 fps; 3,240 frames / 202.5 s per full 5-preset cycle).

### Entry and setup (frames 1–16)

```
frame                    41.973 ms 25.18 Mcyc 100.0%
  fx_shader_draw         40.753 ms 24.45 Mcyc  97.1% x1 40753 us/call
    fx_prepare_column   522.8 us 313.7 kcyc   1.2% x144 3.63 us/call
  fx_palette_base_bake  808.1 us 484.9 kcyc   1.9% x1 808 us/call
    fx_palette_rgb_bake 725.8 us 435.5 kcyc   1.7% x1 726 us/call
  pov_preserve_half     130.8 us  78.5 kcyc   0.3% x0.94 140 us/call
  canvas_clear           94.6 us  56.7 kcyc   0.2% x1 94.6 us/call
  fx_advance             58.8 us  35.3 kcyc   0.1% x1 58.8 us/call
  fx_prepare_frame       18.2 us  10.9 kcyc   0.0% x1 18.2 us/call
  fx_timeline_step        6.6 us   4.0 kcyc   0.0% x1 6.62 us/call
  canvas_buffer_wait      1.6 us   1.0 kcyc   0.0% x1 1.62 us/call
```

Wall min/mean/max was 38.050/41.973/76.328 ms. Render averaged 41.972 ms per frame (`76.326 ms` on setup frame 1, which initializes polygon tables, 3D rope relaxation LUTs, and Sector-0 CSR grids).

### Window containing the live peak (frames 3105–3120, Preset 5 `icosidodec-gothic`)

```
frame                    44.013 ms 26.41 Mcyc 100.0%
  fx_shader_draw         41.849 ms 25.11 Mcyc  95.1% x1 41849 us/call
    fx_prepare_column   554.5 us 332.7 kcyc   1.3% x144 3.85 us/call
  fx_advance              1.046 ms 627.6 kcyc 2.4% x1 1046 us/call
    palette_cycle_step  950.1 us 570.1 kcyc   2.2% x1 950 us/call
  fx_palette_base_bake  781.9 us 469.2 kcyc   1.8% x1 782 us/call
    fx_palette_rgb_bake 648.9 us 389.4 kcyc   1.5% x1 649 us/call
  pov_preserve_half     136.8 us  82.1 kcyc   0.3% x1 137 us/call
  canvas_clear           90.6 us  54.4 kcyc   0.2% x1 90.6 us/call
  fx_timeline_step       15.5 us   9.3 kcyc   0.0% x1 15.5 us/call
  fx_prepare_frame        4.3 us   2.6 kcyc   0.0% x1 4.31 us/call
  canvas_buffer_wait      1.5 us   0.9 kcyc   0.0% x1 1.50 us/call
```

Wall min/mean/max was 38.062/44.013/50.010 ms. Render averaged 44.012 ms per frame (`41.849 ms` in `fx_shader_draw`) and hit the live peak of 50.009 ms at frame 3114 while cycling `icosidodec-gothic` with a cycling-generated complementary palette.

This peak regime leaves 18.488 ms of mean render headroom per display window (12.491 ms min headroom at the peak frame).

### Preset wrap transition (frames 3201–3216, Preset 5 → Preset 1 `Fade{48}`)

```
frame                    40.902 ms 24.54 Mcyc 100.0%
  fx_shader_draw         38.354 ms 23.01 Mcyc  93.8% x0.94 40911 us/call
    fx_prepare_column   527.9 us 316.7 kcyc   1.3% x135 3.91 us/call
  fx_advance            858.4 us 515.1 kcyc   2.1% x1 858 us/call
    palette_cycle_step  642.6 us 385.6 kcyc   1.6% x0.69 935 us/call
  fx_palette_base_bake  853.0 us 511.8 kcyc   2.1% x0.94 910 us/call
    fx_palette_rgb_bake 751.8 us 451.1 kcyc   1.8% x0.94 802 us/call
  pov_preserve_half     153.5 us  92.1 kcyc   0.4% x1 154 us/call
  canvas_clear           89.9 us  54.0 kcyc   0.2% x1 89.9 us/call
  fx_timeline_step       24.1 us  14.5 kcyc   0.1% x1 24.1 us/call
  fx_prepare_frame        9.4 us   5.7 kcyc   0.0% x1 9.44 us/call
  canvas_buffer_wait      1.6 us   0.9 kcyc   0.0% x1 1.56 us/call
```

Wall min/mean/max was 3.042/40.902/49.695 ms (`fade_departures` skips shading when `preset_opacity == 0`, producing 1 zero-draw frame and zero transition spikes).

### Per-preset table

Clean-hold metrics come from `parse_profile.py ... presets`; bucket peaks and live spilled counts come from `parse_profile.py ... buckets` (excluding setup frame 1 in Preset 1, whose clean live peak is 41.390 ms at frame 609).

| Preset | Name | Solid | Clean holds | Worst clean `fx_shader_draw` ms/f | Live peak ms | Live spilled |
|---|---|---|--:|--:|--:|--:|
| 5 | `icosidodec-gothic` | `icosidodecahedron` | 39 | 41.94 | 50.01 | 0/647 |
| 1 | `icosa-gothic` | `icosahedron` | 44 | 39.00 | 41.39 | 0/739 |
| 2 | `truncoct-islamic` | `truncated-octahedron` | 40 | 33.46 | 36.34 | 0/647 |
| 3 | `truncoct-gothic` | `truncated-octahedron` | 39 | 30.85 | 32.66 | 0/647 |
| 4 | `truncoct-girih` | `truncated-octahedron` | 40 | 26.52 | 28.55 | 0/647 |

## Column-ISR / DMA marshaling cost

Frames 3105–3120 (peak live window), measured over the separate 1,000,142 µs interrupt interval. Each row gives calls per frame, min/mean/max cost per call, and CPU share.

```
isr_wake            1152.2/frame  0.546/1.608/20.566 us  2.96%
  isr_pack           144.0/frame  5.480/6.541/9.358 us   1.50%
  isr_dma_submit     144.0/frame  0.646/0.941/5.493 us   0.21%
```

Inclusive `isr_wake` leaves 60.65 ms per 62.5 ms display window outside the flywheel ISR. Pack and submit run inside wake; submission starts asynchronous SPI transfer. DMA completion and other interrupts have no separate timing counter.

## Summary ranking

1. `fx_shader_draw` — 95.1% of the peak-window frame (`41.849 ms`).
2. `fx_advance` (`palette_cycle_step`) — 2.4% of the peak-window frame (`1.046 ms`).
3. `fx_palette_base_bake` — 1.8% of the peak-window frame (`0.782 ms`).
4. `pov_preserve_half` — 0.3% of the peak-window frame (`0.137 ms`).
5. `canvas_clear` — 0.2% of the peak-window frame (`0.091 ms`).

## Caveats

- Foreground scopes absorb interrupt time and `HS_PROFILE` counter overhead.
- `FaceWeave::prepare` relaxes canonical centerlines in 24 warp-field iterations and bakes 64-sample elevation LUTs (`z_lut`) at setup, while `SphereKnotwork::sample` lives in `.text.hot.*` cached flash via `HS_HOT_FLASH_MEMBER`, keeping ITCM growth at `+64 B` over the 44-effect baseline (`+0 B` vs the prior Knotwork baseline) and lowering live peak render from `55.995 ms` to `50.009 ms` by eliminating per-pixel cycle-breaking.

## Harness

`targets/Profile/Profile.ino` uses `HS_PROFILE_TARGET=Knotwork` and `HS_PROFILE_WINDOW=16`.
