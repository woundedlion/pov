# Knotwork on-device profile — Teensy 4.0, segmented mode (2026-12-11, **selective -O3**)

Point-in-time capture of the 210-second Phantasm slot. Raw capture `C:/work/temp/Holosphere-20261210-knotwork-blend/build/prof/knotwork_ship.log`.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM4 (serial 6362390), 600 MHz |
| Image | Shipping selective `-O3` regions on the `-Os` base, newlib-nano |
| Driver | `POVSegmented<288,4,480>`, segment 0 master, synchronized, flywheel and DMA interrupts enabled |
| Effect | Knotwork 288×144, single-entry playlist, captured at `a84ade941ab25954c473794f6c6fc51a16b5c9bc` |
| Method | 210 s slot (1 full 5-preset cycle), 210 s acquisition, 16 frames per counter dump |
| Reproduce | `HS_TEENSY_PORT=COM4 bash tools/profile_one.sh Knotwork profile 210 16` from the captured revision |

Captured 2026-12-11 07:58, America/Los_Angeles. Compiler `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `5ea540c46e551cba9c8ab5a13cb0212d415710accf0346f983fc45e47e000ffd`.

Profile image size `FLASH: code:151848, data:191440, headers:8968 free for files:1679360 / RAM1: variables:314208, code:23592, padding:9176 free for local variables:177312 / RAM2: variables:520064 free for malloc/new:4224`.

Shipping Phantasm image size `FLASH: code:1278408, data:450260, headers:9060 free for files:293888 / RAM1: variables:313760, code:171336, padding:25272 free for local variables:13920 / RAM2: variables:520064 free for malloc/new:4224` (`+64 B` ITCM over the 44-effect `master` baseline `171,272 B`).

Profile ELF SHA-256 `f24c55b2913ddff3c1700d31e9ba8733e8f4620c4d96a00dcbd65333`. Shipping Phantasm ELF SHA-256 `d39092be867db7319b94ddf739ac3c9a1f6545cb9b863d1c9bf9f045352ccbfd`.

Exactness cross-check, frames 3105–3120. The root counter measured 746,887.5 µs (`448,132,511 cyc`), compared with 746,888 µs of wall frame time (0.6 ppm).

## Frame cadence

**Peak confirmed live render 55.995 ms** at frame 3114 (Preset 5 `icosidodec-gothic`). **0/3,335 confirmed live frames spilled** over 62.5 ms (`green=5 red=0` once setup frame 1 is excluded). Setup frame 1 took 70.753 ms render (`70.756 ms` wall). Live render averaged 34.872 ms across frames 2–3336.

Among complete live readouts (208 windows, frames 1–3328), the largest window mean was 46.679 ms/frame render (46.680 ms/frame wall) at frames 3105–3120 (`icosidodec-gothic`, Preset 5). `fx_shader_draw` averaged 44.470 ms/frame in that window; the trailing 8 frames (3329–3336, Preset 1 hold) completed with 0 spills.

The renderer covers one quadrant (10,368 pixels). Half a revolution is 62.5 ms, giving 16 display opportunities per second. Render telemetry subtracts `canvas_buffer_wait` from draw time.

README cells: peak 🟢 55.995 (5), spilled 🟢 0/3335 (0.00%).

README setup frame 1: 70.753 ms.

## Phase-by-phase readout

Knotwork schedules 5 presets with a 600-frame hold and 48-frame `Fade{48}` linear departure transition (648 frames / 40.5 s per slot at 16 fps; 3,240 frames / 202.5 s per full 5-preset cycle).

### Entry and setup (frames 1–16)

```
frame                    39.144 ms 23.49 Mcyc 100.0%
  fx_shader_draw         37.907 ms 22.74 Mcyc  96.8% x1 37907 us/call
    fx_prepare_column   713.9 us 428.3 kcyc   1.8% x144 4.96 us/call
  fx_palette_base_bake  788.0 us 472.8 kcyc   2.0% x1 788 us/call
    fx_palette_rgb_bake 715.2 us 429.1 kcyc   1.8% x1 715 us/call
  pov_preserve_half     132.8 us  79.7 kcyc   0.3% x0.94 142 us/call
  canvas_clear          100.6 us  60.4 kcyc   0.3% x1 101 us/call
  fx_advance             61.9 us  37.2 kcyc   0.2% x1 61.9 us/call
  fx_timeline_step       16.3 us   9.8 kcyc   0.0% x1 16.3 us/call
  fx_prepare_frame       13.5 us   8.1 kcyc   0.0% x1 13.5 us/call
  canvas_buffer_wait      2.3 us   1.4 kcyc   0.0% x1 2.31 us/call
```

Wall min/mean/max was 35.408/39.144/70.756 ms. Render averaged 39.142 ms per frame (`70.753 ms` on setup frame 1, which initializes polygon tables and Sector-0 CSR grids).

### Window containing the live peak and worst window mean (frames 3105–3120, Preset 5 `icosidodec-gothic`)

```
frame                    46.680 ms 28.01 Mcyc 100.0%
  fx_shader_draw         44.470 ms 26.68 Mcyc  95.3% x1 44470 us/call
    fx_prepare_column    1.105 ms 662.9 kcyc  2.4% x144 7.67 us/call
  fx_advance             1.070 ms 642.0 kcyc   2.3% x1 1070 us/call
    palette_cycle_step   1.000 ms 600.1 kcyc   2.1% x1 1000 us/call
  fx_palette_base_bake   750.6 us 450.4 kcyc   1.6% x1 751 us/call
    fx_palette_rgb_bake  643.3 us 386.0 kcyc   1.4% x1 643 us/call
  pov_preserve_half      136.6 us  82.0 kcyc   0.3% x1 137 us/call
  canvas_clear            91.4 us  54.8 kcyc   0.2% x1 91.4 us/call
  fx_timeline_step        15.7 us   9.4 kcyc   0.0% x1 15.7 us/call
  fx_prepare_frame         9.2 us   5.5 kcyc   0.0% x1 9.19 us/call
  canvas_buffer_wait       1.9 us   1.2 kcyc   0.0% x1 1.94 us/call
```

Wall min/mean/max was 37.567/46.680/55.997 ms. Render averaged 46.679 ms per frame (`44.470 ms` in `fx_shader_draw`) and hit the live peak of 55.995 ms at frame 3114 while cycling `icosidodec-gothic` with a cycling-generated complementary palette.

This peak regime leaves 15.821 ms of mean render headroom per display window (6.505 ms min headroom at the peak frame).

### Preset wrap transition (frames 3201–3216, Preset 5 → Preset 1 `Fade{48}`)

```
frame                    41.473 ms 24.88 Mcyc 100.0%
  fx_shader_draw         38.882 ms 23.33 Mcyc  93.8% x0.94 41474 us/call
    fx_prepare_column    946.8 us 568.1 kcyc   2.3% x135 7.01 us/call
  fx_advance             858.9 us 515.4 kcyc   2.1% x1 859 us/call
    palette_cycle_step   649.1 us 389.5 kcyc   1.6% x0.69 944 us/call
  fx_palette_base_bake   838.9 us 503.3 kcyc   2.0% x0.94 895 us/call
    fx_palette_rgb_bake  743.4 us 446.0 kcyc   1.8% x0.94 793 us/call
  pov_preserve_half      153.8 us  92.3 kcyc   0.4% x1 154 us/call
  canvas_clear            91.1 us  54.7 kcyc   0.2% x1 91.1 us/call
  fx_timeline_step        26.7 us  16.0 kcyc   0.1% x1 26.7 us/call
  fx_prepare_frame        11.6 us   7.0 kcyc   0.0% x1 11.6 us/call
  canvas_buffer_wait       2.0 us   1.2 kcyc   0.0% x1 2.00 us/call
```

Wall min/mean/max was 3.212/41.473/54.013 ms (`fade_departures` skips shading when `preset_opacity == 0`, producing 1 zero-draw frame and zero transition spikes).

### Per-preset table

Clean-hold metrics come from `parse_profile.py ... presets`; bucket peaks and live spilled counts come from `parse_profile.py ... buckets` (excluding setup frame 1 in Preset 1).

| Preset | Name | Solid | Clean holds | Worst clean window | `fx_shader_draw` ms/f | Live peak ms | Live spilled |
|---|---|---|--:|---|--:|--:|--:|
| 5 | `icosidodec-gothic` | `icosidodecahedron` | 39 | 3105–3120 | 44.47 | 56.00 | 0/647 |
| 1 | `icosa-gothic` | `icosahedron` | 44 | 3217–3232 | 36.26 | 38.20 | 0/739 |
| 2 | `truncoct-islamic` | `truncated-octahedron` | 40 | 881–896 | 33.21 | 36.20 | 0/647 |
| 3 | `truncoct-gothic` | `truncated-octahedron` | 39 | 1777–1792 | 30.60 | 32.58 | 0/647 |
| 4 | `truncoct-girih` | `truncated-octahedron` | 40 | 2305–2320 | 25.76 | 27.65 | 0/647 |

## Column-ISR / DMA marshaling cost

Frames 3105–3120 (peak live window), measured over the separate 1,001,121 µs interrupt interval. Each row gives calls per frame, min/mean/max cost per call, and CPU share.

```
isr_wake            1153.3/frame  0.546/1.611/17.213 us  2.97%
  isr_pack           144.1/frame  5.476/6.531/9.498 us   1.50%
  isr_dma_submit     144.1/frame  0.740/0.948/10.468 us  0.21%
```

Inclusive `isr_wake` leaves 60.64 ms per 62.5 ms display window outside the flywheel ISR. Pack and submit run inside wake; submission starts asynchronous SPI transfer. DMA completion and other interrupts have no separate timing counter.

## Summary ranking

1. `fx_shader_draw` — 95.3% of the peak-window frame (`44.470 ms`).
2. `fx_advance` (`palette_cycle_step`) — 2.3% of the peak-window frame (`1.070 ms`).
3. `fx_palette_base_bake` — 1.6% of the peak-window frame (`0.751 ms`).
4. `pov_preserve_half` — 0.3% of the peak-window frame (`0.137 ms`).
5. `canvas_clear` — 0.2% of the peak-window frame (`0.091 ms`).

## Caveats

- Foreground scopes absorb interrupt time and `HS_PROFILE` counter overhead.
- `HeightProfile` precomputes inverse crossing intervals at setup and `SphereKnotwork::sample` lives in `.text.hot.*` cached flash via `HS_HOT_FLASH_MEMBER`, keeping ITCM growth to `+64 B` over the `master` baseline.

## Harness

`targets/Profile/Profile.ino` uses `HS_PROFILE_TARGET=Knotwork` and `HS_PROFILE_WINDOW=16`.
