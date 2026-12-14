# Knotwork on-device profile — Teensy 4.0, segmented mode (2026-12-13, **selective -O3**)

Point-in-time capture of the 210-second Phantasm slot. Raw capture `build/prof/knotwork_ship.log` (protected copy in `build/sweep/logs_tip/knotwork_ship.log`). Supersedes the 01:02 capture of this report (revision `7b9d8b0a8`, 600-frame dwells, 240-second slot) and the [2026-12-11 five-preset capture](profile_knotwork_five_presets_teensy_2026-12-11.md).

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM3 (serial 6362410), 600 MHz |
| Image | Shipping selective `-O3` regions on the `-Os` base, newlib-nano |
| Driver | `POVSegmented<288,4,480>`, segment 0 master, synchronized, flywheel and DMA interrupts enabled |
| Effect | Knotwork at 288×144, single-entry playlist, revision `641194f1dcbf2119e9e17344396f22e66e433011` |
| Method | 210 s slot, 213 s acquisition, 16 frames per counter dump |
| Reproduce | Set `HS_PROFILE_TREE` to the captured checkout and run `HS_TEENSY_PORT=COM3 bash tools/profile_one.sh Knotwork profile 210 16` |

Captured 2026-12-13 12:43, America/Los_Angeles, from a clean detached checkout of `641194f1d` (`C:/work/temp/Holosphere-sweep-20261213b`). Compiler `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `81546a609808ec4f1ef44ad36afccdb37ed912fdf073f3e6930a64ae45b32f4d`.

Profile image size `FLASH: code:171496, data:194260, headers:9028 free for files:1656832 / RAM1: variables:314208, code:19800, padding:12968 free for local variables:177312 / RAM2: variables:520064 free for malloc/new:4224`.

Shipping Phantasm image size `FLASH: code:1312392, data:447164, headers:8892 free for files:263168 / RAM1: variables:313760, code:173032, padding:23576 free for local variables:13920 / RAM2: variables:520064 free for malloc/new:4224`. Compared with the 01:02 capture, FLASH code was 2,768 B smaller, FLASH data 5,284 B smaller and RAM1 code 416 B smaller; those builds span other source changes.

Profile ELF SHA-256 `ef0629c57ed25bf769a349730efd7e597709646846ab46a23de2b56aa6b21f47`. Shipping Phantasm ELF SHA-256 `73ed2fd6d8088c4615b52cf3666f14d67cffae895f32bb28bfdeb2bde4797d73`.

Exactness cross-check, frames 1937–1952. The root counter measured 789,694.4 µs (473,816,664 cycles), within 0.7 ppm of the measured wall sum of 789,695 µs (`tools/parse_profile.py ... validate`: VALID; across all 211 windows the delta runs −11.3 to +8.2 ppm).

## Frame cadence

**Peak confirmed live render 50.792 ms** at frame 1830 (preset 6, Dodecahedron Baroque). **0/3,347 confirmed live frames spilled** past 62.5 ms. Setup frame 1 took 79.984 ms render and 79.986 ms wall. Live render averaged 39.916 ms and `fx_shader_draw` averaged 37.699 ms over the 209 complete in-show windows. The largest complete-window mean render was 49.636 ms at frames 1825–1840. The raw-log footer (`peak frame render 79.98 ms, spilled 1/3376`) counts setup frame 1 and the post-slot frames; neither is a steady-state spill.

The shipping ELF assigns Knotwork 1,680 revolutions at 480 RPM. The single-effect harness measures elapsed time from construction, using the first window's clock and successive ISR interval durations. Frames 2–3348 are confirmed live (3,347 frames). Frames 3349–3360 have uncertain membership and peak at 29.276 ms with zero spills; frames 3361–3376 are confirmed after the cutoff. The peak and spill count hold under either cutoff. Ranking uses the confirmed frames. The full playlist's handoff was outside this single-effect measurement.

The renderer covers one quadrant (10,368 pixels). A half revolution gives one display opportunity every 62.5 ms. Render telemetry subtracts `canvas_buffer_wait` from the draw time. The driver also waits between draws. The worst live frame leaves 11.7 ms of headroom under the window.

README cells: peak 🟢 50.792 (6), spilled 🟢 0/3347 (0.00%).

README setup frame 1: 79.984 ms.

## Comparison with earlier captures

Two earlier captures exist for this effect. The `0728acc4d` capture (COM3, 12:14 today, 210 s slot, same 320-frame dwells; `build/sweep/logs_laneA2/knotwork_ship_0728acc4d.log`) predates `9513cafa6` (canonicalized shader document) and the `641194f1d` Plot fix. The 01:02 capture (revision `7b9d8b0a8`, COM3) used 600-frame dwells and a 240 s slot; `0728acc4d` shortened the dwells to 320 frames and edited the preset bank.

Against `0728acc4d` the capture is unchanged: peak 50.921 → 50.792 ms (frame 1830 in both), spilled 0/3,347 in both, setup frame 1 80.000 → 79.984 ms, live render mean 39.915 → 39.916 ms. Per-preset live peaks, `0728acc4d` → `641194f1d`: preset 6 50.921 → 50.792, preset 3 46.609 → 46.469, preset 5 45.046 → 45.086, preset 1 44.157 → 44.234 (entry visit), preset 2 37.972 → 37.939, preset 4 30.456 → 30.390. None moved by more than 0.14 ms.

Against the 01:02 capture the peak is 51.488 → 50.792 ms (−0.696), setup frame 1 79.989 → 79.984 ms and live render mean 40.278 → 39.916 ms. Clean-hold `fx_shader_draw` ms/frame, 01:02 → now: preset 6 48.842 → 47.985, preset 3 41.394 → 40.139, preset 1 41.067 → 41.234, preset 5 38.510 → 37.532, preset 2 36.207 → 35.072, preset 4 27.637 → 27.893. The ordering changed only at presets 1 and 3, which swapped places. No preset is near the display window in either capture. The live denominator fell from 3,830 to 3,347 frames with the shorter slot.

## Phase-by-phase readout

Knotwork holds each preset for 320 frames (`PRESET_DWELL_FRAMES = 320`) and uses a 48-frame linear fade between them, so each preset owns 367 frames from its marker. The in-show preset adoptions occurred at frames 344, 711, 1078, 1445, 1812, 2179, 2546, 2913 and 3280, where the fade crosses zero and the next preset takes ownership. The sequence runs presets 2 through 6, wraps to 1 at frame 2179 and continues through 2, 3 and 4 until the slot ends at frame 3348 inside preset 4.

### Entry and setup (frames 1–16)

```
frame                       44.374 ms 26.62 Mcyc 100.0%
  pov_preserve_half         130.25 us  78.2 kcyc   0.3%  x0.9375  138.9 us/call
  fx_shader_draw            43.043 ms 25.83 Mcyc  97.0%
    fx_prepare_column       956.94 us 574.2 kcyc   2.2%  x144  6.6 us/call
  fx_palette_base_bake      839.62 us 503.8 kcyc   1.9%
    fx_palette_rgb_bake     736.12 us 441.7 kcyc   1.7%
  fx_prepare_frame            8.00 us   4.8 kcyc   0.0%
  fx_advance                 94.38 us  56.7 kcyc   0.2%
  fx_timeline_step           18.88 us  11.3 kcyc   0.0%
  canvas_clear              103.19 us  61.9 kcyc   0.2%
```

Wall min/mean/max was 39.954/44.374/79.986 ms. Frame 1 prepares the first preset's geometry. It is the only confirmed frame whose render exceeded a display window; frames 2–16 render at 43.6 ms and below.

### Held presets (frames 833–848, preset 3, and frames 1937–1952, preset 6)

```
frame                       44.434 ms 26.66 Mcyc 100.0%
  pov_preserve_half         140.62 us  84.4 kcyc   0.3%
  fx_shader_draw            40.139 ms 24.08 Mcyc  90.3%
    fx_prepare_column       954.00 us 572.4 kcyc   2.1%  x144  6.6 us/call
  fx_palette_base_bake       1.804 ms  1.08 Mcyc   4.1%
    fx_palette_rgb_bake      1.609 ms 965.6 kcyc   3.6%
  fx_prepare_frame            6.19 us   3.7 kcyc   0.0%
  fx_advance                 2.093 ms  1.26 Mcyc   4.7%
    palette_cycle_step       1.986 ms  1.19 Mcyc   4.5%
  fx_timeline_step           21.00 us  12.6 kcyc   0.0%
  canvas_clear               98.06 us  58.9 kcyc   0.2%
```

Wall min/mean/max in the selected Dodecahedron Gothic window was 43.822/44.434/44.913 ms. Palette cycling at 16× and palette baking took about 3.90 ms/frame together in this window. This preset's live peak was 46.469 ms at frame 2991, during the second visit.

```
frame                       49.356 ms 29.61 Mcyc 100.0%
  pov_preserve_half         139.69 us  83.8 kcyc   0.3%
  fx_shader_draw            47.985 ms 28.79 Mcyc  97.2%
    fx_prepare_column        1.988 ms  1.19 Mcyc   4.0%  x144  13.8 us/call
  fx_palette_base_bake      859.19 us 515.5 kcyc   1.7%
    fx_palette_rgb_bake     742.50 us 445.5 kcyc   1.5%
  fx_prepare_frame           15.81 us   9.5 kcyc   0.0%
  fx_advance                 91.69 us  55.0 kcyc   0.2%
  fx_timeline_step           22.31 us  13.4 kcyc   0.0%
  canvas_clear               97.06 us  58.3 kcyc   0.2%
```

Dodecahedron Baroque is the costliest hold. Wall min/mean/max was 48.524/49.355/50.178 ms. Shading dominated the window, with 12.3 ms of render headroom at its worst frame.

### Window containing the live peak (frames 1825–1840, preset 6)

```
frame                       49.636 ms 29.78 Mcyc 100.0%
  pov_preserve_half         146.81 us  88.1 kcyc   0.3%
  fx_shader_draw            47.921 ms 28.75 Mcyc  96.5%
    fx_prepare_column        1.988 ms  1.19 Mcyc   4.0%  x144  13.8 us/call
  fx_palette_base_bake      849.50 us 509.7 kcyc   1.7%
    fx_palette_rgb_bake     740.75 us 444.5 kcyc   1.5%
  fx_prepare_frame           15.50 us   9.3 kcyc   0.0%
  fx_advance                 91.88 us  55.1 kcyc   0.2%
  fx_timeline_step           31.00 us  18.6 kcyc   0.1%
  canvas_clear               97.31 us  58.4 kcyc   0.2%
```

Wall min/mean/max was 48.712/49.635/50.792 ms. Peak frame 1830 renders 50.792 ms, 11.708 ms under the window, in the last frames of preset 6's fade-in.

### Preset fade (frames 337–352, presets 1 → 2)

```
frame                       38.252 ms 22.95 Mcyc 100.0%
  pov_preserve_half         152.81 us  91.7 kcyc   0.4%
  fx_shader_draw            35.083 ms 21.05 Mcyc  91.7%  x0.9375  37422.1 us/call
    fx_prepare_column       900.06 us 540.1 kcyc   2.4%  x135  6.7 us/call
  fx_palette_base_bake      740.56 us 444.4 kcyc   1.9%  x0.9375  789.9 us/call
    fx_palette_rgb_bake     647.56 us 388.5 kcyc   1.7%  x0.9375  690.7 us/call
  fx_prepare_frame           11.00 us   6.6 kcyc   0.0%
  fx_advance                 92.69 us  55.6 kcyc   0.2%
  fx_timeline_step           38.75 us  23.3 kcyc   0.1%
  canvas_clear               96.44 us  57.9 kcyc   0.3%
```

Wall min/mean/max was 23.638/38.251/44.234 ms. The zero-opacity frame skipped shading. Across the nine in-show fades (the 48 frames around each adoption) the peak render was 44.234, 45.667, 45.786, 45.086, 50.792, 50.367, 43.497, 46.335 and 45.526 ms in playback order; the two largest belong to preset 6 entering and leaving.

### Per-preset table

Clean holds use complete, setup-free windows outside the fade intervals; presets that run twice (2 and 3, and 1 through its entry visit) pool their visits. The maximum clean-hold shader mean selects each row's representative window. Live peaks and spill counts use marker ownership through the show cutoff and include fades. Preset 1's live frames combine the 342-frame entry visit with the 367-frame second visit; preset 4's include its partial third visit (69 frames before the cutoff).

| Preset | Name | Solid | Clean windows | Frames | Shader ms/frame | Render ms/frame | Live peak ms | Live spilled |
|--:|---|---|--:|---|--:|--:|--:|--:|
| 6 | Dodecahedron Baroque | Dodecahedron | 22 | 1937–1952 | 47.985 | 49.356 | 50.792 | 0/367 |
| 1 | Icosahedron Gothic | Icosahedron | 42 | 129–144 | 41.234 | 42.515 | 44.234 | 0/709 |
| 3 | Dodecahedron Gothic | Dodecahedron | 43 | 833–848 | 40.139 | 44.434 | 46.469 | 0/734 |
| 5 | Icosidodecahedron Gothic | Icosidodecahedron | 22 | 1793–1808 | 37.532 | 40.392 | 45.086 | 0/367 |
| 2 | Truncated Octahedron Islamic | Truncated octahedron | 44 | 2705–2720 | 35.072 | 36.377 | 37.939 | 0/734 |
| 4 | Truncated Octahedron Girih | Truncated octahedron | 26 | 1313–1328 | 27.893 | 29.178 | 30.390 | 0/436 |

### Per-pixel figures

The preset 3 hold window (frames 833–848) averaged about 2,323 shader cycles per quadrant pixel. The preset 6 hold window (frames 1937–1952) averaged about 2,777 shader cycles per quadrant pixel. The renderer samples the quadrant directly. The capture supplies shader and column totals, so these figures use quadrant pixels as their denominator.

## Column-ISR / DMA marshaling cost

Frames 1937–1952, measured over 999,628 µs. Rows give calls per frame, min/mean/max cost per call and CPU share.

```
isr_wake            1151.7/frame  0.600/1.900/20.391 us  3.50%
  isr_pack           143.9/frame  5.285/6.518/9.380 us   1.50%
  isr_dma_submit     143.9/frame  0.710/0.930/2.153 us   0.21%
```

The inclusive wake share leaves about 60.3 ms per display window outside the measured flywheel ISR. Pack and asynchronous DMA submission run inside wake. DMA completion and other interrupts have no separate counters.

## Summary ranking

1. `fx_shader_draw` consumed 47.985 ms/frame (97.2%) in the preset 6 hold window, including 1.988 ms of column preparation.
2. `fx_palette_base_bake` consumed 0.859 ms/frame (1.7%) in that window. For preset 3 it consumed 1.804 ms/frame alongside 2.093 ms/frame in `fx_advance`.
3. `pov_preserve_half` consumed 0.140 ms/frame (0.3%) in that window.

## Caveats

- Foreground scopes absorb interrupt time and instrumentation overhead. The shared `fx_source_store` counter has mixed parents. The capture has scope totals and no per-pixel timing samples.
- The selective-O3 build retained the shipping hot-flash placement of `SphereKnotwork::sample`. The capture used the authored preset order and timing with no dwell compression.
- The source checkout was clean. The 01:02 report used 600-frame dwells and a 240 s slot at revision `7b9d8b0a8`, so its per-preset peaks and live denominator describe that earlier build; the `0728acc4d` capture is the like-for-like predecessor.

## Harness

`targets/Profile/Profile.ino` uses `HS_PROFILE_TARGET=Knotwork` and `HS_PROFILE_WINDOW=16`. Use the locked command in Setup to repeat the acquisition.
