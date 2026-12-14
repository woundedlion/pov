# GridSpace on-device profile — Teensy 4.0, segmented mode (2026-12-13, **selective -O3**)

Point-in-time capture of the 60-second Phantasm slot. Raw capture `build/prof/gridspace_ship.log` (a preserved copy, mtime kept, lives in `build/sweep/logs_laneA/gridspace_ship.log`). Supersedes `profile_gridspace_teensy_2026-11-20.md`.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM3, 600 MHz |
| Image | Shipping selective `-O3` regions on the `-Os` base, newlib-nano |
| Driver | `POVSegmented<288,4,480>`, segment 0 master, synchronized, flywheel and DMA interrupts enabled |
| Effect | GridSpace at source `bd07d254722163a127e5cdfc1cd883ea6f28a0f8` |
| Method | 60 s slot, 66 s acquisition, 32 frames per counter dump |
| Reproduce | `HS_TEENSY_PORT=COM3 bash tools/profile_one.sh GridSpace profile 66 32` from the captured revision |

Captured 2026-12-13 11:25, America/Los_Angeles. Compiler `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `67544c16e2387555e092bdcc68f1c0d773536358978aef797ff258ea1652534a`.

Profile image size `FLASH: code:104640, data:152752, headers:8848 free for files:1765376 / RAM1: variables:314176, code:29384, padding:3384 free for local variables:177344 / RAM2: variables:520064 free for malloc/new:4224`.

Shipping Phantasm image size `FLASH: code:1313224, data:447164, headers:9068 free for files:262160 / RAM1: variables:313760, code:172952, padding:23656 free for local variables:13920 / RAM2: variables:520064 free for malloc/new:4224`.

Profile ELF SHA-256 `a9ecaf46dd323f4a9e10fd97b75c8e97c1ad3f0e89cc723bec8b50814e877c14`. Shipping Phantasm ELF SHA-256 `2b7f8b49ccc4ebfae1310cd9f280806b63b77653682a54bb87229e14ac86e027`.

Exactness cross-check, frames 385–416. The root counter measured 893381.692 µs, compared with 893,384 µs of draw time (2.58 ppm).

## Frame cadence

**Peak confirmed live render 33.067 ms** at frame 403 (GridSpace). **0/944 confirmed live frames spilled** over 62.5 ms. Setup frame 1 took 47.102 ms. Live render averaged 26.826 ms.

Among complete live readouts, the largest window mean was 28.225 ms/frame at frames 897–928. The dominant scope averaged 21.034 ms/frame across those readouts.

The shipping ELF assigns 480 revolutions (60 s). The single-effect harness records elapsed microseconds from its initial ISR snapshot at construction. Consecutive ISR intervals include foreground waits and USB output. Draw durations bound frame completions within the readout that crosses 60 s. Frames 2–945 are confirmed live. The raw file contains 1,001 frames, including 41 confirmed after the boundary.

Boundary resolution leaves 15 frame(s), 946–960, with uncertain membership. Their largest render was 31.727 ms and 0 exceeded the budget. The live denominator lies between 944 and 959. Ranked cells use confirmed frames. Peak and spill count hold under either cutoff.

The renderer covers one quadrant (10,368 pixels). Half a revolution is 62.5 ms, giving 16 display opportunities per second. Render telemetry subtracts `canvas_buffer_wait` from draw time. The driver also waits between draws.

README cells: peak 🟢 33.067, spilled 🟢 0/944 (0.00%).

README setup frame 1: 47.102 ms.

Versus 2026-11-20 (COM4, source `6cca5fb7`): peak live render 32.296 to 33.067 ms (+0.771 ms, +2.4%), setup frame 1 45.993 to 47.102 ms (+1.109 ms), mean live render 26.120 to 26.826 ms (+2.7%), dominant-scope mean 20.439 to 21.034 ms (+2.9%). The earlier capture was on COM4 and this one on COM3 (boards are interchangeable); neither has a spilled frame.

## Phase-by-phase readout

### Entry and setup (frames 1–32)

```
frame                    26.612 ms 15.97 Mcyc 100.0%
  pov_preserve_half      141.08 us  84.7 kcyc   0.5% x0.97 146 us/call
  fx_shader_draw         21.447 ms 12.87 Mcyc  80.6% x1 21447 us/call
    fx_prepare_column    546.58 us 327.9 kcyc   2.1% x144 3.80 us/call
  fx_palette_base_bake   631.70 us 379.0 kcyc   2.4% x1 632 us/call
    fx_palette_rgb_bake  488.22 us 292.9 kcyc   1.8% x1 488 us/call
  fx_prepare_frame        2.940 ms  1.76 Mcyc  11.0% x1 2940 us/call
  fx_advance              1.067 ms 640.5 kcyc   4.0% x1 1067 us/call
    palette_cycle_step    1.007 ms 604.0 kcyc   3.8% x1 1007 us/call
  fx_timeline_step        87.17 us  52.3 kcyc   0.3% x1 87.2 us/call
  canvas_clear            98.99 us  59.4 kcyc   0.4% x1 99.0 us/call
  canvas_buffer_wait       1.06 us    638 cyc   0.0% x1 1.06 us/call
```

Wall min/mean/max was 24.306/26.611/47.104 ms. Render averaged 26.611 ms per frame, including 21.447 ms in `fx_shader_draw`.

This regime leaves 35.889 ms of mean render headroom per display window.

### Window containing the live peak (frames 385–416)

```
frame                    27.918 ms 16.75 Mcyc 100.0%
  pov_preserve_half      143.68 us  86.2 kcyc   0.5% x1 144 us/call
  fx_shader_draw         21.632 ms 12.98 Mcyc  77.5% x1 21632 us/call
    fx_prepare_column    550.77 us 330.5 kcyc   2.0% x144 3.82 us/call
  fx_palette_base_bake    1.653 ms 991.6 kcyc   5.9% x1 1653 us/call
    fx_palette_rgb_bake   1.498 ms 898.5 kcyc   5.4% x1 1498 us/call
  fx_prepare_frame        3.064 ms  1.84 Mcyc  11.0% x1 3064 us/call
  fx_advance              1.055 ms 633.1 kcyc   3.8% x1 1055 us/call
    palette_cycle_step   990.07 us 594.0 kcyc   3.5% x1 990 us/call
  fx_timeline_step        92.41 us  55.4 kcyc   0.3% x1 92.4 us/call
  canvas_clear            95.31 us  57.2 kcyc   0.3% x1 95.3 us/call
  canvas_buffer_wait       1.18 us    705 cyc   0.0% x1 1.18 us/call
```

Wall min/mean/max was 25.556/27.918/33.068 ms. Render averaged 27.917 ms per frame, including 21.632 ms in `fx_shader_draw`.

This regime leaves 34.583 ms of mean render headroom per display window.

### Final complete in-show window (frames 897–928)

```
frame                    28.226 ms 16.94 Mcyc 100.0%
  pov_preserve_half      144.55 us  86.7 kcyc   0.5% x1 145 us/call
  fx_shader_draw         21.537 ms 12.92 Mcyc  76.3% x1 21537 us/call
    fx_prepare_column    546.60 us 328.0 kcyc   1.9% x144 3.80 us/call
  fx_palette_base_bake    2.143 ms  1.29 Mcyc   7.6% x1 2143 us/call
    fx_palette_rgb_bake   1.995 ms  1.20 Mcyc   7.1% x1 1995 us/call
  fx_prepare_frame        2.974 ms  1.78 Mcyc  10.5% x1 2974 us/call
  fx_advance              1.067 ms 639.9 kcyc   3.8% x1 1067 us/call
    palette_cycle_step    1.005 ms 603.3 kcyc   3.6% x1 1005 us/call
  fx_timeline_step        88.19 us  52.9 kcyc   0.3% x1 88.2 us/call
  canvas_clear            95.13 us  57.1 kcyc   0.3% x1 95.1 us/call
  canvas_buffer_wait       0.91 us    549 cyc   0.0% x1 0.91 us/call
```

Wall min/mean/max was 24.729/28.225/32.007 ms. Render averaged 28.225 ms per frame, including 21.537 ms in `fx_shader_draw`.

This regime leaves 34.275 ms of mean render headroom per display window.

### Per-pixel figures

The representative window has no complete blend counter for its 10,368 output pixels.

## Column-ISR / DMA marshaling cost

Frames 385–416, measured over the separate 2,000,473 µs interrupt interval. Each row gives calls per frame, min/mean/max cost per call, and CPU share.

```
isr_wake            1152.3/frame  0.498/1.733/20.923 us  3.19%
  isr_pack           144.0/frame  4.535/7.236/9.940 us  1.66%
  isr_dma_submit     144.0/frame  0.650/0.936/8.676 us  0.21%
```

Inclusive wake time leaves 60.506 ms per display window outside the flywheel ISR. Pack and submit run inside wake. Submission starts asynchronous SPI transfer. The 600-byte strobed column has a 230 µs transfer budget at 24 MHz. DMA completion and other interrupts have no separate timing counter.

## Summary ranking

1. `fx_shader_draw` took 21.632 ms/frame (77.5% of draw time).
2. `fx_prepare_frame` took 3.064 ms/frame (11.0% of draw time).
3. `fx_palette_base_bake` took 1.653 ms/frame (5.9% of draw time).

## Caveats

Foreground scopes include interrupt time and instrumentation overhead. The first caller determines where `filter_blend` appears. Mixed-parent and duplicate-name scope totals can overlap. The image uses shipping selective-O3 and authored preset timing. Captured on board COM3 at source `bd07d2547`, the tip recorded in the capture provenance; its diff against `0728acc4d` touches only `patterns/knotwork.shader.json` and `tools/profile_one.sh`, neither of which this effect reads. The working tree held only uncommitted `docs/` and `hardware/phantasm/diffuser/` changes, so the firmware source was clean. Scoped optimization regions include `core/render/scan/shader.h` and the pullback runtime/palette kernels. The single-entry harness measures duration from effect construction. Inter-effect handoff timing requires a playlist capture.

## Harness

`targets/Profile/Profile.ino` uses `HS_PROFILE_TARGET=GridSpace` and `HS_PROFILE_WINDOW=32`. The measured checkout's recorded source diff held documentation changes only.
