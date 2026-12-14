# Millefiori on-device profile — Teensy 4.0, segmented mode (2026-12-13, **selective -O3**)

Point-in-time capture of the 60-second Phantasm slot. Raw capture `build/prof/millefiori_ship.log` (a preserved copy, mtime kept, lives in `build/sweep/logs_laneA/millefiori_ship.log`). Supersedes `profile_millefiori_teensy_2026-11-20.md`.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM3, 600 MHz |
| Image | Shipping selective `-O3` regions on the `-Os` base, newlib-nano |
| Driver | `POVSegmented<288,4,480>`, segment 0 master, synchronized, flywheel and DMA interrupts enabled |
| Effect | Millefiori at source `bd07d254722163a127e5cdfc1cd883ea6f28a0f8` |
| Method | 60 s slot, 66 s acquisition, 32 frames per counter dump |
| Reproduce | `HS_TEENSY_PORT=COM3 bash tools/profile_one.sh Millefiori profile 66 32` from the captured revision |

Captured 2026-12-13 11:30, America/Los_Angeles. Compiler `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `62511e3810d4c738e5e44377ca4e1c7669616ea567768923cf7b4f9ab7c78511`.

Profile image size `FLASH: code:118184, data:153752, headers:8640 free for files:1751040 / RAM1: variables:314144, code:31592, padding:1176 free for local variables:177376 / RAM2: variables:520064 free for malloc/new:4224`.

Shipping Phantasm image size `FLASH: code:1313224, data:447164, headers:9068 free for files:262160 / RAM1: variables:313760, code:172952, padding:23656 free for local variables:13920 / RAM2: variables:520064 free for malloc/new:4224`.

Profile ELF SHA-256 `659b6fe2e8ef876c4ca936e8be2e87413b0064453d1ae03c40391f37e2388b5e`. Shipping Phantasm ELF SHA-256 `f674f54b4efdfcb0f706cae8474b9ac99cbb3bee728e18ccdabe5fc5fb38e693`.

Exactness cross-check, frames 193–224. The root counter measured 1628845.658 µs, compared with 1,628,841 µs of draw time (2.86 ppm).

## Frame cadence

**Peak confirmed live render 53.196 ms** at frame 385 (Millefiori). **0/950 confirmed live frames spilled** over 62.5 ms. Setup frame 1 took 83.050 ms. Live render averaged 47.823 ms.

Among complete live readouts, the largest window mean was 50.900 ms/frame at frames 193–224. The dominant scope averaged 45.455 ms/frame across those readouts.

The shipping ELF assigns 480 revolutions (60 s). The single-effect harness records elapsed microseconds from its initial ISR snapshot at construction. Consecutive ISR intervals include foreground waits and USB output. Draw durations bound frame completions within the readout that crosses 60 s. Frames 2–951 are confirmed live. The raw file contains 1,000 frames, including 41 confirmed after the boundary.

Boundary resolution leaves 8 frame(s), 952–959, with uncertain membership. Their largest render was 52.300 ms and 0 exceeded the budget. The live denominator lies between 950 and 958. Ranked cells use confirmed frames. Peak and spill count hold under either cutoff.

The renderer covers one quadrant (10,368 pixels). Half a revolution is 62.5 ms, giving 16 display opportunities per second. Render telemetry subtracts `canvas_buffer_wait` from draw time. The driver also waits between draws.

README cells: peak 🟢 53.196, spilled 🟢 0/950 (0.00%).

README setup frame 1: 83.050 ms.

Versus 2026-11-20 (COM4, source `6cca5fb7`): peak live render 53.861 to 53.196 ms (-0.665 ms, -1.2%), setup frame 1 82.441 to 83.050 ms (+0.609 ms), mean live render 48.576 to 47.823 ms (-1.6%), dominant-scope mean 46.145 to 45.455 ms (-1.5%). The earlier capture was on COM4 and this one on COM3 (boards are interchangeable); neither has a spilled frame.

## Phase-by-phase readout

### Entry and setup (frames 1–32)

```
frame                    47.089 ms 28.25 Mcyc 100.0%
  pov_preserve_half      134.19 us  80.5 kcyc   0.3% x0.97 139 us/call
  fx_shader_draw         44.525 ms 26.71 Mcyc  94.6% x1 44525 us/call
    fx_prepare_column     1.039 ms 623.5 kcyc   2.2% x144 7.22 us/call
  fx_palette_base_bake   122.52 us  73.5 kcyc   0.3% x1 123 us/call
  fx_prepare_frame       855.54 us 513.3 kcyc   1.8% x1 856 us/call
  fx_advance              1.089 ms 653.5 kcyc   2.3% x1 1089 us/call
    palette_cycle_step    1.031 ms 618.7 kcyc   2.2% x1 1031 us/call
  fx_timeline_step        78.88 us  47.3 kcyc   0.2% x1 78.9 us/call
  canvas_clear            97.99 us  58.8 kcyc   0.2% x1 98.0 us/call
  canvas_buffer_wait       1.82 us   1.1 kcyc   0.0% x1 1.82 us/call
```

Wall min/mean/max was 41.460/47.089/83.052 ms. Render averaged 47.087 ms per frame, including 44.525 ms in `fx_shader_draw`.

This regime leaves 15.413 ms of mean render headroom per display window.

### Window containing the live peak (frames 385–416)

```
frame                    48.209 ms 28.93 Mcyc 100.0%
  pov_preserve_half      137.37 us  82.4 kcyc   0.3% x1 137 us/call
  fx_shader_draw         45.835 ms 27.50 Mcyc  95.1% x1 45835 us/call
    fx_prepare_column     1.058 ms 634.9 kcyc   2.2% x144 7.35 us/call
  fx_palette_base_bake   125.26 us  75.2 kcyc   0.3% x1 125 us/call
  fx_prepare_frame       786.14 us 471.7 kcyc   1.6% x1 786 us/call
  fx_advance             978.90 us 587.3 kcyc   2.0% x1 979 us/call
    palette_cycle_step   922.16 us 553.3 kcyc   1.9% x1 922 us/call
  fx_timeline_step        79.48 us  47.7 kcyc   0.2% x1 79.5 us/call
  canvas_clear            94.10 us  56.5 kcyc   0.2% x1 94.1 us/call
  canvas_buffer_wait       1.76 us   1.1 kcyc   0.0% x1 1.76 us/call
```

Wall min/mean/max was 44.787/48.209/53.198 ms. Render averaged 48.207 ms per frame, including 45.835 ms in `fx_shader_draw`.

This regime leaves 14.293 ms of mean render headroom per display window.

### Final complete in-show window (frames 897–928)

```
frame                    47.938 ms 28.76 Mcyc 100.0%
  pov_preserve_half      138.31 us  83.0 kcyc   0.3% x1 138 us/call
  fx_shader_draw         45.543 ms 27.33 Mcyc  95.0% x1 45543 us/call
    fx_prepare_column     1.070 ms 642.2 kcyc   2.2% x144 7.43 us/call
  fx_palette_base_bake   124.19 us  74.5 kcyc   0.3% x1 124 us/call
  fx_prepare_frame       827.74 us 496.6 kcyc   1.7% x1 828 us/call
  fx_advance             960.03 us 576.0 kcyc   2.0% x1 960 us/call
    palette_cycle_step   903.25 us 541.9 kcyc   1.9% x1 903 us/call
  fx_timeline_step        78.03 us  46.8 kcyc   0.2% x1 78.0 us/call
  canvas_clear            94.69 us  56.8 kcyc   0.2% x1 94.7 us/call
  canvas_buffer_wait       1.81 us   1.1 kcyc   0.0% x1 1.81 us/call
```

Wall min/mean/max was 45.415/47.938/50.867 ms. Render averaged 47.936 ms per frame, including 45.543 ms in `fx_shader_draw`.

This regime leaves 14.564 ms of mean render headroom per display window.

### Per-pixel figures

The representative window has no complete blend counter for its 10,368 output pixels.

## Column-ISR / DMA marshaling cost

Frames 385–416, measured over the separate 2,001,754 µs interrupt interval. Each row gives calls per frame, min/mean/max cost per call, and CPU share.

```
isr_wake            1153.1/frame  0.600/1.788/27.245 us  3.29%
  isr_pack           144.1/frame  6.880/7.581/10.216 us  1.74%
  isr_dma_submit     144.1/frame  0.653/0.938/9.320 us  0.21%
```

Inclusive wake time leaves 60.444 ms per display window outside the flywheel ISR. Pack and submit run inside wake. Submission starts asynchronous SPI transfer. The 600-byte strobed column has a 230 µs transfer budget at 24 MHz. DMA completion and other interrupts have no separate timing counter.

## Summary ranking

1. `fx_shader_draw` took 45.835 ms/frame (95.1% of draw time).
2. `fx_prepare_column` took 1.058 ms/frame (2.2% of draw time).
3. `fx_advance` took 0.979 ms/frame (2.0% of draw time).

## Caveats

Foreground scopes include interrupt time and instrumentation overhead. The first caller determines where `filter_blend` appears. Mixed-parent and duplicate-name scope totals can overlap. The image uses shipping selective-O3 and authored preset timing. Captured on board COM3 at source `bd07d2547`, the tip recorded in the capture provenance; its diff against `0728acc4d` touches only `patterns/knotwork.shader.json` and `tools/profile_one.sh`, neither of which this effect reads. The working tree held only uncommitted `docs/` and `hardware/phantasm/diffuser/` changes, so the firmware source was clean. Scoped optimization regions include `core/render/scan/shader.h` and the pullback runtime/palette kernels. The single-entry harness measures duration from effect construction. Inter-effect handoff timing requires a playlist capture.

## Harness

`targets/Profile/Profile.ino` uses `HS_PROFILE_TARGET=Millefiori` and `HS_PROFILE_WINDOW=32`. The measured checkout's recorded source diff held documentation changes only.
