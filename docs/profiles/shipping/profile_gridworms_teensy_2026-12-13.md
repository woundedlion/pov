# GridWorms on-device profile — Teensy 4.0, segmented mode (2026-12-13, **selective -O3**)

Point-in-time capture of the 60-second Phantasm slot. Raw capture `build/prof/gridworms_ship.log` (a preserved copy, mtime kept, lives in `build/sweep/logs_laneA/gridworms_ship.log`). Supersedes `profile_gridworms_teensy_2026-11-20.md`.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM3, 600 MHz |
| Image | Shipping selective `-O3` regions on the `-Os` base, newlib-nano |
| Driver | `POVSegmented<288,4,480>`, segment 0 master, synchronized, flywheel and DMA interrupts enabled |
| Effect | GridWorms at source `bd07d254722163a127e5cdfc1cd883ea6f28a0f8` |
| Method | 60 s slot, 66 s acquisition, 32 frames per counter dump |
| Reproduce | `HS_TEENSY_PORT=COM3 bash tools/profile_one.sh GridWorms profile 66 32` from the captured revision |

Captured 2026-12-13 11:27, America/Los_Angeles. Compiler `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `ab5c33b0383c04195e55424d8e1dfa371e5dc737e1b2705249f3d7ce1af26610`.

Profile image size `FLASH: code:103552, data:152852, headers:8812 free for files:1766400 / RAM1: variables:314176, code:29416, padding:3352 free for local variables:177344 / RAM2: variables:520064 free for malloc/new:4224`.

Shipping Phantasm image size `FLASH: code:1313224, data:447164, headers:9068 free for files:262160 / RAM1: variables:313760, code:172952, padding:23656 free for local variables:13920 / RAM2: variables:520064 free for malloc/new:4224`.

Profile ELF SHA-256 `cc89cef68ae0006ea5ac07cb47432fa0c2dc09d752b10bddb91ebd020cdd2340`. Shipping Phantasm ELF SHA-256 `605021f14dd969f9c54c2be07e564ebe16692d9eba05fb7a0c400c850cc97a1f`.

Exactness cross-check, frames 289–320. The root counter measured 1051047.165 µs, compared with 1,051,049 µs of draw time (1.75 ppm).

## Frame cadence

**Peak confirmed live render 38.127 ms** at frame 307 (GridWorms). **0/945 confirmed live frames spilled** over 62.5 ms. Setup frame 1 took 53.211 ms. Live render averaged 29.058 ms.

Among complete live readouts, the largest window mean was 32.845 ms/frame at frames 289–320. The dominant scope averaged 25.743 ms/frame across those readouts.

The shipping ELF assigns 480 revolutions (60 s). The single-effect harness records elapsed microseconds from its initial ISR snapshot at construction. Consecutive ISR intervals include foreground waits and USB output. Draw durations bound frame completions within the readout that crosses 60 s. Frames 2–946 are confirmed live. The raw file contains 1,001 frames, including 41 confirmed after the boundary.

Boundary resolution leaves 14 frame(s), 947–960, with uncertain membership. Their largest render was 32.382 ms and 0 exceeded the budget. The live denominator lies between 945 and 959. Ranked cells use confirmed frames. Peak and spill count hold under either cutoff.

The renderer covers one quadrant (10,368 pixels). Half a revolution is 62.5 ms, giving 16 display opportunities per second. Render telemetry subtracts `canvas_buffer_wait` from draw time. The driver also waits between draws.

README cells: peak 🟢 38.127, spilled 🟢 0/945 (0.00%).

README setup frame 1: 53.211 ms.

Versus 2026-11-20 (COM4, source `6cca5fb7`): peak live render 38.612 to 38.127 ms (-0.485 ms, -1.3%), setup frame 1 52.447 to 53.211 ms (+0.764 ms), mean live render 29.096 to 29.058 ms (-0.1%), dominant-scope mean 25.764 to 25.743 ms (-0.1%). The earlier capture was on COM4 and this one on COM3 (boards are interchangeable); neither has a spilled frame.

## Phase-by-phase readout

### Entry and setup (frames 1–32)

```
frame                    29.489 ms 17.69 Mcyc 100.0%
  pov_preserve_half      138.81 us  83.3 kcyc   0.5% x0.97 143 us/call
  fx_shader_draw         26.477 ms 15.89 Mcyc  89.8% x1 26477 us/call
    fx_prepare_column    717.69 us 430.6 kcyc   2.4% x144 4.98 us/call
  fx_palette_base_bake   840.54 us 504.3 kcyc   2.9% x1 841 us/call
    fx_palette_rgb_bake  696.61 us 418.0 kcyc   2.4% x1 697 us/call
  fx_prepare_frame       673.13 us 403.9 kcyc   2.3% x1 673 us/call
  fx_advance             961.84 us 577.1 kcyc   3.3% x1 962 us/call
    palette_cycle_step   904.55 us 542.7 kcyc   3.1% x1 905 us/call
  fx_timeline_step        96.05 us  57.6 kcyc   0.3% x1 96.1 us/call
  canvas_clear            94.56 us  56.7 kcyc   0.3% x1 94.6 us/call
  canvas_buffer_wait       0.28 us    170 cyc   0.0% x1 0.28 us/call
```

Wall min/mean/max was 25.771/29.488/53.211 ms. Render averaged 29.488 ms per frame, including 26.477 ms in `fx_shader_draw`.

This regime leaves 33.012 ms of mean render headroom per display window.

### Window containing the live peak (frames 289–320)

```
frame                    32.845 ms 19.71 Mcyc 100.0%
  pov_preserve_half      143.59 us  86.2 kcyc   0.4% x1 144 us/call
  fx_shader_draw         28.286 ms 16.97 Mcyc  86.1% x1 28286 us/call
    fx_prepare_column    773.14 us 463.9 kcyc   2.4% x144 5.37 us/call
  fx_palette_base_bake    2.384 ms  1.43 Mcyc   7.3% x1 2384 us/call
    fx_palette_rgb_bake   2.239 ms  1.34 Mcyc   6.8% x1 2239 us/call
  fx_prepare_frame       743.69 us 446.2 kcyc   2.3% x1 744 us/call
  fx_advance             893.53 us 536.1 kcyc   2.7% x1 894 us/call
    palette_cycle_step   841.30 us 504.8 kcyc   2.6% x1 841 us/call
  fx_timeline_step        95.48 us  57.3 kcyc   0.3% x1 95.5 us/call
  canvas_clear            90.66 us  54.4 kcyc   0.3% x1 90.7 us/call
  canvas_buffer_wait       0.31 us    186 cyc   0.0% x1 0.31 us/call
```

Wall min/mean/max was 29.050/32.845/38.127 ms. Render averaged 32.845 ms per frame, including 28.286 ms in `fx_shader_draw`.

This regime leaves 29.655 ms of mean render headroom per display window.

### Final complete in-show window (frames 897–928)

```
frame                    31.655 ms 18.99 Mcyc 100.0%
  pov_preserve_half      141.97 us  85.2 kcyc   0.4% x1 142 us/call
  fx_shader_draw         28.260 ms 16.96 Mcyc  89.3% x1 28260 us/call
    fx_prepare_column    757.86 us 454.7 kcyc   2.4% x144 5.26 us/call
  fx_palette_base_bake    1.293 ms 775.7 kcyc   4.1% x1 1293 us/call
    fx_palette_rgb_bake   1.149 ms 689.6 kcyc   3.6% x1 1149 us/call
  fx_prepare_frame       623.89 us 374.3 kcyc   2.0% x1 624 us/call
  fx_advance             942.39 us 565.4 kcyc   3.0% x1 942 us/call
    palette_cycle_step   889.41 us 533.6 kcyc   2.8% x1 889 us/call
  fx_timeline_step        91.90 us  55.1 kcyc   0.3% x1 91.9 us/call
  canvas_clear            90.58 us  54.3 kcyc   0.3% x1 90.6 us/call
  canvas_buffer_wait       0.27 us    164 cyc   0.0% x1 0.27 us/call
```

Wall min/mean/max was 28.648/31.655/32.604 ms. Render averaged 31.655 ms per frame, including 28.260 ms in `fx_shader_draw`.

This regime leaves 30.845 ms of mean render headroom per display window.

### Per-pixel figures

The representative window has no complete blend counter for its 10,368 output pixels.

## Column-ISR / DMA marshaling cost

Frames 289–320, measured over the separate 1,999,652 µs interrupt interval. Each row gives calls per frame, min/mean/max cost per call, and CPU share.

```
isr_wake            1151.9/frame  0.508/1.721/17.005 us  3.17%
  isr_pack           144.0/frame  5.310/7.186/10.056 us  1.65%
  isr_dma_submit     144.0/frame  0.616/0.943/6.265 us  0.21%
```

Inclusive wake time leaves 60.519 ms per display window outside the flywheel ISR. Pack and submit run inside wake. Submission starts asynchronous SPI transfer. The 600-byte strobed column has a 230 µs transfer budget at 24 MHz. DMA completion and other interrupts have no separate timing counter.

## Summary ranking

1. `fx_shader_draw` took 28.286 ms/frame (86.1% of draw time).
2. `fx_palette_base_bake` took 2.384 ms/frame (7.3% of draw time).
3. `fx_palette_rgb_bake` took 2.239 ms/frame (6.8% of draw time).

## Caveats

Foreground scopes include interrupt time and instrumentation overhead. The first caller determines where `filter_blend` appears. Mixed-parent and duplicate-name scope totals can overlap. The image uses shipping selective-O3 and authored preset timing. Captured on board COM3 at source `bd07d2547`, the tip recorded in the capture provenance; its diff against `0728acc4d` touches only `patterns/knotwork.shader.json` and `tools/profile_one.sh`, neither of which this effect reads. The working tree held only uncommitted `docs/` and `hardware/phantasm/diffuser/` changes, so the firmware source was clean. Scoped optimization regions include `core/render/scan/shader.h` and the pullback runtime/palette kernels. The single-entry harness measures duration from effect construction. Inter-effect handoff timing requires a playlist capture.

## Harness

`targets/Profile/Profile.ino` uses `HS_PROFILE_TARGET=GridWorms` and `HS_PROFILE_WINDOW=32`. The measured checkout's recorded source diff held documentation changes only.
