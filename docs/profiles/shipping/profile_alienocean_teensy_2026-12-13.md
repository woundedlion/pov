# AlienOcean on-device profile — Teensy 4.0, segmented mode (2026-12-13, **selective -O3**)

Point-in-time capture of the 30-second Phantasm slot. Raw capture `build/prof/alienocean_ship.log` (a preserved copy, mtime kept, lives in `build/sweep/logs_laneA/alienocean_ship.log`). Supersedes `profile_alienocean_teensy_2026-11-20.md`.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 on COM3, 600 MHz |
| Image | Shipping selective `-O3` regions on the `-Os` base, newlib-nano |
| Driver | `POVSegmented<288,4,480>`, segment 0 master, synchronized, flywheel and DMA interrupts enabled |
| Effect | AlienOcean at source `bd07d254722163a127e5cdfc1cd883ea6f28a0f8` |
| Method | 30 s slot, 36 s acquisition, 32 frames per counter dump |
| Reproduce | `HS_TEENSY_PORT=COM3 bash tools/profile_one.sh AlienOcean profile 36 32` from the captured revision |

Captured 2026-12-13 11:16, America/Los_Angeles. Compiler `GCC: (Arm GNU Toolchain 15.2.Rel1 (Build arm-15.86)) 15.2.1 20251203`. Raw SHA-256 `704241f25cd57abeda394423d8d54a19149154c2e65c01fa816b90c15d361678`.

Profile image size `FLASH: code:105104, data:153096, headers:9064 free for files:1764352 / RAM1: variables:314176, code:30104, padding:2664 free for local variables:177344 / RAM2: variables:520064 free for malloc/new:4224`.

Shipping Phantasm image size `FLASH: code:1313224, data:447164, headers:9068 free for files:262160 / RAM1: variables:313760, code:172952, padding:23656 free for local variables:13920 / RAM2: variables:520064 free for malloc/new:4224`.

Profile ELF SHA-256 `10dd3ca5d1c962529dd8cf76fcb8bfdc88253e4545bebec2ae829b358b7afcad`. Shipping Phantasm ELF SHA-256 `af7b01ff0d77f3af4c58763c58f218ec3a0cbdd53dbdfd9447eb7aa898f972d9`.

Exactness cross-check, frames 97–128. The root counter measured 840246.543 µs, compared with 840,248 µs of draw time (1.73 ppm).

## Frame cadence

**Peak confirmed live render 28.335 ms** at frame 415 (AlienOcean). **0/463 confirmed live frames spilled** over 62.5 ms. Setup frame 1 took 51.197 ms. Live render averaged 26.329 ms.

Among complete live readouts, the largest window mean was 26.514 ms/frame at frames 417–448. The dominant scope averaged 23.522 ms/frame across those readouts.

The shipping ELF assigns 240 revolutions (30 s). The single-effect harness records elapsed microseconds from its initial ISR snapshot at construction. Consecutive ISR intervals include foreground waits and USB output. Draw durations bound frame completions within the readout that crosses 30 s. Frames 2–464 are confirmed live. The raw file contains 521 frames, including 41 confirmed after the boundary.

Boundary resolution leaves 16 frame(s), 465–480, with uncertain membership. Their largest render was 28.160 ms and 0 exceeded the budget. The live denominator lies between 463 and 479. Ranked cells use confirmed frames. Peak and spill count hold under either cutoff.

The renderer covers one quadrant (10,368 pixels). Half a revolution is 62.5 ms, giving 16 display opportunities per second. Render telemetry subtracts `canvas_buffer_wait` from draw time. The driver also waits between draws.

README cells: peak 🟢 28.335, spilled 🟢 0/463 (0.00%).

README setup frame 1: 51.197 ms.

Versus 2026-11-20 (COM4, source `6cca5fb7`): peak live render 28.276 to 28.335 ms (+0.059 ms, +0.2%), setup frame 1 51.217 to 51.197 ms (-0.020 ms), mean live render 26.411 to 26.329 ms (-0.3%), dominant-scope mean 23.783 to 23.522 ms (-1.1%). The earlier capture was on COM4 and this one on COM3 (boards are interchangeable); neither has a spilled frame.

## Phase-by-phase readout

### Entry and setup (frames 1–32)

```
frame                    26.866 ms 16.12 Mcyc 100.0%
  pov_preserve_half      137.40 us  82.4 kcyc   0.5% x0.97 142 us/call
  fx_shader_draw         24.154 ms 14.49 Mcyc  89.9% x1 24154 us/call
    fx_prepare_column    652.26 us 391.4 kcyc   2.4% x144 4.53 us/call
  fx_palette_base_bake   568.68 us 341.2 kcyc   2.1% x1 569 us/call
    fx_palette_rgb_bake  433.86 us 260.3 kcyc   1.6% x1 434 us/call
  fx_prepare_frame       535.35 us 321.2 kcyc   2.0% x1 535 us/call
  fx_advance              1.058 ms 634.7 kcyc   3.9% x1 1058 us/call
    palette_cycle_step    1.019 ms 611.4 kcyc   3.8% x1 1019 us/call
  fx_timeline_step        72.27 us  43.4 kcyc   0.3% x1 72.3 us/call
  canvas_clear            99.03 us  59.4 kcyc   0.4% x1 99.0 us/call
  canvas_buffer_wait       1.60 us    962 cyc   0.0% x1 1.60 us/call
```

Wall min/mean/max was 24.518/26.866/51.198 ms. Render averaged 26.865 ms per frame, including 24.154 ms in `fx_shader_draw`.

This regime leaves 35.635 ms of mean render headroom per display window.

### Window containing the live peak (frames 385–416)

```
frame                    26.508 ms 15.91 Mcyc 100.0%
  pov_preserve_half      141.13 us  84.7 kcyc   0.5% x1 141 us/call
  fx_shader_draw         23.485 ms 14.09 Mcyc  88.6% x1 23485 us/call
    fx_prepare_column    653.63 us 392.2 kcyc   2.5% x144 4.54 us/call
  fx_palette_base_bake   925.41 us 555.2 kcyc   3.5% x1 925 us/call
    fx_palette_rgb_bake  787.78 us 472.7 kcyc   3.0% x1 788 us/call
  fx_prepare_frame       496.52 us 297.9 kcyc   1.9% x1 497 us/call
  fx_advance              1.040 ms 624.1 kcyc   3.9% x1 1040 us/call
    palette_cycle_step    1.001 ms 600.5 kcyc   3.8% x1 1001 us/call
  fx_timeline_step        78.47 us  47.1 kcyc   0.3% x1 78.5 us/call
  canvas_clear            94.30 us  56.6 kcyc   0.4% x1 94.3 us/call
  canvas_buffer_wait       1.54 us    927 cyc   0.0% x1 1.54 us/call
```

Wall min/mean/max was 25.038/26.508/28.336 ms. Render averaged 26.507 ms per frame, including 23.485 ms in `fx_shader_draw`.

This regime leaves 35.993 ms of mean render headroom per display window.

### Final complete in-show window (frames 417–448)

```
frame                    26.515 ms 15.91 Mcyc 100.0%
  pov_preserve_half      144.48 us  86.7 kcyc   0.5% x1 144 us/call
  fx_shader_draw         23.510 ms 14.11 Mcyc  88.7% x1 23510 us/call
    fx_prepare_column    652.61 us 391.6 kcyc   2.5% x144 4.53 us/call
  fx_palette_base_bake   876.93 us 526.2 kcyc   3.3% x1 877 us/call
    fx_palette_rgb_bake  737.36 us 442.4 kcyc   2.8% x1 737 us/call
  fx_prepare_frame       490.31 us 294.2 kcyc   1.8% x1 490 us/call
  fx_advance              1.074 ms 644.4 kcyc   4.1% x1 1074 us/call
    palette_cycle_step    1.035 ms 621.1 kcyc   3.9% x1 1035 us/call
  fx_timeline_step        77.29 us  46.4 kcyc   0.3% x1 77.3 us/call
  canvas_clear            94.29 us  56.6 kcyc   0.4% x1 94.3 us/call
  canvas_buffer_wait       1.57 us    939 cyc   0.0% x1 1.57 us/call
```

Wall min/mean/max was 25.038/26.515/28.198 ms. Render averaged 26.514 ms per frame, including 23.510 ms in `fx_shader_draw`.

This regime leaves 35.986 ms of mean render headroom per display window.

### Per-pixel figures

The representative window has no complete blend counter for its 10,368 output pixels.

## Column-ISR / DMA marshaling cost

Frames 385–416, measured over the separate 1,999,963 µs interrupt interval. Each row gives calls per frame, min/mean/max cost per call, and CPU share.

```
isr_wake            1152.0/frame  0.508/1.775/23.551 us  3.27%
  isr_pack           144.0/frame  5.306/7.626/10.296 us  1.75%
  isr_dma_submit     144.0/frame  0.578/0.935/5.636 us  0.21%
```

Inclusive wake time leaves 60.456 ms per display window outside the flywheel ISR. Pack and submit run inside wake. Submission starts asynchronous SPI transfer. The 600-byte strobed column has a 230 µs transfer budget at 24 MHz. DMA completion and other interrupts have no separate timing counter.

## Summary ranking

1. `fx_shader_draw` took 23.485 ms/frame (88.6% of draw time).
2. `fx_advance` took 1.040 ms/frame (3.9% of draw time).
3. `palette_cycle_step` took 1.001 ms/frame (3.8% of draw time).

## Caveats

Foreground scopes include interrupt time and instrumentation overhead. The first caller determines where `filter_blend` appears. Mixed-parent and duplicate-name scope totals can overlap. The image uses shipping selective-O3 and authored preset timing. Captured on board COM3 at source `bd07d2547`, the tip recorded in the capture provenance; its diff against `0728acc4d` touches only `patterns/knotwork.shader.json` and `tools/profile_one.sh`, neither of which this effect reads. The working tree held only uncommitted `docs/` and `hardware/phantasm/diffuser/` changes, so the firmware source was clean. Scoped optimization regions include `core/render/scan/shader.h` and the pullback runtime/palette kernels. The single-entry harness measures duration from effect construction. Inter-effect handoff timing requires a playlist capture.

## Harness

`targets/Profile/Profile.ino` uses `HS_PROFILE_TARGET=AlienOcean` and `HS_PROFILE_WINDOW=32`. The measured checkout's recorded source diff held documentation changes only.
