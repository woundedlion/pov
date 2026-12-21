# LiquidWindows on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

The shipping capture uses the authored Phantasm slot. It replaces the previous canonical capture in `profile_liquidwindows_teensy_2026-12-13.md`.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz, COM4, serial 6362390 |
| Image | Shipping `profile`, GCC 15.2.1, newlib-nano, selective `-O3` on `-Os` |
| Driver | `POVSegmented<288, 4, 480>`, 288×144, segment 0 master, live flywheel and DMA interrupts |
| Source | Clean checkout at `f0b5654735a3842a1f811115eca120cf4c6bedce` |
| Method | DWT cycle counters, 32 draws per readout, 64 s capture, authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM4 bash tools/profile_one.sh LiquidWindows profile 64 32` |

Raw capture `build/prof/sweep-f0b565473/liquidwindows_ship.log`. Raw log mtime 2026-12-17 20:34, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `0742ebeab7be2db1abd22b2dbf4e92074a76d67119af060e67e97ebc5b83bfab` |
| Profile ELF | `abec2defe26b568997c9ea3972530e8567aa5bd39430f336c345a417400745a0` |
| Phantasm ELF | `78d544c8d56f3bd8176f0489aaca26c7b314fa89e607c8a76fead6b3b0cccbda` |

Profile image memory in bytes is `FLASH: code:107344, data:154012, headers:8980   free for files:1761280 / RAM1: variables:314208, code:31192, padding:1576   free for local variables:177312 / RAM2: variables:520064  free for malloc/new:4224`.

Phantasm image memory in bytes is `FLASH: code:1352424, data:455280, headers:8872   free for files:215040 / RAM1: variables:313760, code:186568, padding:10040   free for local variables:13920 / RAM2: variables:520064  free for malloc/new:4224`.

In frames 225–256, the root measured 724,625,665 cycles at 600 MHz against 1,207,710 µs of measured wall time. The difference was 0.46 ppm.

## Frame cadence

**Live peak 42.544 ms at frame 257**. Render averaged 34.773 ms with 0 spills over 947 confirmed live draws. A half-revolution at 480 RPM gives a 62.5 ms display window. One display quadrant has 10,368 pixels. Render excludes the display synchronization wait.

Setup draw 1 took 65.554 ms to render and 65.557 ms wall time. Live statistics begin at frame 2.

The linked Phantasm image sets a 60 s slot (480 revolutions). The standalone harness ISR snapshots bracket that elapsed time at 58.410918 s and 60.410834 s from the initial snapshot. Draw wall times and their rounding bound the completed live frames to 2–948. The full playlist handoff was outside the standalone measurement. Frames 949–960 sit inside the completion uncertainty. They peaked at 36.912 ms and had 0 spills. The later acquisition tail is outside the report.

README cells: peak 🟢 42.544, spilled 🟢 0/947 (0.00%).

README setup frame 1: 65.554 ms.

## Phase-by-phase readout

Nested counter rows give per-draw means and their share of root cycles. Each parent includes its children. The tree lists repeated labels as separate counter instances. Scope means combine instances at the same depth.

### Peak complete live readout (frames 257–288)

```text
frame                             37.186 ms  22.3114 Mcyc 100.0% x1
  pov_preserve_half               141.47 us    84.88 kcyc   0.4% x1
  fx_shader_draw                  33.402 ms  20.0409 Mcyc  89.8% x1
    fx_prepare_column              1.250 ms   749.95 kcyc   3.4% x144
  fx_palette_base_bake             1.838 ms   1.1026 Mcyc   4.9% x1
    fx_palette_rgb_bake            1.718 ms   1.0308 Mcyc   4.6% x1
  fx_prepare_frame                748.57 us   449.14 kcyc   2.0% x1
  fx_advance                      796.01 us   477.60 kcyc   2.1% x1
    palette_cycle_step            780.21 us   468.13 kcyc   2.1% x1
  fx_timeline_step                 14.32 us     8.59 kcyc   0.0% x1
  canvas_clear                     92.25 us    55.35 kcyc   0.2% x1
  canvas_buffer_wait                1.72 us     1.03 kcyc   0.0% x1
```

Wall min/mean/max was 35.035/37.185/42.545 ms.
Render peaked at 42.544 ms and averaged 37.185 ms.
The `fx_shader_draw` scope averaged 33.402 ms per draw.

### Mid-show readout (frames 481–512)

```text
frame                             33.253 ms  19.9518 Mcyc 100.0% x1
  pov_preserve_half               142.23 us    85.34 kcyc   0.4% x1
  fx_shader_draw                  30.841 ms  18.5047 Mcyc  92.7% x1
    fx_prepare_column              1.242 ms   745.18 kcyc   3.7% x144
  fx_palette_base_bake            773.40 us   464.04 kcyc   2.3% x1
    fx_palette_rgb_bake           653.68 us   392.21 kcyc   2.0% x1
  fx_prepare_frame                455.27 us   273.16 kcyc   1.4% x1
  fx_advance                      782.76 us   469.65 kcyc   2.4% x1
    palette_cycle_step            766.97 us   460.18 kcyc   2.3% x1
  fx_timeline_step                 13.42 us     8.05 kcyc   0.0% x1
  canvas_clear                     92.36 us    55.42 kcyc   0.3% x1
  canvas_buffer_wait                1.68 us     1.01 kcyc   0.0% x1
```

Wall min/mean/max was 32.007/33.253/34.531 ms.
Render peaked at 34.529 ms and averaged 33.252 ms.
The `fx_shader_draw` scope averaged 30.841 ms per draw.

### Per-pixel figures

The counter tree records draw counts and total stage time. Per-pixel coverage and cycles per blend require a dedicated probe.

## Column-ISR / DMA marshaling cost

The complete live windows span 56.003722 s between ISR snapshots. The rows show calls per second, per-call min/mean/max and CPU share.

```text
isr_wake             18433.2/s 0.578 / 1.790 / 26.471 us   3.30%
  isr_pack            2304.0/s 6.726 / 7.599 / 10.526 us   1.75%
  isr_dma_submit      2304.0/s 0.578 / 0.940 / 11.145 us   0.22%
```

The inclusive wake share leaves about 60.44 ms of foreground time per display window. Pack and submit run inside the wake handler. DMA transfers asynchronously. The handler counters cover wake, column packing and submission.

## Summary ranking

1. `fx_shader_draw` averaged 31.784 ms per draw (91.44% of root cycles).
2. `fx_prepare_column` averaged 1.248 ms per draw (3.59% of root cycles).
3. `fx_palette_base_bake` averaged 1.209 ms per draw (3.48% of root cycles).
4. `fx_palette_rgb_bake` averaged 1.089 ms per draw (3.13% of root cycles).
5. `fx_advance` averaged 0.807 ms per draw (2.32% of root cycles).

## Caveats

- The DWT clock continues through interrupts. Render measurements reflect that interference.
- Blend counters can be attributed to their first caller. A per-pixel probe would add instrumentation cost, so this capture used standard counters.
- The measured shader route includes the selectively optimized composed shade, frame interval and palette paths. The sweep uses authored dwell and departure timing.

## Harness

`targets/Profile/Profile.ino` emits the per-draw and window readouts. `tools/profile_one.sh` captures the locked board and attests both ELFs. Use `python tools/parse_profile.py build/prof/sweep-f0b565473/liquidwindows_ship.log validate` for raw-window diagnostics, then apply the slot cutoff above.
