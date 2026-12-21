# CurlFlow on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

The shipping capture uses the authored Phantasm slot. It replaces the previous canonical capture in `profile_curlflow_teensy_2026-12-16.md`.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz, COM3, serial 6362410 |
| Image | Shipping `profile`, GCC 15.2.1, newlib-nano, selective `-O3` on `-Os` |
| Driver | `POVSegmented<288, 4, 480>`, 288×144, segment 0 master, live flywheel and DMA interrupts |
| Source | Clean checkout at `f0b5654735a3842a1f811115eca120cf4c6bedce` |
| Method | DWT cycle counters, 32 draws per readout, 64 s capture, authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM3 bash tools/profile_one.sh CurlFlow profile 64 32` |

Raw capture `build/prof/sweep-f0b565473/curlflow_ship.log`. Raw log mtime 2026-12-17 20:32, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `7f4a33c523380e7815c80853d00cd897e4c6eb90b640ccefa3fc36ef4795936f` |
| Profile ELF | `59165a20186f6a36e702425c3edc9ebc04502b4e3bbd4467aa9a7b2ae253aacd` |
| Phantasm ELF | `78d544c8d56f3bd8176f0489aaca26c7b314fa89e607c8a76fead6b3b0cccbda` |

Profile image memory in bytes is `FLASH: code:114872, data:153108, headers:8500   free for files:1755136 / RAM1: variables:314208, code:32888, padding:32648   free for local variables:144544 / RAM2: variables:520064  free for malloc/new:4224`.

Phantasm image memory in bytes is `FLASH: code:1352424, data:455280, headers:8872   free for files:215040 / RAM1: variables:313760, code:186568, padding:10040   free for local variables:13920 / RAM2: variables:520064  free for malloc/new:4224`.

In frames 257–288, the root measured 919,656,602 cycles at 600 MHz against 1,532,760 µs of measured wall time. The difference was 0.65 ppm.

## Frame cadence

**Live peak 49.792 ms at frame 281**. Render averaged 45.030 ms with 0 spills over 949 confirmed live draws. A half-revolution at 480 RPM gives a 62.5 ms display window. One display quadrant has 10,368 pixels. Render excludes the display synchronization wait.

Setup draw 1 took 83.450 ms to render and 83.452 ms wall time. Live statistics begin at frame 2.

The linked Phantasm image sets a 60 s slot (480 revolutions). The standalone harness ISR snapshots bracket that elapsed time at 58.421861 s and 60.421012 s from the initial snapshot. Draw wall times and their rounding bound the completed live frames to 2–950. The full playlist handoff was outside the standalone measurement. Frames 951–960 sit inside the completion uncertainty. They peaked at 47.202 ms and had 0 spills. The later acquisition tail is outside the report.

README cells: peak 🟢 49.792, spilled 🟢 0/949 (0.00%).

README setup frame 1: 83.450 ms.

## Phase-by-phase readout

Nested counter rows give per-draw means and their share of root cycles. Each parent includes its children. The tree lists repeated labels as separate counter instances. Scope means combine instances at the same depth.

### Peak complete live readout (frames 257–288)

```text
frame                             47.899 ms  28.7393 Mcyc 100.0% x1
  pov_preserve_half               137.29 us    82.37 kcyc   0.3% x1
  fx_shader_draw                  40.724 ms  24.4344 Mcyc  85.0% x1
    fx_prepare_column             747.51 us   448.50 kcyc   1.6% x144
  fx_palette_base_bake            112.52 us    67.51 kcyc   0.2% x1
  fx_prepare_frame                 5.610 ms   3.3663 Mcyc  11.7% x1
  fx_advance                      975.84 us   585.50 kcyc   2.0% x1
    palette_cycle_step            926.23 us   555.74 kcyc   1.9% x1
  fx_timeline_step                113.41 us    68.05 kcyc   0.2% x1
  canvas_clear                     92.32 us    55.39 kcyc   0.2% x1
  canvas_buffer_wait                0.15 us     0.09 kcyc   0.0% x1
```

Wall min/mean/max was 46.095/47.898/49.792 ms.
Render peaked at 49.792 ms and averaged 47.899 ms.
The `fx_shader_draw` scope averaged 40.724 ms per draw.

### Mid-show readout (frames 481–512)

```text
frame                             43.347 ms  26.0080 Mcyc 100.0% x1
  pov_preserve_half               139.32 us    83.59 kcyc   0.3% x1
  fx_shader_draw                  36.497 ms  21.8984 Mcyc  84.2% x1
    fx_prepare_column             744.96 us   446.97 kcyc   1.7% x144
  fx_palette_base_bake            114.22 us    68.53 kcyc   0.3% x1
  fx_prepare_frame                 5.326 ms   3.1958 Mcyc  12.3% x1
  fx_advance                      931.92 us   559.15 kcyc   2.1% x1
    palette_cycle_step            881.53 us   528.92 kcyc   2.0% x1
  fx_timeline_step                117.38 us    70.43 kcyc   0.3% x1
  canvas_clear                     92.70 us    55.62 kcyc   0.2% x1
  canvas_buffer_wait                0.21 us     0.13 kcyc   0.0% x1
```

Wall min/mean/max was 41.964/43.346/44.519 ms.
Render peaked at 44.519 ms and averaged 43.347 ms.
The `fx_shader_draw` scope averaged 36.497 ms per draw.

### Per-pixel figures

The counter tree records draw counts and total stage time. Per-pixel coverage and cycles per blend require a dedicated probe.

## Column-ISR / DMA marshaling cost

The complete live windows span 56.002209 s between ISR snapshots. The rows show calls per second, per-call min/mean/max and CPU share.

```text
isr_wake             18433.2/s 0.498 / 1.766 / 29.636 us   3.26%
  isr_pack            2304.0/s 6.318 / 7.478 / 10.460 us   1.72%
  isr_dma_submit      2304.0/s 0.578 / 0.934 / 12.376 us   0.22%
```

The inclusive wake share leaves about 60.47 ms of foreground time per display window. Pack and submit run inside the wake handler. DMA transfers asynchronously. The handler counters cover wake, column packing and submission.

## Summary ranking

1. `fx_shader_draw` averaged 37.969 ms per draw (84.50% of root cycles).
2. `fx_prepare_frame` averaged 5.430 ms per draw (12.08% of root cycles).
3. `fx_advance` averaged 0.946 ms per draw (2.11% of root cycles).
4. `palette_cycle_step` averaged 0.896 ms per draw (1.99% of root cycles).
5. `fx_prepare_column` averaged 0.750 ms per draw (1.67% of root cycles).

## Caveats

- The DWT clock continues through interrupts. Render measurements reflect that interference.
- Blend counters can be attributed to their first caller. A per-pixel probe would add instrumentation cost, so this capture used standard counters.
- The measured shader route includes the selectively optimized composed shade, frame interval and palette paths. The sweep uses authored dwell and departure timing.

## Harness

`targets/Profile/Profile.ino` emits the per-draw and window readouts. `tools/profile_one.sh` captures the locked board and attests both ELFs. Use `python tools/parse_profile.py build/prof/sweep-f0b565473/curlflow_ship.log validate` for raw-window diagnostics, then apply the slot cutoff above.
