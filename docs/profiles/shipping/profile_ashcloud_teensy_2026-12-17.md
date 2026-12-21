# AshCloud on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

The shipping capture uses the authored Phantasm slot. It refreshes the earlier capture on this date.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz, COM4, serial 6362390 |
| Image | Shipping `profile`, GCC 15.2.1, newlib-nano, selective `-O3` on `-Os` |
| Driver | `POVSegmented<288, 4, 480>`, 288×144, segment 0 master, live flywheel and DMA interrupts |
| Source | Clean checkout at `f0b5654735a3842a1f811115eca120cf4c6bedce` |
| Method | DWT cycle counters, 32 draws per readout, 64 s capture, authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM4 bash tools/profile_one.sh AshCloud profile 64 32` |

Raw capture `build/prof/sweep-f0b565473/ashcloud_ship.log`. Raw log mtime 2026-12-17 19:37, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `9bf9489ecf51f7b3f1e8206bf2c0cc3ab8e28a38d5bd48e8eff1061cc5f59787` |
| Profile ELF | `142e102be575db8334146aa9db2836fa6ac217d319ed6ed7f45abf5a9b9d11fb` |
| Phantasm ELF | `78d544c8d56f3bd8176f0489aaca26c7b314fa89e607c8a76fead6b3b0cccbda` |

Profile image memory in bytes is `FLASH: code:134736, data:164060, headers:8404   free for files:1724416 / RAM1: variables:314208, code:36392, padding:29144   free for local variables:144544 / RAM2: variables:520064  free for malloc/new:4224`.

Phantasm image memory in bytes is `FLASH: code:1352424, data:455280, headers:8872   free for files:215040 / RAM1: variables:313760, code:186568, padding:10040   free for local variables:13920 / RAM2: variables:520064  free for malloc/new:4224`.

In frames 897–928, the root measured 988,894,715 cycles at 600 MHz against 1,648,156 µs of measured wall time. The difference was 1.13 ppm.

## Frame cadence

**Live peak 55.249 ms at frame 922**. Render averaged 48.451 ms with 0 spills over 950 confirmed live draws. A half-revolution at 480 RPM gives a 62.5 ms display window. One display quadrant has 10,368 pixels. Render excludes the display synchronization wait.

Setup draw 1 took 84.824 ms to render and 84.827 ms wall time. Live statistics begin at frame 2.

The linked Phantasm image sets a 60 s slot (480 revolutions). The standalone harness ISR snapshots bracket that elapsed time at 58.427398 s and 60.423398 s from the initial snapshot. Draw wall times and their rounding bound the completed live frames to 2–951. The full playlist handoff was outside the standalone measurement. Frames 952–959 sit inside the completion uncertainty. They peaked at 51.299 ms and had 0 spills. The later acquisition tail is outside the report.

README cells: peak 🟢 55.249, spilled 🟢 0/950 (0.00%).

README setup frame 1: 84.824 ms.

## Phase-by-phase readout

Nested counter rows give per-draw means and their share of root cycles. Each parent includes its children. The tree lists repeated labels as separate counter instances. Scope means combine instances at the same depth.

### Peak complete live readout (frames 897–928)

```text
frame                             51.505 ms  30.9030 Mcyc 100.0% x1
  pov_preserve_half               135.77 us    81.46 kcyc   0.3% x1
  fx_shader_draw                  47.573 ms  28.5438 Mcyc  92.4% x1
    fx_prepare_column              1.455 ms   872.97 kcyc   2.8% x144
  fx_palette_base_bake             1.036 ms   621.71 kcyc   2.0% x1
    fx_palette_rgb_bake           879.20 us   527.52 kcyc   1.7% x1
  fx_prepare_frame                 1.284 ms   770.59 kcyc   2.5% x1
  fx_advance                       1.086 ms   651.88 kcyc   2.1% x1
    palette_cycle_step            997.17 us   598.30 kcyc   1.9% x1
  fx_timeline_step                 97.09 us    58.25 kcyc   0.2% x1
  canvas_clear                     93.10 us    55.86 kcyc   0.2% x1
  canvas_buffer_wait                1.93 us     1.16 kcyc   0.0% x1
```

Wall min/mean/max was 48.551/51.504/55.250 ms.
Render peaked at 55.249 ms and averaged 51.503 ms.
The `fx_shader_draw` scope averaged 47.573 ms per draw.

### Mid-show readout (frames 481–512)

```text
frame                             47.223 ms  28.3336 Mcyc 100.0% x1
  pov_preserve_half               137.97 us    82.78 kcyc   0.3% x1
  fx_shader_draw                  43.531 ms  26.1189 Mcyc  92.2% x1
    fx_prepare_column              1.329 ms   797.69 kcyc   2.8% x144
  fx_palette_base_bake            776.27 us   465.76 kcyc   1.6% x1
    fx_palette_rgb_bake           616.19 us   369.72 kcyc   1.3% x1
  fx_prepare_frame                 1.301 ms   780.45 kcyc   2.8% x1
  fx_advance                       1.082 ms   649.28 kcyc   2.3% x1
    palette_cycle_step            995.41 us   597.25 kcyc   2.1% x1
  fx_timeline_step                105.32 us    63.19 kcyc   0.2% x1
  canvas_clear                     92.74 us    55.64 kcyc   0.2% x1
  canvas_buffer_wait                1.51 us     0.91 kcyc   0.0% x1
```

Wall min/mean/max was 45.209/47.222/49.217 ms.
Render peaked at 49.216 ms and averaged 47.221 ms.
The `fx_shader_draw` scope averaged 43.531 ms per draw.

### Per-pixel figures

The counter tree records draw counts and total stage time. Per-pixel coverage and cycles per blend require a dedicated probe.

## Column-ISR / DMA marshaling cost

The complete live windows span 56.010236 s between ISR snapshots. The rows show calls per second, per-call min/mean/max and CPU share.

```text
isr_wake             18433.2/s 0.486 / 1.793 / 28.343 us   3.31%
  isr_pack            2304.0/s 6.915 / 7.751 / 10.980 us   1.79%
  isr_dma_submit      2304.0/s 0.580 / 0.940 / 11.278 us   0.22%
```

The inclusive wake share leaves about 60.43 ms of foreground time per display window. Pack and submit run inside the wake handler. DMA transfers asynchronously. The handler counters cover wake, column packing and submission.

## Summary ranking

1. `fx_shader_draw` averaged 44.894 ms per draw (92.42% of root cycles).
2. `fx_prepare_column` averaged 1.364 ms per draw (2.81% of root cycles).
3. `fx_prepare_frame` averaged 1.289 ms per draw (2.65% of root cycles).
4. `fx_advance` averaged 1.079 ms per draw (2.22% of root cycles).
5. `palette_cycle_step` averaged 0.993 ms per draw (2.04% of root cycles).

## Caveats

- The DWT clock continues through interrupts. Render measurements reflect that interference.
- Blend counters can be attributed to their first caller. A per-pixel probe would add instrumentation cost, so this capture used standard counters.
- The measured shader route includes the selectively optimized composed shade, frame interval and palette paths. The sweep uses authored dwell and departure timing.

## Harness

`targets/Profile/Profile.ino` emits the per-draw and window readouts. `tools/profile_one.sh` captures the locked board and attests both ELFs. Use `python tools/parse_profile.py build/prof/sweep-f0b565473/ashcloud_ship.log validate` for raw-window diagnostics, then apply the slot cutoff above.
