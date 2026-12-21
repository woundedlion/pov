# KaleidoscopeHexBright on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

The shipping capture uses the authored Phantasm slot. It replaces the previous canonical capture in `profile_kaleidoscopehexbright_teensy_2026-12-13.md`.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz, COM3, serial 6362410 |
| Image | Shipping `profile`, GCC 15.2.1, newlib-nano, selective `-O3` on `-Os` |
| Driver | `POVSegmented<288, 4, 480>`, 288×144, segment 0 master, live flywheel and DMA interrupts |
| Source | Clean checkout at `f0b5654735a3842a1f811115eca120cf4c6bedce` |
| Method | DWT cycle counters, 16 draws per readout, 108 s capture, authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM3 bash tools/profile_one.sh KaleidoscopeHexBright profile 108 16` |

Raw capture `build/prof/sweep-f0b565473/kaleidoscopehexbright_ship.log`. Raw log mtime 2026-12-17 20:20, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `042fb4d3df44f21a3714741d77456edf8e62afcceba3a0131e843a010fd19ec6` |
| Profile ELF | `eb4b88c59bd9f7cc4d4d92901db93355164b7c3d1ff01c23cdc3d3cb0a728378` |
| Phantasm ELF | `78d544c8d56f3bd8176f0489aaca26c7b314fa89e607c8a76fead6b3b0cccbda` |

Profile image memory in bytes is `FLASH: code:110280, data:153272, headers:8832   free for files:1759232 / RAM1: variables:314208, code:30728, padding:2040   free for local variables:177312 / RAM2: variables:520064  free for malloc/new:4224`.

Phantasm image memory in bytes is `FLASH: code:1352424, data:455280, headers:8872   free for files:215040 / RAM1: variables:313760, code:186568, padding:10040   free for local variables:13920 / RAM2: variables:520064  free for malloc/new:4224`.

In frames 913–928, the root measured 357,290,704 cycles at 600 MHz against 595,482 µs of measured wall time. The difference was 4.21 ppm.

## Frame cadence

**Live peak 41.826 ms at frame 397** during hex-twin-wave. Render averaged 34.615 ms with 0 spills over 1,667 confirmed live draws. A half-revolution at 480 RPM gives a 62.5 ms display window. One display quadrant has 10,368 pixels. Render excludes the display synchronization wait.

Setup draw 1 took 60.075 ms to render and 60.075 ms wall time. Live statistics begin at frame 2.

The linked Phantasm image sets a 105 s slot (840 revolutions). The standalone harness ISR snapshots bracket that elapsed time at 104.408725 s and 105.409320 s from the initial snapshot. Draw wall times and their rounding bound the completed live frames to 2–1,668. The full playlist handoff was outside the standalone measurement. Frames 1,669–1,680 sit inside the completion uncertainty. They peaked at 36.650 ms and had 0 spills. The later acquisition tail is outside the report.

README cells: peak 🟢 41.826 (2), spilled 🟢 0/1667 (0.00%).

README setup frame 1: 60.075 ms.

## Phase-by-phase readout

Nested counter rows give per-draw means and their share of root cycles. Each parent includes its children. The tree lists repeated labels as separate counter instances. Scope means combine instances at the same depth.

### Peak complete live readout (frames 385–400)

```text
frame                             37.554 ms  22.5321 Mcyc 100.0% x1
  pov_preserve_half               138.91 us    83.35 kcyc   0.4% x1
  fx_shader_draw                  30.805 ms  18.4830 Mcyc  82.0% x1
    fx_prepare_column             604.63 us   362.78 kcyc   1.6% x144
  fx_palette_base_bake             2.294 ms   1.3766 Mcyc   6.1% x1
    fx_palette_rgb_bake            2.155 ms   1.2929 Mcyc   5.7% x1
  fx_prepare_frame                 3.037 ms   1.8222 Mcyc   8.1% x1
  fx_advance                      935.20 us   561.12 kcyc   2.5% x1
    palette_cycle_step            895.20 us   537.12 kcyc   2.4% x1
  fx_timeline_step                 90.32 us    54.19 kcyc   0.2% x1
  canvas_clear                     89.55 us    53.73 kcyc   0.2% x1
  canvas_buffer_wait                1.63 us     0.98 kcyc   0.0% x1
```

Wall min/mean/max was 33.470/37.553/41.827 ms.
Render peaked at 41.826 ms and averaged 37.552 ms.
The `fx_shader_draw` scope averaged 30.805 ms per draw.

### Readout crossing a preset change (frames 593–608)

```text
frame                             31.949 ms  19.1695 Mcyc 100.0% x1
  pov_preserve_half               144.40 us    86.64 kcyc   0.5% x1
  fx_shader_draw                  26.949 ms  16.1694 Mcyc  84.3% x1
    fx_prepare_column             769.38 us   461.63 kcyc   2.4% x144
  fx_palette_base_bake            610.70 us   366.42 kcyc   1.9% x1
    fx_palette_rgb_bake           467.87 us   280.72 kcyc   1.5% x1
  fx_prepare_frame                 2.923 ms   1.7538 Mcyc   9.1% x1
  fx_advance                      924.68 us   554.81 kcyc   2.9% x1
    palette_cycle_step            875.92 us   525.55 kcyc   2.7% x1
  fx_timeline_step                141.98 us    85.19 kcyc   0.4% x1
  canvas_clear                     90.29 us    54.17 kcyc   0.3% x1
  canvas_buffer_wait                1.52 us     0.92 kcyc   0.0% x1
```

Wall min/mean/max was 29.858/31.949/34.377 ms.
Render peaked at 34.376 ms and averaged 31.948 ms.
The `fx_shader_draw` scope averaged 26.949 ms per draw.

### Per-preset table

Means use complete single-owner readouts away from the first and last readout of longer ownership intervals. The stream records ownership changes. When it lacks separate transition or construction markers, interior means describe the observed preset or morph and can include residual transition work. Peaks and spills retain every live draw.

| Preset or mode | Windows | V/E/F/I | `fx_shader_draw` ms/frame | Hold peak ms | Live peak ms (frame) | Spilled | Peak fps |
|---|---:|---|---:|---:|---:|---:|---:|
| hex-twin-wave | 34 | — | 29.280 | — | 41.826 (397) | 0/598 | 16 |
| hex-twin-wave-alt | 64 | — | 28.856 | — | 39.878 (926) | 0/1069 | 16 |

### Per-pixel figures

The counter tree records draw counts and total stage time. Per-pixel coverage and cycles per blend require a dedicated probe.

## Column-ISR / DMA marshaling cost

The complete live windows span 103.004417 s between ISR snapshots. The rows show calls per second, per-call min/mean/max and CPU share.

```text
isr_wake             18433.2/s 0.495 / 1.774 / 28.123 us   3.27%
  isr_pack            2304.0/s 6.231 / 7.617 / 15.580 us   1.75%
  isr_dma_submit      2304.0/s 0.580 / 0.935 / 11.561 us   0.22%
```

The inclusive wake share leaves about 60.46 ms of foreground time per display window. Pack and submit run inside the wake handler. DMA transfers asynchronously. The handler counters cover wake, column packing and submission.

## Summary ranking

1. `fx_shader_draw` averaged 28.930 ms per draw (83.53% of root cycles).
2. `fx_prepare_frame` averaged 3.050 ms per draw (8.81% of root cycles).
3. `fx_palette_base_bake` averaged 1.214 ms per draw (3.50% of root cycles).
4. `fx_palette_rgb_bake` averaged 1.074 ms per draw (3.10% of root cycles).
5. `fx_advance` averaged 0.929 ms per draw (2.68% of root cycles).

## Caveats

- The DWT clock continues through interrupts. Render measurements reflect that interference.
- Blend counters can be attributed to their first caller. A per-pixel probe would add instrumentation cost, so this capture used standard counters.
- The measured shader route includes the selectively optimized composed shade, frame interval and palette paths. The sweep uses authored dwell and departure timing.

## Harness

`targets/Profile/Profile.ino` emits the per-draw and window readouts. `tools/profile_one.sh` captures the locked board and attests both ELFs. Use `python tools/parse_profile.py build/prof/sweep-f0b565473/kaleidoscopehexbright_ship.log validate` for raw-window diagnostics, then apply the slot cutoff above.
