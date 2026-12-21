# JewelMelt on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

The shipping capture uses the authored Phantasm slot. It replaces the previous canonical capture in `profile_jewelmelt_teensy_2026-12-13.md`.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz, COM3, serial 6362410 |
| Image | Shipping `profile`, GCC 15.2.1, newlib-nano, selective `-O3` on `-Os` |
| Driver | `POVSegmented<288, 4, 480>`, 288×144, segment 0 master, live flywheel and DMA interrupts |
| Source | Clean checkout at `f0b5654735a3842a1f811115eca120cf4c6bedce` |
| Method | DWT cycle counters, 32 draws per readout, 64 s capture, authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM3 bash tools/profile_one.sh JewelMelt profile 64 32` |

Raw capture `build/prof/sweep-f0b565473/jewelmelt_ship.log`. Raw log mtime 2026-12-17 20:39, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `b7fdca7a941bea588b3e2a1cb7e8408a2e9e44b58c5ce1aa6a2117ba341b2af2` |
| Profile ELF | `76221543f4794997a40e7a1837616ba3337763578a5f50f746dda4947004e4f0` |
| Phantasm ELF | `78d544c8d56f3bd8176f0489aaca26c7b314fa89e607c8a76fead6b3b0cccbda` |

Profile image memory in bytes is `FLASH: code:110456, data:152680, headers:8224   free for files:1760256 / RAM1: variables:314208, code:32760, padding:8   free for local variables:177312 / RAM2: variables:520064  free for malloc/new:4224`.

Phantasm image memory in bytes is `FLASH: code:1352424, data:455280, headers:8872   free for files:215040 / RAM1: variables:313760, code:186568, padding:10040   free for local variables:13920 / RAM2: variables:520064  free for malloc/new:4224`.

In frames 481–512, the root measured 910,156,933 cycles at 600 MHz against 1,516,930 µs of measured wall time. The difference was 1.17 ppm.

## Frame cadence

**Live peak 54.464 ms at frame 315**. Render averaged 46.187 ms with 0 spills over 949 confirmed live draws. A half-revolution at 480 RPM gives a 62.5 ms display window. One display quadrant has 10,368 pixels. Render excludes the display synchronization wait.

Setup draw 1 took 85.533 ms to render and 85.533 ms wall time. Live statistics begin at frame 2.

The linked Phantasm image sets a 60 s slot (480 revolutions). The standalone harness ISR snapshots bracket that elapsed time at 58.423526 s and 60.421728 s from the initial snapshot. Draw wall times and their rounding bound the completed live frames to 2–950. The full playlist handoff was outside the standalone measurement. Frames 951–960 sit inside the completion uncertainty. They peaked at 48.005 ms and had 0 spills. The later acquisition tail is outside the report.

README cells: peak 🟢 54.464, spilled 🟢 0/949 (0.00%).

README setup frame 1: 85.533 ms.

## Phase-by-phase readout

Nested counter rows give per-draw means and their share of root cycles. Each parent includes its children. The tree lists repeated labels as separate counter instances. Scope means combine instances at the same depth.

### Peak complete live readout (frames 289–320)

```text
frame                             48.399 ms  29.0396 Mcyc 100.0% x1
  pov_preserve_half               139.21 us    83.53 kcyc   0.3% x1
  fx_shader_draw                  41.413 ms  24.8481 Mcyc  85.6% x1
    fx_prepare_column             563.48 us   338.09 kcyc   1.2% x144
  fx_palette_base_bake             2.389 ms   1.4331 Mcyc   4.9% x1
    fx_palette_rgb_bake            2.262 ms   1.3571 Mcyc   4.7% x1
  fx_prepare_frame                 3.182 ms   1.9094 Mcyc   6.6% x1
  fx_advance                      939.14 us   563.48 kcyc   1.9% x1
    palette_cycle_step            886.41 us   531.85 kcyc   1.8% x1
  fx_timeline_step                104.95 us    62.97 kcyc   0.2% x1
  canvas_clear                     90.03 us    54.02 kcyc   0.2% x1
  canvas_buffer_wait                0.87 us     0.52 kcyc   0.0% x1
```

Wall min/mean/max was 44.031/48.399/54.466 ms.
Render peaked at 54.464 ms and averaged 48.399 ms.
The `fx_shader_draw` scope averaged 41.413 ms per draw.

### Mid-show readout (frames 481–512)

```text
frame                             47.404 ms  28.4424 Mcyc 100.0% x1
  pov_preserve_half               137.96 us    82.77 kcyc   0.3% x1
  fx_shader_draw                  42.297 ms  25.3781 Mcyc  89.2% x1
    fx_prepare_column             573.78 us   344.27 kcyc   1.2% x144
  fx_palette_base_bake            814.59 us   488.75 kcyc   1.7% x1
    fx_palette_rgb_bake           686.77 us   412.06 kcyc   1.4% x1
  fx_prepare_frame                 2.941 ms   1.7648 Mcyc   6.2% x1
  fx_advance                      883.01 us   529.81 kcyc   1.9% x1
    palette_cycle_step            830.12 us   498.07 kcyc   1.8% x1
  fx_timeline_step                104.35 us    62.61 kcyc   0.2% x1
  canvas_clear                     91.01 us    54.61 kcyc   0.2% x1
  canvas_buffer_wait                1.12 us     0.67 kcyc   0.0% x1
```

Wall min/mean/max was 45.431/47.404/49.362 ms.
Render peaked at 49.360 ms and averaged 47.403 ms.
The `fx_shader_draw` scope averaged 42.297 ms per draw.

### Per-pixel figures

The counter tree records draw counts and total stage time. Per-pixel coverage and cycles per blend require a dedicated probe.

## Column-ISR / DMA marshaling cost

The complete live windows span 56.006084 s between ISR snapshots. The rows show calls per second, per-call min/mean/max and CPU share.

```text
isr_wake             18433.2/s 0.491 / 1.762 / 25.063 us   3.25%
  isr_pack            2304.0/s 6.460 / 7.377 / 10.681 us   1.70%
  isr_dma_submit      2304.0/s 0.578 / 0.935 / 11.645 us   0.22%
```

The inclusive wake share leaves about 60.47 ms of foreground time per display window. Pack and submit run inside the wake handler. DMA transfers asynchronously. The handler counters cover wake, column packing and submission.

## Summary ranking

1. `fx_shader_draw` averaged 40.535 ms per draw (87.71% of root cycles).
2. `fx_prepare_frame` averaged 3.040 ms per draw (6.58% of root cycles).
3. `fx_palette_base_bake` averaged 1.250 ms per draw (2.71% of root cycles).
4. `fx_palette_rgb_bake` averaged 1.121 ms per draw (2.43% of root cycles).
5. `fx_advance` averaged 0.926 ms per draw (2.00% of root cycles).

## Caveats

- The DWT clock continues through interrupts. Render measurements reflect that interference.
- Blend counters can be attributed to their first caller. A per-pixel probe would add instrumentation cost, so this capture used standard counters.
- The measured shader route includes the selectively optimized composed shade, frame interval and palette paths. The sweep uses authored dwell and departure timing.

## Harness

`targets/Profile/Profile.ino` emits the per-draw and window readouts. `tools/profile_one.sh` captures the locked board and attests both ELFs. Use `python tools/parse_profile.py build/prof/sweep-f0b565473/jewelmelt_ship.log validate` for raw-window diagnostics, then apply the slot cutoff above.
