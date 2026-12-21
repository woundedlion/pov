# GridWorms on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

The shipping capture uses the authored Phantasm slot. It replaces the previous canonical capture in `profile_gridworms_teensy_2026-12-13.md`.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz, COM3, serial 6362410 |
| Image | Shipping `profile`, GCC 15.2.1, newlib-nano, selective `-O3` on `-Os` |
| Driver | `POVSegmented<288, 4, 480>`, 288×144, segment 0 master, live flywheel and DMA interrupts |
| Source | Clean checkout at `f0b5654735a3842a1f811115eca120cf4c6bedce` |
| Method | DWT cycle counters, 32 draws per readout, 64 s capture, authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM3 bash tools/profile_one.sh GridWorms profile 64 32` |

Raw capture `build/prof/sweep-f0b565473/gridworms_com3_parallel_ship.log`. Raw log mtime 2026-12-17 20:45, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `a1c12089dd94f00f263781b0bf16a5a9a6691fce57d9747f75e4b27bc51aca35` |
| Profile ELF | `dbb1cda7d5cacab5140216c6e663a62bd0b0bf078ff883686f4c6c76dcbb6fdd` |
| Phantasm ELF | `78d544c8d56f3bd8176f0489aaca26c7b314fa89e607c8a76fead6b3b0cccbda` |

Profile image memory in bytes is `FLASH: code:107704, data:153324, headers:8284   free for files:1762304 / RAM1: variables:314208, code:31112, padding:1656   free for local variables:177312 / RAM2: variables:520064  free for malloc/new:4224`.

Phantasm image memory in bytes is `FLASH: code:1352424, data:455280, headers:8872   free for files:215040 / RAM1: variables:313760, code:186568, padding:10040   free for local variables:13920 / RAM2: variables:520064  free for malloc/new:4224`.

In frames 289–320, the root measured 657,154,479 cycles at 600 MHz against 1,095,255 µs of measured wall time. The difference was 2.25 ppm.

## Frame cadence

**Live peak 39.844 ms at frame 303**. Render averaged 30.251 ms with 0 spills over 945 confirmed live draws. A half-revolution at 480 RPM gives a 62.5 ms display window. One display quadrant has 10,368 pixels. Render excludes the display synchronization wait.

Setup draw 1 took 55.599 ms to render and 55.600 ms wall time. Live statistics begin at frame 2.

The linked Phantasm image sets a 60 s slot (480 revolutions). The standalone harness ISR snapshots bracket that elapsed time at 58.406950 s and 60.405229 s from the initial snapshot. Draw wall times and their rounding bound the completed live frames to 2–946. The full playlist handoff was outside the standalone measurement. Frames 947–960 sit inside the completion uncertainty. They peaked at 33.554 ms and had 0 spills. The later acquisition tail is outside the report.

README cells: peak 🟢 39.844, spilled 🟢 0/945 (0.00%).

README setup frame 1: 55.599 ms.

## Phase-by-phase readout

Nested counter rows give per-draw means and their share of root cycles. Each parent includes its children. The tree lists repeated labels as separate counter instances. Scope means combine instances at the same depth.

### Peak complete live readout (frames 289–320)

```text
frame                             34.227 ms  20.5361 Mcyc 100.0% x1
  pov_preserve_half               142.73 us    85.64 kcyc   0.4% x1
  fx_shader_draw                  29.708 ms  17.8246 Mcyc  86.8% x1
    fx_prepare_column             749.62 us   449.77 kcyc   2.2% x144
  fx_palette_base_bake             2.379 ms   1.4276 Mcyc   7.0% x1
    fx_palette_rgb_bake            2.243 ms   1.3460 Mcyc   6.6% x1
  fx_prepare_frame                741.41 us   444.85 kcyc   2.2% x1
  fx_advance                      891.19 us   534.71 kcyc   2.6% x1
    palette_cycle_step            855.88 us   513.53 kcyc   2.5% x1
  fx_timeline_step                 73.49 us    44.10 kcyc   0.2% x1
  canvas_clear                     91.35 us    54.81 kcyc   0.3% x1
  canvas_buffer_wait                1.44 us     0.87 kcyc   0.0% x1
```

Wall min/mean/max was 30.318/34.226/39.845 ms.
Render peaked at 39.844 ms and averaged 34.226 ms.
The `fx_shader_draw` scope averaged 29.708 ms per draw.

### Mid-show readout (frames 481–512)

```text
frame                             27.589 ms  16.5535 Mcyc 100.0% x1
  pov_preserve_half               142.23 us    85.34 kcyc   0.5% x1
  fx_shader_draw                  24.910 ms  14.9461 Mcyc  90.3% x1
    fx_prepare_column             715.11 us   429.07 kcyc   2.6% x144
  fx_palette_base_bake            795.98 us   477.59 kcyc   2.9% x1
    fx_palette_rgb_bake           663.91 us   398.35 kcyc   2.4% x1
  fx_prepare_frame                478.13 us   286.88 kcyc   1.7% x1
  fx_advance                      899.15 us   539.49 kcyc   3.3% x1
    palette_cycle_step            866.14 us   519.68 kcyc   3.1% x1
  fx_timeline_step                 78.19 us    46.92 kcyc   0.3% x1
  canvas_clear                     92.65 us    55.59 kcyc   0.3% x1
  canvas_buffer_wait                1.16 us     0.69 kcyc   0.0% x1
```

Wall min/mean/max was 26.152/27.589/29.002 ms.
Render peaked at 29.001 ms and averaged 27.589 ms.
The `fx_shader_draw` scope averaged 24.910 ms per draw.

### Per-pixel figures

The counter tree records draw counts and total stage time. Per-pixel coverage and cycles per blend require a dedicated probe.

## Column-ISR / DMA marshaling cost

The complete live windows span 56.004771 s between ISR snapshots. The rows show calls per second, per-call min/mean/max and CPU share.

```text
isr_wake             18433.2/s 0.491 / 1.704 / 27.570 us   3.14%
  isr_pack            2304.0/s 4.535 / 7.075 / 14.580 us   1.63%
  isr_dma_submit      2304.0/s 0.581 / 0.935 / 10.645 us   0.22%
```

The inclusive wake share leaves about 60.54 ms of foreground time per display window. Pack and submit run inside the wake handler. DMA transfers asynchronously. The handler counters cover wake, column packing and submission.

## Summary ranking

1. `fx_shader_draw` averaged 26.994 ms per draw (89.34% of root cycles).
2. `fx_palette_base_bake` averaged 1.240 ms per draw (4.11% of root cycles).
3. `fx_palette_rgb_bake` averaged 1.105 ms per draw (3.66% of root cycles).
4. `fx_advance` averaged 0.891 ms per draw (2.95% of root cycles).
5. `palette_cycle_step` averaged 0.857 ms per draw (2.84% of root cycles).

## Caveats

- The DWT clock continues through interrupts. Render measurements reflect that interference.
- Blend counters can be attributed to their first caller. A per-pixel probe would add instrumentation cost, so this capture used standard counters.
- The measured shader route includes the selectively optimized composed shade, frame interval and palette paths. The sweep uses authored dwell and departure timing.

## Harness

`targets/Profile/Profile.ino` emits the per-draw and window readouts. `tools/profile_one.sh` captures the locked board and attests both ELFs. Use `python tools/parse_profile.py build/prof/sweep-f0b565473/gridworms_com3_parallel_ship.log validate` for raw-window diagnostics, then apply the slot cutoff above.
