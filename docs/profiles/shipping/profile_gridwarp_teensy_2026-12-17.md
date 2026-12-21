# GridWarp on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

The shipping capture uses the authored Phantasm slot. It replaces the previous canonical capture in `profile_gridwarp_teensy_2026-12-13.md`.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz, COM4, serial 6362390 |
| Image | Shipping `profile`, GCC 15.2.1, newlib-nano, selective `-O3` on `-Os` |
| Driver | `POVSegmented<288, 4, 480>`, 288×144, segment 0 master, live flywheel and DMA interrupts |
| Source | Clean checkout at `f0b5654735a3842a1f811115eca120cf4c6bedce` |
| Method | DWT cycle counters, 32 draws per readout, 64 s capture, authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM4 bash tools/profile_one.sh GridWarp profile 64 32` |

Raw capture `build/prof/sweep-f0b565473/gridwarp_ship.log`. Raw log mtime 2026-12-17 20:36, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `d91a3d56074cb0ced2960996f03a449ad8652931b3c73b3c3ae22ddceceeabd1` |
| Profile ELF | `3f4ad44077a40def8bf552488fd3ae333bd9d7db9e9e37ee992823ba9cc0350b` |
| Phantasm ELF | `78d544c8d56f3bd8176f0489aaca26c7b314fa89e607c8a76fead6b3b0cccbda` |

Profile image memory in bytes is `FLASH: code:120024, data:155920, headers:8728   free for files:1746944 / RAM1: variables:314208, code:31768, padding:1000   free for local variables:177312 / RAM2: variables:520064  free for malloc/new:4224`.

Phantasm image memory in bytes is `FLASH: code:1352424, data:455280, headers:8872   free for files:215040 / RAM1: variables:313760, code:186568, padding:10040   free for local variables:13920 / RAM2: variables:520064  free for malloc/new:4224`.

In frames 97–128, the root measured 1,099,703,692 cycles at 600 MHz against 1,832,837 µs of measured wall time. The difference was 1.36 ppm.

## Frame cadence

**Live peak 63.227 ms at frame 317**. Render averaged 51.762 ms with 3 spills over 951 confirmed live draws. A half-revolution at 480 RPM gives a 62.5 ms display window. One display quadrant has 10,368 pixels. Render excludes the display synchronization wait.

Setup draw 1 took 91.533 ms to render and 91.536 ms wall time. Live statistics begin at frame 2.

The linked Phantasm image sets a 60 s slot (480 revolutions). The standalone harness ISR snapshots bracket that elapsed time at 58.431916 s and 60.433190 s from the initial snapshot. Draw wall times and their rounding bound the completed live frames to 2–952. The full playlist handoff was outside the standalone measurement. Frames 953–955 sit inside the completion uncertainty. They peaked at 59.010 ms and had 0 spills. The later acquisition tail is outside the report.

README cells: peak 🔴 63.227, spilled 🔴 3/951 (0.32%).

README setup frame 1: 91.533 ms.

## Phase-by-phase readout

Nested counter rows give per-draw means and their share of root cycles. Each parent includes its children. The tree lists repeated labels as separate counter instances. Scope means combine instances at the same depth.

### Peak complete live readout (frames 289–320)

```text
frame                             57.333 ms  34.4001 Mcyc 100.0% x1
  pov_preserve_half               137.85 us    82.71 kcyc   0.2% x1
  fx_shader_draw                  50.486 ms  30.2915 Mcyc  88.1% x1
    fx_prepare_column              4.447 ms   2.6681 Mcyc   7.8% x144
  fx_palette_base_bake             2.323 ms   1.3940 Mcyc   4.1% x1
    fx_palette_rgb_bake            2.198 ms   1.3190 Mcyc   3.8% x1
  fx_prepare_frame                 3.142 ms   1.8853 Mcyc   5.5% x1
  fx_advance                      906.34 us   543.81 kcyc   1.6% x1
    palette_cycle_step            858.57 us   515.14 kcyc   1.5% x1
  fx_timeline_step                 57.63 us    34.58 kcyc   0.1% x1
  canvas_clear                    103.01 us    61.81 kcyc   0.2% x1
  canvas_buffer_wait                1.64 us     0.98 kcyc   0.0% x1
```

Wall min/mean/max was 52.268/57.333/63.228 ms.
Render peaked at 63.227 ms and averaged 57.332 ms.
The `fx_shader_draw` scope averaged 50.486 ms per draw.

### Mid-show readout (frames 481–512)

```text
frame                             44.551 ms  26.7305 Mcyc 100.0% x1
  pov_preserve_half               139.59 us    83.75 kcyc   0.3% x1
  fx_shader_draw                  39.491 ms  23.6945 Mcyc  88.6% x1
    fx_prepare_column              2.289 ms   1.3736 Mcyc   5.1% x144
  fx_palette_base_bake            775.51 us   465.31 kcyc   1.7% x1
    fx_palette_rgb_bake           646.60 us   387.96 kcyc   1.5% x1
  fx_prepare_frame                 2.888 ms   1.7329 Mcyc   6.5% x1
  fx_advance                      925.60 us   555.36 kcyc   2.1% x1
    palette_cycle_step            878.07 us   526.84 kcyc   2.0% x1
  fx_timeline_step                 56.74 us    34.04 kcyc   0.1% x1
  canvas_clear                    100.64 us    60.38 kcyc   0.2% x1
  canvas_buffer_wait                2.04 us     1.22 kcyc   0.0% x1
```

Wall min/mean/max was 41.819/44.550/49.716 ms.
Render peaked at 49.715 ms and averaged 44.549 ms.
The `fx_shader_draw` scope averaged 39.491 ms per draw.

### Per-pixel figures

The counter tree records draw counts and total stage time. Per-pixel coverage and cycles per blend require a dedicated probe.

## Column-ISR / DMA marshaling cost

The complete live windows span 56.005311 s between ISR snapshots. The rows show calls per second, per-call min/mean/max and CPU share.

```text
isr_wake             18433.2/s 0.498 / 1.801 / 28.985 us   3.32%
  isr_pack            2304.0/s 6.691 / 7.651 / 11.131 us   1.76%
  isr_dma_submit      2304.0/s 0.585 / 0.936 / 11.361 us   0.22%
```

The inclusive wake share leaves about 60.43 ms of foreground time per display window. Pack and submit run inside the wake handler. DMA transfers asynchronously. The handler counters cover wake, column packing and submission.

## Summary ranking

1. `fx_shader_draw` averaged 45.911 ms per draw (89.18% of root cycles).
2. `fx_prepare_column` averaged 3.628 ms per draw (7.05% of root cycles).
3. `fx_prepare_frame` averaged 2.988 ms per draw (5.80% of root cycles).
4. `fx_palette_base_bake` averaged 1.207 ms per draw (2.34% of root cycles).
5. `fx_palette_rgb_bake` averaged 1.078 ms per draw (2.09% of root cycles).

## Caveats

- The DWT clock continues through interrupts. Render measurements reflect that interference.
- Blend counters can be attributed to their first caller. A per-pixel probe would add instrumentation cost, so this capture used standard counters.
- The measured shader route includes the selectively optimized composed shade, frame interval and palette paths. The sweep uses authored dwell and departure timing.

## Harness

`targets/Profile/Profile.ino` emits the per-draw and window readouts. `tools/profile_one.sh` captures the locked board and attests both ELFs. Use `python tools/parse_profile.py build/prof/sweep-f0b565473/gridwarp_ship.log validate` for raw-window diagnostics, then apply the slot cutoff above.
