# KaleidoscopeMelt on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

The shipping capture uses the authored Phantasm slot. It replaces the previous canonical capture in `profile_kaleidoscopemelt_teensy_2026-12-13.md`.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz, COM4, serial 6362390 |
| Image | Shipping `profile`, GCC 15.2.1, newlib-nano, selective `-O3` on `-Os` |
| Driver | `POVSegmented<288, 4, 480>`, 288×144, segment 0 master, live flywheel and DMA interrupts |
| Source | Clean checkout at `f0b5654735a3842a1f811115eca120cf4c6bedce` |
| Method | DWT cycle counters, 32 draws per readout, 64 s capture, authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM4 bash tools/profile_one.sh KaleidoscopeMelt profile 64 32` |

Raw capture `build/prof/sweep-f0b565473/kaleidoscopemelt_ship.log`. Raw log mtime 2026-12-17 20:42, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `9d70d61f67fa09ff4bd6ac46f41ab8ea72901a95d3bc47578a740386144b5f29` |
| Profile ELF | `e3d18ac22271f8db67589fc5b13ebe83bb6d265c93ad6b10c279141db11a782d` |
| Phantasm ELF | `78d544c8d56f3bd8176f0489aaca26c7b314fa89e607c8a76fead6b3b0cccbda` |

Profile image memory in bytes is `FLASH: code:105536, data:152964, headers:8764   free for files:1764352 / RAM1: variables:314176, code:31384, padding:1384   free for local variables:177344 / RAM2: variables:520064  free for malloc/new:4224`.

Phantasm image memory in bytes is `FLASH: code:1352424, data:455280, headers:8872   free for files:215040 / RAM1: variables:313760, code:186568, padding:10040   free for local variables:13920 / RAM2: variables:520064  free for malloc/new:4224`.

In frames 193–224, the root measured 949,334,020 cycles at 600 MHz against 1,582,222 µs of measured wall time. The difference was 0.86 ppm.

## Frame cadence

**Live peak 51.687 ms at frame 191**. Render averaged 47.301 ms with 0 spills over 950 confirmed live draws. A half-revolution at 480 RPM gives a 62.5 ms display window. One display quadrant has 10,368 pixels. Render excludes the display synchronization wait.

Setup draw 1 took 80.215 ms to render and 80.218 ms wall time. Live statistics begin at frame 2.

The linked Phantasm image sets a 60 s slot (480 revolutions). The standalone harness ISR snapshots bracket that elapsed time at 58.424532 s and 60.423645 s from the initial snapshot. Draw wall times and their rounding bound the completed live frames to 2–951. The full playlist handoff was outside the standalone measurement. Frames 952–960 sit inside the completion uncertainty. They peaked at 49.747 ms and had 0 spills. The later acquisition tail is outside the report.

README cells: peak 🟢 51.687, spilled 🟢 0/950 (0.00%).

README setup frame 1: 80.215 ms.

## Phase-by-phase readout

Nested counter rows give per-draw means and their share of root cycles. Each parent includes its children. The tree lists repeated labels as separate counter instances. Scope means combine instances at the same depth.

### Peak complete live readout (frames 161–192)

```text
frame                             49.182 ms  29.5093 Mcyc 100.0% x1
  pov_preserve_half               137.81 us    82.69 kcyc   0.3% x1
  fx_shader_draw                  45.091 ms  27.0544 Mcyc  91.7% x1
    fx_prepare_column             513.43 us   308.06 kcyc   1.0% x144
  fx_palette_base_bake            341.53 us   204.92 kcyc   0.7% x1
  fx_prepare_frame                 2.421 ms   1.4527 Mcyc   4.9% x1
  fx_advance                      830.37 us   498.22 kcyc   1.7% x1
    palette_cycle_step            789.02 us   473.41 kcyc   1.6% x1
  fx_timeline_step                 91.15 us    54.69 kcyc   0.2% x1
  canvas_clear                    101.83 us    61.10 kcyc   0.2% x1
  canvas_buffer_wait                3.00 us     1.80 kcyc   0.0% x1
```

Wall min/mean/max was 46.903/49.182/51.690 ms.
Render peaked at 51.687 ms and averaged 49.180 ms.
The `fx_shader_draw` scope averaged 45.091 ms per draw.

### Mid-show readout (frames 481–512)

```text
frame                             46.969 ms  28.1812 Mcyc 100.0% x1
  pov_preserve_half               135.97 us    81.58 kcyc   0.3% x1
  fx_shader_draw                  42.859 ms  25.7153 Mcyc  91.2% x1
    fx_prepare_column             504.84 us   302.90 kcyc   1.1% x144
  fx_palette_base_bake            339.94 us   203.96 kcyc   0.7% x1
  fx_prepare_frame                 2.438 ms   1.4626 Mcyc   5.2% x1
  fx_advance                      846.29 us   507.77 kcyc   1.8% x1
    palette_cycle_step            806.14 us   483.69 kcyc   1.7% x1
  fx_timeline_step                 91.19 us    54.71 kcyc   0.2% x1
  canvas_clear                    100.72 us    60.43 kcyc   0.2% x1
  canvas_buffer_wait                3.99 us     2.39 kcyc   0.0% x1
```

Wall min/mean/max was 44.912/46.968/49.234 ms.
Render peaked at 49.233 ms and averaged 46.965 ms.
The `fx_shader_draw` scope averaged 42.859 ms per draw.

### Per-pixel figures

The counter tree records draw counts and total stage time. Per-pixel coverage and cycles per blend require a dedicated probe.

## Column-ISR / DMA marshaling cost

The complete live windows span 56.006225 s between ISR snapshots. The rows show calls per second, per-call min/mean/max and CPU share.

```text
isr_wake             18433.2/s 0.575 / 1.816 / 22.751 us   3.35%
  isr_pack            2304.0/s 6.906 / 7.749 / 13.385 us   1.79%
  isr_dma_submit      2304.0/s 0.586 / 0.931 / 10.318 us   0.21%
```

The inclusive wake share leaves about 60.41 ms of foreground time per display window. Pack and submit run inside the wake handler. DMA transfers asynchronously. The handler counters cover wake, column packing and submission.

## Summary ranking

1. `fx_shader_draw` averaged 43.194 ms per draw (91.26% of root cycles).
2. `fx_prepare_frame` averaged 2.440 ms per draw (5.16% of root cycles).
3. `fx_advance` averaged 0.858 ms per draw (1.81% of root cycles).
4. `palette_cycle_step` averaged 0.817 ms per draw (1.73% of root cycles).
5. `fx_prepare_column` averaged 0.508 ms per draw (1.07% of root cycles).

## Caveats

- The DWT clock continues through interrupts. Render measurements reflect that interference.
- Blend counters can be attributed to their first caller. A per-pixel probe would add instrumentation cost, so this capture used standard counters.
- The measured shader route includes the selectively optimized composed shade, frame interval and palette paths. The sweep uses authored dwell and departure timing.

## Harness

`targets/Profile/Profile.ino` emits the per-draw and window readouts. `tools/profile_one.sh` captures the locked board and attests both ELFs. Use `python tools/parse_profile.py build/prof/sweep-f0b565473/kaleidoscopemelt_ship.log validate` for raw-window diagnostics, then apply the slot cutoff above.
