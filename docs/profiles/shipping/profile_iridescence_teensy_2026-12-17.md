# Iridescence on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

The shipping capture uses the authored Phantasm slot. It replaces the previous canonical capture in `profile_iridescence_teensy_2026-12-13.md`.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz, COM3, serial 6362410 |
| Image | Shipping `profile`, GCC 15.2.1, newlib-nano, selective `-O3` on `-Os` |
| Driver | `POVSegmented<288, 4, 480>`, 288×144, segment 0 master, live flywheel and DMA interrupts |
| Source | Clean checkout at `f0b5654735a3842a1f811115eca120cf4c6bedce` |
| Method | DWT cycle counters, 32 draws per readout, 64 s capture, authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM3 bash tools/profile_one.sh Iridescence profile 64 32` |

Raw capture `build/prof/sweep-f0b565473/iridescence_ship.log`. Raw log mtime 2026-12-17 20:34, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `1287132744cbbfbd693357d8ff9fcca2319daa08f1819f96a7eb272716202df2` |
| Profile ELF | `00735bf7d539e0375acb7f40aec886a5167e0098c67ed261d2d12f7faf6722a2` |
| Phantasm ELF | `78d544c8d56f3bd8176f0489aaca26c7b314fa89e607c8a76fead6b3b0cccbda` |

Profile image memory in bytes is `FLASH: code:123400, data:158740, headers:8676   free for files:1740800 / RAM1: variables:314208, code:30136, padding:2632   free for local variables:177312 / RAM2: variables:520064  free for malloc/new:4224`.

Phantasm image memory in bytes is `FLASH: code:1352424, data:455280, headers:8872   free for files:215040 / RAM1: variables:313760, code:186568, padding:10040   free for local variables:13920 / RAM2: variables:520064  free for malloc/new:4224`.

In frames 289–320, the root measured 889,751,570 cycles at 600 MHz against 1,482,922 µs of measured wall time. The difference was 1.83 ppm.

## Frame cadence

**Live peak 46.786 ms at frame 899**. Render averaged 46.192 ms with 0 spills over 949 confirmed live draws. A half-revolution at 480 RPM gives a 62.5 ms display window. One display quadrant has 10,368 pixels. Render excludes the display synchronization wait.

Setup draw 1 took 85.503 ms to render and 85.505 ms wall time. Live statistics begin at frame 2.

The linked Phantasm image sets a 60 s slot (480 revolutions). The standalone harness ISR snapshots bracket that elapsed time at 58.420234 s and 60.420162 s from the initial snapshot. Draw wall times and their rounding bound the completed live frames to 2–950. The full playlist handoff was outside the standalone measurement. Frames 951–960 sit inside the completion uncertainty. They peaked at 46.279 ms and had 0 spills. The later acquisition tail is outside the report.

README cells: peak 🟢 46.786, spilled 🟢 0/949 (0.00%).

README setup frame 1: 85.503 ms.

## Phase-by-phase readout

Nested counter rows give per-draw means and their share of root cycles. Each parent includes its children. The tree lists repeated labels as separate counter instances. Scope means combine instances at the same depth.

### Peak complete live readout (frames 897–928)

```text
frame                             46.290 ms  27.7738 Mcyc 100.0% x1
  pov_preserve_half               136.20 us    81.72 kcyc   0.3% x1
  fx_shader_draw                  43.200 ms  25.9197 Mcyc  93.3% x1
    fx_prepare_column              1.478 ms   886.92 kcyc   3.2% x144
  fx_palette_base_bake             54.08 us    32.45 kcyc   0.1% x1
  fx_prepare_frame                 2.534 ms   1.5201 Mcyc   5.5% x1
  fx_advance                       27.49 us    16.50 kcyc   0.1% x1
  fx_timeline_step                 16.68 us    10.01 kcyc   0.0% x1
  canvas_clear                     89.64 us    53.78 kcyc   0.2% x1
  canvas_buffer_wait                0.15 us     0.09 kcyc   0.0% x1
```

Wall min/mean/max was 45.936/46.289/46.786 ms.
Render peaked at 46.786 ms and averaged 46.290 ms.
The `fx_shader_draw` scope averaged 43.200 ms per draw.

### Mid-show readout (frames 481–512)

```text
frame                             46.123 ms  27.6740 Mcyc 100.0% x1
  pov_preserve_half               138.64 us    83.18 kcyc   0.3% x1
  fx_shader_draw                  43.038 ms  25.8226 Mcyc  93.3% x1
    fx_prepare_column              1.482 ms   889.24 kcyc   3.2% x144
  fx_palette_base_bake             53.81 us    32.29 kcyc   0.1% x1
  fx_prepare_frame                 2.529 ms   1.5176 Mcyc   5.5% x1
  fx_advance                       27.11 us    16.27 kcyc   0.1% x1
  fx_timeline_step                 17.01 us    10.21 kcyc   0.0% x1
  canvas_clear                     89.72 us    53.83 kcyc   0.2% x1
  canvas_buffer_wait                0.15 us     0.09 kcyc   0.0% x1
```

Wall min/mean/max was 45.873/46.123/46.416 ms.
Render peaked at 46.416 ms and averaged 46.123 ms.
The `fx_shader_draw` scope averaged 43.038 ms per draw.

### Per-pixel figures

The counter tree records draw counts and total stage time. Per-pixel coverage and cycles per blend require a dedicated probe.

## Column-ISR / DMA marshaling cost

The complete live windows span 56.000083 s between ISR snapshots. The rows show calls per second, per-call min/mean/max and CPU share.

```text
isr_wake             18433.2/s 0.528 / 1.776 / 26.483 us   3.27%
  isr_pack            2304.0/s 6.743 / 7.526 / 10.560 us   1.73%
  isr_dma_submit      2304.0/s 0.575 / 0.931 / 10.476 us   0.21%
```

The inclusive wake share leaves about 60.45 ms of foreground time per display window. Pack and submit run inside the wake handler. DMA transfers asynchronously. The handler counters cover wake, column packing and submission.

## Summary ranking

1. `fx_shader_draw` averaged 43.104 ms per draw (93.32% of root cycles).
2. `fx_prepare_frame` averaged 2.529 ms per draw (5.48% of root cycles).
3. `fx_prepare_column` averaged 1.469 ms per draw (3.18% of root cycles).
4. `pov_preserve_half` averaged 0.138 ms per draw (0.30% of root cycles).
5. `canvas_clear` averaged 0.090 ms per draw (0.19% of root cycles).

## Caveats

- The DWT clock continues through interrupts. Render measurements reflect that interference.
- Blend counters can be attributed to their first caller. A per-pixel probe would add instrumentation cost, so this capture used standard counters.
- The measured shader route includes the selectively optimized composed shade, frame interval and palette paths. The sweep uses authored dwell and departure timing.

## Harness

`targets/Profile/Profile.ino` emits the per-draw and window readouts. `tools/profile_one.sh` captures the locked board and attests both ELFs. Use `python tools/parse_profile.py build/prof/sweep-f0b565473/iridescence_ship.log validate` for raw-window diagnostics, then apply the slot cutoff above.
