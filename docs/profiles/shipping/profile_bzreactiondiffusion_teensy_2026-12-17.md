# BZReactionDiffusion on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

The shipping capture uses the authored Phantasm slot. It refreshes the earlier capture on this date.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz, COM4, serial 6362390 |
| Image | Shipping `profile`, GCC 15.2.1, newlib-nano, selective `-O3` on `-Os` |
| Driver | `POVSegmented<288, 4, 480>`, 288×144, segment 0 master, live flywheel and DMA interrupts |
| Source | Clean checkout at `f0b5654735a3842a1f811115eca120cf4c6bedce` |
| Method | DWT cycle counters, 32 draws per readout, 70 s capture, authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM4 bash tools/profile_one.sh BZReactionDiffusion profile 70 32` |

Raw capture `build/prof/sweep-f0b565473/bzreactiondiffusion_com4_retry2_ship.log`. Raw log mtime 2026-12-17 19:35, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `74e997773a094b1624856af8f06812f89cd2c29e61ea6798445f4d6c008c0b88` |
| Profile ELF | `4ddd9ca3c4ed45486455ab1c0bf7ba739d8eff71b35f072e0402b32a1ef8a962` |
| Phantasm ELF | `78d544c8d56f3bd8176f0489aaca26c7b314fa89e607c8a76fead6b3b0cccbda` |

Profile image memory in bytes is `FLASH: code:65656, data:248856, headers:9072   free for files:1708032 / RAM1: variables:314048, code:18136, padding:14632   free for local variables:177472 / RAM2: variables:520064  free for malloc/new:4224`.

Phantasm image memory in bytes is `FLASH: code:1352424, data:455280, headers:8872   free for files:215040 / RAM1: variables:313760, code:186568, padding:10040   free for local variables:13920 / RAM2: variables:520064  free for malloc/new:4224`.

In frames 97–128, the root measured 992,129,936 cycles at 600 MHz against 1,653,546 µs of measured wall time. The difference was 2.35 ppm.

## Frame cadence

**Live peak 51.838 ms at frame 604**. Render averaged 51.525 ms with 0 spills over 950 confirmed live draws. A half-revolution at 480 RPM gives a 62.5 ms display window. One display quadrant has 10,368 pixels. Render excludes the display synchronization wait.

Setup draw 1 took 90.480 ms to render and 90.481 ms wall time. Live statistics begin at frame 2.

The linked Phantasm image sets a 60 s slot (480 revolutions). The standalone harness ISR snapshots bracket that elapsed time at 58.425402 s and 60.425606 s from the initial snapshot. Draw wall times and their rounding bound the completed live frames to 2–951. The full playlist handoff was outside the standalone measurement. Frames 952–958 sit inside the completion uncertainty. They peaked at 51.680 ms and had 0 spills. The later acquisition tail is outside the report.

README cells: peak 🟢 51.838, spilled 🟢 0/950 (0.00%).

README setup frame 1: 90.480 ms.

## Phase-by-phase readout

Nested counter rows give per-draw means and their share of root cycles. Each parent includes its children. The tree lists repeated labels as separate counter instances. Scope means combine instances at the same depth.

### Peak complete live readout (frames 577–608)

```text
frame                             51.640 ms  30.9837 Mcyc 100.0% x1
  pov_preserve_half               134.34 us    80.60 kcyc   0.3% x1
  bz_render                       51.357 ms  30.8142 Mcyc  99.5% x1
    bz_raster                     47.136 ms  28.2819 Mcyc  91.3% x2
    bz_physics                     4.144 ms   2.4864 Mcyc   8.0% x2
    rd_lattice_basis               72.40 us    43.44 kcyc   0.1% x1
  rd_timeline_step                 49.60 us    29.76 kcyc   0.1% x1
  canvas_clear                     86.62 us    51.97 kcyc   0.2% x1
  canvas_buffer_wait                0.31 us     0.18 kcyc   0.0% x1
```

Wall min/mean/max was 51.439/51.639/51.838 ms.
Render peaked at 51.838 ms and averaged 51.639 ms.
The `bz_render` scope averaged 51.357 ms per draw.

### Mid-show readout (frames 449–480)

```text
frame                             51.483 ms  30.8899 Mcyc 100.0% x1
  pov_preserve_half               133.51 us    80.11 kcyc   0.3% x1
  bz_render                       51.205 ms  30.7230 Mcyc  99.5% x1
    bz_raster                     46.975 ms  28.1853 Mcyc  91.2% x2
    bz_physics                     4.153 ms   2.4918 Mcyc   8.1% x2
    rd_lattice_basis               72.40 us    43.44 kcyc   0.1% x1
  rd_timeline_step                 45.58 us    27.35 kcyc   0.1% x1
  canvas_clear                     86.40 us    51.84 kcyc   0.2% x1
  canvas_buffer_wait                0.31 us     0.18 kcyc   0.0% x1
```

Wall min/mean/max was 51.350/51.483/51.632 ms.
Render peaked at 51.632 ms and averaged 51.483 ms.
The `bz_render` scope averaged 51.205 ms per draw.

### Per-pixel figures

The counter tree records draw counts and total stage time. Per-pixel coverage and cycles per blend require a dedicated probe.

## Column-ISR / DMA marshaling cost

The complete live windows span 55.999996 s between ISR snapshots. The rows show calls per second, per-call min/mean/max and CPU share.

```text
isr_wake             18433.2/s 0.508 / 1.770 / 19.510 us   3.26%
  isr_pack            2304.0/s 7.023 / 7.761 / 10.381 us   1.79%
  isr_dma_submit      2304.0/s 0.586 / 0.929 / 1.205 us   0.21%
```

The inclusive wake share leaves about 60.46 ms of foreground time per display window. Pack and submit run inside the wake handler. DMA transfers asynchronously. The handler counters cover wake, column packing and submission.

## Summary ranking

1. `bz_render` averaged 51.267 ms per draw (99.45% of root cycles).
2. `bz_raster` averaged 47.040 ms per draw (91.25% of root cycles).
3. `bz_physics` averaged 4.151 ms per draw (8.05% of root cycles).
4. `pov_preserve_half` averaged 0.136 ms per draw (0.26% of root cycles).
5. `canvas_clear` averaged 0.087 ms per draw (0.17% of root cycles).

## Caveats

- The DWT clock continues through interrupts. Render measurements reflect that interference.
- Blend counters can be attributed to their first caller. A per-pixel probe would add instrumentation cost, so this capture used standard counters.
- The `profile` build enables the same tagged selective-O3 regions as the shipping environment. The sweep uses authored dwell and departure timing.

## Harness

`targets/Profile/Profile.ino` emits the per-draw and window readouts. `tools/profile_one.sh` captures the locked board and attests both ELFs. Use `python tools/parse_profile.py build/prof/sweep-f0b565473/bzreactiondiffusion_com4_retry2_ship.log validate` for raw-window diagnostics, then apply the slot cutoff above.
