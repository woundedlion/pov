# MobiusGrid on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

The shipping capture uses the authored Phantasm slot. It replaces the previous canonical capture in `profile_mobiusgrid_teensy_2026-12-13.md`.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz, COM4, serial 6362390 |
| Image | Shipping `profile`, GCC 15.2.1, newlib-nano, selective `-O3` on `-Os` |
| Driver | `POVSegmented<288, 4, 480>`, 288×144, segment 0 master, live flywheel and DMA interrupts |
| Source | Clean checkout at `f0b5654735a3842a1f811115eca120cf4c6bedce` |
| Method | DWT cycle counters, 16 draws per readout, 114 s capture, authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM4 bash tools/profile_one.sh MobiusGrid profile 114 16` |

Raw capture `build/prof/sweep-f0b565473/mobiusgrid_com4_retry2_ship.log`. Raw log mtime 2026-12-17 20:25, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `ce355f0fca332d163e1802a8c9e5ccd87e55e33df552a29ad7eb5287beafc148` |
| Profile ELF | `73b8c122136da9ec09d697da4a753399af559c1d375f46c28cd3e74108991e05` |
| Phantasm ELF | `78d544c8d56f3bd8176f0489aaca26c7b314fa89e607c8a76fead6b3b0cccbda` |

Profile image memory in bytes is `FLASH: code:111360, data:153268, headers:8780   free for files:1758208 / RAM1: variables:314176, code:30552, padding:2216   free for local variables:177344 / RAM2: variables:520064  free for malloc/new:4224`.

Phantasm image memory in bytes is `FLASH: code:1352424, data:455280, headers:8872   free for files:215040 / RAM1: variables:313760, code:186568, padding:10040   free for local variables:13920 / RAM2: variables:520064  free for malloc/new:4224`.

In frames 689–704, the root measured 318,994,286 cycles at 600 MHz against 531,655 µs of measured wall time. The difference was 4.03 ppm.

## Frame cadence

**Live peak 35.068 ms at frame 700** during mobius-grid-2. Render averaged 31.599 ms with 0 spills over 1,666 confirmed live draws. A half-revolution at 480 RPM gives a 62.5 ms display window. One display quadrant has 10,368 pixels. Render excludes the display synchronization wait.

Setup draw 1 took 58.942 ms to render and 58.945 ms wall time. Live statistics begin at frame 2.

The linked Phantasm image sets a 105 s slot (840 revolutions). The standalone harness ISR snapshots bracket that elapsed time at 104.404108 s and 105.404153 s from the initial snapshot. Draw wall times and their rounding bound the completed live frames to 2–1,667. The full playlist handoff was outside the standalone measurement. Frames 1,668–1,680 sit inside the completion uncertainty. They peaked at 32.883 ms and had 0 spills. The later acquisition tail is outside the report.

README cells: peak 🟢 35.068 (2), spilled 🟢 0/1666 (0.00%).

README setup frame 1: 58.942 ms.

## Phase-by-phase readout

Nested counter rows give per-draw means and their share of root cycles. Each parent includes its children. The tree lists repeated labels as separate counter instances. Scope means combine instances at the same depth.

### Peak complete live readout (frames 689–704)

```text
frame                             33.229 ms  19.9371 Mcyc 100.0% x1
  pov_preserve_half               143.22 us    85.93 kcyc   0.4% x1
  fx_shader_draw                  30.965 ms  18.5789 Mcyc  93.2% x1
    fx_prepare_column              1.195 ms   716.79 kcyc   3.6% x144
  fx_palette_base_bake            123.09 us    73.86 kcyc   0.4% x1
  fx_prepare_frame                454.73 us   272.84 kcyc   1.4% x1
  fx_advance                       1.052 ms   631.37 kcyc   3.2% x1
    palette_cycle_step            988.25 us   592.95 kcyc   3.0% x1
  fx_timeline_step                223.88 us   134.33 kcyc   0.7% x1
  canvas_clear                     92.17 us    55.30 kcyc   0.3% x1
  canvas_buffer_wait                0.16 us     0.10 kcyc   0.0% x1
```

Wall min/mean/max was 31.736/33.228/35.068 ms.
Render peaked at 35.068 ms and averaged 33.228 ms.
The `fx_shader_draw` scope averaged 30.965 ms per draw.

### Readout crossing a preset change (frames 593–608)

```text
frame                             32.305 ms  19.3828 Mcyc 100.0% x1
  pov_preserve_half               139.22 us    83.53 kcyc   0.4% x1
  fx_shader_draw                  30.133 ms  18.0795 Mcyc  93.3% x1
    fx_prepare_column             955.10 us   573.06 kcyc   3.0% x144
  fx_palette_base_bake            113.74 us    68.24 kcyc   0.4% x1
  fx_prepare_frame                454.17 us   272.50 kcyc   1.4% x1
  fx_advance                       1.029 ms   617.68 kcyc   3.2% x1
    palette_cycle_step            961.26 us   576.76 kcyc   3.0% x1
  fx_timeline_step                173.26 us   103.96 kcyc   0.5% x1
  canvas_clear                     90.43 us    54.26 kcyc   0.3% x1
  canvas_buffer_wait                0.18 us     0.11 kcyc   0.0% x1
```

Wall min/mean/max was 30.110/32.304/34.280 ms.
Render peaked at 34.280 ms and averaged 32.305 ms.
The `fx_shader_draw` scope averaged 30.133 ms per draw.

### Per-preset table

Means use complete single-owner readouts away from the first and last readout of longer ownership intervals. The stream records ownership changes. When it lacks separate transition or construction markers, interior means describe the observed preset or morph and can include residual transition work. Peaks and spills retain every live draw.

| Preset or mode | Windows | V/E/F/I | `fx_shader_draw` ms/frame | Hold peak ms | Live peak ms (frame) | Spilled | Peak fps |
|---|---:|---|---:|---:|---:|---:|---:|
| mobius-grid-2 | 64 | — | 29.513 | — | 35.068 (700) | 0/1068 | 16 |
| mobius-grid | 34 | — | 29.280 | — | 33.884 (573) | 0/598 | 16 |

### Per-pixel figures

The counter tree records draw counts and total stage time. Per-pixel coverage and cycles per blend require a dedicated probe.

## Column-ISR / DMA marshaling cost

The complete live windows span 103.000505 s between ISR snapshots. The rows show calls per second, per-call min/mean/max and CPU share.

```text
isr_wake             18433.2/s 0.578 / 1.763 / 28.905 us   3.25%
  isr_pack            2304.0/s 4.936 / 7.372 / 15.156 us   1.70%
  isr_dma_submit      2304.0/s 0.580 / 0.940 / 9.665 us   0.22%
```

The inclusive wake share leaves about 60.47 ms of foreground time per display window. Pack and submit run inside the wake handler. DMA transfers asynchronously. The handler counters cover wake, column packing and submission.

## Summary ranking

1. `fx_shader_draw` averaged 29.448 ms per draw (93.18% of root cycles).
2. `fx_advance` averaged 1.035 ms per draw (3.27% of root cycles).
3. `palette_cycle_step` averaged 0.974 ms per draw (3.08% of root cycles).
4. `fx_prepare_column` averaged 0.845 ms per draw (2.67% of root cycles).
5. `fx_prepare_frame` averaged 0.438 ms per draw (1.39% of root cycles).

## Caveats

- The DWT clock continues through interrupts. Render measurements reflect that interference.
- Blend counters can be attributed to their first caller. A per-pixel probe would add instrumentation cost, so this capture used standard counters.
- The measured shader route includes the selectively optimized composed shade, frame interval and palette paths. The sweep uses authored dwell and departure timing.

## Harness

`targets/Profile/Profile.ino` emits the per-draw and window readouts. `tools/profile_one.sh` captures the locked board and attests both ELFs. Use `python tools/parse_profile.py build/prof/sweep-f0b565473/mobiusgrid_com4_retry2_ship.log validate` for raw-window diagnostics, then apply the slot cutoff above.
