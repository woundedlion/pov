# RiverStones on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

The shipping capture uses the authored Phantasm slot. It refreshes the earlier capture on this date.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz, COM4, serial 6362390 |
| Image | Shipping `profile`, GCC 15.2.1, newlib-nano, selective `-O3` on `-Os` |
| Driver | `POVSegmented<288, 4, 480>`, 288×144, segment 0 master, live flywheel and DMA interrupts |
| Source | Clean checkout at `f0b5654735a3842a1f811115eca120cf4c6bedce` |
| Method | DWT cycle counters, 16 draws per readout, 108 s capture, authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM4 bash tools/profile_one.sh RiverStones profile 108 16` |

Raw capture `build/prof/sweep-f0b565473/riverstones_ship.log`. Raw log mtime 2026-12-17 20:19, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `ebe482ce73395058897be6347fa145a2043aaad0562efb9785ef7f06832d31c3` |
| Profile ELF | `5400b1c2ba9b71f2eccaa218ada201e521b859bafbfd957eadbae0b81a3d8eb8` |
| Phantasm ELF | `78d544c8d56f3bd8176f0489aaca26c7b314fa89e607c8a76fead6b3b0cccbda` |

Profile image memory in bytes is `FLASH: code:134040, data:158020, headers:8996   free for files:1730560 / RAM1: variables:314112, code:32840, padding:32696   free for local variables:144640 / RAM2: variables:520064  free for malloc/new:4224`.

Phantasm image memory in bytes is `FLASH: code:1352424, data:455280, headers:8872   free for files:215040 / RAM1: variables:313760, code:186568, padding:10040   free for local variables:13920 / RAM2: variables:520064  free for malloc/new:4224`.

In frames 993–1,008, the root measured 528,440,827 cycles at 600 MHz against 880,735 µs of measured wall time. The difference was 0.33 ppm.

## Frame cadence

**Live peak 56.128 ms at frame 1,026** during river-stones-2. Render averaged 49.445 ms with 0 spills over 1,670 confirmed live draws. A half-revolution at 480 RPM gives a 62.5 ms display window. One display quadrant has 10,368 pixels. Render excludes the display synchronization wait.

Setup draw 1 took 68.556 ms to render and 68.559 ms wall time. Live statistics begin at frame 2.

The linked Phantasm image sets a 105 s slot (840 revolutions). The standalone harness ISR snapshots bracket that elapsed time at 104.420327 s and 105.427857 s from the initial snapshot. Draw wall times and their rounding bound the completed live frames to 2–1,671. The full playlist handoff was outside the standalone measurement. Frames 1,672–1,676 sit inside the completion uncertainty. They peaked at 48.396 ms and had 0 spills. The later acquisition tail is outside the report.

README cells: peak 🟢 56.128 (2), spilled 🟢 0/1670 (0.00%).

README setup frame 1: 68.556 ms.

## Phase-by-phase readout

Nested counter rows give per-draw means and their share of root cycles. Each parent includes its children. The tree lists repeated labels as separate counter instances. Scope means combine instances at the same depth.

### Peak complete live readout (frames 1,025–1,040)

```text
frame                             53.883 ms  32.3296 Mcyc 100.0% x1
  pov_preserve_half               134.63 us    80.78 kcyc   0.2% x1
  fx_shader_draw                  47.532 ms  28.5189 Mcyc  88.2% x1
    fx_prepare_column              1.913 ms   1.1479 Mcyc   3.6% x144
  fx_prepare_frame                 5.409 ms   3.2454 Mcyc  10.0% x1
  fx_advance                       89.01 us    53.41 kcyc   0.2% x1
  fx_timeline_step                347.70 us   208.62 kcyc   0.6% x1
  canvas_clear                    101.33 us    60.80 kcyc   0.2% x1
  canvas_buffer_wait                1.29 us     0.78 kcyc   0.0% x1
```

Wall min/mean/max was 50.835/53.882/56.129 ms.
Render peaked at 56.128 ms and averaged 53.882 ms.
The `fx_shader_draw` scope averaged 47.532 ms per draw.

### Readout crossing a preset change (frames 593–608)

```text
frame                             50.123 ms  30.0739 Mcyc 100.0% x1
  pov_preserve_half               137.75 us    82.65 kcyc   0.3% x1
  fx_shader_draw                  43.876 ms  26.3257 Mcyc  87.5% x1
    fx_prepare_column              1.467 ms   880.19 kcyc   2.9% x144
  fx_prepare_frame                 5.392 ms   3.2353 Mcyc  10.8% x1
  fx_advance                      108.25 us    64.95 kcyc   0.2% x1
  fx_timeline_step                246.32 us   147.79 kcyc   0.5% x1
  canvas_clear                    100.64 us    60.38 kcyc   0.2% x1
  canvas_buffer_wait                1.47 us     0.88 kcyc   0.0% x1
```

Wall min/mean/max was 46.403/50.123/54.976 ms.
Render peaked at 54.975 ms and averaged 50.122 ms.
The `fx_shader_draw` scope averaged 43.876 ms per draw.

### Per-preset table

Means use complete single-owner readouts away from the first and last readout of longer ownership intervals. The stream records ownership changes. When it lacks separate transition or construction markers, interior means describe the observed preset or morph and can include residual transition work. Peaks and spills retain every live draw.

| Preset or mode | Windows | V/E/F/I | `fx_shader_draw` ms/frame | Hold peak ms | Live peak ms (frame) | Spilled | Peak fps |
|---|---:|---|---:|---:|---:|---:|---:|
| river-stones-2 | 64 | — | 43.845 | — | 56.128 (1,026) | 0/1072 | 16 |
| river-stones | 34 | — | 42.664 | — | 53.177 (203) | 0/598 | 16 |

### Per-pixel figures

The counter tree records draw counts and total stage time. Per-pixel coverage and cycles per blend require a dedicated probe.

## Column-ISR / DMA marshaling cost

The complete live windows span 103.004070 s between ISR snapshots. The rows show calls per second, per-call min/mean/max and CPU share.

```text
isr_wake             18433.2/s 0.496 / 1.767 / 28.756 us   3.26%
  isr_pack            2304.0/s 6.325 / 7.469 / 16.503 us   1.72%
  isr_dma_submit      2304.0/s 0.578 / 0.932 / 10.311 us   0.21%
```

The inclusive wake share leaves about 60.46 ms of foreground time per display window. Pack and submit run inside the wake handler. DMA transfers asynchronously. The handler counters cover wake, column packing and submission.

## Summary ranking

1. `fx_shader_draw` averaged 43.363 ms per draw (87.56% of root cycles).
2. `fx_prepare_frame` averaged 5.390 ms per draw (10.88% of root cycles).
3. `fx_prepare_column` averaged 1.267 ms per draw (2.56% of root cycles).
4. `fx_timeline_step` averaged 0.194 ms per draw (0.39% of root cycles).
5. `pov_preserve_half` averaged 0.138 ms per draw (0.28% of root cycles).

## Caveats

- The DWT clock continues through interrupts. Render measurements reflect that interference.
- Blend counters can be attributed to their first caller. A per-pixel probe would add instrumentation cost, so this capture used standard counters.
- The measured shader route includes the selectively optimized composed shade, frame interval and palette paths. The sweep uses authored dwell and departure timing.

## Harness

`targets/Profile/Profile.ino` emits the per-draw and window readouts. `tools/profile_one.sh` captures the locked board and attests both ELFs. Use `python tools/parse_profile.py build/prof/sweep-f0b565473/riverstones_ship.log validate` for raw-window diagnostics, then apply the slot cutoff above.
