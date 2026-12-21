# Filigree on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

The shipping capture uses the authored Phantasm slot. It replaces the previous canonical capture in `profile_filigree_teensy_2026-12-13.md`.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz, COM4, serial 6362390 |
| Image | Shipping `profile`, GCC 15.2.1, newlib-nano, selective `-O3` on `-Os` |
| Driver | `POVSegmented<288, 4, 480>`, 288×144, segment 0 master, live flywheel and DMA interrupts |
| Source | Clean checkout at `f0b5654735a3842a1f811115eca120cf4c6bedce` |
| Method | DWT cycle counters, 16 draws per readout, 81 s capture, authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM4 bash tools/profile_one.sh Filigree profile 81 16` |

Raw capture `build/prof/sweep-f0b565473/filigree_ship.log`. Raw log mtime 2026-12-17 20:31, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `3b49720f9b9179231e76bdbd5c0c151fd9ebb02e6457bc4844d4c5a750025370` |
| Profile ELF | `b38a991e8747977f96bd0ca8e7dc98e8cbda0dbf99066d738529e1463b19dca0` |
| Phantasm ELF | `78d544c8d56f3bd8176f0489aaca26c7b314fa89e607c8a76fead6b3b0cccbda` |

Profile image memory in bytes is `FLASH: code:179728, data:206044, headers:8468   free for files:1637376 / RAM1: variables:314400, code:32904, padding:32632   free for local variables:144352 / RAM2: variables:520064  free for malloc/new:4224`.

Phantasm image memory in bytes is `FLASH: code:1352424, data:455280, headers:8872   free for files:215040 / RAM1: variables:313760, code:186568, padding:10040   free for local variables:13920 / RAM2: variables:520064  free for malloc/new:4224`.

In frames 177–192, the root measured 541,076,654 cycles at 600 MHz against 901,791 µs of measured wall time. The difference was 3.80 ppm.

## Frame cadence

**Live peak 61.587 ms at frame 624** during ember-lattice. Render averaged 51.078 ms with 0 spills over 1,237 confirmed live draws. A half-revolution at 480 RPM gives a 62.5 ms display window. One display quadrant has 10,368 pixels. Render excludes the display synchronization wait.

Setup draw 1 took 99.752 ms to render and 99.753 ms wall time. Live statistics begin at frame 2.

The linked Phantasm image sets a 78 s slot (624 revolutions). The standalone harness ISR snapshots bracket that elapsed time at 77.420017 s and 78.420221 s from the initial snapshot. Draw wall times and their rounding bound the completed live frames to 2–1,238. The full playlist handoff was outside the standalone measurement. Frames 1,239–1,244 sit inside the completion uncertainty. They peaked at 46.019 ms and had 0 spills. The later acquisition tail is outside the report.

README cells: peak 🟢 61.587 (2), spilled 🟢 0/1237 (0.00%).

README setup frame 1: 99.752 ms.

## Phase-by-phase readout

Nested counter rows give per-draw means and their share of root cycles. Each parent includes its children. The tree lists repeated labels as separate counter instances. Scope means combine instances at the same depth.

### Peak complete live readout (frames 609–624)

```text
frame                             56.934 ms  34.1607 Mcyc 100.0% x1
  pov_preserve_half               153.88 us    92.33 kcyc   0.3% x1
  fx_shader_draw                  51.465 ms  30.8790 Mcyc  90.4% x0.938
    fx_prepare_column              6.021 ms   3.6125 Mcyc  10.6% x135
  fx_palette_base_bake            655.23 us   393.13 kcyc   1.2% x0.938
    fx_palette_rgb_bake           572.79 us   343.67 kcyc   1.0% x0.938
  fx_prepare_frame                204.36 us   122.62 kcyc   0.4% x1
  fx_advance                       85.98 us    51.59 kcyc   0.2% x1
  fx_timeline_step                 38.21 us    22.93 kcyc   0.1% x1
  canvas_clear                     93.88 us    56.33 kcyc   0.2% x1
  canvas_buffer_wait                0.25 us     0.15 kcyc   0.0% x1
fx_source_store                    3.654 ms   2.1922 Mcyc   6.4% x1
  tiling_coarse                    3.422 ms   2.0529 Mcyc   6.0% x0.0625
  tiling_edges                     56.19 us    33.71 kcyc   0.1% x0.0625
  tiling_mesh                     118.44 us    71.07 kcyc   0.2% x0.0625
```

Wall min/mean/max was 56.305/56.934/61.587 ms.
Render peaked at 61.587 ms and averaged 56.935 ms.
The `fx_shader_draw` scope averaged 51.465 ms per draw.

### Mid-show readout (frames 593–608)

```text
frame                             56.625 ms  33.9748 Mcyc 100.0% x1
  pov_preserve_half               145.35 us    87.21 kcyc   0.3% x1
  fx_shader_draw                  55.145 ms  33.0869 Mcyc  97.4% x1
    fx_prepare_column              6.417 ms   3.8500 Mcyc  11.3% x144
  fx_palette_base_bake            697.43 us   418.46 kcyc   1.2% x1
    fx_palette_rgb_bake           614.41 us   368.65 kcyc   1.1% x1
  fx_prepare_frame                 45.79 us    27.48 kcyc   0.1% x1
  fx_advance                       99.71 us    59.82 kcyc   0.2% x1
  fx_timeline_step                 26.56 us    15.93 kcyc   0.0% x1
  canvas_clear                     92.43 us    55.46 kcyc   0.2% x1
  canvas_buffer_wait                0.18 us     0.11 kcyc   0.0% x1
fx_source_store                     5.37 us     3.22 kcyc   0.0% x1
```

Wall min/mean/max was 55.920/56.624/57.229 ms.
Render peaked at 57.229 ms and averaged 56.625 ms.
The `fx_shader_draw` scope averaged 55.145 ms per draw.

### Per-preset table

Means use complete single-owner readouts away from the first and last readout of longer ownership intervals. The stream records ownership changes. When it lacks separate transition or construction markers, interior means describe the observed preset or morph and can include residual transition work. Peaks and spills retain every live draw.

| Preset or mode | Windows | V/E/F/I | `fx_shader_draw` ms/frame | Hold peak ms | Live peak ms (frame) | Spilled | Peak fps |
|---|---:|---|---:|---:|---:|---:|---:|
| jade-weave | 35 | — | 54.854 | — | 57.229 (602) | 0/622 | 16 |
| ember-lattice | 36 | — | 45.288 | — | 61.587 (624) | 0/615 | 16 |

### Per-pixel figures

The counter tree records draw counts and total stage time. Per-pixel coverage and cycles per blend require a dedicated probe.

## Column-ISR / DMA marshaling cost

The complete live windows span 75.990324 s between ISR snapshots. The rows show calls per second, per-call min/mean/max and CPU share.

```text
isr_wake             18433.2/s 0.575 / 1.647 / 27.185 us   3.04%
  isr_pack            2304.0/s 4.535 / 6.472 / 10.480 us   1.49%
  isr_dma_submit      2304.0/s 0.581 / 0.931 / 8.615 us   0.21%
```

The inclusive wake share leaves about 60.60 ms of foreground time per display window. Pack and submit run inside the wake handler. DMA transfers asynchronously. The handler counters cover wake, column packing and submission.

## Summary ranking

1. `fx_shader_draw` averaged 50.035 ms per draw (98.03% of root cycles).
2. `fx_prepare_column` averaged 5.042 ms per draw (9.88% of root cycles).
3. `fx_palette_base_bake` averaged 0.397 ms per draw (0.78% of root cycles).
4. `fx_palette_rgb_bake` averaged 0.308 ms per draw (0.60% of root cycles).
5. `pov_preserve_half` averaged 0.137 ms per draw (0.27% of root cycles).

## Caveats

- The DWT clock continues through interrupts. Render measurements reflect that interference.
- Blend counters can be attributed to their first caller. A per-pixel probe would add instrumentation cost, so this capture used standard counters.
- The measured shader route includes the selectively optimized composed shade, frame interval and palette paths. The sweep uses authored dwell and departure timing.

## Harness

`targets/Profile/Profile.ino` emits the per-draw and window readouts. `tools/profile_one.sh` captures the locked board and attests both ELFs. Use `python tools/parse_profile.py build/prof/sweep-f0b565473/filigree_ship.log validate` for raw-window diagnostics, then apply the slot cutoff above.
