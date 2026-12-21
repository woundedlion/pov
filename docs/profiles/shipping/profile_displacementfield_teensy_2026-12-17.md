# DisplacementField on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

The shipping capture uses the authored Phantasm slot. It refreshes the earlier capture on this date.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz, COM4, serial 6362390 |
| Image | Shipping `profile`, GCC 15.2.1, newlib-nano, selective `-O3` on `-Os` |
| Driver | `POVSegmented<288, 4, 480>`, 288×144, segment 0 master, live flywheel and DMA interrupts |
| Source | Clean checkout at `f0b5654735a3842a1f811115eca120cf4c6bedce` |
| Method | DWT cycle counters, 32 draws per readout, 125 s capture, authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM4 bash tools/profile_one.sh DisplacementField profile 125 32` |

Raw capture `build/prof/sweep-f0b565473/displacementfield_ship.log`. Raw log mtime 2026-12-17 20:15, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `3743e1e2988cdb8679943c19c60895654fb6c6d6c831503c125b9d685848ba5c` |
| Profile ELF | `5dcda2b6da0e8583c0d154c3f4b0f874ac7acb37e41c583117dbec6d42351623` |
| Phantasm ELF | `78d544c8d56f3bd8176f0489aaca26c7b314fa89e607c8a76fead6b3b0cccbda` |

Profile image memory in bytes is `FLASH: code:123504, data:150984, headers:9160   free for files:1747968 / RAM1: variables:314432, code:26536, padding:6232   free for local variables:177088 / RAM2: variables:520064  free for malloc/new:4224`.

Phantasm image memory in bytes is `FLASH: code:1352424, data:455280, headers:8872   free for files:215040 / RAM1: variables:313760, code:186568, padding:10040   free for local variables:13920 / RAM2: variables:520064  free for malloc/new:4224`.

In frames 737–768, the root measured 820,676,646 cycles at 600 MHz against 1,367,795 µs of measured wall time. The difference was 0.43 ppm.

## Frame cadence

**Live peak 44.332 ms at frame 603** during noise. Render averaged 35.650 ms with 0 spills over 1,919 confirmed live draws. A half-revolution at 480 RPM gives a 62.5 ms display window. One display quadrant has 10,368 pixels. Render excludes the display synchronization wait.

Setup draw 1 took 18.417 ms to render and 18.419 ms wall time. Live statistics begin at frame 2.

The linked Phantasm image sets a 121 s slot (968 revolutions). The standalone harness ISR snapshots bracket that elapsed time at 120.402160 s and 122.404981 s from the initial snapshot. Draw wall times and their rounding bound the completed live frames to 2–1,920. The full playlist handoff was outside the standalone measurement. Frames 1,921–1,940 sit inside the completion uncertainty. They peaked at 30.933 ms and had 0 spills. The later acquisition tail is outside the report.

README cells: peak 🟢 44.332 (2), spilled 🟢 0/1919 (0.00%).

README setup frame 1: 18.417 ms.

## Phase-by-phase readout

Nested counter rows give per-draw means and their share of root cycles. Each parent includes its children. The tree lists repeated labels as separate counter instances. Scope means combine instances at the same depth.

### Peak complete live readout (frames 577–608)

```text
ring_stack_table                   1.838 ms   1.1031 Mcyc   4.4% x2
frame                             41.947 ms  25.1681 Mcyc 100.0% x1
  pov_preserve_half               143.39 us    86.04 kcyc   0.3% x1
  df_timeline_step                41.677 ms  25.0064 Mcyc  99.4% x1
    df_draw_rings                 41.524 ms  24.9142 Mcyc  99.0% x1
      df_fused_scan               24.624 ms  14.7746 Mcyc  58.7% x1
      df_lut_bake                 15.020 ms   9.0121 Mcyc  35.8% x42.8
        df_hue_table_prep          1.208 ms   724.92 kcyc   2.9% x21.2
        df_octave_noise           10.565 ms   6.3388 Mcyc  25.2% x42.8
      df_chunk_cull               432.72 us   259.63 kcyc   1.0% x44.1
    animation_noise_clock           0.20 us     0.12 kcyc   0.0% x1
  canvas_clear                     95.35 us    57.21 kcyc   0.2% x1
  canvas_buffer_wait                3.57 us     2.14 kcyc   0.0% x1
  df_prepare_fields                 1.67 us     1.00 kcyc   0.0% x1
```

Wall min/mean/max was 39.780/41.946/44.335 ms.
Render peaked at 44.332 ms and averaged 41.944 ms.
The `df_timeline_step` scope averaged 41.677 ms per draw.

### Readout crossing a preset change (frames 897–928)

```text
frame                             18.150 ms  10.8901 Mcyc 100.0% x1
  pov_preserve_half               147.52 us    88.51 kcyc   0.8% x1
  df_timeline_step                17.839 ms  10.7033 Mcyc  98.3% x1
    df_draw_rings                 17.640 ms  10.5840 Mcyc  97.2% x1
      df_fused_scan               12.121 ms   7.2724 Mcyc  66.8% x0.875
      df_lut_bake                  2.659 ms   1.5953 Mcyc  14.6% x9.41
        df_hue_table_prep          71.06 us    42.63 kcyc   0.4% x9.38
      df_chunk_cull               130.25 us    78.15 kcyc   0.7% x9.41
      df_lut_bake                 280.22 us   168.13 kcyc   1.5% x3.69
        df_hue_table_prep           4.50 us     2.70 kcyc   0.0% x1.5
      df_chunk_cull                61.79 us    37.07 kcyc   0.3% x4.38
      df_fused_scan                1.233 ms   739.64 kcyc   6.8% x0.125
        ring_stack_table           1.604 ms   962.45 kcyc   8.8% x1.88
    animation_noise_clock           0.20 us     0.12 kcyc   0.0% x1
  canvas_clear                     99.46 us    59.68 kcyc   0.5% x1
  canvas_buffer_wait                3.54 us     2.12 kcyc   0.0% x1
  df_prepare_fields                 4.90 us     2.94 kcyc   0.0% x1
```

Wall min/mean/max was 11.377/18.149/26.163 ms.
Render peaked at 26.160 ms and averaged 18.147 ms.
The `df_timeline_step` scope averaged 17.839 ms per draw.

### Per-preset table

Means use complete single-owner readouts away from the first and last readout of longer ownership intervals. The stream records ownership changes. When it lacks separate transition or construction markers, interior means describe the observed preset or morph and can include residual transition work. Peaks and spills retain every live draw.

| Preset or mode | Windows | V/E/F/I | `df_timeline_step` ms/frame | Hold peak ms | Live peak ms (frame) | Spilled | Peak fps |
|---|---:|---|---:|---:|---:|---:|---:|
| noise | 25 | — | 39.812 | — | 44.332 (603) | 0/907 | 16 |
| balls | 28 | — | 33.888 | — | 37.534 (1,254) | 0/1012 | 16 |

### Per-pixel figures

The counter tree records draw counts and total stage time. Per-pixel coverage and cycles per blend require a dedicated probe.

## Column-ISR / DMA marshaling cost

The complete live windows span 117.995461 s between ISR snapshots. The rows show calls per second, per-call min/mean/max and CPU share.

```text
isr_wake             18433.2/s 0.485 / 1.668 / 24.856 us   3.08%
  isr_pack            2304.0/s 4.535 / 7.076 / 10.116 us   1.63%
  isr_dma_submit      2304.0/s 0.576 / 0.931 / 10.248 us   0.21%
```

The inclusive wake share leaves about 60.58 ms of foreground time per display window. Pack and submit run inside the wake handler. DMA transfers asynchronously. The handler counters cover wake, column packing and submission.

## Summary ranking

1. `df_timeline_step` averaged 35.462 ms per draw (99.18% of root cycles).
2. `df_draw_rings` averaged 35.243 ms per draw (98.56% of root cycles).
3. `df_fused_scan` averaged 21.115 ms per draw (59.05% of root cycles).
4. `df_lut_bake` averaged 12.267 ms per draw (34.31% of root cycles).
5. `df_octave_noise` averaged 4.553 ms per draw (12.73% of root cycles).

## Caveats

- The DWT clock continues through interrupts. Render measurements reflect that interference.
- Blend counters can be attributed to their first caller. A per-pixel probe would add instrumentation cost, so this capture used standard counters.
- The `profile` build enables the same tagged selective-O3 regions as the shipping environment. The sweep uses authored dwell and departure timing.

## Harness

`targets/Profile/Profile.ino` emits the per-draw and window readouts. `tools/profile_one.sh` captures the locked board and attests both ELFs. Use `python tools/parse_profile.py build/prof/sweep-f0b565473/displacementfield_ship.log validate` for raw-window diagnostics, then apply the slot cutoff above.
