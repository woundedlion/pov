# IslamicStars on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

The shipping capture uses the authored Phantasm slot. It refreshes the earlier capture on this date.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz, COM3, serial 6362410 |
| Image | Shipping `profile`, GCC 15.2.1, newlib-nano, selective `-O3` on `-Os` |
| Driver | `POVSegmented<288, 4, 480>`, 288×144, segment 0 master, live flywheel and DMA interrupts |
| Source | Clean checkout at `f0b5654735a3842a1f811115eca120cf4c6bedce` |
| Method | DWT cycle counters, 16 draws per readout, 309 s capture, authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM3 bash tools/profile_one.sh IslamicStars profile 309 16` |

Raw capture `build/prof/sweep-f0b565473/islamicstars_ship.log`. Raw log mtime 2026-12-17 19:57, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `0d729dd3dd7d93498b1d322140003910d3f45f1e33d273cb9e79c9bfd305df27` |
| Profile ELF | `254f472b25cc4df453d95ccd46b7afa6d9380643f68ec5aec4373acb447fd008` |
| Phantasm ELF | `78d544c8d56f3bd8176f0489aaca26c7b314fa89e607c8a76fead6b3b0cccbda` |

Profile image memory in bytes is `FLASH: code:197672, data:196712, headers:9072   free for files:1628160 / RAM1: variables:314688, code:35112, padding:30424   free for local variables:144064 / RAM2: variables:520064  free for malloc/new:4224`.

Phantasm image memory in bytes is `FLASH: code:1352424, data:455280, headers:8872   free for files:215040 / RAM1: variables:313760, code:186568, padding:10040   free for local variables:13920 / RAM2: variables:520064  free for malloc/new:4224`.

In frames 2,049–2,064, the root measured 530,481,306 cycles at 600 MHz against 884,138 µs of measured wall time. The difference was 2.82 ppm.

## Frame cadence

**Live peak 57.183 ms at frame 2,056** during dodecahedron_hk35_ambo_hk62_ambo_relax_hk42. Render averaged 24.595 ms with 0 spills over 4,879 confirmed live draws. A half-revolution at 480 RPM gives a 62.5 ms display window. One display quadrant has 10,368 pixels. Render excludes the display synchronization wait.

Setup draw 1 took 17.270 ms to render and 17.270 ms wall time. Live statistics begin at frame 2.

The linked Phantasm image sets a 306 s slot (2,448 revolutions). The standalone harness ISR snapshots bracket that elapsed time at 305.399284 s and 306.400394 s from the initial snapshot. Draw wall times and their rounding bound the completed live frames to 2–4,880. The full playlist handoff was outside the standalone measurement. Frames 4,881–4,896 sit inside the completion uncertainty. They peaked at 26.562 ms and had 0 spills. The later acquisition tail is outside the report.

README cells: peak 🟢 57.183 (16), spilled 🟢 0/4879 (0.00%).

README setup frame 1: 17.270 ms.

## Phase-by-phase readout

Nested counter rows give per-draw means and their share of root cycles. Each parent includes its children. The tree lists repeated labels as separate counter instances. Scope means combine instances at the same depth.

### Peak complete live readout (frames 2,049–2,064)

```text
scan_face_setup                   517.58 us   310.55 kcyc   0.9% x20.5
mesh_copy_capture                 314.85 us   188.91 kcyc   0.6% x25.2
mesh_capture                       2.640 ms   1.5840 Mcyc   4.8% x5
mesh_classify                      1.568 ms   940.81 kcyc   2.8% x1
frame                             55.258 ms  33.1551 Mcyc 100.0% x1
  pov_preserve_half               140.46 us    84.28 kcyc   0.3% x1
  is_timeline_step                54.926 ms  32.9557 Mcyc  99.4% x1
    is_draw_shape                 54.757 ms  32.8541 Mcyc  99.1% x1
      is_mesh_scan                45.595 ms  27.3571 Mcyc  82.5% x1
        scan_face_sweep            5.586 ms   3.3517 Mcyc  10.1% x1
          scan_sweep_column        2.361 ms   1.4167 Mcyc   4.3% x144
        mesh_sweep_paths          129.81 us    77.88 kcyc   0.2% x1
        scan_mesh_raster          25.785 ms  15.4712 Mcyc  46.7% x390
        scan_face_setup            5.553 ms   3.3315 Mcyc  10.0% x429
      is_face_offsets              31.21 us    18.73 kcyc   0.1% x1
      is_mesh_transform            2.700 ms   1.6200 Mcyc   4.9% x1
      mesh_visibility              1.241 ms   744.53 kcyc   2.2% x1
  is_ripple_prepare                16.32 us     9.79 kcyc   0.0% x1
  canvas_clear                     93.87 us    56.32 kcyc   0.2% x1
  canvas_buffer_wait                3.57 us     2.14 kcyc   0.0% x1
```

Wall min/mean/max was 53.193/55.258/57.186 ms.
Render peaked at 57.183 ms and averaged 55.256 ms.
The `is_timeline_step` scope averaged 54.926 ms per draw.

### Mesh construction readout (frames 2,481–2,496)

```text
scan_mesh_raster                  33.825 ms  20.2951 Mcyc  75.3% x203
scan_face_setup                    3.101 ms   1.8608 Mcyc   6.9% x220
mesh_visibility                   547.46 us   328.47 kcyc   1.2% x1
frame                             44.917 ms  26.9503 Mcyc 100.0% x1
  pov_preserve_half               141.98 us    85.19 kcyc   0.3% x1
  is_timeline_step                43.659 ms  26.1952 Mcyc  97.2% x1
    hk_conway_previous             1.036 ms   621.56 kcyc   2.3% x0.938
    is_build_draw                 40.843 ms  24.5057 Mcyc  90.9% x1
      is_build_scan               39.717 ms  23.8301 Mcyc  88.4% x1
        scan_face_setup            62.78 us    37.67 kcyc   0.1% x2.5
        mesh_copy_capture          20.56 us    12.34 kcyc   0.0% x2.62
        mesh_capture              291.33 us   174.80 kcyc   0.6% x2.81
        mesh_classify             357.54 us   214.52 kcyc   0.8% x0.562
      is_mesh_transform           111.68 us    67.01 kcyc   0.2% x1
    hk_conway_compile             382.43 us   229.46 kcyc   0.9% x1
    hk_conway_sweep                1.157 ms   693.95 kcyc   2.6% x1
  is_ripple_prepare                 4.27 us     2.56 kcyc   0.0% x1
  canvas_clear                     93.02 us    55.81 kcyc   0.2% x1
  canvas_buffer_wait                2.64 us     1.58 kcyc   0.0% x1
```

Wall min/mean/max was 41.065/44.917/55.772 ms.
Render peaked at 55.769 ms and averaged 44.915 ms.
The `is_timeline_step` scope averaged 43.659 ms per draw.

### Readout crossing a preset change (frames 2,145–2,160)

```text
frame                             34.580 ms  20.7479 Mcyc 100.0% x1
  pov_preserve_half               145.61 us    87.36 kcyc   0.4% x1
  is_timeline_step                34.292 ms  20.5755 Mcyc  99.2% x1
    is_draw_shape                 34.095 ms  20.4569 Mcyc  98.6% x1
      is_mesh_scan                31.168 ms  18.7005 Mcyc  90.1% x1
        scan_mesh_raster          25.084 ms  15.0506 Mcyc  72.5% x348
        scan_face_setup            4.665 ms   2.7990 Mcyc  13.5% x367
      is_face_offsets             476.90 us   286.14 kcyc   1.4% x1
      is_mesh_transform           336.95 us   202.17 kcyc   1.0% x1
      mesh_visibility              1.185 ms   710.85 kcyc   3.4% x1
  is_ripple_prepare                 1.09 us     0.65 kcyc   0.0% x1
  canvas_clear                     92.75 us    55.65 kcyc   0.3% x1
  canvas_buffer_wait                2.12 us     1.27 kcyc   0.0% x1
```

Wall min/mean/max was 31.791/34.579/35.748 ms.
Render peaked at 35.748 ms and averaged 34.578 ms.
The `is_timeline_step` scope averaged 34.292 ms per draw.

### Per-preset table

Completed-mesh means use windows after the built marker, with a 17-draw margin around fades, one shape draw per frame and zero build draws. Geometry records the seed and completed mesh separately. Live peaks and spills retain construction and fades.

| Preset or mode | Windows | V/E/F/I | `is_timeline_step` ms/frame | Hold peak ms | Live peak ms (frame) | Spilled | Peak fps |
|---|---:|---|---:|---:|---:|---:|---:|
| truncatedIcosidodecahedron_truncate50d_ambo_dual | 0 | 120/180/62/360 seed | — | — | 55.769 (2,481) | 0/312 | 16 |
| truncatedIcosahedron_hk58_chamfer63 | 0 | 60/90/32/180 seed | — | — | 32.679 (408) | 0/248 | 16 |
| truncatedIcosahedron_ambo_relax_truncate001_hankin59 | 0 | 60/90/32/180 seed | — | — | 47.388 (1,432) | 0/288 | 16 |
| truncatedCube_hk90_meta | 0 | 24/36/14/72 seed | — | — | 50.405 (934) | 0/368 | 16 |
| snubDodecahedron_truncate5d_ambo_dual | 0 | 60/150/92/300 seed | — | — | 35.686 (3,105) | 0/312 | 16 |
| rhombicuboctahedron_hk63_ambo_hk63 | 0 | 24/48/26/96 seed | — | — | 31.806 (3,553) | 0/280 | 16 |
| octahedron_hk17_ambo_hk73 | 0 | 6/12/8/24 seed | — | — | 35.016 (2,160) | 0/280 | 16 |
| icosidodecahedron_truncate5d_ambo_dual | 0 | 30/60/32/120 seed | — | — | 27.407 (2,752) | 0/312 | 16 |
| icosahedron_truncate25_hk60_ambo_relax100_hk60 | 0 | 12/30/20/60 seed | — | — | 41.073 (4,781) | 0/305 | 16 |
| icosahedron_snub_relax_truncate033_hankin62 | 0 | 12/30/20/60 seed | — | — | 34.431 (4,475) | 0/288 | 16 |
| icosahedron_ambo_truncate033_hankin59 | 0 | 12/30/20/60 seed | — | — | 29.996 (1,693) | 0/272 | 16 |
| dodecahedron_hk72_ambo_dual_hk20 | 0 | 20/30/12/60 seed | — | — | 33.895 (4,187) | 0/352 | 16 |
| dodecahedron_hk62_ambo_hk62 | 0 | 20/30/12/60 seed | — | — | 26.370 (187) | 0/278 | 16 |
| dodecahedron_hk54_ambo_hk72 | 0 | 20/30/12/60 seed | — | — | 27.350 (3,834) | 0/280 | 16 |
| dodecahedron_hk35_ambo_hk62_ambo_relax_hk42 | 0 | 20/30/12/60 seed | — | — | 57.183 (2,056) | 0/352 | 16 |
| dodecahedron_bevel2_relax_gyro | 0 | 20/30/12/60 seed | — | — | 34.678 (656) | 0/352 | 16 |

### Per-pixel figures

The counter tree records draw counts and total stage time. Per-pixel coverage and cycles per blend require a dedicated probe.

## Column-ISR / DMA marshaling cost

The complete live windows span 304.014004 s between ISR snapshots. The rows show calls per second, per-call min/mean/max and CPU share.

```text
isr_wake             18433.2/s 0.480 / 1.760 / 29.376 us   3.25%
  isr_pack            2304.0/s 4.535 / 7.439 / 23.536 us   1.71%
  isr_dma_submit      2304.0/s 0.578 / 0.935 / 11.198 us   0.22%
```

The inclusive wake share leaves about 60.47 ms of foreground time per display window. Pack and submit run inside the wake handler. DMA transfers asynchronously. The handler counters cover wake, column packing and submission.

## Summary ranking

1. `is_timeline_step` averaged 24.316 ms per draw (98.68% of root cycles).
2. `scan_mesh_raster` averaged 18.900 ms per draw (76.70% of root cycles).
3. `is_draw_shape` averaged 15.395 ms per draw (62.48% of root cycles).
4. `is_mesh_scan` averaged 14.324 ms per draw (58.13% of root cycles).
5. `is_build_draw` averaged 8.321 ms per draw (33.77% of root cycles).

## Caveats

- The DWT clock continues through interrupts. Render measurements reflect that interference.
- Blend counters can be attributed to their first caller. A per-pixel probe would add instrumentation cost, so this capture used standard counters.
- The `profile` build enables the same tagged selective-O3 regions as the shipping environment. The sweep uses authored dwell and departure timing.

## Harness

`targets/Profile/Profile.ino` emits the per-draw and window readouts. `tools/profile_one.sh` captures the locked board and attests both ELFs. Use `python tools/parse_profile.py build/prof/sweep-f0b565473/islamicstars_ship.log validate` for raw-window diagnostics, then apply the slot cutoff above.
