# HankinSolids on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

The shipping capture uses the authored Phantasm slot. It refreshes the earlier capture on this date.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz, COM3, serial 6362410 |
| Image | Shipping `profile`, GCC 15.2.1, newlib-nano, selective `-O3` on `-Os` |
| Driver | `POVSegmented<288, 4, 480>`, 288×144, segment 0 master, live flywheel and DMA interrupts |
| Source | Clean checkout at `f0b5654735a3842a1f811115eca120cf4c6bedce` |
| Method | DWT cycle counters, 16 draws per readout, 173 s capture, authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM3 bash tools/profile_one.sh HankinSolids profile 173 16` |

Raw capture `build/prof/sweep-f0b565473/hankinsolids_ship.log`. Raw log mtime 2026-12-17 19:36, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `4ee66ad19630d884af7e4ef13a6c70855b03c897c7a2ff94ef8452fac1a3e49c` |
| Profile ELF | `4033559eed573ab432fed028a9b121a14a9fb38341e9bcafd480ca45f2cb906d` |
| Phantasm ELF | `78d544c8d56f3bd8176f0489aaca26c7b314fa89e607c8a76fead6b3b0cccbda` |

Profile image memory in bytes is `FLASH: code:171392, data:163604, headers:9068   free for files:1687552 / RAM1: variables:314656, code:34664, padding:30872   free for local variables:144096 / RAM2: variables:520064  free for malloc/new:4224`.

Phantasm image memory in bytes is `FLASH: code:1352424, data:455280, headers:8872   free for files:215040 / RAM1: variables:313760, code:186568, padding:10040   free for local variables:13920 / RAM2: variables:520064  free for malloc/new:4224`.

In frames 1,409–1,424, the root measured 270,427,358 cycles at 600 MHz against 450,712 µs of measured wall time. The difference was 0.58 ppm.

## Frame cadence

**Live peak 32.278 ms at frame 1,915** during truncatedDodecahedron. Render averaged 17.311 ms with 0 spills over 2,703 confirmed live draws. A half-revolution at 480 RPM gives a 62.5 ms display window. One display quadrant has 10,368 pixels. Render excludes the display synchronization wait.

Setup draw 1 took 19.804 ms to render and 19.806 ms wall time. Live statistics begin at frame 2.

The linked Phantasm image sets a 170 s slot (1,360 revolutions). The standalone harness ISR snapshots bracket that elapsed time at 169.386589 s and 170.390537 s from the initial snapshot. Draw wall times and their rounding bound the completed live frames to 2–2,704. The full playlist handoff was outside the standalone measurement. Frames 2,705–2,720 sit inside the completion uncertainty. They peaked at 18.320 ms and had 0 spills. The later acquisition tail is outside the report.

README cells: peak 🟢 32.278 (18), spilled 🟢 0/2703 (0.00%).

README setup frame 1: 19.804 ms.

## Phase-by-phase readout

Nested counter rows give per-draw means and their share of root cycles. Each parent includes its children. The tree lists repeated labels as separate counter instances. Scope means combine instances at the same depth.

### Peak complete live readout (frames 1,905–1,920)

```text
frame                             27.332 ms  16.3995 Mcyc 100.0% x1
  pov_preserve_half               143.86 us    86.32 kcyc   0.5% x1
  hk_timeline_step                27.039 ms  16.2236 Mcyc  98.9% x1
    hk_update_hankin              345.64 us   207.39 kcyc   1.3% x1
    hk_draw_mesh                  26.149 ms  15.6897 Mcyc  95.7% x1
      hk_mesh_scan                25.436 ms  15.2614 Mcyc  93.1% x1
        scan_face_sweep            4.434 ms   2.6601 Mcyc  16.2% x1.81
          scan_sweep_column        1.454 ms   872.40 kcyc   5.3% x209
        mesh_sweep_paths           26.68 us    16.01 kcyc   0.1% x1.81
        scan_face_setup           171.05 us   102.63 kcyc   0.6% x5.75
        mesh_copy_capture          79.64 us    47.79 kcyc   0.3% x7.38
        mesh_capture              115.86 us    69.51 kcyc   0.4% x3.62
        mesh_classify             232.94 us   139.77 kcyc   0.9% x0.875
        scan_mesh_raster          18.414 ms  11.0483 Mcyc  67.4% x56.1
        scan_face_setup           952.77 us   571.66 kcyc   3.5% x56.1
      hk_mesh_transform           481.18 us   288.71 kcyc   1.8% x1
    hk_update_hankin              394.49 us   236.69 kcyc   1.4% x1
  canvas_clear                     97.95 us    58.77 kcyc   0.4% x1
  canvas_buffer_wait                3.96 us     2.37 kcyc   0.0% x1
```

Wall min/mean/max was 16.871/27.332/32.283 ms.
Render peaked at 32.278 ms and averaged 27.329 ms.
The `hk_timeline_step` scope averaged 27.039 ms per draw.

### Readout crossing a preset change (frames 2,513–2,528)

```text
frame                             21.065 ms  12.6388 Mcyc 100.0% x1
  pov_preserve_half               144.75 us    86.85 kcyc   0.7% x1
  hk_timeline_step                20.804 ms  12.4827 Mcyc  98.8% x1
    hk_conway_previous             35.16 us    21.10 kcyc   0.2% x0.312
    hk_draw_mesh                   3.530 ms   2.1179 Mcyc  16.8% x0.312
      hk_mesh_scan                 3.470 ms   2.0822 Mcyc  16.5% x0.312
      hk_mesh_transform             5.88 us     3.53 kcyc   0.0% x0.312
    hk_conway_compile              26.07 us    15.64 kcyc   0.1% x0.312
    hk_conway_sweep                49.43 us    29.66 kcyc   0.2% x0.312
    hk_update_hankin              322.83 us   193.70 kcyc   1.5% x0.625
    hk_draw_mesh                  15.967 ms   9.5804 Mcyc  75.8% x0.688
      hk_mesh_scan                15.773 ms   9.4635 Mcyc  74.9% x0.688
        scan_mesh_raster          17.953 ms  10.7717 Mcyc  85.2% x53.5
        scan_face_setup           841.65 us   504.99 kcyc   4.0% x57.2
      hk_mesh_transform            27.11 us    16.27 kcyc   0.1% x0.688
    hk_update_hankin              371.99 us   223.19 kcyc   1.8% x0.688
  canvas_clear                     89.04 us    53.42 kcyc   0.4% x1
  canvas_buffer_wait                5.49 us     3.29 kcyc   0.0% x1
```

Wall min/mean/max was 11.887/21.064/29.141 ms.
Render peaked at 29.136 ms and averaged 21.060 ms.
The `hk_timeline_step` scope averaged 20.804 ms per draw.

### Per-preset table

Means use complete single-owner readouts away from the first and last readout of longer ownership intervals. The stream records ownership changes. When it lacks separate transition or construction markers, interior means describe the observed preset or morph and can include residual transition work. Peaks and spills retain every live draw.

| Preset or mode | Windows | V/E/F/I | `hk_timeline_step` ms/frame | Hold peak ms | Live peak ms (frame) | Spilled | Peak fps |
|---|---:|---|---:|---:|---:|---:|---:|
| snubDodecahedron | 4 | — | 22.685 | — | 30.047 (2,597) | 0/117 | 16 |
| truncatedIcosidodecahedron | 4 | — | 22.264 | — | 31.044 (2,379) | 0/117 | 16 |
| truncatedDodecahedron | 4 | — | 21.725 | — | 32.278 (1,915) | 0/105 | 16 |
| truncatedTetrahedron | 3 | — | 21.083 | — | 27.162 (732) | 0/105 | 16 |
| rhombicosidodecahedron | 4 | — | 20.999 | — | 28.419 (2,199) | 0/117 | 16 |
| truncatedCube | 4 | — | 20.729 | — | 31.038 (972) | 0/105 | 16 |
| truncatedIcosahedron | 4 | — | 20.725 | — | 27.698 (2,035) | 0/105 | 16 |
| snubCube | 5 | — | 19.917 | — | 28.802 (1,628) | 0/117 | 16 |
| truncatedCuboctahedron | 5 | — | 19.382 | — | 30.568 (1,420) | 0/117 | 16 |
| truncatedOctahedron | 4 | — | 19.360 | — | 25.263 (1,100) | 0/105 | 16 |
| rhombicuboctahedron | 4 | — | 18.875 | — | 22.958 (1,216) | 0/105 | 16 |
| icosidodecahedron | 8 | — | 17.310 | — | 25.956 (1,809) | 0/285 | 16 |
| icosahedron | 5 | — | 16.767 | — | 22.742 (569) | 0/176 | 16 |
| cuboctahedron | 7 | — | 16.608 | — | 21.132 (828) | 0/285 | 16 |
| octahedron | 6 | — | 16.454 | — | 21.442 (289) | 0/177 | 16 |
| dodecahedron | 8 | — | 15.896 | — | 22.526 (480) | 0/225 | 16 |
| cube | 6 | — | 15.244 | — | 22.327 (199) | 0/213 | 16 |
| tetrahedron | 4 | — | 13.909 | — | 17.920 (4) | 0/127 | 16 |

### Per-pixel figures

The counter tree records draw counts and total stage time. Per-pixel coverage and cycles per blend require a dedicated probe.

## Column-ISR / DMA marshaling cost

The complete live windows span 167.996061 s between ISR snapshots. The rows show calls per second, per-call min/mean/max and CPU share.

```text
isr_wake             18433.2/s 0.475 / 1.704 / 30.778 us   3.14%
  isr_pack            2304.0/s 6.296 / 7.495 / 14.980 us   1.73%
  isr_dma_submit      2304.0/s 0.575 / 0.934 / 11.346 us   0.22%
```

The inclusive wake share leaves about 60.54 ms of foreground time per display window. Pack and submit run inside the wake handler. DMA transfers asynchronously. The handler counters cover wake, column packing and submission.

## Summary ranking

1. `hk_timeline_step` averaged 17.036 ms per draw (98.37% of root cycles).
2. `hk_draw_mesh` averaged 16.434 ms per draw (94.90% of root cycles).
3. `hk_mesh_scan` averaged 16.017 ms per draw (92.49% of root cycles).
4. `scan_mesh_raster` averaged 12.704 ms per draw (73.36% of root cycles).
5. `scan_face_sweep` averaged 1.981 ms per draw (11.44% of root cycles).

## Caveats

- The DWT clock continues through interrupts. Render measurements reflect that interference.
- Blend counters can be attributed to their first caller. A per-pixel probe would add instrumentation cost, so this capture used standard counters.
- The `profile` build enables the same tagged selective-O3 regions as the shipping environment. The sweep uses authored dwell and departure timing.

## Harness

`targets/Profile/Profile.ino` emits the per-draw and window readouts. `tools/profile_one.sh` captures the locked board and attests both ELFs. Use `python tools/parse_profile.py build/prof/sweep-f0b565473/hankinsolids_ship.log validate` for raw-window diagnostics, then apply the slot cutoff above.
