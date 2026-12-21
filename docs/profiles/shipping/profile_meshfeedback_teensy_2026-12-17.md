# MeshFeedback on-device profile — Teensy 4.0, segmented mode (2026-12-17, **selective -O3**)

The shipping capture uses the authored Phantasm slot. It refreshes the earlier capture on this date.

## Setup

| Item | Configuration |
|---|---|
| Hardware | Teensy 4.0 at 600 MHz, COM4, serial 6362390 |
| Image | Shipping `profile`, GCC 15.2.1, newlib-nano, selective `-O3` on `-Os` |
| Driver | `POVSegmented<288, 4, 480>`, 288×144, segment 0 master, live flywheel and DMA interrupts |
| Source | Clean checkout at `f0b5654735a3842a1f811115eca120cf4c6bedce` |
| Method | DWT cycle counters, 16 draws per readout, 184 s capture, authored timing |
| Reproduce | `HS_PROFILE_TREE="$PWD" HS_TEENSY_PORT=COM4 bash tools/profile_one.sh MeshFeedback profile 184 16` |

Raw capture `build/prof/sweep-f0b565473/meshfeedback_ship.log`. Raw log mtime 2026-12-17 20:11, America/Los_Angeles.

| Artifact | SHA-256 |
|---|---|
| Raw log | `3748071b5fd1fb1b414bfc9e89c024cf70ddf0fa299366513114d0855cb641ce` |
| Profile ELF | `47ecb87db5729bdf2b77378abf83c59ebe0f4486d900e505024cf63d40667ae1` |
| Phantasm ELF | `78d544c8d56f3bd8176f0489aaca26c7b314fa89e607c8a76fead6b3b0cccbda` |

Profile image memory in bytes is `FLASH: code:196240, data:190848, headers:9200   free for files:1635328 / RAM1: variables:314208, code:46408, padding:19128   free for local variables:144544 / RAM2: variables:520064  free for malloc/new:4224`.

Phantasm image memory in bytes is `FLASH: code:1352424, data:455280, headers:8872   free for files:215040 / RAM1: variables:313760, code:186568, padding:10040   free for local variables:13920 / RAM2: variables:520064  free for malloc/new:4224`.

In frames 513–528, the root measured 499,497,385 cycles at 600 MHz against 832,496 µs of measured wall time. The difference was 0.43 ppm.

## Frame cadence

**Live peak 56.139 ms at frame 2,651** during preset 12. Render averaged 47.350 ms with 0 spills over 2,886 confirmed live draws. A half-revolution at 480 RPM gives a 62.5 ms display window. MeshFeedback renders the full 41,472-pixel feedback canvas. Render excludes the display synchronization wait.

Setup draw 1 took 32.084 ms to render and 32.085 ms wall time. Live statistics begin at frame 2.

The linked Phantasm image sets a 181 s slot (1,448 revolutions). The standalone harness ISR snapshots bracket that elapsed time at 180.421790 s and 181.424671 s from the initial snapshot. Draw wall times and their rounding bound the completed live frames to 2–2,887. The full playlist handoff was outside the standalone measurement. Frames 2,888–2,892 sit inside the completion uncertainty. They peaked at 52.999 ms and had 0 spills. The later acquisition tail is outside the report.

README cells: peak 🟢 56.139 (12), spilled 🟢 0/2886 (0.00%).

README setup frame 1: 32.084 ms.

## Phase-by-phase readout

Nested counter rows give per-draw means and their share of root cycles. Each parent includes its children. The tree lists repeated labels as separate counter instances. Scope means combine instances at the same depth.

### Peak complete live readout (frames 2,641–2,656)

```text
frame                             44.939 ms  26.9636 Mcyc 100.0% x1
  feedback_forward                826.60 us   495.96 kcyc   1.8% x1
  mf_mesh_draw                     9.493 ms   5.6957 Mcyc  21.1% x1
  mf_feedback_flush               34.406 ms  20.6435 Mcyc  76.6% x1
    feedback_composite            33.400 ms  20.0402 Mcyc  74.3% x1
    feedback_populate             490.46 us   294.28 kcyc   1.1% x1
  mf_timeline_step                104.55 us    62.73 kcyc   0.2% x1
  mf_apply_params                  56.94 us    34.16 kcyc   0.1% x1
  canvas_buffer_wait                2.35 us     1.41 kcyc   0.0% x1
```

Wall min/mean/max was 42.657/44.939/56.141 ms.
Render peaked at 56.139 ms and averaged 44.937 ms.
The `mf_feedback_flush` scope averaged 34.406 ms per draw.

### Readout crossing a preset change (frames 1,201–1,216)

```text
frame                             51.500 ms  30.9000 Mcyc 100.0% x1
  feedback_forward                 1.386 ms   831.76 kcyc   2.7% x1
  mf_mesh_draw                     7.952 ms   4.7713 Mcyc  15.4% x1
  mf_feedback_flush               41.961 ms  25.1765 Mcyc  81.5% x1
    feedback_composite            32.639 ms  19.5837 Mcyc  63.4% x1
    feedback_populate              7.766 ms   4.6593 Mcyc  15.1% x1
  mf_timeline_step                114.63 us    68.78 kcyc   0.2% x1
    animation_noise_clock           0.19 us     0.11 kcyc   0.0% x1
  mf_apply_params                  27.41 us    16.45 kcyc   0.1% x1
  canvas_buffer_wait                2.43 us     1.46 kcyc   0.0% x1
```

Wall min/mean/max was 49.744/51.500/53.655 ms.
Render peaked at 53.653 ms and averaged 51.498 ms.
The `mf_feedback_flush` scope averaged 41.961 ms per draw.

### Per-preset table

Means use complete single-owner readouts away from the first and last readout of longer ownership intervals. The stream records ownership changes. When it lacks separate transition or construction markers, interior means describe the observed preset or morph and can include residual transition work. Peaks and spills retain every live draw.

| Preset or mode | Windows | V/E/F/I | `mf_feedback_flush` ms/frame | Hold peak ms | Live peak ms (frame) | Spilled | Peak fps |
|---|---:|---|---:|---:|---:|---:|---:|
| preset 3 | 12 | — | 42.737 | — | 53.279 (638) | 0/241 | 16 |
| preset 9 | 12 | — | 42.231 | — | 54.029 (2,070) | 0/241 | 16 |
| preset 5 | 12 | — | 42.053 | — | 52.295 (1,162) | 0/241 | 16 |
| preset 2 | 13 | — | 40.925 | — | 48.573 (259) | 0/241 | 16 |
| preset 6 | 12 | — | 40.379 | — | 53.653 (1,208) | 0/241 | 16 |
| preset 8 | 12 | — | 40.121 | — | 53.177 (1,847) | 0/241 | 16 |
| preset 4 | 12 | — | 38.200 | — | 46.137 (746) | 0/241 | 16 |
| preset 1 | 12 | — | 37.192 | — | 48.447 (160) | 0/239 | 16 |
| preset 7 | 12 | — | 37.041 | — | 48.931 (1,448) | 0/241 | 16 |
| preset 11 | 12 | — | 34.357 | — | 53.264 (2,410) | 0/241 | 16 |
| preset 12 | 12 | — | 33.940 | — | 56.139 (2,651) | 0/237 | 16 |
| preset 10 | 12 | — | 33.875 | — | 51.061 (2,169) | 0/241 | 16 |

### Per-pixel figures

The counter tree records draw counts and total stage time. Per-pixel coverage and cycles per blend require a dedicated probe.

## Column-ISR / DMA marshaling cost

The complete live windows span 179.000859 s between ISR snapshots. The rows show calls per second, per-call min/mean/max and CPU share.

```text
isr_wake             18433.2/s 0.476 / 1.761 / 28.310 us   3.25%
  isr_pack            2304.0/s 4.595 / 7.475 / 11.233 us   1.72%
  isr_dma_submit      2304.0/s 0.631 / 0.942 / 12.631 us   0.22%
```

The inclusive wake share leaves about 60.47 ms of foreground time per display window. Pack and submit run inside the wake handler. DMA transfers asynchronously. The handler counters cover wake, column packing and submission.

## Summary ranking

1. `mf_feedback_flush` averaged 38.640 ms per draw (81.57% of root cycles).
2. `feedback_composite` averaged 31.275 ms per draw (66.02% of root cycles).
3. `mf_mesh_draw` averaged 7.319 ms per draw (15.45% of root cycles).
4. `feedback_populate` averaged 6.079 ms per draw (12.83% of root cycles).
5. `feedback_forward` averaged 1.235 ms per draw (2.61% of root cycles).

## Caveats

- The DWT clock continues through interrupts. Render measurements reflect that interference.
- Blend counters can be attributed to their first caller. A per-pixel probe would add instrumentation cost, so this capture used standard counters.
- The `profile` build enables the same tagged selective-O3 regions as the shipping environment. The sweep uses authored dwell and departure timing.

## Harness

`targets/Profile/Profile.ino` emits the per-draw and window readouts. `tools/profile_one.sh` captures the locked board and attests both ELFs. Use `python tools/parse_profile.py build/prof/sweep-f0b565473/meshfeedback_ship.log validate` for raw-window diagnostics, then apply the slot cutoff above.
